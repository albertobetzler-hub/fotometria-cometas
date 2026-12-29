"""Formatação e incertezas dos resultados, sem novos ajustes fotométricos ou astrométricos."""
from io import BytesIO
from zipfile import ZipFile
import numpy as np
import pandas as pd

GRANDEZAS=('B','V','R','B-V','V-R')
FOTO=['Objeto','JD (UTC)','Catálogo']+[c for g in GRANDEZAS for c in (g,'σ('+g+')')]+['Aviso']
ASTRO=['permID','provID','trkSub','stn','obsTime','ra','dec','mag','band','astCat','mode',
       'observador','medidor','telescópio','abertura (m)','Aviso']


def _numero(v):
    try:
        x=float(v)
        return x if np.isfinite(x) else None
    except (ValueError,TypeError,OverflowError):
        return None


def _jacobianos(T):
    """Derivadas exatas das equações existentes; ordem (b, v, r).

    As cores são diferenças das derivadas, não erros de magnitudes
    tratadas como independentes. Não se ajusta nenhum coeficiente.
    """
    j={}
    if all(_numero(T.get(k)) is not None for k in ('Tvr','Tv')):
        a,v=float(T['Tvr']),float(T['Tv'])
        j['V-R']=np.array([0.,a,-a])
        j['V']=np.array([0.,1.+v*a,-v*a])
        j['R']=j['V']-j['V-R']
    if _numero(T.get('Tbv')) is not None:
        b=float(T['Tbv'])
        j['B-V']=np.array([b,-b,0.])
        if 'V' in j:
            j['B']=j['V']+j['B-V']
        elif _numero(T.get('Tb')) is not None:
            t=float(T['Tb'])
            j['B']=np.array([1.+t*b,-t*b,0.])
            j['V']=j['B']-j['B-V']
    return j


def _incertezas(linha, dp, medidas, T):
    """DP da calibração como componente empírica + ruído da própria fonte.

    A dispersão NÃO é dividida por sqrt(N): as estimativas compartilham
    coeficientes e fluxos. Não somar separadamente um jackknife dos mesmos
    coeficientes como se fosse independente dessa dispersão.
    """
    erros={}
    para_fonte=medidas.loc[medidas.filtro.isin(('B','V','R')) & medidas.magnitude.notna()]
    for _,r in para_fonte.iterrows():
        snr=_numero(r.get('SNR'))
        if snr is not None and snr>0:
            erros[r.filtro]=(2.5/np.log(10.))/snr
    flags=[]
    if len(para_fonte):
        ganhos=pd.to_numeric(para_fonte.ganho_e_ADU,errors='coerce')
        if (~np.isfinite(ganhos)|(ganhos<=0)).any():
            flags.append('Ganho desconhecido; incerteza parcial (sem Poisson da fonte)')
        if any(v>2.5/np.log(10.)/5. for v in erros.values()):
            flags.append('SNR < 5')
    jac=_jacobianos(T)
    for g in GRANDEZAS:
        if _numero(linha.get(g)) is None:
            continue
        j=jac.get(g)
        d=_numero(dp.get(g))
        if j is None or d is None or d<0 or any(
                a!=0 and b not in erros for a,b in zip(j,'BVR')):
            flags.append('Incerteza indisponível')
            continue
        var=sum((a*erros[b])**2 for a,b in zip(j,'BVR') if a!=0)
        linha['σ('+g+')']=float(np.sqrt(d*d+var))
    return list(dict.fromkeys(flags))


def _coeficientes(res, expo):
    c=res.get('Coeficientes',pd.DataFrame())
    if {'exposicao','coeficiente','T'}.issubset(c.columns):
        return c.loc[c.exposicao.eq(expo)].set_index('coeficiente')['T'].to_dict()
    return {}


def _fotometria(resultados,principal,medidas,avisos,consultas,meta):
    out=[]
    modelos={}
    faltas=[str(c.get('servico','Campo')) for c in consultas
            if c.get('status') not in ('OK',None)]
    aviso_campo='; '.join(dict.fromkeys(
        (['Consulta incompleta: '+', '.join(dict.fromkeys(faltas))] if faltas else [])+
        (['Fotometria de variáveis incompleta; revisar.'] if avisos else [])))
    for label,res in resultados.items():
        for grupo,g in res['Resumo'].groupby('exposicao',sort=True):
            expo=int(grupo)
            cat=str(res['Catalogo'].loc[res['Catalogo'].exposicao.eq(expo),'catalogo'].iloc[0]) if 'Catalogo' in res else label
            fonte=principal.loc[principal.grupo.eq(expo)&principal.calibracao.eq(cat)]
            p=fonte.loc[fonte.filtro.eq('V')]
            T=_coeficientes(res,expo)
            modelos[(cat,expo)]=T
            jd=_numero(p.iloc[0].JD_UTC) if len(p) else None
            nome=meta.get('objeto') or meta.get('designacao') or (p.iloc[0].estrela if len(p) else 'Objeto principal')
            linha={'Objeto':nome,'JD (UTC)':jd,'Catálogo':cat,'Aviso':aviso_campo}
            dp={}
            for _,r in g.iterrows():
                if r.grandeza in GRANDEZAS:
                    linha[r.grandeza]=_numero(r.mediana)
                    dp[r.grandeza]=_numero(r.dp_amostral)
            flags=_incertezas(linha,dp,fonte,T)
            linha['Aviso']='; '.join(filter(None,[linha['Aviso'],*flags]))
            # Sinalizar problemas relevantes, sem reproduzir os diagnósticos.
            if 'Alertas' in res and len(res['Alertas']):
                alertas=res['Alertas']
                if {'exposicao','nivel','mensagem'}.issubset(alertas.columns):
                    a=alertas.loc[alertas.exposicao.eq(expo)&alertas.nivel.eq('Atenção'),'mensagem'].astype(str)
                    msg='; '.join(a).lower()
                    extras=[]
                    if 'céu' in msg: extras.append('Revisar fundo de céu')
                    if 'coeficiente' in msg: extras.append('Revisar coeficientes')
                    if extras: linha['Aviso']='; '.join(filter(None,[linha['Aviso'],*extras]))
            out.append(linha)
    if not medidas.empty:
        variaveis=medidas.loc[medidas.classe.eq('Variável')]
        for (nome,cat,grupo),g in variaveis.groupby(['estrela','calibracao','grupo'],sort=False):
            if not g.magnitude.notna().any(): continue
            v=g.loc[g.filtro.eq('V')]
            linha={'Objeto':nome,'Catálogo':cat,
                   'JD (UTC)':_numero(v.iloc[0].JD_UTC) if len(v) else None}
            dp={}
            for _,r in g.iterrows():
                if r.filtro in ('B','V','R'):
                    linha[r.filtro]=_numero(r.magnitude)
                    dp[r.filtro]=_numero(r.dp_calibracao)
            if len(v):
                for k in ('B-V','V-R'):
                    linha[k]=_numero(v.iloc[0].get(k))
                    dp[k]=_numero(v.iloc[0].get('DP('+k+')'))
            flags=_incertezas(linha,dp,g,modelos.get((cat,int(grupo)),{}))
            alerta='; '.join(g.alertas.fillna('').astype(str)).lower()
            if 'magnitude não independente' in alerta: flags.append('Fonte usada como referência')
            if g.magnitude.isna().any(): flags.append('Bandas incompletas')
            if 'saturação' in alerta and 'limite de saturação não informado' not in alerta:
                flags.append('Revisar saturação')
            linha['Aviso']='; '.join(flags)
            out.append(linha)
    return pd.DataFrame(out,columns=FOTO)


def _astrometria(datadir,principal,meta,dados):
    # Consumir a mesma tabela que o exportador MPC original já produz.
    # Não publicar coordenadas que o exportador não validou.
    erro=''
    try:
        if isinstance(dados,tuple): raise ValueError(str(dados[0]))
        with ZipFile(dados) as z:
            tab=pd.read_csv(BytesIO(z.read('astrometria.csv')))
    except Exception as exc:
        tab=pd.DataFrame()
        erro=str(exc) or 'Astrometria indisponível.'
    campos={'codigo':'código MPC','designacao':'designação','tipo_id':'tipo de designação',
            'observador':'observador','medidor':'medidor','design':'tipo de telescópio',
            'abertura':'abertura','detector':'detector'}
    ausentes=[nome for k,nome in campos.items() if not meta.get(k)]
    if meta.get('conflitos'):
        ausentes.append('confirmar headers divergentes')
    out=[]
    for b in ('B','V','R'):
        for f in datadir.get('fits'+b,[]):
            rows=tab.loc[tab.imagem.eq(f)] if 'imagem' in tab else pd.DataFrame()
            r=rows.iloc[0] if len(rows) else pd.Series(dtype=object)
            valido=str(r.get('status','')).startswith('Validada')
            ra=_numero(r.get('ra_wcs')) if valido else None
            dec=_numero(r.get('dec_wcs')) if valido else None
            valido=valido and ra is not None and dec is not None
            p=principal.loc[principal.imagem.eq(f)&principal.filtro.eq(b)]
            if len(p)>1:
                preferido=p.loc[p.calibracao.astype(str).str.contains('Gaia',case=False,na=False)]
                if len(preferido):p=preferido
            mag=_numero(p.iloc[0].magnitude) if len(p) else None
            linha={k:meta.get('designacao','') if meta.get('tipo_id')==k else '' for k in ('permID','provID','trkSub')}
            linha.update(stn=meta.get('codigo',''),obsTime=r.get('obsTime',''),ra=ra,dec=dec,
                         mag=mag,band=b if mag is not None else '',astCat='Gaia3' if valido else '',
                         mode=meta.get('detector',''),observador=meta.get('observador',''),
                         medidor=meta.get('medidor',''))
            linha['telescópio']=meta.get('design','')
            linha['abertura (m)']=_numero(meta.get('abertura'))
            flags=[]
            if not valido:
                detalhe=r.get('alerta','')
                flags.append('Não validada: '+(str(detalhe) if pd.notna(detalhe) and detalhe else erro or 'sem solução validada'))
            if ausentes:flags.append('Completar: '+', '.join(ausentes))
            linha['Aviso']='; '.join(flags)
            out.append(linha)
    return pd.DataFrame(out,columns=ASTRO)


def montar(datadir,resultados,principal,medidas,avisos,consultas,meta,dados_astro):
    fotos=_fotometria(resultados,principal,medidas,avisos,consultas,meta)
    astro=_astrometria(datadir,principal,meta,dados_astro)
    out=BytesIO()
    with pd.ExcelWriter(out,engine='openpyxl') as w:
        for nome,frame in (('Fotometria',fotos),('Astrometria',astro)):
            frame.to_excel(w,sheet_name=nome,index=False)
            ws=w.sheets[nome];ws.freeze_panes='A2';ws.auto_filter.ref=ws.dimensions
            for col in ws.columns:
                h=col[0].value
                for c in col[1:]:
                    # Impedir a interpretação de identificações/textos como fórmulas.
                    if c.data_type=='f': c.data_type='s'
                    if c.value is not None and isinstance(c.value,(int,float)):
                        if h in GRANDEZAS or h.startswith('σ(') or h=='mag':
                            c.number_format='0.000'
                        elif h in ('ra','dec'):c.number_format='0.00000000'
                        elif h=='JD (UTC)':c.number_format='0.00000000'
                ws.column_dimensions[col[0].column_letter].width=min(
                    50,max(12,len(str(h))+2,max((len(str(c.value)) for c in col[1:] if c.value is not None),default=0)+2))
    out.seek(0)
    return out
