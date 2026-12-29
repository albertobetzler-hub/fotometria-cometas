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


def _identificacao_mpc(previsao):
    """Usar o número ou a designação fornecidos pelo SkyBoT, nunca o nome do alvo principal."""
    import re
    nome=str(previsao.get('identificacao','')).strip()
    numero=str(previsao.get('numero_mpc','')).strip()
    classe=str(previsao.get('classe','')).lower()
    if classe!='comet' and re.fullmatch(r'[1-9]\d*',numero):
        return numero,''
    if re.fullmatch(r'\d+[PDI](?:-[A-Z]+)?',nome):
        return nome,''
    if re.fullmatch(r'(?:[ACDPIX]/)?\d{4} [A-Z][A-Z0-9]*\d*(?:-[A-Z]+)?',nome):
        return '',nome
    return '',''


def _moveis_validados(medidas, moveis, solucoes):
    """Reutilizar detecção/fluxo existentes e a WCS realmente validada, nunca a efeméride."""
    if medidas.empty or not moveis or not solucoes:
        return pd.DataFrame()
    from astrometria_mpc import _world, _propagar, _xyz
    # Só uma associação inequívoca do detector existente por nome e imagem.
    previsoes={}
    for r in moveis:
        if r.get('associacao')=='Possível associação posicional':
            k=(r.get('imagem'),r.get('identificacao'))
            previsoes.setdefault(k,[]).append(r)
    out=[]; estrelas={}
    for _,m in medidas.loc[medidas.classe.eq('Móvel conhecido')].iterrows():
        f,nome=m.imagem,m.estrela
        pp=previsoes.get((f,nome),[])
        if len(pp)!=1 or f not in solucoes:
            continue
        p=pp[0]
        snr,flux,x,y=(_numero(m.get(k)) for k in ('SNR','fluxo_liquido_ADU','x','y'))
        # Mesmo limiar de qualidade já empregado pelo exportador e detector.
        if snr is None or snr<5 or flux is None or flux<=0 or x is None or y is None:
            continue
        try:
            w,cat,t=solucoes[f]
            if f not in estrelas:
                if cat is None or cat.empty:
                    continue
                pos=_propagar(cat.fillna({'pmRA':0.,'pmDE':0.}),t)
                estrelas[f]=_xyz(pos[:,0],pos[:,1])
            ra,dec=map(float,_world(w,np.asarray([[x,y]],float))[0])
            if not (0<=ra<360 and -90<=dec<=90):
                continue
            alvo=_xyz(np.array([ra]),np.array([dec]))[0]
            rp,dp,lim=(_numero(p.get(k)) for k in ('ra_prevista_deg','dec_prevista_deg','raio_associacao_arcsec'))
            if rp is None or dp is None or lim is None or lim<=0 or abs(dp)>90:
                continue
            previsto=_xyz(np.array([rp]),np.array([dp]))[0]
            margem=2*np.sin(np.deg2rad(min(lim/3600.,180.))/2)
            if np.linalg.norm(alvo-previsto)>margem:
                continue
            # Uma estrela Gaia na posição medida pode ser uma sobreposição,
            # não uma detecção do asteroide. Usar a tolerância astrométrica
            # original (sem expandir com o erro da efeméride).
            tol=max(2.,lim-max(0.,_numero(p.get('erro_efemeride_arcsec')) or 0.))
            raio_estrela=2*np.sin(np.deg2rad(min(tol/3600.,180.))/2)
            if np.any(np.linalg.norm(estrelas[f]-alvo,axis=1)<=raio_estrela):
                continue
            perm,prov=_identificacao_mpc(p)
            linha=m.to_dict()
            linha.update(ra_medida=ra,dec_medida=dec,permID=perm,provID=prov,
                         obsTime=t.isoformat(timespec='milliseconds').replace('+00:00','Z'))
            out.append(linha)
        except (ValueError,TypeError,KeyError,IndexError,AttributeError,OverflowError,np.linalg.LinAlgError):
            # Uma fonte adicional inválida não impede a redução já concluída.
            continue
    return pd.DataFrame(out)


def _moveis_com_fotometria(datadir, validos):
    """Só reportar BVR/cores calculadas de uma sequência completa e mensurável."""
    if validos.empty:
        return validos
    grupos=[]
    for (_,_,grupo),g in validos.groupby(['estrela','calibracao','grupo'],sort=False):
        i=int(grupo)-1
        esperadas={b for b in ('B','V','R') if 0<=i<len(datadir.get('fits'+b,[]))}
        if (esperadas and set(g.filtro)==esperadas and len(g)==len(esperadas)
                and all(_numero(v) is not None for v in g.magnitude)):
            grupos.append(g)
    return pd.concat(grupos,ignore_index=True) if grupos else validos.iloc[:0]


def _astrometria_moveis(meta, validos, foto):
    """Linhas ADES de posição medida; magnitude opcional quando BVR completo."""
    if validos.empty:
        return pd.DataFrame(columns=ASTRO)
    campos={'codigo':'código MPC','observador':'observador','medidor':'medidor',
            'design':'tipo de telescópio','abertura':'abertura','detector':'detector'}
    ausentes=[nome for k,nome in campos.items() if not meta.get(k)]
    if meta.get('conflitos'):
        ausentes.append('confirmar headers divergentes')
    out=[]
    for (nome,f,b),g in validos.groupby(['estrela','imagem','filtro'],sort=False):
        # Uma coordenada por exposição, independentemente do catálogo fotométrico.
        preferido=g.loc[g.calibracao.astype(str).str.contains('Gaia',case=False,na=False)]
        r=(preferido if len(preferido) else g).iloc[0]
        p=foto.loc[(foto.estrela.eq(nome)&foto.imagem.eq(f)&foto.filtro.eq(b))] if not foto.empty else foto
        if len(p):
            q=p.loc[p.calibracao.astype(str).str.contains('Gaia',case=False,na=False)]
            mag=_numero((q if len(q) else p).iloc[0].magnitude)
        else:
            mag=None
        flags=['Revisar associação posicional SkyBoT: '+str(nome)]
        if not r.permID and not r.provID:
            flags.append('Confirmar designação MPC')
        if ausentes:
            flags.append('Completar: '+', '.join(ausentes))
        out.append(dict(permID=r.permID,provID=r.provID,trkSub='',stn=meta.get('codigo',''),
                        obsTime=r.obsTime,ra=r.ra_medida,dec=r.dec_medida,
                        mag=mag,band=b if mag is not None else '',astCat='Gaia3',
                        mode=meta.get('detector',''),observador=meta.get('observador',''),
                        medidor=meta.get('medidor',''),telescópio=meta.get('design',''),
                        **{'abertura (m)':_numero(meta.get('abertura')),'Aviso':'; '.join(flags)}))
    return pd.DataFrame(out,columns=ASTRO)


def _fotometria(resultados,principal,medidas,avisos,consultas,meta,moveis_foto=None):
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
        if moveis_foto is not None and not moveis_foto.empty:
            variaveis=pd.concat([variaveis,moveis_foto],ignore_index=True)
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
            if g.classe.eq('Móvel conhecido').all():
                flags.append('Revisar associação posicional SkyBoT')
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


def montar(datadir,resultados,principal,medidas,avisos,consultas,meta,dados_astro,
           moveis=(),solucoes_validadas=None):
    # Uma falha na inclusão de móveis não impede a entrega anterior.
    try:
        validos=_moveis_validados(medidas,moveis,solucoes_validadas if not isinstance(dados_astro,tuple) else None)
        moveis_foto=_moveis_com_fotometria(datadir,validos)
        extras=_astrometria_moveis(meta,validos,moveis_foto)
    except Exception:
        import logging
        logging.getLogger(__name__).exception('Falha na inclusão de objetos móveis')
        moveis_foto=pd.DataFrame()
        extras=pd.DataFrame(columns=ASTRO)
        consultas=[*consultas,dict(servico='SkyBoT (associação)',status='Falha')]
    fotos=_fotometria(resultados,principal,medidas,avisos,consultas,meta,moveis_foto)
    astro=_astrometria(datadir,principal,meta,dados_astro)
    if not extras.empty:
        astro=pd.concat([astro,extras],ignore_index=True)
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
