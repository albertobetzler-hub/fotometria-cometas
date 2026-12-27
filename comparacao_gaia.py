"""Comparação experimental, sem modificar as medições originais."""
import numpy as np
import pandas as pd
from reducao_cientifica import processar, _transformar_2mass
from catalogo_gaia import consultar_gaia

def _chaves(res, exp):
    if res is None:
        return set()
    ref = res['Referencias'].loc[res['Referencias'].exposicao == exp]
    return set(zip(ref.x.astype(float), ref.y.astype(float)))

def comparar(table, datadir, consulta=consultar_gaia):
    resultados = {}
    mensagens = []
    enriquecida = table.copy()
    for c in ('gaia_id','gaia_b','gaia_v','gaia_r'):
        enriquecida[c] = None if c == 'gaia_id' else np.nan
    try:
        enriquecida = (consultar_gaia(table, datadir, permitir_sem_fotometria=True)
                       if consulta is consultar_gaia else consulta(table, datadir))
        resultados['Gaia'] = processar(enriquecida, datadir.copy(), catalogo='Gaia GSPC',
                                       excluir_variaveis=True)
    except Exception as exc:
        mensagens.append({'exposicao':None,'metodo':'Gaia','mensagem':
            f'Gaia indisponível ou referências insuficientes ({type(exc).__name__}): {exc}. Resultado 2MASS mantido; Gaia não calculado.'})
    baseline = processar(enriquecida, datadir.copy(), excluir_variaveis=True)
    resultados = {'2MASS':baseline, **resultados}
    for exp, f in enumerate(datadir['fitsV'], 1):
        ref = enriquecida.loc[(enriquecida.tipo=='src') & (enriquecida.banda=='fitsV:'+f)]
        flag = ref.get('gaia_variabilidade', pd.Series(None, index=ref.index, dtype=object))
        nvar = int(flag.eq('VARIABLE').sum())
        nsem = int((~flag.isin(['VARIABLE', 'NOT_AVAILABLE', 'CONSTANT'])).sum())
        if nvar or nsem:
            mensagens.append({'exposicao':exp,'metodo':'Ambos','mensagem':
                f'Gaia VARIABLE: {nvar} referência(s) excluída(s); variabilidade não verificada: {nsem}.'})
    comuns = {}
    if 'Gaia' in resultados:
        for exp in range(1,len(datadir['fitsV'])+1):
            # As comparações comuns são independentes por exposição, portanto
            # uma exposição com poucas referências não invalida as demais.
            conjunto = _chaves(baseline,exp) & _chaves(resultados['Gaia'],exp)
            if len(conjunto)<4:
                mensagens.append({'exposicao':exp,'metodo':'Comuns','mensagem':'Menos de quatro referências comuns; controle não calculado.'})
                continue
            one = {k:[v[exp-1]] if k in ('fitsB','fitsV','fitsR') and v else [] for k,v in datadir.items() if k in ('fitsB','fitsV','fitsR')}
            try:
                a=processar(enriquecida,one.copy(),referencias_fixas={1:conjunto}, excluir_variaveis=True)
                b=processar(enriquecida,one.copy(),catalogo='Gaia GSPC',referencias_fixas={1:conjunto}, excluir_variaveis=True)
                if _chaves(a,1)!=conjunto or _chaves(b,1)!=conjunto:
                    raise ValueError('Amostras finais não coincidem.')
                for res in (a,b):
                    for quadro in res.values():
                        if 'exposicao' in quadro:
                            quadro['exposicao'] = exp
                comuns[exp]=(a,b)
            except (ValueError,KeyError,IndexError,np.linalg.LinAlgError) as exc:
                mensagens.append({'exposicao':exp,'metodo':'Comuns','mensagem':f'Controle indisponível: {exc}'})
    return resultados, comuns, enriquecida, mensagens

def _linha(res,exp,rotulo):
    out={}
    if res is not None:
        a=res['Resumo'].query('exposicao == @exp').set_index('grandeza')
        out[f'N {rotulo}']=len(_chaves(res,exp))
    else:
        a=pd.DataFrame()
        out[f'N {rotulo}']=None
    for g in ('V','B-V','V-R'):
        for stat,desc in (('mediana',''),('dp_amostral','DP '),('media','Média '),('mad_normalizado','MADn ')):
            out[f'{desc}{g} {rotulo}']=float(a.loc[g,stat]) if g in a.index else None
    return out

def quadros_comparacao(resultados,comuns,enriquecida,mensagens,datadir,jds):
    baseline=resultados['2MASS'];gaia=resultados.get('Gaia')
    summary=[];common=[];stars=[];coef=[];resid=[];alert=list(mensagens)
    for exp,f in enumerate(datadir['fitsV'],1):
        line={'JD (UTC)':jds.get(exp),'Exposição':exp}
        summary.append({**line,**_linha(baseline,exp,'2MASS'),**_linha(gaia,exp,'Gaia'),
                        'Status Gaia':'Calculado' if gaia is not None else 'Indisponível; ver Alertas'})
        ca,cb=comuns.get(exp,(None,None))
        common.append({**line,**_linha(ca,exp,'2MASS'),**_linha(cb,exp,'Gaia'),
                       'Status':'Mesmas estrelas finais' if ca is not None else 'Não calculado'})
        ref=enriquecida.loc[(enriquecida.tipo=='src')&(enriquecida.banda=='fitsV:'+f)].copy()
        jk=_transformar_2mass(pd.to_numeric(ref.j,errors='coerce').reset_index(drop=True),pd.to_numeric(ref.k,errors='coerce').reset_index(drop=True))
        ref['B 2MASS (estimado)']=(jk.V+jk['B-V']).to_numpy()
        ref['V 2MASS (estimado)']=jk.V.to_numpy()
        ref['R 2MASS (estimado)']=(jk.V-jk['V-R']).to_numpy()
        for label,res in [('Usada 2MASS',baseline),('Usada Gaia',gaia),('Usada em ambos (controle)',ca)]:
            keys=_chaves(res,exp)
            ref[label]=[(float(x),float(y)) in keys for x,y in zip(ref.x,ref.y)]
        ref['Exposição']=exp
        ref=ref.rename(columns={'j':'J 2MASS','k':'K 2MASS','gaia_b':'B Gaia','gaia_v':'V Gaia','gaia_r':'R Gaia','gaia_id':'ID Gaia'})
        cols=['Exposição','sid','ra','dec','x','y','J 2MASS','K 2MASS','B 2MASS (estimado)','V 2MASS (estimado)','R 2MASS (estimado)','ID Gaia','B Gaia','V Gaia','R Gaia','Usada 2MASS','Usada Gaia','Usada em ambos (controle)']
        stars.append(ref.reindex(columns=cols))
    all_methods=list(resultados.items())
    for exp,(a,b) in comuns.items():
        all_methods += [('2MASS - comuns',a),('Gaia - comuns',b)]
    for name,res in all_methods:
        coef.append(res['Coeficientes'].assign(amostra=name))
        resid.append(res['Residuos'].assign(amostra=name))
        alert.extend(res['Alertas'].assign(metodo=name).to_dict('records'))
    return {'Resultados':pd.DataFrame(summary),'Estrelas comuns':pd.DataFrame(common),
            'Estrelas':pd.concat(stars,ignore_index=True),'Coeficientes':pd.concat(coef,ignore_index=True),
            'Residuos':pd.concat(resid,ignore_index=True),'Alertas':pd.DataFrame(alert)}
