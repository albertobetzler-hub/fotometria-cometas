"""Redução diferencial BVR/BV/VR para imagens FITS já alinhadas.

Preserva a mediana de múltiplas aberturas de céu, de mesma área da abertura
fotométrica. Usa as equações de Bruce Gary. Os coeficientes são calculados
com referências ópticas estimadas de J,K (2MASS), NÃO por padrões ópticos.
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm

BANDAS = ('fitsB', 'fitsV', 'fitsR')


def _medidas_banda(table, band, filename):
    subset = table[table['banda'].astype(str) == f'{band}:{filename}'].copy()
    if subset.empty:
        raise ValueError(f'Não há medições para {band}:{filename}.')
    sky = pd.to_numeric(subset.loc[subset.tipo == 'sky', 'flux'], errors='coerce').dropna()
    if len(sky) < 12:
        raise ValueError(f'{band}:{filename}: são necessárias ao menos 12 amostras do céu.')
    med = float(np.median(sky))
    subset['flux_liquido'] = pd.to_numeric(subset.flux, errors='coerce') - med
    # Fonte ruim não invalida toda a exposição. Apenas o objeto precisa de fluxo válido.
    target = subset.loc[subset.tipo == 'obj', 'flux_liquido']
    if len(target) != 1 or not np.isfinite(target.iloc[0]) or target.iloc[0] <= 0:
        raise ValueError(f'{band}:{filename}: objeto sem fluxo líquido positivo, ou múltiplos objetos.')
    good = subset['flux_liquido'].gt(0) & np.isfinite(subset['flux_liquido'])
    subset['m_inst'] = np.nan
    subset.loc[good, 'm_inst'] = -2.5*np.log10(subset.loc[good,'flux_liquido'].astype(float))
    subset['ceu_mediano'] = med
    subset['ceu_dp_amostral'] = float(np.std(sky, ddof=1))
    subset['n_ceu'] = int(len(sky))
    return subset


def _associar(base, outras, banda, tolerancia=5.0):
    """Associa por ID quando disponível; senão por vizinhança, sem bloquear ausentes."""
    base=base.reset_index(drop=True)
    outras=outras.reset_index(drop=True)
    if not len(base): return base.copy()
    matches=[]; used=set()
    has_sid=('sid' in base and 'sid' in outras and
             base.sid.notna().all() and outras.sid.notna().all() and
             base.sid.astype(str).is_unique and outras.sid.astype(str).is_unique)
    if has_sid:
        lookup={str(v):i for i,v in enumerate(outras.sid)}
        matches=[lookup.get(str(v),None) for v in base.sid]
    else:
        a=base[['x','y']].to_numpy(float)
        b=outras[['x','y']].to_numpy(float) if len(outras) else np.empty((0,2))
        for xy in a:
            if not len(b): matches.append(None);continue
            d=np.sqrt(np.sum((b-xy)**2,axis=1))
            indices=np.argsort(d)
            idx=next((int(z) for z in indices if z not in used and d[z]<=tolerancia),None)
            matches.append(idx)
            if idx is not None: used.add(idx)
    result=[]
    for idx in matches:
        if idx is None: result.append({col:np.nan for col in outras.columns})
        else: result.append(outras.iloc[idx].to_dict())
    return pd.DataFrame(result).reindex(columns=outras.columns).reset_index(drop=True)


def _transformar_2mass(j, k):
    jk = j - k
    return pd.DataFrame({
        'J': j, 'K': k, 'J-K': jk,
        'V-R': .3458*jk**3 - .5401*jk**2 + 1.0038*jk + .0451,
        'V': j + 1.4688*jk**3 - 2.325*jk**2 + 3.5143*jk + .1496,
        'B-V': .2807*jk**3 - .4535*jk**2 + 1.7006*jk + .0484,
    })


def _regressao(x, y, nome):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 4 or np.ptp(x) < .05:
        raise ValueError(f'{nome}: referências insuficientes ou intervalo de cor < 0,05 mag.')
    X = sm.add_constant(x)
    fit = sm.QuantReg(y, X).fit(q=.5, max_iter=5000)
    slope = float(fit.params[1])
    if not np.isfinite(slope) or abs(slope) < 1e-8:
        raise ValueError(f'{nome}: inclinação indefinida ou próxima de zero.')
    res = y - np.asarray(fit.predict(X))
    # Leave-one-out para diagnosticar instabilidade das inclinações.
    loo = []
    for z in range(len(x)):
        mask = np.arange(len(x)) != z
        try:
            lfit = sm.QuantReg(y[mask], sm.add_constant(x[mask])).fit(q=.5, max_iter=2000)
            loo.append(float(lfit.params[1]))
        except (ValueError, np.linalg.LinAlgError):
            continue
    s_loo = float(np.sqrt((len(loo)-1)/len(loo) * np.sum((np.array(loo)-np.mean(loo))**2))) if len(loo) == len(x) else np.nan
    return slope, {'coeficiente': nome, 'n_estrelas': len(x), 'intervalo_cor_mag': float(np.ptp(x)),
                   'inclinacao': slope, 'intercepto': float(fit.params[0]),
                   'dp_residuos_mag': float(np.std(res, ddof=1)),
                   'dp_jackknife_inclinacao': s_loo}, x, y, res



def _modelos_transformacao(std, magnitudes):
    """Mesmos pares (x,y) usados na calibração Gary original."""
    v = magnitudes['fitsV']
    Vi = std['V'].to_numpy(float)
    bv = std['B-V'].to_numpy(float)
    vr = std['V-R'].to_numpy(float)
    modelos = {}
    if 'fitsR' in magnitudes:
        r = magnitudes['fitsR']
        modelos['Tvr'] = (vr, v-r)
        modelos['Tv'] = (vr, Vi-v)
    if 'fitsB' in magnitudes:
        b = magnitudes['fitsB']
        modelos['Tbv'] = (bv, b-v)
        if 'fitsR' not in magnitudes:
            modelos['Tb'] = (bv, std['B'].to_numpy(float)-b)
    return modelos


def _filtrar_referencias_robusto(std, magnitudes, limiar=2.5, minimo=8, max_iter=3):
    """Rejeição global pelas regressões, sem escolher estrelas pelas cores do objeto.

    Usa a mesma máscara de referências em todos os coeficientes. Mantém o máximo
    de estrelas com suporte; nenhum corte para amostras muito pequenas.
    """
    from warnings import catch_warnings, simplefilter
    n = len(std)
    ativos = np.ones(n, dtype=bool)
    modelos = _modelos_transformacao(std, magnitudes)
    detalhes = []
    if n < minimo:
        return ativos, detalhes
    for rodada in range(max_iter):
        candidatos = np.zeros(n, dtype=bool)
        for tag, (xx, yy) in modelos.items():
            x = np.asarray(xx, float)[ativos]
            y = np.asarray(yy, float)[ativos]
            if len(x) < minimo or np.ptp(x) < .05:
                continue
            try:
                with catch_warnings():
                    simplefilter('ignore')
                    ajustado = sm.QuantReg(y, sm.add_constant(x)).fit(q=.5, max_iter=5000)
                res = y - np.asarray(ajustado.predict(sm.add_constant(x)))
            except (ValueError, np.linalg.LinAlgError):
                continue
            centro = float(np.median(res))
            sigma = float(1.4826*np.median(np.abs(res-centro)))
            if not np.isfinite(sigma) or sigma < 1e-8:
                # Sem dispersão genuína, não rejeitar por resíduos numéricos.
                continue
            # Piso contra rejeição de diferenças desprezíveis. 2,5 MAD é
            # um corte robusto, não uma exigência de SNR ou amplitude mínima.
            corte = max(limiar*sigma, 0.03)
            fora = np.abs(res-centro) > corte
            candidatos[np.flatnonzero(ativos)[fora]] = True
        n_rejeitar = int(np.sum(candidatos))
        if n_rejeitar == 0:
            break
        # Não eliminar a amostra necessária à calibração.
        if int(ativos.sum()) - n_rejeitar < minimo:
            detalhes.append('Rejeição robusta interrompida: amostra insuficiente.')
            break
        ativos[candidatos] = False
        detalhes.append(f'Iteração {rodada+1}: {n_rejeitar} referência(s) discrepante(s) removida(s).')
    return ativos, detalhes




def _filtrar_sinal_dinamico(grouped, s_v, alinhadas, valid, catalogo='2MASS'):
    """Uma máscara para todas as bandas, a partir de SINAL / ruído do céu.

    A variabilidade das aberturas de céu é um indicador de ruído empírico,
    NÃO um SNR fotométrico absoluto (não inclui necessariamente Poisson da fonte).
    O escore de cada estrela é o menor entre as bandas disponíveis. Detecta
    somente valores anormalmente baixos na distribuição de log(escore), sem
    limiar de SNR, número de estrelas ou fração predeterminados.
    """
    n = len(s_v)
    todas = np.ones(n, dtype=bool)
    if n < 12:
        return todas, False
    escores = []
    bandas = {'fitsV':s_v}
    for banda in ('fitsB','fitsR'):
        if banda in grouped:
            bandas[banda] = alinhadas[banda].loc[valid].reset_index(drop=True)
    for banda, fontes in bandas.items():
        # Mesma área de abertura e mesmas posições de céu da redução.
        ruido = float(grouped[banda]['ceu_dp_amostral'].iloc[0])
        flux = pd.to_numeric(fontes['flux_liquido'], errors='coerce').to_numpy(float)
        if not np.isfinite(ruido) or ruido <= 0:
            return todas, False
        escores.append(flux / ruido)
    menor = np.min(np.column_stack(escores), axis=1)
    if not np.all(np.isfinite(menor) & (menor > 0)):
        # Referências não positivas já deveriam ter sido removidas antes.
        return todas, False
    logq = np.log(menor)
    q1, q3 = np.quantile(logq, [.25, .75])
    iqr = float(q3 - q1)
    if not np.isfinite(iqr) or iqr <= 1e-10:
        return todas, False
    # Regra robusta de Tukey no log do sinal relativo ao céu: rejeita só a
    # cauda inferior *atípica*; não procura um mínimo de dispersão a posteriori.
    escolhidas = logq >= (q1 - 1.5*iqr)
    if np.all(escolhidas):
        return todas, False
    # A calibração exige variedade de cores: na falta dela, conservar a amostra.
    jk = (pd.to_numeric(s_v['j'],errors='coerce').to_numpy(float)
          -pd.to_numeric(s_v['k'],errors='coerce').to_numpy(float))
    # Para referências Gaia sem fotometria 2MASS, conservar a diversidade
    # das cores ópticas efetivamente empregadas. No fluxo antigo, nada muda.
    cores = [jk]
    if catalogo == 'Gaia GSPC' and not np.isfinite(jk).all():
        cores = []
        for banda, a, b in (('fitsB','gaia_b','gaia_v'), ('fitsR','gaia_v','gaia_r')):
            if banda in grouped:
                cores.append(s_v[a].to_numpy(float)-s_v[b].to_numpy(float))
    if int(escolhidas.sum()) < 8 or any(
            not np.isfinite(c[escolhidas]).all() or np.ptp(c[escolhidas]) < .05
            for c in cores):
        return todas, True
    return escolhidas, False


def _diagnostico_ceu(df, exposicao, band):
    """Avaliação não intrusiva; não modifica a subtração mediana do céu."""
    sky = df[df.tipo == 'sky'].copy()
    f = pd.to_numeric(sky.flux, errors='coerce').to_numpy(float)
    f = f[np.isfinite(f)]
    if len(f) < 3:
        return None
    med = float(np.median(f))
    mad = float(1.4826*np.median(np.abs(f-med)))
    desvio = float(np.std(f, ddof=1))
    suspeitas = int(np.count_nonzero(np.abs(f-med)>3.5*mad)) if mad > 0 else 0
    gradiente = np.nan
    pos = sky[['x','y']].apply(pd.to_numeric, errors='coerce').to_numpy(float)
    flux = pd.to_numeric(sky.flux, errors='coerce').to_numpy(float)
    ok = np.isfinite(pos).all(axis=1) & np.isfinite(flux)
    if np.count_nonzero(ok)>=6:
        xy = pos[ok]; valores = flux[ok]
        desenho = np.column_stack([np.ones(len(xy)), xy[:,0]-np.mean(xy[:,0]), xy[:,1]-np.mean(xy[:,1])])
        try:
            modelo = np.linalg.lstsq(desenho, valores, rcond=None)[0]
            previsto = desenho @ modelo
            gradiente = float(np.ptp(previsto))
        except np.linalg.LinAlgError:
            pass
    alerta = ('Verificar céu: possível contaminação ou gradiente.'
              if suspeitas > 0 or (np.isfinite(gradiente) and gradiente > max(3*mad, .03*abs(med)))
              else '')
    return {'exposicao':exposicao,'filtro':band,'n_regioes':len(f),
            'ceu_mediano_ADU':med,'dp_regioes_ADU':desvio,
            'dispersao_relativa_pct':100*desvio/abs(med) if med else np.nan,
            'regioes_suspeitas':suspeitas,'gradiente_estimado_ADU':gradiente,'alerta':alerta}

def _stats(values):
    a = np.asarray(values, float)
    a = a[np.isfinite(a)]
    n = len(a)
    return {'n': n, 'media': float(np.mean(a)) if n else np.nan,
            'mediana': float(np.median(a)) if n else np.nan,
            'dp_amostral': float(np.std(a, ddof=1)) if n > 1 else np.nan,
            'mad_normalizado': float(1.4826*np.median(np.abs(a-np.median(a)))) if n > 1 else np.nan,
            # erro padrão somente descritivo: medições compartilham fluxo do objeto e catálogos
            'ep_media_condicional': float(np.std(a, ddof=1)/np.sqrt(n)) if n > 1 else np.nan}


def processar(table, datadir, catalogo="2MASS", referencias_fixas=None, excluir_variaveis=False, gaia_sem_jk=False):
    """Retorna dict de DataFrames para livro Excel; sem depender de sessão Flask."""
    if catalogo not in ("2MASS", "Gaia GSPC"):
        raise ValueError("Catálogo desconhecido.")
    for key in BANDAS:
        datadir.setdefault(key, [])
    n = len(datadir['fitsV'])
    if not n or not (datadir['fitsB'] or datadir['fitsR']):
        raise ValueError('É preciso V mais B e/ou R.')
    for key in ('fitsB', 'fitsR'):
        if datadir[key] and len(datadir[key]) != n:
            raise ValueError(f'{key}: número de imagens diferente de V; forme pares ou trios de exposições.')
    must = {'banda','tipo','x','y','flux','j','k'}
    if not must.issubset(table.columns):
        raise ValueError(f'Colunas obrigatórias ausentes: {sorted(must-set(table.columns))}.')
    medidas = []
    referencias = []
    estimativas = []
    coeficientes = []
    residuos = []
    resumo = []
    alertas = []
    diagnosticos_ceu = []
    for i in range(n):
        names = {key: datadir[key][i] for key in BANDAS if datadir[key]}
        grouped = {key: _medidas_banda(table, key, filename) for key, filename in names.items()}
        for key, df in grouped.items():
            medidas.append(df.assign(exposicao=i+1, filtro=key))
            diag = _diagnostico_ceu(df, i+1, key)
            if diag:
                diagnosticos_ceu.append(diag)
                if diag['alerta']:
                    alertas.append({'exposicao':i+1,'nivel':'Atenção',
                                    'mensagem':f"{key}: {diag['alerta']}"})
        # A mesma referência deve existir e ser corretamente identificada entre filtros.
        bv = grouped['fitsV']
        s_v_total = bv[bv.tipo == 'src'].reset_index(drop=True)
        s_v = s_v_total.copy()
        o_v = bv[bv.tipo == 'obj'].reset_index(drop=True)
        if len(o_v) != 1:
            raise ValueError(f'Exposição {i+1}: exige exatamente 1 objeto por banda.')
        # Filtragem uniforme das mesmas estrelas; evitar alteração de ordem.
        k = pd.to_numeric(s_v.k, errors='coerce').to_numpy(float)
        j = pd.to_numeric(s_v.j, errors='coerce').to_numpy(float)
        valid = np.isfinite(j) & np.isfinite(k) & ((j-k)>-.1) & ((j-k)<1.) & np.isfinite(s_v.m_inst.to_numpy(float))
        if catalogo == "Gaia GSPC" and gaia_sem_jk:
            valid = np.isfinite(s_v.m_inst.to_numpy(float))
        # Identificar fontes equivalentes nas demais bandas antes de filtrar.
        alinhadas={}
        for band in ('fitsB','fitsR'):
            if band in grouped:
                alinhadas[band]=_associar(s_v_total,grouped[band][grouped[band].tipo=='src'],band)
                valid &= np.isfinite(pd.to_numeric(alinhadas[band].m_inst, errors='coerce').to_numpy(float))
        if catalogo == "Gaia GSPC":
            # Mantém a seleção inicial 2MASS e o critério existente J-K.
            # Só utiliza magnitudes Gaia nas bandas disponíveis.
            bandas_gaia = {'fitsV':'gaia_v', 'fitsB':'gaia_b', 'fitsR':'gaia_r'}
            for band in grouped:
                coluna = bandas_gaia[band]
                if coluna not in s_v:
                    raise ValueError("Gaia: magnitudes não consultadas.")
                valid &= np.isfinite(pd.to_numeric(s_v[coluna], errors='coerce'))
            valid &= s_v.gaia_id.notna()
            valid &= ~s_v.gaia_id.duplicated(keep=False)
            if int(valid.sum()) < 4:
                raise ValueError("Gaia: menos de quatro referências válidas.")
        if excluir_variaveis and 'gaia_variabilidade' in s_v:
            variaveis = s_v.gaia_variabilidade.eq('VARIABLE').fillna(False).to_numpy(dtype=bool)
            valid &= ~variaveis
        if excluir_variaveis and 'variavel_catalogada' in s_v:
            # Gaia DR3 e VSX, identificadas antes de qualquer ajuste.
            valid &= ~s_v.variavel_catalogada.eq(True).fillna(False).to_numpy(dtype=bool)
        if referencias_fixas is not None:
            permitidas = referencias_fixas.get(i+1, set())
            valid &= np.array([(float(x),float(y)) in permitidas for x,y in zip(s_v.x,s_v.y)])
        s_v = s_v.loc[valid].reset_index(drop=True)
        if len(s_v)<4:
            raise ValueError(f'Exposição {i+1}: apenas {len(s_v)} referências válidas; são necessárias pelo menos 4 para ajustar as transformações.')
        if len(s_v)<8: alertas.append({'exposicao':i+1,'nivel':'Atenção','mensagem':f'Apenas {len(s_v)} estrelas utilizáveis; calibração potencialmente instável.'})

        # Primeiro: um único filtro dinâmico de qualidade fotométrica, antes
        # de qualquer ajuste e sem depender da magnitude ou cor do objeto.
        if referencias_fixas is None:
            mascara_sinal, insuficiente = _filtrar_sinal_dinamico(grouped, s_v, alinhadas, valid, catalogo)
        else:
            # Controle experimental: interseção das amostras finais dos dois
            # métodos, sem nova rejeição diferencial por catálogo.
            mascara_sinal, insuficiente = np.ones(len(s_v), dtype=bool), False
        if insuficiente:
            alertas.append({'exposicao':i+1,'nivel':'Atenção',
                            'mensagem':'Seleção de qualidade limitada pela quantidade ou variedade de cores das referências.'})
        s_v = s_v.loc[mascara_sinal].reset_index(drop=True)
        # Máscara conjunta preserva a correspondência das estrelas entre bandas.
        alinhadas_validas = {}
        for band in ('fitsB','fitsR'):
            if band in grouped:
                alinhadas_validas[band] = alinhadas[band].loc[valid].reset_index(drop=True).loc[mascara_sinal].reset_index(drop=True)
        std = _transformar_2mass(pd.to_numeric(s_v.j).reset_index(drop=True), pd.to_numeric(s_v.k).reset_index(drop=True))
        std['B'] = std['V'] + std['B-V']
        std['R'] = std['V'] - std['V-R']
        if catalogo == "Gaia GSPC":
            for letra in ("B", "V", "R"):
                std[letra] = pd.to_numeric(s_v["gaia_"+letra.lower()], errors="coerce").to_numpy(float)
            std["B-V"] = std["B"] - std["V"]
            std["V-R"] = std["V"] - std["R"]
        # Um único conjunto de estrelas é usado nos coeficientes e nas
        # estimativas finais. Recalcular os ajustes após exclusão robusta.
        mags = {'fitsV': s_v.m_inst.to_numpy(float)}
        for band in ('fitsB','fitsR'):
            if band in grouped:
                mags[band] = alinhadas_validas[band]['m_inst'].to_numpy(float)
        if referencias_fixas is None:
            mascara_robusta, detalhes_rejeicao = _filtrar_referencias_robusto(std, mags)
        else:
            mascara_robusta, detalhes_rejeicao = np.ones(len(std), dtype=bool), []
        removidas = int(np.sum(~mascara_robusta))

        for detalhe in detalhes_rejeicao:
            if 'interrompida' in detalhe:
                alertas.append({'exposicao':i+1,'nivel':'Atenção','mensagem':detalhe})
        # Registrar quais estrelas foram usadas, sem esconder excluídas.
        std = std.loc[mascara_robusta].reset_index(drop=True)
        s_v = s_v.loc[mascara_robusta].reset_index(drop=True)
        s = {'fitsV': s_v}
        o = {'fitsV': o_v}
        for band in ('fitsB', 'fitsR'):
            if band in grouped:
                s[band] = alinhadas_validas[band].loc[mascara_robusta].reset_index(drop=True)
                o[band] = grouped[band][grouped[band].tipo=='obj'].reset_index(drop=True)
        v = s_v.m_inst.to_numpy(float)
        vo = float(o_v.m_inst.iloc[0])
        Vi = std['V'].to_numpy(float)
        BV = std['B-V'].to_numpy(float)
        VR = std['V-R'].to_numpy(float)
        vals = {}
        fitted = {}
        def fit(x, y, tag, reciprocal=False):
            slope, diagnostic, xx, yy, residual = _regressao(x, y, tag)
            T = 1/slope if reciprocal else slope
            diagnostic.update({'exposicao':i+1, 'T':T, 'metodo':'regressao quantilica q=0.5',
                              'catalogo':('Gaia DR3 GSPC (JKC)' if catalogo == 'Gaia GSPC' else 'BVR estimado de 2MASS J,K')})
            coeficientes.append(diagnostic)
            if diagnostic['dp_residuos_mag']>0.15:
                alertas.append({'exposicao':i+1,'nivel':'Atenção','mensagem':f'{tag}: dispersão dos resíduos {diagnostic["dp_residuos_mag"]:.3f} mag (>0,15 mag).'})
            if np.isfinite(diagnostic['dp_jackknife_inclinacao']) and abs(diagnostic['dp_jackknife_inclinacao'])>0.25*abs(diagnostic['inclinacao']):
                alertas.append({'exposicao':i+1,'nivel':'Atenção','mensagem':f'{tag}: coeficiente sensível à exclusão de referências (jackknife).'})
            for xi, yi, ri in zip(xx,yy,residual):
                residuos.append({'exposicao':i+1, 'coeficiente':tag, 'x':xi,'y':yi,'residuo':ri})
            return T
        if 'fitsR' in s:
            r = s['fitsR'].m_inst.to_numpy(float)
            ro = float(o['fitsR'].m_inst.iloc[0])
            Tvr = fit(VR, v-r, 'Tvr', True)
            Tv = fit(VR, Vi-v, 'Tv')
            vR = VR+Tvr*((vo-ro)-(v-r))
            Vcal = vo+(Vi-v)+Tv*(vR-VR)
            vals.update({'V-R':vR, 'V':Vcal, 'R':Vcal-vR})
        if 'fitsB' in s:
            b = s['fitsB'].m_inst.to_numpy(float)
            bo = float(o['fitsB'].m_inst.iloc[0])
            Tbv = fit(BV, b-v, 'Tbv', True)
            bV = BV+Tbv*((bo-vo)-(b-v))
            vals['B-V'] = bV
            if 'fitsR' not in s:
                Tb = fit(BV, std['B'].to_numpy(float)-b, 'Tb')
                # Gary BV: diferenças de cores PADRÃO na correção de B.
                Bcal = bo+(std['B'].to_numpy(float)-b)+Tb*(bV-BV)
                vals.update({'B':Bcal, 'V':Bcal-bV})
            else:
                vals['B'] = vals['V'] + bV
        refs = pd.concat([s_v[['x','y']].reset_index(drop=True), std], axis=1)
        if catalogo == 'Gaia GSPC':
            refs['gaia_id'] = s_v.gaia_id.to_numpy()
        refs['exposicao'] = i+1
        referencias.append(refs)
        for indice, col in vals.items():
            if len(col) != len(s_v):
                raise ValueError(f'{indice}: divergência entre objeto e estrelas de comparação.')
            for star_idx, val in enumerate(col):
                estimativas.append({'exposicao':i+1,'indice_estrela':star_idx+1, 'grandeza':indice,'estimativa_mag':float(val)})
            resumo.append({'exposicao':i+1,'grandeza':indice,**_stats(col)})
    if not alertas: alertas.append({'exposicao':None,'nivel':'OK','mensagem':'Nenhum alerta automático de qualidade pelos critérios implementados.'})
    return {'Alertas':pd.DataFrame(alertas), 'Resumo':pd.DataFrame(resumo), 'Estimativas':pd.DataFrame(estimativas),
            'Coeficientes':pd.DataFrame(coeficientes), 'Residuos':pd.DataFrame(residuos),
            'Referencias':pd.concat(referencias,ignore_index=True),
            'DiagnosticoCeu':pd.DataFrame(diagnosticos_ceu),
            'Medicoes':pd.concat(medidas,ignore_index=True)}
