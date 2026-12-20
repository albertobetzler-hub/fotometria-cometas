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
    if len(sky) < 3:
        raise ValueError(f'{band}:{filename}: são necessárias ao menos 3 amostras do céu.')
    med = float(np.median(sky))
    subset['flux_liquido'] = pd.to_numeric(subset.flux, errors='coerce') - med
    objs = subset.tipo.isin(['src', 'obj'])
    if (subset.loc[objs, 'flux_liquido'] <= 0).any() or subset.loc[objs, 'flux_liquido'].isna().any():
        raise ValueError(f'{band}:{filename}: fluxo líquido não positivo/indefinido em estrela ou objeto.')
    subset.loc[objs, 'm_inst'] = -2.5 * np.log10(subset.loc[objs, 'flux_liquido'].astype(float))
    subset['ceu_mediano'] = med
    subset['ceu_dp_amostral'] = float(np.std(sky, ddof=1))
    subset['n_ceu'] = int(len(sky))
    return subset


def _associar(base, outras, banda, tolerancia=2.0):
    """Associa fontes em imagens alinhadas via coordenadas; rejeita ambiguidades."""
    base = base.reset_index(drop=True)
    outras = outras.reset_index(drop=True)
    if len(base) != len(outras):
        raise ValueError(f'{banda}: números de fontes diferentes entre filtros ({len(base)} x {len(outras)}).')
    if not len(base):
        return base
    a = base[['x', 'y']].to_numpy(float)
    b = outras[['x', 'y']].to_numpy(float)
    distances = np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(axis=2))
    matches = distances.argmin(axis=1)
    if len(set(matches)) != len(matches) or np.any(distances[np.arange(len(matches)), matches] > tolerancia):
        raise ValueError(f'{banda}: associação espacial ambígua; confira coordenadas e imagens alinhadas.')
    return outras.iloc[matches].reset_index(drop=True)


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


def _stats(values):
    a = np.asarray(values, float)
    a = a[np.isfinite(a)]
    n = len(a)
    return {'n': n, 'media': float(np.mean(a)) if n else np.nan,
            'mediana': float(np.median(a)) if n else np.nan,
            'dp_amostral': float(np.std(a, ddof=1)) if n > 1 else np.nan,
            # erro padrão somente descritivo: medições compartilham fluxo do objeto e catálogos
            'ep_media_condicional': float(np.std(a, ddof=1)/np.sqrt(n)) if n > 1 else np.nan}


def processar(table, datadir):
    """Retorna dict de DataFrames para livro Excel; sem depender de sessão Flask."""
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
    for i in range(n):
        names = {key: datadir[key][i] for key in BANDAS if datadir[key]}
        grouped = {key: _medidas_banda(table, key, filename) for key, filename in names.items()}
        for key, df in grouped.items():
            medidas.append(df.assign(exposicao=i+1, filtro=key))
        # A mesma referência deve existir e ser corretamente identificada entre filtros.
        bv = grouped['fitsV']
        s_v_total = bv[bv.tipo == 'src'].reset_index(drop=True)
        s_v = s_v_total.copy()
        o_v = bv[bv.tipo == 'obj'].reset_index(drop=True)
        if len(s_v) < 12 or len(o_v) != 1:
            raise ValueError(f'Exposição {i+1}: exige >=12 estrelas de referência e exatamente 1 cometa por banda.')
        # Filtragem uniforme das mesmas estrelas; evitar alteração de ordem.
        k = pd.to_numeric(s_v.k, errors='coerce').to_numpy(float)
        j = pd.to_numeric(s_v.j, errors='coerce').to_numpy(float)
        valid = np.isfinite(j-k) & ((j-k) > -.1) & ((j-k) < 1.)
        s_v = s_v.loc[valid].reset_index(drop=True)
        if len(s_v) < 12:
            raise ValueError('Menos de 12 estrelas com J-K entre -0,1 e 1,0.')
        std = _transformar_2mass(pd.to_numeric(s_v.j).reset_index(drop=True), pd.to_numeric(s_v.k).reset_index(drop=True))
        std['B'] = std['V'] + std['B-V']
        std['R'] = std['V'] - std['V-R']
        s = {'fitsV': s_v}
        o = {'fitsV': o_v}
        for band in ('fitsB', 'fitsR'):
            if band in grouped:
                s[band] = _associar(s_v_total, grouped[band][grouped[band].tipo == 'src'], band).loc[valid].reset_index(drop=True)
                o[band] = _associar(o_v, grouped[band][grouped[band].tipo == 'obj'], band)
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
                              'catalogo':'BVR estimado de 2MASS J,K'})
            coeficientes.append(diagnostic)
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
        refs['exposicao'] = i+1
        referencias.append(refs)
        for indice, col in vals.items():
            if len(col) != len(s_v):
                raise ValueError(f'{indice}: divergência entre objeto e estrelas de comparação.')
            for star_idx, val in enumerate(col):
                estimativas.append({'exposicao':i+1,'indice_estrela':star_idx+1, 'grandeza':indice,'estimativa_mag':float(val)})
            resumo.append({'exposicao':i+1,'grandeza':indice,**_stats(col)})
    return {'Resumo':pd.DataFrame(resumo), 'Estimativas':pd.DataFrame(estimativas),
            'Coeficientes':pd.DataFrame(coeficientes), 'Residuos':pd.DataFrame(residuos),
            'Referencias':pd.concat(referencias,ignore_index=True),
            'Medicoes':pd.concat(medidas,ignore_index=True)}
