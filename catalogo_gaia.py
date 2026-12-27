"""Consultas regionais 2MASS e Gaia DR3/GSPC pelo VizieR."""
from io import BytesIO
import logging

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

LOG = logging.getLogger('gunicorn.error')
BANDAS = ('b', 'v', 'r')
COLUNAS = ['gaia_id', 'gaia_b', 'gaia_v', 'gaia_r', 'gaia_variabilidade']
RAIO_ARCSEC = 2.0
LIMITE = 100000
VIZIER_SERVIDORES = (
    ('IDIA', 'vizier.idia.ac.za'),
    ('Harvard', 'vizier.cfa.harvard.edu'),
    ('Strasbourg', 'vizier.cds.unistra.fr'),
)
CAMPOS = ['source_id', 'ra', 'dec'] + [
    f'{b}_jkc_{s}' for b in BANDAS for s in ('mag', 'flag')
]


def _xyz(ra, dec):
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack((np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)))


def _regiao(coords):
    xyz = _xyz(coords.ra, coords.dec)
    c = xyz.mean(axis=0)
    if np.linalg.norm(c) < 1e-12:
        raise ValueError('Gaia: referências não constituem um campo único.')
    c /= np.linalg.norm(c)
    ra = np.degrees(np.arctan2(c[1], c[0])) % 360
    dec = np.degrees(np.arctan2(c[2], np.hypot(c[0], c[1])))
    dist = np.degrees(np.arctan2(np.linalg.norm(np.cross(xyz, c), axis=1), xyz @ c))
    # Margem suficiente para incluir todos os candidatos dentro de 2 arcsec.
    return ra, dec, float(dist.max() + (RAIO_ARCSEC + 0.1)/3600)


def _id_exato(v):
    if pd.isna(v):
        return None
    if isinstance(v, (float, np.floating)):
        raise ValueError('Gaia: identificador recebido em ponto flutuante.')
    return str(int(v))


def _normalizar(result):
    if not set(CAMPOS).issubset(result.columns):
        raise ValueError('Gaia: resposta sem as colunas esperadas.')
    if len(result) >= LIMITE:
        raise ValueError('Gaia: limite de resultados atingido.')
    result = result.copy()
    if 'variabilidade' not in result:
        result['variabilidade'] = None
    result = result[CAMPOS + ['variabilidade']].copy()
    result['variabilidade'] = result['variabilidade'].map(
        lambda v: (v.decode() if isinstance(v, bytes) else str(v)).strip().upper()
        if pd.notna(v) else None)
    result['source_id'] = result.source_id.map(_id_exato)
    for col in CAMPOS[1:]:
        result[col] = pd.to_numeric(result[col], errors='coerce')
    if result.source_id.isna().any() or not (
        np.isfinite(result.ra) & np.isfinite(result.dec)
        & result.ra.between(0, 360, inclusive='left')
        & result.dec.between(-90, 90)
    ).all():
        raise ValueError('Gaia: resposta com posições ou identificadores inválidos.')
    if result.source_id.duplicated().any():
        raise ValueError('Gaia: identificadores duplicados na resposta.')
    return result


def _ler_votable(conteudo, colunas):
    """Valida a resposta antes de aceitar uma tabela, inclusive se vazia."""
    from astropy.io.votable import parse
    if not conteudo.strip():
        raise ValueError('Resposta HTTP vazia.')
    # Erros de serviço não podem ser tratados como ausência de estrelas.
    try:
        vot = parse(BytesIO(conteudo))
    except Exception as exc:
        raise ValueError('Resposta não é um VOTable válido: ' + str(exc)[:200]) from exc

    def verificar_infos(item):
        for info in getattr(item, 'infos', ()):
            nome = str(getattr(info, 'name', '')).lower()
            valor = str(getattr(info, 'value', ''))
            if nome == 'error' or (nome == 'query_status' and valor.upper() != 'OK'):
                raise ValueError('VizieR: ' + nome + ' ' + valor[:200])

    verificar_infos(vot)
    def verificar_recursos(recursos):
        for rec in recursos:
            verificar_infos(rec)
            for tab in rec.tables:
                verificar_infos(tab)
            verificar_recursos(rec.resources)
    verificar_recursos(vot.resources)
    for tab in vot.iter_tables():
        t = tab.to_table(use_names_over_ids=True)
        if set(colunas).issubset(t.colnames):
            return t[list(colunas)].copy()
    raise ValueError('VOTable sem a tabela/colunas solicitadas.')


def _buscar_vizier(centro, raio, catalogo, colunas, limite, servidor):
    """Consulta regional HTTPS, sem depender do HTTP do astroquery 0.4.6."""
    import requests
    c = centro.icrs
    ra, dec = float(c.ra.deg), float(c.dec.deg)
    radius = float(raio.to_value('deg'))
    if not (np.isfinite([ra, dec, radius]).all() and 0 <= ra < 360
            and -90 <= dec <= 90 and 0 < radius <= 180):
        raise ValueError('Coordenadas ou raio inválidos para consulta.')
    params = {
        '-source': catalogo,
        '-c': f'{ra:.10f} {dec:+.10f}',
        '-c.rd': f'{radius:.12f}',
        '-out': ','.join(colunas),
        '-out.max': str(limite),
        '-oc.form': 'd',
    }
    url = f'https://{servidor}/viz-bin/votable'
    LOG.warning('VizieR HTTPS: %s %s RA=%.10f DEC=%.10f raio=%.10f deg',
                servidor, catalogo, ra, dec, radius)
    resp = requests.get(url, params=params, timeout=(5,20),
                        headers={'Accept': 'application/x-votable+xml, application/xml, text/xml'})
    LOG.warning('VizieR %s %s HTTP=%s tipo=%s bytes=%s',
                servidor, catalogo, resp.status_code,
                resp.headers.get('Content-Type',''), len(resp.content))
    resp.raise_for_status()
    t = _ler_votable(resp.content, colunas)
    LOG.warning('VizieR %s %s fontes=%d', servidor, catalogo, len(t))
    return t


def consultar_2mass(centro, raio, limite=50000, busca=None):
    """Mesmo 2MASS PSC, exclusivamente pelo VizieR."""
    if busca is None:
        busca = _buscar_vizier
    colunas = ['RAJ2000', 'DEJ2000', 'Jmag', 'Kmag']
    erros = []
    vazios = []
    for nome, servidor in VIZIER_SERVIDORES:
        try:
            t = busca(centro, raio, 'II/246/out', colunas, limite, servidor)
            for a, b in zip(colunas, ('ra', 'dec', 'j_m', 'k_m')):
                t.rename_column(a, b)
            if len(t) >= limite:
                raise ValueError("VizieR: limite de resultados atingido; consulta incompleta.")
            if len(t):
                return t
            vazios.append(t)
            erros.append(f'{nome}: tabela válida, 0 fontes')
        except Exception as exc:
            erros.append(f'{nome}: {type(exc).__name__}: {exc}')
            LOG.warning('2MASS: %s falhou: %s', nome, exc)
    if len(vazios) == len(VIZIER_SERVIDORES):
        return vazios[0]
    raise ValueError('2MASS: consulta não confirmada. ' + ' | '.join(erros))


def _consultar_vizier(ra, dec, raio, servidor, permitir_sem_fotometria=False):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    centro = SkyCoord(ra=ra*u.deg, dec=dec*u.deg, frame='icrs')

    def buscar(catalogo, colunas):
        t = _buscar_vizier(centro, raio*u.deg, catalogo, colunas, LIMITE, servidor)
        if len(t) >= LIMITE:
            raise ValueError('VizieR: limite de resultados atingido.')
        t = t.to_pandas()
        t['Source'] = t.Source.map(_id_exato)
        return t

    # Todas as posições Gaia, inclusive as sem fotometria sintética,
    # são necessárias para detectar associações ambíguas.
    ast = buscar('I/355/gaiadr3', ['Source', 'RA_ICRS', 'DE_ICRS', 'VarFlag'])
    if ast.empty:
        raise ValueError('VizieR: nenhuma fonte Gaia no campo.')
    campos_fot = ['Source', 'Bmag', 'Vmag', 'Rmag', 'BFlag', 'VFlag', 'RFlag']
    try:
        fot = buscar('I/360/syntphot', campos_fot)
        if fot.empty:
            raise ValueError('VizieR: nenhuma fonte GSPC no campo.')
        result = ast.merge(fot, on='Source', how='left', validate='one_to_one')
    except Exception as exc:
        if not permitir_sem_fotometria:
            raise
        LOG.warning('Gaia GSPC indisponível em %s: %s; preservando a variabilidade DR3.', servidor, exc)
        result = ast.copy()
        for c in campos_fot[1:]:
            result[c] = np.nan
    nomes = {'Source':'source_id', 'RA_ICRS':'ra', 'DE_ICRS':'dec',
             'VarFlag':'variabilidade'}
    for b in BANDAS:
        nomes[b.upper() + 'mag'] = f'{b}_jkc_mag'
        nomes[b.upper() + 'Flag'] = f'{b}_jkc_flag'
    return result.rename(columns=nomes)


def _consultar_regiao(ra, dec, raio, post=None, permitir_sem_fotometria=False):
    erros = []
    parcial = None
    for nome, servidor in VIZIER_SERVIDORES:
        try:
            if permitir_sem_fotometria:
                catalogo = _normalizar(_consultar_vizier(ra, dec, raio, servidor,
                                                        permitir_sem_fotometria=True))
            else:
                catalogo = _normalizar(_consultar_vizier(ra, dec, raio, servidor))
            if permitir_sem_fotometria and not catalogo.v_jkc_mag.notna().any():
                if parcial is None:
                    parcial = catalogo
                continue
            return catalogo
        except Exception as exc:
            erros.append(f'{nome}: {type(exc).__name__}: {exc}')
            LOG.warning('Gaia: %s falhou: %s', nome, exc)
    if parcial is not None:
        return parcial
    raise ValueError('Gaia/VizieR indisponível: ' + ' | '.join(erros))


def consultar_gaia(table, datadir, post=None, consulta=None, permitir_sem_fotometria=False):
    out = table.copy()
    for col in COLUNAS:
        out[col] = None if col in ('gaia_id', 'gaia_variabilidade') else np.nan
    mask = (out.tipo == 'src') & out.banda.astype(str).isin(
        ['fitsV:' + str(f) for f in datadir.get('fitsV', [])])
    refs = out.loc[mask, ['ra', 'dec']].apply(pd.to_numeric, errors='coerce')
    refs = refs[np.isfinite(refs.ra) & np.isfinite(refs.dec)
                & refs.ra.between(0, 360, inclusive='left')
                & refs.dec.between(-90, 90)]
    if refs.empty:
        raise ValueError('Gaia: nenhuma coordenada válida de referência.')
    coords = refs.drop_duplicates().reset_index(drop=True)
    ra, dec, raio = _regiao(coords)
    if consulta is not None:
        catalogo = _normalizar(consulta(ra, dec, raio))
    elif permitir_sem_fotometria:
        catalogo = _consultar_regiao(ra, dec, raio, post, permitir_sem_fotometria=True)
    else:
        catalogo = _consultar_regiao(ra, dec, raio, post)
    if catalogo.empty:
        return out
    # Distância esférica exata via corda na esfera unitária; mesma
    # tolerância de 2 arcsec da versão anterior, independente da abertura.
    tree = cKDTree(_xyz(catalogo.ra, catalogo.dec))
    chord = 2*np.sin(np.deg2rad(RAIO_ARCSEC/3600)/2)
    candidatos = tree.query_ball_point(_xyz(refs.ra, refs.dec), chord)
    for idx, matches in zip(refs.index, candidatos):
        if len(matches) != 1:
            continue
        fonte = catalogo.iloc[matches[0]]
        out.at[idx, 'gaia_id'] = fonte.source_id
        out.at[idx, 'gaia_variabilidade'] = fonte.variabilidade
        for b in BANDAS:
            mag = fonte[f'{b}_jkc_mag']
            if np.isfinite(mag) and fonte[f'{b}_jkc_flag'] == 1:
                out.at[idx, f'gaia_{b}'] = mag
    return out
