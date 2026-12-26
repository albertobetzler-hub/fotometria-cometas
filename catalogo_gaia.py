"""Busca regional Gaia DR3/GSPC e associação local às referências já medidas."""
from io import BytesIO

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

BANDAS = ('b', 'v', 'r')
COLUNAS = ['gaia_id', 'gaia_b', 'gaia_v', 'gaia_r']
RAIO_ARCSEC = 2.0
LIMITE = 100000
TAP_SERVIDORES = (
    ('Heidelberg (ARI)', 'https://gaia.ari.uni-heidelberg.de/tap/sync'),
    ('ESA', 'https://gea.esac.esa.int/tap-server/tap/sync'),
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
    result = result[CAMPOS].copy()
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


def _consultar_vizier(ra, dec, raio):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from astroquery.vizier import Vizier

    centro = SkyCoord(ra=ra*u.deg, dec=dec*u.deg, frame='icrs')

    def buscar(catalogo, colunas):
        v = Vizier(columns=colunas, row_limit=LIMITE, timeout=25)
        ts = v.query_region(centro, radius=raio*u.deg, catalog=catalogo)
        if not len(ts):
            return pd.DataFrame(columns=colunas)
        t = ts[0].to_pandas()
        if len(t) >= LIMITE:
            raise ValueError('VizieR: limite de resultados atingido.')
        if not set(colunas).issubset(t.columns):
            raise ValueError('VizieR: resposta incompleta de ' + catalogo)
        t = t[colunas].copy()
        t['Source'] = t.Source.map(_id_exato)
        return t

    # Consultas por campo, sem enviar listas de estrelas ao servidor.
    # O catálogo principal é necessário para detectar ambiguidades, mesmo
    # quando a segunda estrela não tem fotometria sintética GSPC.
    ast = buscar('I/355/gaiadr3', ['Source', 'RA_ICRS', 'DE_ICRS'])
    if ast.empty:
        raise ValueError('VizieR: nenhuma fonte Gaia no campo.')
    fot = buscar('I/360/syntphot',
                 ['Source', 'Bmag', 'Vmag', 'Rmag', 'BFlag', 'VFlag', 'RFlag'])
    result = ast.merge(fot, on='Source', how='left', validate='one_to_one')
    nomes = {'Source':'source_id', 'RA_ICRS':'ra', 'DE_ICRS':'dec'}
    for b in BANDAS:
        nomes[b.upper() + 'mag'] = f'{b}_jkc_mag'
        nomes[b.upper() + 'Flag'] = f'{b}_jkc_flag'
    return result.rename(columns=nomes)


def _ler_resposta(content):
    from astropy.io.votable import parse
    vot = parse(BytesIO(content))
    for item in [vot, *vot.resources]:
        for info in getattr(item, 'infos', ()):
            if info.name == 'QUERY_STATUS' and str(info.value).upper() != 'OK':
                raise ValueError('Gaia TAP: ' + str(info.value))
        for tabela in getattr(item, 'tables', ()):
            for info in getattr(tabela, 'infos', ()):
                if info.name == 'QUERY_STATUS' and str(info.value).upper() != 'OK':
                    raise ValueError('Gaia TAP: ' + str(info.value))
    return vot.get_first_table().to_table().to_pandas()


def _consultar_regiao(ra, dec, raio, post=None):
    erros = []
    try:
        return _normalizar(_consultar_vizier(ra, dec, raio))
    except Exception as exc:
        erros.append(f'VizieR: {type(exc).__name__}: {exc}')
    # Contingência: a mesma busca regional, sem TAP_UPLOAD.
    if post is None:
        import requests
        post = requests.post
    query = f"""SELECT g.source_id, g.ra, g.dec,
                p.b_jkc_mag, p.v_jkc_mag, p.r_jkc_mag,
                p.b_jkc_flag, p.v_jkc_flag, p.r_jkc_flag
                FROM gaiadr3.gaia_source AS g
                LEFT OUTER JOIN gaiadr3.synthetic_photometry_gspc AS p
                ON g.source_id=p.source_id
                WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),
                    CIRCLE('ICRS',{ra:.12f},{dec:.12f},{raio:.12f}))"""
    for nome, url in TAP_SERVIDORES:
        try:
            resp = post(url, data={'REQUEST':'doQuery','LANG':'ADQL',
                'FORMAT':'votable','QUERY':query,'MAXREC':str(LIMITE)},
                timeout=(8,25))
            resp.raise_for_status()
            return _normalizar(_ler_resposta(resp.content))
        except Exception as exc:
            erros.append(f'{nome}: {type(exc).__name__}: {exc}')
    raise ValueError('Falha nos servidores Gaia: ' + ' | '.join(erros))


def consultar_gaia(table, datadir, post=None, consulta=None):
    out = table.copy()
    for col in COLUNAS:
        out[col] = None if col == 'gaia_id' else np.nan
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
    catalogo = (_consultar_regiao(ra, dec, raio, post) if consulta is None
                else _normalizar(consulta(ra, dec, raio)))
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
        for b in BANDAS:
            mag = fonte[f'{b}_jkc_mag']
            if np.isfinite(mag) and fonte[f'{b}_jkc_flag'] == 1:
                out.at[idx, f'gaia_{b}'] = mag
    return out
