"""Consulta apenas referências já medidas; não altera imagens nem coordenadas."""
from io import BytesIO
import numpy as np
import pandas as pd

# Serviço TAP documentado pelo ARI; a consulta explícita continua em gaiadr3.
# A disponibilidade do endpoint síncrono pode variar.
TAP_SERVIDORES = (
    ('Heidelberg (ARI)', 'https://gaia.ari.uni-heidelberg.de/tap/sync'),
    ('ESA', 'https://gea.esac.esa.int/tap-server/tap/sync'),
)
BANDAS = ('b', 'v', 'r')
COLUNAS = ['gaia_id', 'gaia_b', 'gaia_v', 'gaia_r']

def consultar_gaia(table, datadir, post=None):
    from astropy.table import Table
    if post is None:
        import requests
        post = requests.post
    out = table.copy()
    for col in COLUNAS:
        out[col] = None if col == 'gaia_id' else np.nan
    # V é a referência de associação que processar() já utiliza.
    mask = (out.tipo == 'src') & out.banda.astype(str).isin(
        ['fitsV:' + str(f) for f in datadir.get('fitsV', [])])
    refs = out.loc[mask, ['ra', 'dec']].apply(pd.to_numeric, errors='coerce')
    refs = refs[np.isfinite(refs.ra) & np.isfinite(refs.dec)
                & refs.ra.between(0, 360, inclusive='left') & refs.dec.between(-90, 90)]
    coords = refs.drop_duplicates().reset_index(drop=True)
    if coords.empty:
        raise ValueError('Gaia: nenhuma coordenada válida de referência.')
    coords['rid'] = np.arange(len(coords), dtype=np.int64)
    vv = BytesIO()
    Table.from_pandas(coords[['rid', 'ra', 'dec']]).write(vv, format='votable')
    # Raio de associação, não raio fotométrico. Sem reconstruir fonte ausente.
    # Buscar todos os candidatos para recusar associações ambíguas.
    query = """SELECT t.rid, g.source_id, p.b_jkc_mag, p.v_jkc_mag, p.r_jkc_mag,
                      p.b_jkc_flag, p.v_jkc_flag, p.r_jkc_flag
               FROM TAP_UPLOAD.refs AS t
               JOIN gaiadr3.gaia_source AS g
               ON 1=CONTAINS(POINT('ICRS',g.ra,g.dec),
                             CIRCLE('ICRS',t.ra,t.dec,0.000555555556))
               LEFT OUTER JOIN gaiadr3.synthetic_photometry_gspc AS p
               ON g.source_id=p.source_id"""
    result = _consultar_servidores(post, query, vv.getvalue(), len(coords))
    # Não escolher às cegas entre múltiplas fontes da Gaia.
    result = result.loc[~result.rid.duplicated(keep=False)].set_index('rid')
    associations = coords.merge(result, left_on='rid', right_index=True, how='left')
    for b in BANDAS:
        mag = pd.to_numeric(associations[f'{b}_jkc_mag'], errors='coerce')
        flag = pd.to_numeric(associations[f'{b}_jkc_flag'], errors='coerce')
        associations[f'gaia_{b}'] = mag.where(np.isfinite(mag) & (flag == 1))
    # Inteiros Gaia de 64 bits: converter em string antes do merge externo.
    # Reconstruir pelo índice rid do resultado original, evitando float em source_id.
    ids = {int(rid):str(int(sid)) for rid,sid in result.source_id.items() if pd.notna(sid)}
    associations['gaia_id'] = associations.rid.map(ids)
    matched = refs.merge(associations[['ra','dec']+COLUNAS],on=['ra','dec'],how='left')
    matched.index = refs.index
    out.loc[refs.index,COLUNAS] = matched[COLUNAS]
    return out


def _consultar_servidores(post, query, upload, n_refs, parse_result=None):
    """Tenta o ARI e, se a consulta falhar, o ESA; nunca mistura respostas."""
    if parse_result is None:
        parse_result = _ler_resposta
    erros = []
    for nome, url in TAP_SERVIDORES:
        try:
            resp = post(url, data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'votable',
                        'UPLOAD':'refs,param:refs','QUERY':query,
                        'MAXREC':str(max(1000,10*n_refs))},
                        files={'refs':('refs.vot',upload,'application/x-votable+xml')},
                        timeout=(8,35))
            resp.raise_for_status()
            result = parse_result(resp.content)
            if result.empty:
                raise ValueError('nenhuma associação encontrada')
            required = {'rid','source_id'} | {f'{b}_jkc_{suffix}' for b in BANDAS for suffix in ('mag','flag')}
            if not required.issubset(result.columns):
                raise ValueError('resposta sem as colunas esperadas')
            return result
        except Exception as exc:
            erros.append(f'{nome}: {type(exc).__name__}: {exc}')
    raise ValueError('Falha nos servidores Gaia: ' + ' | '.join(erros))


def _ler_resposta(content):
    from astropy.io.votable import parse
    vot = parse(BytesIO(content))
    # TAP pode informar erro ou truncamento no próprio VOTable.
    for item in [vot, *vot.resources]:
        for info in getattr(item, 'infos', ()):
            if info.name == 'QUERY_STATUS' and str(info.value).upper() != 'OK':
                raise ValueError('Gaia TAP: ' + str(info.value))
        for tabela in getattr(item, 'tables', ()):
            for info in getattr(tabela, 'infos', ()):
                if info.name == 'QUERY_STATUS' and str(info.value).upper() != 'OK':
                    raise ValueError('Gaia TAP: ' + str(info.value))
    return vot.get_first_table().to_table().to_pandas()
