"""Escolha automática por exposição; sem alterar as medições ou os ajustes."""
import logging

import numpy as np
import pandas as pd

from catalogo_gaia import consultar_gaia
from reducao_cientifica import processar, BANDAS

LOG = logging.getLogger('gunicorn.error')


def calibrar(table, datadir, consulta=None):
    """Gaia GSPC primeiro. 2MASS somente se Gaia não puder calibrar.

    Um único catálogo por exposição; nunca misturar magnitudes de referência.
    A consulta regional Gaia também fornece o indicador de variabilidade.
    """
    n = len(datadir.get('fitsV', []))
    if not n or not any(datadir.get(k) for k in ('fitsB', 'fitsR')):
        raise ValueError('É preciso V mais B e/ou R.')
    for k in ('fitsB', 'fitsR'):
        if datadir.get(k) and len(datadir[k]) != n:
            raise ValueError(f'{k}: número de imagens diferente de V.')
    if consulta is None:
        consulta = lambda t, d: consultar_gaia(t, d, permitir_sem_fotometria=True)
    falha_consulta = None
    try:
        enriquecida = consulta(table, datadir)
    except Exception as exc:
        LOG.warning('Gaia indisponível para calibração: %s', exc)
        falha_consulta = 'Consulta Gaia/VizieR indisponível.'
        enriquecida = table.copy()
    blocos = []
    for i in range(n):
        one = {k: [datadir[k][i]] if datadir.get(k) else [] for k in BANDAS}
        refs = enriquecida.loc[(enriquecida.tipo == 'src') &
                               (enriquecida.banda == 'fitsV:' + one['fitsV'][0])]
        flag = refs.get('gaia_variabilidade', pd.Series(None, index=refs.index, dtype=object))
        nvar = int(flag.eq('VARIABLE').sum())
        nsem = int((~flag.isin(['VARIABLE', 'NOT_AVAILABLE', 'CONSTANT'])).sum())
        motivo = falha_consulta
        usado = 'Gaia DR3 GSPC'
        if motivo is None:
            try:
                res = processar(enriquecida, one, catalogo='Gaia GSPC',
                                excluir_variaveis=True, gaia_sem_jk=True)
            except (ValueError, np.linalg.LinAlgError) as exc:
                motivo = str(exc)
        if motivo is not None:
            usado = '2MASS (J,K → BVR)'
            LOG.warning('Exposição %s: contingência 2MASS; %s', i+1, motivo)
            try:
                res = processar(enriquecida, one, excluir_variaveis=True)
            except (ValueError, np.linalg.LinAlgError) as exc:
                raise ValueError(f'Exposição {i+1}: Gaia: {motivo} | 2MASS: {exc}') from exc
        for quadro in res.values():
            if 'exposicao' in quadro:
                quadro.loc[quadro.exposicao.notna(), 'exposicao'] = i+1
        avisos = []
        if motivo is not None:
            avisos.append(f'2MASS utilizado como contingência: {motivo}')
        if nsem:
            avisos.append(f'Variabilidade não verificada para {nsem} referência(s) sem associação/indicador Gaia.')
        if nvar:
            avisos.append(f'{nvar} referência(s) identificada(s) como VARIABLE no Gaia e excluída(s).')
        if avisos:
            res['Alertas'] = pd.concat([res['Alertas'], pd.DataFrame([
                {'exposicao':i+1, 'nivel':'Atenção', 'mensagem':a} for a in avisos
            ])], ignore_index=True)
        res['Catalogo'] = pd.DataFrame([{
            'exposicao':i+1, 'catalogo':usado, 'variaveis_excluidas':nvar,
            'variabilidade_nao_verificada':nsem, 'motivo_contingencia':motivo or ''
        }])
        blocos.append(res)
    return {k: pd.concat([b[k] for b in blocos], ignore_index=True) for k in blocos[0]}
