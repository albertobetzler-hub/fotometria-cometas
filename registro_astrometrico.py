"""Registro relativo entre FITS, sem resampling nem ajuste ao Gaia."""
import numpy as np
from scipy.spatial import cKDTree, ConvexHull, QhullError

MIN_TREINO = 6
MIN_TESTE = 6
RAIO_PAR = 5.0
RMS_MAX_PX = .5


class WCSRegistrada:
    """WCS da referência composta com p_ref = p_imagem - deslocamento.

    Usa a transformação original completa (inclusive distorções SIP), sem
    editar o FITS/WCS ou alterar as coordenadas usadas na fotometria.
    """
    def __init__(self, wcs, delta):
        self.wcs = wcs
        self.delta = np.asarray(delta, float)

    def pixel_to_world(self, x, y):
        return self.wcs.pixel_to_world(x-self.delta[0], y-self.delta[1])


def _rms(d):
    return float(np.sqrt(np.mean(np.sum(d*d, axis=1))))


def _cobre(p, obj):
    try:
        hull = ConvexHull(p)
        return bool(np.all(hull.equations[:,:-1] @ obj + hull.equations[:,-1] <= 1e-8))
    except QhullError:
        return False


def propor(referencia, imagem, confiavel, objeto):
    """Pares recíprocos de centroides estelares; treino e teste disjuntos.

    A saída contém os índices na imagem, para que a validação Gaia compare
    exatamente as mesmas estrelas de teste. Sem uso do cometa ou do Gaia
    no cálculo da translação. O cometa só verifica a cobertura espacial.
    """
    ref = np.asarray(referencia, float).reshape(-1,2)
    img = np.asarray(imagem, float).reshape(-1,2)
    ids = np.flatnonzero(confiavel)
    if min(len(ref), len(ids)) < MIN_TREINO + MIN_TESTE:
        return dict(motivo='Poucas estrelas comuns para treino e teste independentes.')
    p = img[ids]
    dist, j = cKDTree(ref).query(p,k=2)
    dist_back, i_back = cKDTree(p).query(ref,k=2)
    # Não usar pares ambíguos nem a posição já medida como contingência.
    a = np.arange(len(p))
    keep = ((dist[:,0] <= RAIO_PAR) & (dist[:,0] < .65*dist[:,1])
            & (i_back[j[:,0],0] == a)
            & (dist_back[j[:,0],0] < .65*dist_back[j[:,0],1]))
    ip = ids[keep]
    ir = j[keep,0]
    if len(ip) < MIN_TREINO + MIN_TESTE:
        return dict(motivo='Poucos pares recíprocos de estrelas.')
    # Alternar fontes ordenadas pela posição, mantendo cobertura em x.
    order = np.lexsort((ref[ir,1],ref[ir,0]))
    ip, ir = ip[order], ir[order]
    p, q = img[ip], ref[ir]
    d = p-q
    # Dois grupos determinísticos; nunca reajustar sobre o grupo de teste.
    treino = np.arange(len(ip)) % 2 == 0
    teste = ~treino
    dt = d[treino]
    mask = np.ones(len(dt), bool)
    for _ in range(3):
        delta = np.median(dt[mask], axis=0)
        r = np.linalg.norm(dt-delta, axis=1)
        med = np.median(r[mask])
        mad = 1.4826*np.median(abs(r[mask]-med))
        new = mask & (r <= max(.20,med+3.5*mad))
        if new.sum() < MIN_TREINO or new.sum() < .6*len(dt):
            return dict(motivo='Registro sem consenso entre estrelas de treino.')
        if np.array_equal(new, mask):
            break
        mask = new
    delta = np.median(dt[mask], axis=0)
    nfit = int(mask.sum())
    result = dict(delta=delta,n_treino=nfit,n_teste=int(teste.sum()),
                  indices_teste=ip[teste], motivo='')
    if not _cobre(p[treino][mask], objeto):
        result['motivo'] = 'Objeto fora da cobertura das estrelas de registro.'
        return result
    resid = d[teste]-delta
    # Resíduos em todas as estrelas reservadas, sem rejeição pós-teste.
    rms = _rms(resid)
    result['rms_px'] = rms
    if rms > RMS_MAX_PX:
        result.update(motivo='Registro por translação insuficiente.', geometria=True)
        return result
    # Detectar rotação, escala ou cisalhamento relevantes: estimar o termo
    # afim sobre o treino e testar no grupo reservado, sem adotá-lo.
    orig = q[treino][mask].mean(axis=0)
    scale = max(float(np.ptp(q[treino][mask],axis=0).max()),1.)
    A = np.column_stack([np.ones(nfit),(q[treino][mask]-orig)/scale])
    if np.linalg.matrix_rank(A)==3:
        coef = np.linalg.lstsq(A,dt[mask],rcond=None)[0]
        At = np.column_stack([np.ones(teste.sum()),(q[teste]-orig)/scale])
        rms_aff = _rms(d[teste]-At@coef)
        trend = np.max(np.linalg.norm((q-orig)/scale@coef[1:],axis=1))
        result.update(rms_afim_px=rms_aff,tendencia_afim_px=float(trend))
        if trend>.5 and rms-rms_aff>.08 and rms_aff<.8*rms:
            result.update(motivo='Rotação/escala/cisalhamento significativo.',geometria=True)
    return result
