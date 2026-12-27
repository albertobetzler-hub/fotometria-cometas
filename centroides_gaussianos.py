"""Ajuste da PSF gaussiana circular para centralização subpixel.

Não mede fluxo nem altera imagem, raio fotométrico ou posição do céu.
O retorno None permite manter a centralização anterior como contingência.
"""
import numpy as np
from scipy.optimize import least_squares


def ajustar_gaussiana(img, cx, cy, raio):
    """Ajusta B + H exp(-[(x-x0)^2+(y-y0)^2]/(2 sigma^2)).

    Usa somente os pixels finitos no círculo de busca original. A posição
    inicial continua sendo a marcação/detecção já usada pelo aplicativo.
    Rejeita soluções degeneradas ou encostadas nos limites numéricos, sem
    aplicar novo corte de SNR ou catálogo. Retorna também o jacobiano para
    propagação da incerteza astrométrica; não substitui a fotometria de abertura.
    """
    cx, cy, r = float(cx), float(cy), float(raio)
    if not np.isfinite([cx, cy, r]).all() or r <= .45:
        return None
    if np.ndim(img) != 2:
        return None
    h, w = img.shape
    if not (0 <= cx < w and 0 <= cy < h):
        return None
    half = int(np.ceil(r))
    x1, x2 = max(0, int(np.floor(cx))-half), min(w, int(np.floor(cx))+half+2)
    y1, y2 = max(0, int(np.floor(cy))-half), min(h, int(np.floor(cy))+half+2)
    cut = np.asarray(img[y1:y2, x1:x2], dtype=float)
    yy, xx = np.mgrid[y1:y2, x1:x2]
    valid = ((xx-cx)**2+(yy-cy)**2 <= r*r) & np.isfinite(cut)
    if valid.sum() < 9:
        return None
    x, y, z = xx[valid].astype(float), yy[valid].astype(float), cut[valid]
    b = float(np.median(z))
    amp = float(np.max(z)-b)
    if not np.isfinite(amp) or amp <= 0:
        return None

    def model(p):
        x0, y0, height, sigma, bg = p
        dx, dy = x-x0, y-y0
        q = dx*dx+dy*dy
        e = np.exp(-q/(2*sigma*sigma))
        return dx, dy, q, e, height*e

    def resid(p):
        return p[4]+model(p)[4]-z

    def jac(p):
        dx, dy, q, e, sig = model(p)
        s = p[3]
        return np.column_stack((sig*dx/s**2, sig*dy/s**2,
                                e, sig*q/s**3, np.ones_like(z)))

    try:
        sol = least_squares(
            resid, [cx, cy, max(amp, 1.), min(1.5, (.45+r)/2), b],
            jac=jac,
            bounds=([max(0., cx-r/2), max(0., cy-r/2), 0., .45, -np.inf],
                    [min(w-1., cx+r/2), min(h-1., cy+r/2), np.inf, r, np.inf]),
            x_scale='jac', max_nfev=300)
        p = sol.x
        if (not sol.success or not np.isfinite(p).all()
                or p[2] <= 0 or not .451 < p[3] < r-.001
                or np.hypot(p[0]-cx, p[1]-cy) >= r/2-.001
                or not (0 <= p[0] < w and 0 <= p[1] < h)
                or np.any(sol.active_mask[:4] != 0)
                or not np.isfinite(sol.jac).all()
                or np.linalg.matrix_rank(sol.jac) < 5):
            return None
        return dict(x=float(p[0]), y=float(p[1]), sigma=float(p[3]),
                    jac=sol.jac, signal=model(p)[4])
    except (ValueError, RuntimeError, FloatingPointError, OverflowError, np.linalg.LinAlgError):
        return None
