"""Seleção semiautomática, independente da interface.

Sem ganho, o SNR é estimado apenas a partir do ruído de céu. Essa
estimativa é otimista e não representa uma incerteza completa.
"""
import numpy as np
from astropy.stats import sigma_clipped_stats
from photutils.detection import DAOStarFinder
from photutils.aperture import CircularAperture, aperture_photometry

MIN_ESTRELAS = 12
ALVO_ESTRELAS = 20
SNR_MINIMO = 30.0
JK_MINIMO = -0.1
JK_MAXIMO = 1.0


def medir_fluxo(img, x, y, r):
    # Photutils expects a numeric image. FITS may use big-endian integers,
    # masked arrays or data with an unsupported array dtype.
    a = np.asarray(img, dtype=np.float64)
    if a.ndim != 2:
        raise ValueError(f'FITS não é imagem bidimensional (ndim={a.ndim}).')
    if not np.isfinite(a).all():
        raise ValueError('FITS contém valores NaN ou infinitos; revise a imagem.')
    xx, yy, rr = float(x), float(y), float(r)
    if not np.isfinite([xx, yy, rr]).all() or rr <= 0:
        raise ValueError('Coordenadas ou raio da abertura inválidos.')
    # Arrays contíguos float64 também evitam problemas de byte order.
    phot = aperture_photometry(np.ascontiguousarray(a), CircularAperture((xx, yy), rr))
    valor = float(phot['aperture_sum'][0])
    if not np.isfinite(valor):
        raise ValueError('Fluxo fotométrico não finito.')
    return valor


def detectar_estrelas(img, raio, fwhm=3.0):
    img = np.asarray(img, float)
    if img.ndim != 2 or not np.all(np.isfinite(img)):
        raise ValueError('Imagem FITS deve ser bidimensional e finita.')
    _, med, sig = sigma_clipped_stats(img, sigma=3)
    if not np.isfinite(sig) or sig <= 0:
        raise ValueError('Não é possível estimar o ruído do céu.')
    found = DAOStarFinder(fwhm=fwhm, threshold=5 * sig)(img - med)
    if found is None:
        return [], float(med), float(sig)
    h, w = img.shape
    margin = max(raio + 2, 2 * fwhm)
    candidates = []
    for star in found:
        x, y = float(star['xcentroid']), float(star['ycentroid'])
        peak = float(star['peak'])
        if not (margin <= x < w-margin and margin <= y < h-margin):
            continue
        if not (np.isfinite(peak) and peak > 0):
            continue
        candidates.append({'x':x,'y':y,'peak':peak})
    candidates.sort(key=lambda s: -s['peak'])
    return candidates, float(med), float(sig)


def selecionar_ceu(img, r, fontes, objeto, minimo=20, desejado=30):
    """Regiões independentes, evitam fontes e objeto; rejeitam regiões anômalas."""
    img = np.asarray(img, float)
    h, w = img.shape
    _, median, sigma = sigma_clipped_stats(img, sigma=3)
    step = max(int(np.ceil(3*r)), 6)
    forbidden = [(float(s['x']),float(s['y'])) for s in fontes]
    if objeto is not None:
        forbidden.append((float(objeto[0]),float(objeto[1])))
    locations = []
    values = []
    for y in range(int(np.ceil(2*r)), h-int(np.ceil(2*r)), step):
        for x in range(int(np.ceil(2*r)), w-int(np.ceil(2*r)), step):
            if any((x-fx)**2+(y-fy)**2 < (3*r)**2 for fx,fy in forbidden):
                continue
            flux = medir_fluxo(img,x,y,r)
            npix = np.pi*r*r
            if abs(flux-npix*median) > 3 * max(1.,sigma) * np.sqrt(npix):
                continue
            locations.append((x,y))
            values.append(flux)
    if len(locations)<minimo:
        raise ValueError(f'Céu: só {len(locations)} regiões adequadas; são necessárias {minimo}.')
    # Espalhar espacialmente: amostrar posições igualmente ao longo do campo.
    ids = np.linspace(0,len(locations)-1,min(desejado,len(locations)), dtype=int)
    return [locations[int(i)] for i in ids]


def snr_aproximado(flux_liquido, npix, sigma_ceu, ganho=None, ruido_leitura=0):
    """SNR baseado no ruído de céu (sem ganho), ou incluindo Poisson com ganho.

    Sem ganho, SNR_ceu = F / (sigma_ceu * sqrt(Npix)). É uma aproximação
    *otimista* para objetos brilhantes: omite shot noise do objeto e erro
    de estimativa do céu. Não é uma incerteza fotométrica completa.
    Com ganho, var(ADU) ~= F/ganho + Npix*sigma_ceu**2.
    """
    try:
        flux_liquido = float(flux_liquido)
        npix = float(npix)
        sigma_ceu = float(sigma_ceu)
    except (ValueError, TypeError, OverflowError) as exc:
        raise ValueError('Fluxo, área e dispersão do céu precisam ser numéricos.') from exc
    if not (np.isfinite(flux_liquido) and np.isfinite(npix) and np.isfinite(sigma_ceu)):
        raise ValueError('Fluxo, área e dispersão do céu precisam ser finitos.')
    if npix <= 0 or sigma_ceu <= 0:
        raise ValueError('Área ou dispersão do céu inválida para o SNR.')
    if flux_liquido <= 0:
        return 0.0
    var = npix * sigma_ceu**2
    if ganho is not None and str(ganho).strip() != '':
        try:
            ganho = float(ganho)
        except (ValueError, TypeError, OverflowError) as exc:
            raise ValueError('Ganho informado não é numérico.') from exc
        if not np.isfinite(ganho) or ganho <= 0:
            raise ValueError('Ganho informado deve ser positivo.')
        var += flux_liquido / ganho
    return float(flux_liquido / np.sqrt(var))


def selecionar_equilibradas(candidatos, minimo=MIN_ESTRELAS, alvo=ALVO_ESTRELAS):
    """Equilibra J-K sem extrapolar a faixa ou reduzir qualidade."""
    accepted = [dict(c) for c in candidatos if all(np.isfinite(float(c.get(k,np.nan))) for k in ('j','k','snr'))
                and JK_MINIMO<float(c['j'])-float(c['k'])<JK_MAXIMO and float(c['snr'])>=SNR_MINIMO]
    if len(accepted)<minimo:
        raise ValueError(f'Apenas {len(accepted)} estrelas cumprem J-K e SNR; mínimo {minimo}.')
    for c in accepted:
        c['jk']=float(c['j'])-float(c['k'])
    # Dividir cor em quintis da faixa permitida; selecionar a melhor SNR por faixa.
    bins=np.linspace(JK_MINIMO,JK_MAXIMO,6)
    groups=[[] for _ in range(5)]
    for c in accepted:
        index=min(4,int(np.searchsorted(bins,c['jk'],side='right')-1))
        groups[index].append(c)
    for g in groups:
        g.sort(key=lambda c:-float(c['snr']))
    chosen=[]
    while len(chosen)<min(alvo,len(accepted)) and any(groups):
        for group in groups:
            if group and len(chosen)<min(alvo,len(accepted)):
                chosen.append(group.pop(0))
    if np.ptp([c['jk'] for c in chosen])<0.2:
        raise ValueError('Estrelas muito concentradas em J-K (amplitude < 0,20 mag).')
    return chosen


