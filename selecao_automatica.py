"""Seleção semiautomática, independente da interface.

Sem ganho, o SNR é estimado apenas a partir do ruído de céu. Essa
estimativa é otimista e não representa uma incerteza completa.
"""
import numpy as np
from astropy.stats import sigma_clipped_stats
from photutils.detection import DAOStarFinder
from photutils.aperture import CircularAperture, aperture_photometry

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


def selecionar_ceu_multibanda(series, r, objetos, fontes_referencia):
    """Amostra independente por FITS, sem seleção pelo fluxo do céu."""
    from scipy.ndimage import distance_transform_edt
    resultado = {}
    margem = int(np.ceil(r + 1))
    passo = max(1, int(np.ceil(r)))
    for chave, a, med, sig, _, sat in series:
        h, w = a.shape
        fontes, _, _ = detectar_estrelas(a, r)
        mascara = ~np.isfinite(a)
        if sat is not None and np.isfinite(sat):
            mascara |= a >= sat
        # Máscaras locais, sem construir uma imagem inteira por estrela.
        def excluir(x, y, raio):
            x0 = max(0, int(np.floor(x-raio)))
            x1 = min(w, int(np.ceil(x+raio))+1)
            y0 = max(0, int(np.floor(y-raio)))
            y1 = min(h, int(np.ceil(y+raio))+1)
            if x0 >= x1 or y0 >= y1:
                return
            yy, xx = np.ogrid[y0:y1, x0:x1]
            mascara[y0:y1, x0:x1] |= (xx-x)**2+(yy-y)**2 <= raio**2
        for f in list(fontes)+list(fontes_referencia):
            excluir(f['x'], f['y'], max(r, 4.))
        excluir(*objetos[chave], 3*r)
        dist = distance_transform_edt(~mascara) if mascara.any() else np.full(a.shape, np.inf)
        pontos = np.array([(x,y) for y in range(margem,h-margem,passo)
                           for x in range(margem,w-margem,passo)
                           if dist[y,x] > r+0.71], dtype=int).reshape(-1,2)
        escolhidos = []
        if len(pontos):
            # Começa perto do centro e maximiza a distância à amostra existente.
            i = int(np.argmin((pontos[:,0]-w/2)**2+(pontos[:,1]-h/2)**2))
            dmin = np.full(len(pontos), np.inf)
            while len(escolhidos) < 30:
                p = pontos[i]
                escolhidos.append(tuple(map(int,p)))
                dmin = np.minimum(dmin, np.sum((pontos-p)**2,axis=1))
                i = int(np.argmax(dmin))
                if dmin[i] < (2*r)**2:
                    break
        resultado[chave] = escolhidos
    return resultado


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


def selecionar_equilibradas(candidatos, minimo=None, alvo=None):
    """Mantém TODAS as fontes com J e K finitos e -0,1 < J-K < 1,0.

    Não impõe SNR mínimo, balanço de cores, mínimo de 12 ou limite de 20.
    Parâmetros `minimo` e `alvo` são aceitos apenas para compatibilidade.
    Não inclui fontes sem fluxos medíveis: essa verificação ocorre na rota.
    """
    accepted = []
    for candidato in candidatos:
        try:
            j, k = float(candidato['j']), float(candidato['k'])
        except (KeyError, ValueError, TypeError, OverflowError):
            continue
        if np.isfinite(j) and np.isfinite(k) and JK_MINIMO < j-k < JK_MAXIMO:
            item = dict(candidato)
            item['j'], item['k'], item['jk'] = j, k, j-k
            accepted.append(item)
    if not accepted:
        raise ValueError('Nenhuma estrela com J e K válidos em -0,1 < J-K < 1,0.')
    # Ordem determinística (maior fluxo de pico quando disponível), SEM truncar.
    accepted.sort(key=lambda c: -float(c.get('peak', 0.0)))
    return accepted
