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
    """Máscara de fontes por FITS; posições comuns preferidas, sem corte de fluxo global."""
    from scipy.ndimage import median_filter, binary_dilation, distance_transform_edt
    h, w = series[0][1].shape
    margem = int(np.ceil(r + 1))
    passo = max(1, int(np.ceil(r)))
    pontos = [(x,y) for y in range(margem,h-margem,passo)
                    for x in range(margem,w-margem,passo)]
    livres = {}
    for chave, a, med, sig, _, sat in series:
        fontes, _, _ = detectar_estrelas(a,r)
        fundo = median_filter(a, size= max(15, 2*int(np.ceil(3*r))+1))
        mascara = ~np.isfinite(a) | (a-fundo > 5*max(sig,1e-12))
        if sat is not None and np.isfinite(sat):
            mascara |= a >= sat
        mascara = binary_dilation(mascara, iterations=2)
        yy,xx = np.ogrid[:h,:w]
        for f in list(fontes)+list(fontes_referencia):
            mascara |= (xx-f['x'])**2+(yy-f['y'])**2 <= max(r,4.)**2
        ox,oy = objetos[chave]
        mascara |= (xx-ox)**2+(yy-oy)**2 <= (3*r)**2
        dist = distance_transform_edt(~mascara)
        livres[chave] = {(x,y) for x,y in pontos if dist[y,x]>r+0.71}
    comuns = set.intersection(*livres.values())
    def escolher(disponiveis, iniciais=()):
        escolhidos = list(iniciais)
        contagem = np.zeros(25,dtype=int)
        def setor(p): return min(4,5*p[1]//h)*5+min(4,5*p[0]//w)
        for p in escolhidos: contagem[setor(p)]+=1
        candidatos = sorted(disponiveis-set(escolhidos))
        while candidatos and len(escolhidos)<30:
            candidatos = [p for p in candidatos if all((p[0]-q[0])**2+(p[1]-q[1])**2 >= (2*r)**2 for q in escolhidos)]
            if not candidatos: break
            def ordem(p):
                d = min(((p[0]-q[0])**2+(p[1]-q[1])**2 for q in escolhidos),default=0)
                return (contagem[setor(p)],-d,p[1],p[0])
            p = min(candidatos,key=ordem)
            escolhidos.append(p); contagem[setor(p)]+=1
            candidatos.remove(p)
        return escolhidos
    base = escolher(comuns)
    return {chave: escolher(locais,base) for chave,locais in livres.items()}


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
