"""Centroide iterativo experimental, janela gaussiana de escala fixa por FITS."""
import os
import numpy as np
from centroides_gaussianos import ajustar_gaussiana


def experimental():
    return os.getenv('CENTROIDE_MODO', 'janela').lower() != 'legado'


def seeing(img, fontes, raio):
    sigmas=[]
    for x,y in list(fontes)[:20]:
        g=ajustar_gaussiana(img,x,y,raio)
        if g is not None:
            sigmas.append(g['sigma'])
    return float(2.35482*np.median(sigmas)) if len(sigmas)>=3 else 3.0


def medir(img,cx,cy,raio,fwhm=3., fator=1.):
    cx,cy,r=map(float,(cx,cy,raio))
    if np.ndim(img)!=2 or not np.isfinite([cx,cy,r,fwhm,fator]).all() or min(r,fwhm,fator)<=0:
        return None,'entrada inválida'
    h,w=img.shape
    if min(cx,cy,w-1-cx,h-1-cy)<r:
        return None,'janela próxima da borda'
    s=max(.6,min(r/2,float(fwhm)*fator/2.35482))
    yy,xx=np.mgrid[int(np.floor(cy-r)):int(np.ceil(cy+r))+1,int(np.floor(cx-r)):int(np.ceil(cx+r))+1]
    z=np.asarray(img[yy,xx],float)
    mask=((xx-cx)**2+(yy-cy)**2<=r*r)&np.isfinite(z)
    if mask.sum()<9: return None,'pixels insuficientes'
    x,y,z=xx[mask].astype(float),yy[mask].astype(float),z[mask]
    edge=(x-cx)**2+(y-cy)**2>=(.75*r)**2
    if edge.sum()<5: return None,'fundo insuficiente'
    bg=float(np.median(z[edge])); signal=z-bg
    p=np.array([cx,cy]); coords=np.column_stack((x,y))
    for it in range(1,101):
        d=coords-p; weights=np.exp(-np.sum(d*d,axis=1)/(2*s*s)); total=weights@signal
        if total<=0: return None,'sinal ponderado não positivo'
        step=(weights*signal)@d/total
        if not np.isfinite(step).all(): return None,'passo inválido'
        p=p+step
        if np.linalg.norm(p-[cx,cy])>=r/2: return None,'deslocamento excessivo'
        if np.linalg.norm(step)<1e-5: break
    else: return None,'sem convergência'
    d=coords-p; weights=np.exp(-np.sum(d*d,axis=1)/(2*s*s)); total=weights@signal
    # Derivada implícita da equação sum(w*signal*d)=0, escala e fundo fixos.
    a=(d.T*(weights*signal))@d/s**2-total*np.eye(2)
    if total<=0 or np.max(np.linalg.eigvalsh(a))>=-1e-6*total: return None,'máximo instável'
    deriv=-np.linalg.solve(a,(d*weights[:,None]).T)
    return dict(x=float(p[0]),y=float(p[1]),sigma=s,iterations=it,deriv=deriv,signal=np.maximum(signal,0)),''
