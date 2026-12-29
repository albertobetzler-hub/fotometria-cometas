"""Exportação astrométrica independente da fotometria.

Usa a WCS resolvida da sessão e reajusta os centroides por imagem.
Seleciona WCS original, registrada relativamente por estrelas comuns ou
solução independente. Gaia DR3 valida, sem aplicar translação celeste.
"""
from datetime import datetime, timedelta, timezone
from io import BytesIO
from zipfile import ZipFile, ZIP_DEFLATED
import os
import logging
import re

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree, ConvexHull, QhullError
from centroides_gaussianos import ajustar_gaussiana
from centroides_janela import experimental, medir
from metadados_fits import ganho_eletronico
from registro_astrometrico import propor, WCSRegistrada, MIN_TESTE

LOG = logging.getLogger('gunicorn.error')
ARCSEC = 180.0 / np.pi * 3600.0
MIN_REFS = 6
MATCH_ARCSEC = 2.0


def _xyz(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    return np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)], axis=-1)


def _tangent(ra0, dec0):
    a, d = np.deg2rad([ra0, dec0])
    return _xyz(ra0, dec0), np.array([-np.sin(a), np.cos(a), 0.]), np.array([
        -np.sin(d)*np.cos(a), -np.sin(d)*np.sin(a), np.cos(d)])


def _project(ra, dec, ra0, dec0):
    c, e, n = _tangent(ra0, dec0)
    p = _xyz(ra, dec)
    z = p @ c
    if np.any(z <= 0):
        raise ValueError('Campo incompatível com a projeção astrométrica local.')
    return ARCSEC * np.stack([p @ e / z, p @ n / z], axis=-1)


def _unproject(xy, ra0, dec0):
    c, e, n = _tangent(ra0, dec0)
    xy = np.asarray(xy, float) / ARCSEC
    p = c + xy[...,0,None]*e + xy[...,1,None]*n
    return (np.degrees(np.arctan2(p[...,1], p[...,0])) % 360,
            np.degrees(np.arctan2(p[...,2], np.hypot(p[...,0],p[...,1]))))


def _epoch(dt):
    # Julian year (365.25 days) relative to the J2000 epoch.
    return 2000.0 + (dt - datetime(2000,1,1,12,tzinfo=timezone.utc)).total_seconds()/31557600.


def _propagar(cat, dt):
    # Gaia pmRA = mu_alpha*cos(delta), in mas/year. Direction on unit sphere.
    # Linear proper motion in the tangent plane; no false assumption of
    # parallax or radial velocity when unavailable.
    a = cat['RA_ICRS'].to_numpy(float)
    d = cat['DE_ICRS'].to_numpy(float)
    t = _epoch(dt) - 2016.0
    ar, dr = np.deg2rad(a), np.deg2rad(d)
    e = np.column_stack([-np.sin(ar), np.cos(ar), np.zeros(len(a))])
    n = np.column_stack([-np.sin(dr)*np.cos(ar),-np.sin(dr)*np.sin(ar),np.cos(dr)])
    v = (_xyz(a,d) + (t/1000./ARCSEC)*(cat.pmRA.to_numpy(float)[:,None]*e
                                      +cat.pmDE.to_numpy(float)[:,None]*n))
    return np.column_stack((np.degrees(np.arctan2(v[:,1],v[:,0]))%360,
                             np.degrees(np.arctan2(v[:,2], np.hypot(v[:,0],v[:,1])))))


def _normalizar_gaia(cat):
    cols=['Source','RA_ICRS','DE_ICRS','pmRA','pmDE']
    if not set(cols).issubset(cat.columns):
        raise ValueError('Gaia DR3: resposta astrométrica incompleta.')
    cat=cat[cols].copy()
    from catalogo_gaia import _id_exato
    cat['Source']=cat.Source.map(_id_exato)
    for c in cols[1:]:
        cat[c]=pd.to_numeric(cat[c],errors='coerce')
    # Keep positional records without PM for ambiguity checks, but do
    # not use those records as calibration references.
    valid=(cat.Source.notna() & np.isfinite(cat.RA_ICRS) & np.isfinite(cat.DE_ICRS)
           & cat.RA_ICRS.between(0,360,inclusive='left') & cat.DE_ICRS.between(-90,90))
    cat=cat.loc[valid].reset_index(drop=True)
    if cat.Source.duplicated().any() or not len(cat):
        raise ValueError('Gaia DR3: posições ausentes ou identificadores duplicados.')
    return cat


def consultar_gaia_astrometrico(ra,dec,raio):
    # Reuse the same validated VizieR transport. Does not query GSPC,
    # 2MASS or modify the photometry catalogue.
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from catalogo_gaia import _buscar_vizier, VIZIER_SERVIDORES, LIMITE
    centro=SkyCoord(ra=ra*u.deg,dec=dec*u.deg,frame='icrs')
    erros=[]
    for nome, servidor in VIZIER_SERVIDORES:
        try:
            t=_buscar_vizier(centro,raio*u.deg,'I/355/gaiadr3',
                             ['Source','RA_ICRS','DE_ICRS','pmRA','pmDE'],LIMITE,servidor)
            if len(t)>=LIMITE:
                raise ValueError('Limite de fontes atingido; consulta incompleta.')
            cat=_normalizar_gaia(t.to_pandas())
            if len(cat)<MIN_REFS:
                raise ValueError('Poucas referências Gaia no campo.')
            return cat
        except Exception as exc:
            erros.append(f'{nome}: {exc}')
    raise ValueError('Consulta astrométrica Gaia indisponível: '+' | '.join(erros))


def _associar(pred, cat, dt, indices=False):
    # At observation epoch. Missing proper motion records can mark an
    # ambiguous association but are never selected for the fit.
    cm = np.isfinite(cat.pmRA.to_numpy(float)) & np.isfinite(cat.pmDE.to_numpy(float))
    propagated = _propagar(cat.fillna({'pmRA':0.,'pmDE':0.}),dt)
    tree=cKDTree(_xyz(propagated[:,0],propagated[:,1]))
    chord = 2*np.sin(np.deg2rad(MATCH_ARCSEC/3600.)/2)
    near=tree.query_ball_point(_xyz(pred[:,0],pred[:,1]),chord)
    # Enforce unique associations in both directions.
    counts={}
    for ids in near:
        for j in ids: counts[j]=counts.get(j,0)+1
    pairs=[(i,int(ids[0])) for i,ids in enumerate(near)
           if len(ids)==1 and counts[ids[0]]==1 and cm[ids[0]]]
    if len(pairs)<MIN_REFS:
        raise ValueError(f'Apenas {len(pairs)} referências Gaia inequívocas (mínimo {MIN_REFS}).')
    i,j=np.asarray(pairs,int).T
    return (pred[i], propagated[j], i) if indices else (pred[i], propagated[j])


def _ajuste(pred, ref, obj, return_mask=False):
    # Resíduos Gaia - WCS no plano tangente do objeto. Preserva a seleção
    # robusta das referências; a translação mediana é apenas diagnóstica.
    a=_project(pred[:,0],pred[:,1],*obj)
    b=_project(ref[:,0],ref[:,1],*obj)
    d=b-a
    mask=np.ones(len(d),bool)
    for _ in range(3):
        delta=np.median(d[mask],axis=0)
        dist=np.linalg.norm(d[mask]-delta,axis=1)
        med=np.median(dist)
        mad=1.4826*np.median(abs(dist-med))
        keep=np.linalg.norm(d-delta,axis=1)<=max(.15,med+3.5*mad)
        keep &= mask
        if keep.sum()<MIN_REFS:
            raise ValueError('Referências insuficientes após rejeição astrométrica robusta.')
        if np.array_equal(keep,mask): break
        mask=keep
    d=d[mask]; a=a[mask]
    delta=np.median(d,axis=0)
    if np.linalg.norm(delta)>MATCH_ARCSEC:
        raise ValueError('Deslocamento astrométrico além da tolerância de associação.')
    try:
        hull=ConvexHull(a)
        if np.any(hull.equations[:,-1]>1e-8):
            raise ValueError('Objeto fora da cobertura das referências Gaia.')
    except QhullError as exc:
        raise ValueError('Referências Gaia sem cobertura bidimensional.') from exc
    loo=np.array([d[i]-np.median(np.delete(d,i,axis=0),axis=0) for i in range(len(d))])
    # RMS da WCS que será exportada: nenhum deslocamento removido.
    # Inclui o desvio sistemático, além da dispersão das referências retidas.
    rms=np.sqrt(np.mean(d**2,axis=0))
    rms_loo=np.sqrt(np.mean(loo**2,axis=0))
    coord=_unproject(delta,*obj)
    result = dict(ra=float(obj[0]),dec=float(obj[1]),n=len(d),
                dx=float(delta[0]),dy=float(delta[1]),rms_ra=float(rms[0]),
                rms_dec=float(rms[1]),rms_fit=float(np.hypot(*rms)),
                ra_gaia_diagnostico=float(coord[0]),
                dec_gaia_diagnostico=float(coord[1]),
                rms_ra_gaia_loo=float(rms_loo[0]),
                rms_dec_gaia_loo=float(rms_loo[1]),
                rms_fit_gaia_loo=float(np.hypot(*rms_loo)))
    return (result, mask) if return_mask else result


def _date(value):
    s=str(value).strip().replace('Z','+00:00')
    d=datetime.fromisoformat(s)
    if d.tzinfo is None: d=d.replace(tzinfo=timezone.utc)
    return d.astimezone(timezone.utc)


def _date_field(h, suffix):
    for k in ('DATE-'+suffix,'MJD-'+suffix,'JD-'+suffix):
        if k not in h: continue
        if k.startswith('DATE'):
            s=str(h[k]).strip()
            if len(s)<=10: continue
            return _date(s)
        jd=float(h[k])+(2400000.5 if k.startswith('MJD') else 0.)
        return datetime(1970,1,1,tzinfo=timezone.utc)+timedelta(days=jd-2440587.5)
    return None


def instante_central(h, convencao):
    if str(h.get('TIMESYS','UTC')).strip().upper() not in ('UTC','UT'):
        raise ValueError('TIMESYS não é UTC; horário exige verificação.')
    avg=_date_field(h,'AVG')
    beg=_date_field(h,'BEG')
    end=_date_field(h,'END')
    try: exp=float(h.get('EXPTIME',h.get('EXPOSURE',np.nan)))
    except (ValueError,TypeError): exp=np.nan
    if avg is not None:
        return avg,'DATE/MJD/JD-AVG'
    if beg is not None and end is not None:
        if end<=beg: raise ValueError('Intervalo de exposição inválido.')
        return beg+(end-beg)/2,'DATE-BEG/END'
    ncombine=_positive(h.get('NCOMBINE'))
    if ncombine is not None and ncombine>1:
        raise ValueError('Imagem combinada: informe horário médio explícito (DATE-AVG ou DATE-BEG/END).')
    if not np.isfinite(exp) or exp<=0:
        raise ValueError('EXPTIME/EXPOSURE ausente ou inválido.')
    if beg is not None: return beg+timedelta(seconds=exp/2),'DATE-BEG + EXPTIME/2'
    if end is not None: return end-timedelta(seconds=exp/2),'DATE-END - EXPTIME/2'
    obs=_date_field(h,'OBS')
    # Slooh and other FITS contain a separate explicit UT-START.
    if h.get('UT-START') and h.get('DATE-OBS'):
        s=str(h['DATE-OBS']).strip()[:10]+'T'+str(h['UT-START']).strip()
        start=_date(s)
        if obs is not None:
            start=min([start-timedelta(days=1), start, start+timedelta(days=1)],
                      key=lambda v: abs((v-obs).total_seconds()))
            if abs((start-obs).total_seconds())>exp+1:
                raise ValueError('DATE-OBS e UT-START incompatíveis.')
        # Account for a midnight rollover if DATE-OBS is a midpoint.
        return start+timedelta(seconds=exp/2),'UT-START + EXPTIME/2'
    if obs is None:
        for key, offset in (('JD',0.),('MJD',2400000.5)):
            if key in h:
                obs=datetime(1970,1,1,tzinfo=timezone.utc)+timedelta(days=float(h[key])+offset-2440587.5)
                break
    if obs is None: raise ValueError('Instante de observação não encontrado.')
    if convencao not in ('inicio','meio','fim'):
        raise ValueError('Confirme se DATE-OBS/JD indica início, meio ou fim da exposição.')
    factor={'inicio':.5,'meio':0.,'fim':-.5}[convencao]
    return obs+timedelta(seconds=exp*factor),f'DATE-OBS/JD ({convencao}), confirmado pelo usuário'


def _world(w, xy):
    xy=np.asarray(xy,float)
    obj=w.pixel_to_world(xy[:,0],xy[:,1]).icrs
    result=np.column_stack([obj.ra.deg,obj.dec.deg])
    if not np.isfinite(result).all(): raise ValueError('WCS: coordenadas não finitas.')
    return result


def _centroid_error(img, x, y, r, gain, w, obj, gauss=None, janela=None):
    # Propagação de ruído pelo modelo gaussiano ou centro de luz anterior.
    h,ww=img.shape; outer=2*r+2
    if min(x,y,ww-1-x,h-1-y)<outer:
        raise ValueError('Optocentro perto da borda; incerteza não estimável.')
    x1,x2=int(np.floor(x-outer)),int(np.ceil(x+outer))+1
    y1,y2=int(np.floor(y-outer)),int(np.ceil(y+outer))+1
    yy,xx=np.mgrid[y1:y2,x1:x2]; z=np.asarray(img[y1:y2,x1:x2],float)
    q=(xx-x)**2+(yy-y)**2
    sky=z[(q>=(r+2)**2)&(q<=outer**2)&np.isfinite(z)]
    inside=q<=r*r
    if len(sky)<20 or not np.isfinite(z[inside]).all():
        raise ValueError('Amostra local de céu insuficiente para a incerteza do optocentro.')
    bg=float(np.median(sky)); sig=float(1.4826*np.median(abs(sky-bg)))
    if sig<=0 or not np.isfinite(sig):
        raise ValueError('Ruído local não estimável.')
    if janela is not None:
        var=np.full_like(janela['signal'],sig**2)
        if gain is not None: var+=janela['signal']/gain
        deriv=janela['deriv']
        cov=(deriv*var[None,:])@deriv.T
    elif gauss is not None:
        # Covariância linearizada do ajuste por mínimos quadrados não
        # ponderados: J+ diag(var) (J+)^T, incluindo os parâmetros de
        # largura, amplitude e fundo como parâmetros livres.
        signal=gauss['signal']
        var=np.full_like(signal,sig**2)
        if gain is not None: var+=signal/gain
        deriv=np.linalg.pinv(gauss['jac'])[:2,:]
        cov=(deriv*var[None,:])@deriv.T
    else:
        signal=np.maximum(z[inside]-bg,0.)
        total=float(np.sum(signal))
        if total<=0: raise ValueError('Sinal do optocentro não positivo.')
        var=np.full_like(signal,sig**2)
        if gain is not None: var+=signal/gain
        deriv=np.column_stack((xx[inside]-x,yy[inside]-y))/total
        cov=deriv.T@(var[:,None]*deriv)
    # Local WCS Jacobian, including pixel orientation and cos(dec).
    pts=np.array([[x+0.5,y],[x-0.5,y],[x,y+0.5],[x,y-0.5]])
    coords=_world(w,pts); p=_project(coords[:,0],coords[:,1],*obj)
    j=np.column_stack([p[0]-p[1],p[2]-p[3]])
    covsky=j@cov@j.T
    return np.sqrt(np.maximum(np.diag(covsky),0.))


def _positive(value):
    try:
        v=float(value)
        return v if np.isfinite(v) and v>0 else None
    except (ValueError,TypeError): return None


def _safe(value,label,required=False):
    v=str(value or '').strip()
    if required and not v: raise ValueError(f'Informe {label}.')
    if any(c in v for c in ('|','\r','\n')) or len(v)>100:
        raise ValueError(f'{label}: texto inválido.')
    return v


def metadados(form):
    code=_safe(form.get('codigo'),'código MPC')
    desig=_safe(form.get('designacao'),'designação MPC')
    tipo=form.get('tipo_id','permID') or ('permID' if not desig else '')
    if tipo not in ('permID','provID','trkSub'): raise ValueError('Tipo de designação inválido.')
    mode=form.get('detector','')
    design=_safe(form.get('design'),'tipo do telescópio')
    observer=_safe(form.get('observador'),'observador')
    measurer=_safe(form.get('medidor'),'medidor')
    aperture=_positive(form.get('abertura'))
    if code and not re.fullmatch(r'[A-Z0-9]{3}',code):
        raise ValueError('Código MPC deve conter três caracteres alfanuméricos.')
    if desig and tipo=='permID' and not re.fullmatch(r'[1-9][0-9]*(?:[PDI](?:-[A-Z]{1,2})?)?',desig):
        raise ValueError('Designação permanente: use, por exemplo, 12P ou 12345 (sem zeros iniciais).')
    if desig and tipo=='trkSub' and not re.fullmatch(r'[A-Za-z0-9]{1,8}',desig):
        raise ValueError('Identificador temporário deve ter 1 a 8 caracteres alfanuméricos.')
    if desig and tipo=='provID' and not re.fullmatch(r'(?:[CPDXAI]/)?[0-9]{4} [A-Z][A-Z0-9]{1,8}(?:-[A-Z]{1,2})?',desig):
        raise ValueError('Designação provisória: use, por exemplo, C/2023 A3 ou 2023 AB1.')
    ready=bool(code and desig and observer and measurer and design and aperture and mode in ('CCD','CMO'))
    return dict(code=code,desig=desig,tipo=tipo,mode=mode,design=design,observer=observer,
                measurer=measurer,aperture=aperture,ready=ready)


def _psv(meta,rows):
    # ADES 2022 PSV; no photometry fields (do not mix calibrations).
    lines=['# version=2022','# observatory','! mpcCode '+meta['code'],
           '# submitter','! name '+meta['measurer'],'# observers','! name '+meta['observer'],
           '# measurers','! name '+meta['measurer'],'# telescope','! design '+meta['design'],
           '! aperture '+str(meta['aperture']),'! detector '+meta['mode'],
           '# software','! astrometry Fotometria de Cometas',
           'permID|provID|trkSub|mode|stn|obsTime|ra|dec|rmsRA|rmsDec|rmsFit|astCat']
    for r in rows:
        # Invariante: exporta apenas a WCS efetivamente escolhida e validada;
        # nunca aplica uma translação celeste Gaia.
        if r['ra'] != r['ra_wcs'] or r['dec'] != r['dec_wcs']:
            raise ValueError('Inconsistência: coordenadas ADES diferentes da WCS.')
        ids=[meta['desig'] if meta['tipo']==k else '' for k in ('permID','provID','trkSub')]
        sigma=[f"{r[k]:.3f}" if r.get(k) is not None and r[k]>=.0005 else ''
               for k in ('rmsRA','rmsDec')]
        rmsfit=f"{r['rms_fit']:.3f}" if r['rms_fit']>=.0005 else ''
        lines.append('|'.join(ids+[meta['mode'],meta['code'],r['obsTime'],f"{round(r['ra_wcs'],8)%360:.8f}",
                           f"{r['dec_wcs']:.8f}"]+sigma+[rmsfit,'Gaia3']))
    return '\n'.join(lines)+'\n'


def _medir_referencias(img, tab, raio, fwhm):
    height,width=img.shape
    ref=tab[tab.tipo=='src'][['x','y']].apply(pd.to_numeric,errors='coerce')
    ref=ref[np.isfinite(ref).all(axis=1)&ref.x.between(0,width-1)&ref.y.between(0,height-1)].drop_duplicates()
    ref_xy=ref.to_numpy(float).copy()
    if len(ref_xy)<MIN_REFS:
        raise ValueError('Poucas referências medidas nesta imagem.')
    confiavel=np.zeros(len(ref_xy),bool)
    n_gauss=0; n_janela=0
    for i,(x,y) in enumerate(ref_xy):
        jref,_=medir(img,x,y,raio,fwhm) if experimental() else (None,'')
        if jref is not None:
            ref_xy[i]=jref['x'],jref['y']; n_janela+=1; confiavel[i]=True
            continue
        gref=ajustar_gaussiana(img,x,y,raio)
        if gref is not None:
            ref_xy[i]=gref['x'],gref['y']; n_gauss+=1; confiavel[i]=True
    return ref_xy,confiavel,dict(n_centroides_gaussianos=n_gauss,
        n_centroides_janela=n_janela,n_centroides_contingencia=len(ref_xy)-n_gauss-n_janela)


def _avaliar_wcs(w, ref_xy, xy, catalogo, t):
    obj=_world(w,xy[None,:])[0]
    pred=_world(w,ref_xy)
    a,b,ids=_associar(pred,catalogo,t,indices=True)
    fit,mask=_ajuste(a,b,obj,return_mask=True)
    return dict(w=w,fit=fit,obj=obj,ids=ids[mask],ref=b[mask],pred=a[mask])


def _rms_comum(candidato, w_original, ref_xy, indices=None):
    # Comparar no MESMO conjunto de estrelas Gaia do candidato, evitando
    # premiar uma solução só porque ela perdeu associações de alto resíduo.
    ids=candidato['ids']
    mask=np.ones(len(ids),bool) if indices is None else np.isin(ids,indices)
    if mask.sum() < MIN_TESTE:
        return None
    ids=ids[mask]
    obj=candidato['obj']
    ref=candidato['ref'][mask]
    a=candidato['pred'][mask]
    orig=_world(w_original,ref_xy[ids])
    b=_project(ref[:,0],ref[:,1],*obj)
    def rms(sky):
        d=b-_project(sky[:,0],sky[:,1],*obj)
        return float(np.sqrt(np.mean(np.sum(d*d,axis=1))))
    return rms(orig),rms(a),int(mask.sum())


def _selecionar_wcs(w, ref_xy, confiavel, xy, catalogo, t, referencia, is_ref,
                    resolver, row):
    """Nenhuma decisão depende da efeméride ou da posição prevista do alvo."""
    raw=None; motivos=[]
    row['metodo_wcs']='WCS original'
    row['motivo_escolha_wcs']=''
    try:
        raw=_avaliar_wcs(w,ref_xy,xy,catalogo,t)
        row.update(rms_fit_original=raw['fit']['rms_fit'],n_gaia_original=raw['fit']['n'])
    except (ValueError,TypeError,KeyError,OverflowError,np.linalg.LinAlgError) as exc:
        motivos.append('WCS original: '+str(exc))
    raw_ok=raw is not None and raw['fit']['rms_fit']<=1.
    escolhido=raw
    registro_ok=False; geometria=False
    if not is_ref and referencia is not None:
        reg=propor(referencia,ref_xy,confiavel,xy)
        geometria=reg.get('geometria',False)
        if 'delta' in reg:
            row.update(registro_dx_px=float(reg['delta'][0]),registro_dy_px=float(reg['delta'][1]),
                       registro_n_treino=reg['n_treino'],registro_n_teste=reg['n_teste'])
        for src,dest in [('rms_px','registro_rms_teste_px'),('rms_afim_px','registro_rms_afim_px'),
                         ('tendencia_afim_px','registro_tendencia_afim_px')]:
            if src in reg: row[dest]=reg[src]
        if reg['motivo']:
            motivos.append(reg['motivo'])
        else:
            try:
                wa=WCSRegistrada(w,reg['delta'])
                aligned=_avaliar_wcs(wa,ref_xy,xy,catalogo,t)
                row.update(rms_fit_registrada=aligned['fit']['rms_fit'],
                           n_gaia_registrada=aligned['fit']['n'])
                common=_rms_comum(aligned,w,ref_xy,reg['indices_teste'])
                if common is not None:
                    old,new,n=common
                    row.update(rms_teste_original=old,rms_teste_registrada=new,n_gaia_teste=n)
                    # 0,05" e 10% evitam alternar por diferenças triviais.
                    # Se a original falha, basta uma melhora real no teste,
                    # além de RMS total <= 1".
                    margem=max(.05,.1*old) if raw_ok else 0.
                    if (aligned['fit']['rms_fit']<=1. and new<=1. and old-new>margem
                        and (not raw_ok or aligned['fit']['rms_fit']<raw['fit']['rms_fit'])):
                        escolhido=aligned
                        registro_ok=True
                        row['metodo_wcs']='WCS registrada'
                        motivos.append('Registro relativo melhorou as estrelas Gaia reservadas.')
                    else:
                        motivos.append('Registro não demonstrou melhora suficiente na validação.')
                else:
                    motivos.append('Poucas referências Gaia reservadas para validar o registro.')
            except (ValueError,TypeError,KeyError,OverflowError,np.linalg.LinAlgError) as exc:
                motivos.append('WCS registrada: '+str(exc))
    elif not is_ref:
        motivos.append('Referência de registro indisponível.')

    # Resolver somente quando a solução barata não passa na qualidade,
    # ou há evidência de geometria não translacional. Sem alterar sessão.
    if not registro_ok and (not raw_ok or geometria) and resolver is not None:
        try:
            wi=resolver()
            if wi is None or not wi.has_celestial:
                raise ValueError('Resolvedor independente não obteve WCS válida.')
            independente=_avaliar_wcs(wi,ref_xy,xy,catalogo,t)
            row.update(rms_fit_independente=independente['fit']['rms_fit'],
                       n_gaia_independente=independente['fit']['n'])
            common=_rms_comum(independente,w,ref_xy)
            if common is not None:
                old,new,n=common
                row.update(rms_comum_original=old,rms_comum_independente=new,n_gaia_comum=n)
                if (independente['fit']['rms_fit']<=1. and
                    (not raw_ok or (old-new>max(.05,.1*old)
                                    and independente['fit']['rms_fit']<raw['fit']['rms_fit']))):
                    escolhido=independente
                    row['metodo_wcs']='WCS independente'
                    motivos.append('Solução independente validada pelas referências Gaia.')
                else:
                    motivos.append('Solução independente não demonstrou melhora suficiente.')
        except Exception as exc:
            LOG.warning('MPC: solução independente indisponível: %s',exc)
            motivos.append('Solução independente indisponível: '+str(exc))
    if escolhido is None:
        row['motivo_escolha_wcs']='; '.join(motivos)
        raise ValueError(row['motivo_escolha_wcs'] or 'Nenhuma solução astrométrica validável.')
    if row['metodo_wcs']=='WCS original' and raw_ok:
        motivos.append('WCS original preservada.')
    row['motivo_escolha_wcs']='; '.join(motivos)
    return escolhido


def exportar(pasta, datadir, tabela, wcs_path, raio, form, consulta=None, fwhm_map=None, resolver_independente=None,
             solucoes_validadas=None):
    from astropy.io import fits
    from astropy.wcs import WCS
    meta=metadados(form)
    if not np.isfinite(raio) or raio<=0: raise ValueError('Raio de abertura inválido.')
    w_header=fits.getheader(wcs_path)
    w=WCS(w_header).celestial
    if not w.has_celestial: raise ValueError('Solução WCS inválida.')
    width,height=int(w_header['SOLWID']),int(w_header['SOLHEI'])
    # One regional consultation for the entire series.
    corners=_world(w,np.array([[0,0],[width-1,0],[0,height-1],[width-1,height-1],[width/2,height/2]]))
    center=corners[-1]; pts=_project(corners[:4,0],corners[:4,1],*center)
    radius=(np.max(np.linalg.norm(pts,axis=1))+30.)/3600.
    if not (0<radius<5): raise ValueError('Campo WCS anormal para exportação astrométrica.')
    catalogo = None; erro_catalogo=''
    try:
        catalogo=_normalizar_gaia((consulta or consultar_gaia_astrometrico)(*center,float(radius)))
    except Exception as exc:
        LOG.warning('MPC: consulta Gaia indisponível: %s',exc)
        erro_catalogo=str(exc)
    rows=[]; aceitas=[]; instrumentos=set()
    nome_ref=os.path.basename(wcs_path).removesuffix('.solved-wcs')
    chave_ref=next((f'{b}:{nome_ref}' for b in ('fitsB','fitsV','fitsR')
                    if nome_ref in datadir.get(b,[])),None)
    referencias=None; cache_ref=None
    if catalogo is not None and chave_ref and nome_ref==os.path.basename(nome_ref):
        try:
            img_ref=fits.getdata(pasta/nome_ref)
            if img_ref.shape!=(height,width):
                raise ValueError('Dimensões da referência incompatíveis.')
            cache_ref=_medir_referencias(img_ref,tabela[tabela.banda.astype(str)==chave_ref],
                                        raio,float((fwhm_map or {}).get(chave_ref,3.)))
            referencias=cache_ref[0][cache_ref[1]]
        except (ValueError,TypeError,KeyError,OSError,OverflowError,np.linalg.LinAlgError) as exc:
            LOG.warning('MPC: registro relativo indisponível: %s',exc)
        finally:
            if 'img_ref' in locals(): del img_ref
    for banda in ('fitsB','fitsV','fitsR'):
        for filename in datadir.get(banda,[]):
            key=f'{banda}:{filename}'
            row={'imagem':filename,'filtro':banda.removeprefix('fits'),'status':'Não validada','alerta':''}
            rows.append(row)
            try:
                if filename != os.path.basename(filename):
                    raise ValueError('Nome de imagem inválido.')
                img,h=fits.getdata(pasta/filename,header=True)
                if img.shape!=(height,width):
                    raise ValueError('Dimensões diferentes da solução WCS.')
                instrumentos.add((str(h.get('TELESCOP','')).strip(),str(h.get('INSTRUME','')).strip()))
                tab=tabela[tabela.banda.astype(str)==key]
                ob=tab[tab.tipo=='obj']
                if len(ob)!=1: raise ValueError('Marque exatamente um objeto nesta imagem.')
                xy=ob[['x','y']].to_numpy(float)[0]
                if not np.isfinite(xy).all() or not (0<=xy[0]<width and 0<=xy[1]<height):
                    raise ValueError('Optocentro inválido.')
                row.update(x_fotometria=xy[0], y_fotometria=xy[1])
                fwhm=float((fwhm_map or {}).get(key,3.))
                janela, motivo = medir(img,*xy,raio,fwhm) if experimental() else (None,'modo legado')
                gauss_obj=None
                row.update(fwhm_janela_px=fwhm, motivo_rejeicao_janela=motivo)
                diagnosticos={}
                for fator in (.75,1.,1.5):
                    teste,_=medir(img,*xy,raio,fwhm,fator) if experimental() else (None,'')
                    if teste is not None:
                        diagnosticos[f'janela_{fator}']=[teste['x'],teste['y']]
                legado=ajustar_gaussiana(img,*xy,raio)
                pos_legado=[legado['x'],legado['y']] if legado is not None else xy
                diagnosticos['gauss_ou_posicao']=pos_legado
                if janela is not None:
                    xy=np.array([janela['x'],janela['y']])
                    row.update(metodo_centroide='Janela gaussiana',iteracoes_janela=janela['iterations'])
                elif legado is not None:
                    gauss_obj=legado
                    xy=np.array(pos_legado)
                    row['metodo_centroide']='Gaussiana 2D'
                else:
                    row['metodo_centroide']='Posição já medida (contingência)'
                obj=_world(w,xy[None,:])[0]
                row.update(x=xy[0], y=xy[1], ra_wcs=obj[0], dec_wcs=obj[1],
                           ra_wcs_original=obj[0],dec_wcs_original=obj[1],
                           imagem_wcs_referencia=nome_ref,metodo_wcs='WCS original')
                # Preservar diagnósticos mesmo quando o Gaia não está disponível.
                for label,p in diagnosticos.items():
                    pos=_world(w,np.array([p]))[0]
                    row.update({f'ra_{label}':pos[0],f'dec_{label}':pos[1]})
                t,origem=instante_central(h,form.get('convencao',''))
                row.update(obsTime=t.isoformat(timespec='milliseconds').replace('+00:00','Z'),
                           tempo_origem=origem)
                if catalogo is None: raise ValueError('Gaia indisponível: '+erro_catalogo)
                ref_xy,confiavel,contagens=(cache_ref if key==chave_ref and cache_ref is not None
                                            else _medir_referencias(img,tab,raio,fwhm))
                row.update(contagens)
                escolhido=_selecionar_wcs(w,ref_xy,confiavel,xy,catalogo,t,
                    referencias,key==chave_ref,
                    (lambda: resolver_independente(pasta/filename)) if resolver_independente else None,
                    row)
                w_sel=escolhido['w']; obj=escolhido['obj']; fit=escolhido['fit']
                row.update(ra_wcs=float(obj[0]),dec_wcs=float(obj[1]))
                row.update(fit)
                for label,p in diagnosticos.items():
                    pos=_world(w_sel,np.array([p]))[0]
                    row.update({f'ra_{label}':pos[0],f'dec_{label}':pos[1]})
                if fit['rms_fit']>1.0:
                    raise ValueError('Nenhuma solução WCS demonstrou RMS de validação <= 1 arcsec.')
                gain=ganho_eletronico(h)
                row['ganho_e_adu']=gain
                try:
                    sigma=_centroid_error(np.asarray(img,float),*xy,raio,gain,w_sel,obj,gauss=gauss_obj, janela=janela)
                    row.update(sigma_optocentro_ra=float(sigma[0]),sigma_optocentro_dec=float(sigma[1]))
                    if gain is not None:
                        row.update(rmsRA=float(np.hypot(fit['rms_ra'],sigma[0])),
                                   rmsDec=float(np.hypot(fit['rms_dec'],sigma[1])))
                    else:
                        row['alerta']='Ganho eletrônico ausente ou não confirmado no FITS; incerteza do optocentro considera apenas ruído de céu (sem Poisson da fonte). rmsRA/rmsDec omitidos no ADES.'
                except ValueError as exc:
                    row['alerta']=f'{exc} rmsRA/rmsDec omitidos no ADES.'
                row['status']='Validada; revisar optocentro e metadados'
                aceitas.append(row)
                if solucoes_validadas is not None:
                    solucoes_validadas[filename]=(w_sel,catalogo,t)
            except (ValueError,TypeError,KeyError,OSError,OverflowError,np.linalg.LinAlgError) as exc:
                row['alerta']=str(exc)
    if len(instrumentos)>1:
        meta['ready']=False
        aviso='Instrumentos diferentes: separe as observações por estação/instrumento antes de gerar ADES.'
    elif not meta['ready']:
        aviso='Metadados MPC incompletos. Preencha código, designação, observador, medidor e telescópio para gerar ADES.'
    else:
        aviso=''
    emitidas=sorted(aceitas,key=lambda r:r['obsTime']) if meta['ready'] else []
    out=BytesIO()
    with ZipFile(out,'w',ZIP_DEFLATED) as z:
        z.writestr('astrometria.csv',pd.DataFrame(rows).to_csv(index=False).encode('utf-8-sig'))
        if emitidas: z.writestr('observacoes.psv',_psv(meta,emitidas).encode('utf-8'))
        z.writestr('LEIA-ME.txt',(
            f'Imagens medidas: {len(rows)}\nValidadas: {len(aceitas)}\nLinhas ADES: {len(emitidas)}\n{aviso}\n'
            'Revise as coordenadas, identificação, horários, código MPC e imagens antes de enviar. '
            'Nenhum dado foi submetido ao MPC.\n'
            'As coordenadas exportadas (ra/dec) são as da WCS escolhida (ra_wcs/dec_wcs). A WCS original também consta no CSV. Sem translação celeste Gaia. '
            'metodo_wcs e motivo_escolha_wcs registram a escolha automática; registro relativo pelas estrelas do campo, com teste Gaia reservado e solução independente somente quando necessário. '
            'Centroide: janela gaussiana experimental, ajuste gaussiano ou posição já medida como contingência. '
            'O método do objeto e as contagens de ajustes das referências estão no CSV. '
            'Gaia DR3 propagado por movimento próprio para validação. dx/dy e ra_gaia_diagnostico/dec_gaia_diagnostico são diagnósticos, não aplicados à exportação. '
            'rms_ra, rms_dec e rms_fit: RMS Gaia-WCS sem translação nas referências retidas (arcsec, RA no plano tangente). rms_fit_gaia_loo e componentes: diagnóstico leave-one-out com translação. '
            'Não inclui sistemáticos de fotocentro cometário, paralaxe estelar, refração diferencial ou timing. '
            'As incertezas aleatórias estimadas do optocentro são aproximadas. '
            'Medidas com WCS original ou registrada compartilham a solução de placa de referência.\n'
        ).encode('utf-8'))
    out.seek(0)
    return out
