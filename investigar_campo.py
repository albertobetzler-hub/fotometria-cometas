"""Inventário independente de fontes conhecidas. Não escreve FITS, WCS ou data.xlsx."""
import re
import time
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from pathlib import Path

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

from astrometria_mpc import instante_central, _propagar, _xyz
from catalogo_gaia import _buscar_vizier, VIZIER_SERVIDORES, LIMITE, _id_exato
from selecao_automatica import detectar_estrelas

SKYBOT = 'https://ssp.imcce.fr/webservices/skybot/api/conesearch.php'
SUFIXO = '.solved-wcs'
GAIA = ['Source','RA_ICRS','DE_ICRS','pmRA','pmDE','VarFlag','Gmag']
VSX = ['Name','RAJ2000','DEJ2000','Type','Period']
VAR_COLS = ['catalogo','identificacao','tipo','periodo_d','G_catalogo','imagem','UTC',
            'ra_catalogo_deg','dec_catalogo_deg','epoca_posicao','x_previsto','y_previsto',
            'associacao','n_deteccoes_proximas','separacao_arcsec','x_detectado',
            'y_detectado','ra_detectada_deg','dec_detectada_deg']
MOV_COLS = ['identificacao','classe','imagem','filtro','UTC','observador','base_WCS',
            'ra_prevista_deg','dec_prevista_deg','V_prevista','erro_efemeride_arcsec',
            'mov_RA_cosDec_arcsec_h','mov_Dec_arcsec_h','x_previsto','y_previsto',
            'raio_associacao_arcsec','associacao','n_deteccoes_proximas','separacao_arcsec',
            'x_detectado','y_detectado','ra_detectada_deg','dec_detectada_deg']


def _numero(value):
    try:
        v = float(value)
        return v if np.isfinite(v) else None
    except (ValueError, TypeError, OverflowError):
        return None


def _texto(value):
    return '' if value is None or pd.isna(value) else str(value).strip()


def _catalogo(c, radius, name, cols):
    erros = []
    for nome, host in VIZIER_SERVIDORES:
        try:
            tab = _buscar_vizier(c, radius*u.deg, name, cols, LIMITE, host)
            if len(tab) >= LIMITE:
                raise ValueError('Catálogo truncado: limite atingido.')
            return tab.to_pandas(), nome
        except Exception as exc:
            erros.append(f'{nome}: {exc}')
    raise ValueError(' | '.join(erros))


def consultar_skybot(c, radius, utc, codigo):
    params = {'TIME':utc.isoformat().replace('+00:00',''), 'RA':float(c.ra.deg),
              'DEC':float(c.dec.deg), 'SR':float(radius), 'RESPONSEFORMAT':'json',
              'VERB':'2', '-observer':codigo, '-objFilter':'101', '-filter':'0'}
    response = requests.get(SKYBOT, params=params, timeout=(5,12))
    if response.status_code == 204:
        return []  # Sem corpos encontrados (resposta efetivamente verificada).
    response.raise_for_status()
    data = response.json()
    if not isinstance(data, list):
        raise ValueError('Resposta SkyBoT não é uma lista válida de objetos.')
    rows = []
    for x in data:
        if not isinstance(x, dict) or not x.get('Name') or not x.get('Class'):
            raise ValueError('SkyBoT: registro inválido.')
        ra = x.get('RA (hms)', x.get('RA (hour)'))
        de = x.get('DEC (dms)', x.get('DEC (deg)'))
        if ra is None or de is None:
            raise ValueError('SkyBoT: coordenadas ausentes.')
        a = SkyCoord(str(ra), str(de), unit=(u.hourangle,u.deg), frame='icrs')
        rows.append(dict(identificacao=str(x['Name']), classe=str(x['Class']),
                         numero_mpc=str(x.get('Num') or ''),
                         ra_prevista_deg=float(a.ra.deg), dec_prevista_deg=float(a.dec.deg),
                         V_prevista=_numero(x.get('VMag (mag)')),
                         erro_efemeride_arcsec=_numero(x.get('Err (arcsec)')),
                         mov_RA_cosDec_arcsec_h=_numero(x.get('dRA (arcsec/h)')),
                         mov_Dec_arcsec_h=_numero(x.get('dDEC (arcsec/h)'))))
    return rows


def _wcs(path, shape):
    header = fits.getheader(path)
    if (header.get('SOLHEI'),header.get('SOLWID')) != shape:
        raise ValueError('Dimensões incompatíveis com a solução de placa.')
    w = WCS(header).celestial
    if not w.has_celestial:
        raise ValueError('WCS não celeste.')
    return w


def _geometria(w, shape):
    h,k = shape
    # Cantos e pontos intermediários da borda, incluindo distorção SIP.
    x = np.r_[np.linspace(0,k-1,9),np.linspace(0,k-1,9),np.zeros(9),np.full(9,k-1)]
    y = np.r_[np.zeros(9),np.full(9,h-1),np.linspace(0,h-1,9),np.linspace(0,h-1,9)]
    c = w.pixel_to_world((k-1)/2,(h-1)/2).icrs
    radius = float(c.separation(w.pixel_to_world(x,y).icrs).max().deg)+30/3600
    if not np.isfinite(radius) or not 0 < radius < 5:
        raise ValueError('Campo WCS anormal.')
    scale = float(np.max(proj_plane_pixel_scales(w)))*3600
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError('Escala WCS inválida.')
    return c, radius, max(2., 1.5*scale)


def _deteccoes(img, w, raio):
    # Detecta o campo todo, não apenas as estrelas fotométricas selecionadas.
    found, _, _ = detectar_estrelas(img, raio)
    xy = np.asarray([[s['x'],s['y']] for s in found],float).reshape(-1,2)
    if not len(xy):
        return xy, None, None
    sc = w.pixel_to_world(xy[:,0],xy[:,1]).icrs
    good = np.isfinite(sc.ra.deg) & np.isfinite(sc.dec.deg)
    xy, sc = xy[good], sc[good]
    return xy, sc, cKDTree(_xyz(sc.ra.deg,sc.dec.deg)) if len(xy) else None


def _visivel(w, shape, ra, dec):
    try:
        x,y = w.world_to_pixel(SkyCoord(ra*u.deg,dec*u.deg,frame='icrs'))
        x,y = float(x),float(y)
    except Exception:
        return None
    h,k = shape
    return (x,y) if np.isfinite([x,y]).all() and -.5 <= x < k-.5 and -.5 <= y < h-.5 else None


def _associacao(det, ra, dec, tolerancia, erro_det=None):
    xy, coords, tree = det
    if erro_det:
        return dict(associacao='Detecção indisponível: '+erro_det)
    if tree is None:
        return dict(associacao='Sem detecção pontual',n_deteccoes_proximas=0)
    chord = 2*np.sin(np.deg2rad(min(tolerancia/3600.,180.))/2)
    ids = tree.query_ball_point(_xyz(np.asarray([ra]),np.asarray([dec]))[0],chord)
    row = dict(n_deteccoes_proximas=len(ids))
    if len(ids) != 1:
        row['associacao'] = 'Ambígua' if ids else 'Sem detecção pontual'
        return row
    i = int(ids[0])
    sep = SkyCoord(ra*u.deg,dec*u.deg).separation(coords[i]).arcsec
    row.update(associacao='Possível associação posicional',separacao_arcsec=float(sep),
               x_detectado=float(xy[i,0]),y_detectado=float(xy[i,1]),
               ra_detectada_deg=float(coords[i].ra.deg),dec_detectada_deg=float(coords[i].dec.deg))
    return row


def _ambiguidades(rows, group):
    # Uma detecção compatível com múltiplos objetos do MESMO catálogo não é inequívoca.
    pares = {}
    for r in rows:
        if 'x_detectado' in r:
            k = tuple(r.get(c) for c in group)+(r['x_detectado'],r['y_detectado'])
            pares.setdefault(k,[]).append(r)
    for rlist in pares.values():
        if len(rlist)>1:
            for r in rlist:
                r['associacao'] = 'Ambígua: mais de um objeto previsto'


def _variaveis(name, cat, dados, utc):
    info = []
    w, shape, det, tol, erro, filename = dados
    if name == 'Gaia DR3':
        allrows = cat.copy()
        for col in ('RA_ICRS','DE_ICRS','pmRA','pmDE','Gmag'):
            allrows[col] = pd.to_numeric(allrows[col],errors='coerce')
        allrows = allrows[np.isfinite(allrows.RA_ICRS)&np.isfinite(allrows.DE_ICRS)].reset_index(drop=True)
        goodpm = np.isfinite(allrows.pmRA)&np.isfinite(allrows.pmDE)
        pos = _propagar(allrows.fillna({'pmRA':0.,'pmDE':0.}),utc) if len(allrows) and utc else allrows[['RA_ICRS','DE_ICRS']].to_numpy(float)
        entries = []
        for i, row in allrows.iterrows():
            if _texto(row.VarFlag).upper() != 'VARIABLE':
                continue
            entries.append(dict(identificacao='Gaia DR3 '+_id_exato(row.Source),
                                tipo='VARIABLE',G_catalogo=_numero(row.Gmag),
                                ra_catalogo_deg=float(pos[i,0]),dec_catalogo_deg=float(pos[i,1]),
                                epoca_posicao='Propagada à exposição' if (utc and goodpm.iloc[i]) else 'Gaia J2016.0 (sem propagação)'))
    else:
        entries = []
        for row in cat.to_dict('records'):
            ra,dec = _numero(row['RAJ2000']),_numero(row['DEJ2000'])
            if ra is None or dec is None:
                continue
            tipo = _texto(row['Type'])
            if tipo.upper() == 'CST':
                continue
            entries.append(dict(identificacao=_texto(row['Name']),tipo=tipo,periodo_d=_numero(row['Period']),
                                ra_catalogo_deg=ra,dec_catalogo_deg=dec,epoca_posicao='Posição VSX (equador J2000)'))
    for row in entries:
        ra,dec = row['ra_catalogo_deg'],row['dec_catalogo_deg']
        p = _visivel(w,shape,ra,dec)
        if p is None:
            continue
        row.update(catalogo=name,imagem=filename,UTC=utc.isoformat() if utc else '',
                   x_previsto=p[0],y_previsto=p[1])
        row.update(_associacao(det,ra,dec,tol,erro))
        if name=='Gaia DR3' and 'x_detectado' in row:
            # Considera também fontes Gaia não-variáveis próximas da detecção.
            if len(pos):
                near = SkyCoord(row['ra_detectada_deg']*u.deg,row['dec_detectada_deg']*u.deg)
                possible = near.separation(SkyCoord(pos[:,0]*u.deg,pos[:,1]*u.deg)).arcsec <= tol
                if possible.sum()>1:
                    row['associacao'] = 'Ambígua: mais de uma fonte Gaia'
        info.append(row)
    _ambiguidades(info,['catalogo','imagem'])
    return info


def preparar_variaveis(pasta, datadir, wcs_path, tabela, convencao='', consulta_catalogo=None):
    """Identifica variáveis ANTES da calibração, sem alterar as medições.

    Reutiliza exatamente as consultas do inventário para a fotometria posterior.
    A máscara é aplicada a todas as bandas de cada SID associado; preserva o
    objeto, o céu e os fluxos/centróides de todas as fontes.
    """
    consulta = consulta_catalogo or _catalogo
    pasta, wcs_path = Path(pasta), Path(wcs_path)
    ref = wcs_path.name.removesuffix(SUFIXO)
    if ref not in [f for b in ('fitsB','fitsV','fitsR') for f in datadir.get(b,[])]:
        raise ValueError('Solução de placa não corresponde à sessão.')
    img, hdr = fits.getdata(pasta/ref, header=True)
    w = _wcs(wcs_path, img.shape)
    c, radius, tol = _geometria(w, img.shape)
    try:
        utc, _ = instante_central(hdr, convencao)
    except (ValueError, TypeError, OverflowError):
        utc = None
    # A mesma posição catalogada e a mesma tolerância do inventário.
    dados = (w, img.shape, (np.empty((0,2)), None, None), tol, None, ref)
    del img
    out = tabela.copy()
    out['variavel_catalogada'] = False
    src = out.loc[out.tipo.eq('src')]
    refsrc = src.loc[src.banda.astype(str).str.endswith(':'+ref)]
    coords = src[['ra','dec']].apply(pd.to_numeric,errors='coerce').to_numpy(float)
    xy = refsrc[['x','y']].apply(pd.to_numeric,errors='coerce').to_numpy(float)
    goodxy = np.isfinite(xy).all(axis=1)
    if goodxy.any():
        sc = w.pixel_to_world(xy[goodxy,0],xy[goodxy,1]).icrs
        refcoords = np.column_stack((sc.ra.deg,sc.dec.deg))
    else:
        refcoords = np.empty((0,2))
    cache = {}
    with ThreadPoolExecutor(max_workers=2) as pool:
        consultas = [(label, cat, pool.submit(consulta,c,radius,cat,cols))
                     for label,cat,cols in [('Gaia DR3','I/355/gaiadr3',GAIA),
                                           ('AAVSO VSX','B/vsx/vsx',VSX)]]
        for label, cat, future in consultas:
            try:
                catalogo, servidor = future.result()
                rows = _variaveis(label,catalogo,dados,utc)
                if rows:
                    pos = np.array([[r['ra_catalogo_deg'],r['dec_catalogo_deg']] for r in rows])
                    tree = cKDTree(_xyz(pos[:,0],pos[:,1]))
                    chord = 2*np.sin(np.deg2rad(tol/3600.)/2)
                    def coincidem(a):
                        good = np.isfinite(a).all(axis=1)&(np.abs(a[:,1])<=90)
                        hit = np.zeros(len(a),dtype=bool)
                        if good.any():
                            d,_ = tree.query(_xyz(a[good,0],a[good,1]))
                            hit[good] = d <= chord
                        return hit
                    idx = src.index[coincidem(coords)].union(refsrc.index[goodxy][coincidem(refcoords)])
                    out.loc[idx,'variavel_catalogada'] = True
                cache[cat] = (catalogo,servidor)
            except Exception as exc:
                cache[cat] = exc
    if 'sid' in out:
        ids = out.loc[out.variavel_catalogada & out.sid.notna(),'sid']
        out.loc[out.tipo.eq('src') & out.sid.notna() & out.sid.isin(ids),'variavel_catalogada'] = True
    def consulta_previa(centro, raio, nome, colunas):
        # Nenhuma variável nova descoberta depois do ajuste por uma segunda consulta.
        resposta = cache[nome]
        if isinstance(resposta,Exception):
            raise resposta
        return resposta
    return out, consulta_previa


def _candidatos(gaia,vsx,table,images,refdados,mov,status,raio):
    """Inventário de detecções sem contraparte posicional, não descobertas.
    Comparação com Gaia/VSX/SkyBoT só quando as consultas foram confirmadas.
    Agrupa apenas fontes coincidentes em posições; não presume movimento.
    """
    from fotometria_variaveis import deslocamento
    if gaia is None or vsx is None or gaia.empty:
        return [],[],['Catálogos incompletos: busca de candidatos não confirmada.']
    wref,shape,_,tol,_,ref=refdados
    g=gaia.copy()
    for c in ('RA_ICRS','DE_ICRS','pmRA','pmDE'):
        g[c]=pd.to_numeric(g[c],errors='coerce')
    g=g.dropna(subset=['RA_ICRS','DE_ICRS']).fillna({'pmRA':0.,'pmDE':0.})
    v=vsx[['RAJ2000','DEJ2000']].apply(pd.to_numeric,errors='coerce').dropna().to_numpy(float)
    targets=[]; rows=[]; avisos=[]
    for f,z in images.items():
        if not any(a['servico']=='SkyBoT' and a['imagem']==f and a['status']=='OK' for a in status):
            avisos.append(f'{f}: SkyBoT não confirmado; candidatos não classificados.')
            continue
        xy,sc,_=z['det']
        if not len(xy) or z['utc'] is None: continue
        key=table.loc[table.banda.str.endswith(':'+f),'banda'].iloc[0]
        try:
            shared=z['origem'].startswith('WCS compartilhada')
            norm=xy-deslocamento(table,ref,key) if shared else xy
            coords=wref.pixel_to_world(norm[:,0],norm[:,1]).icrs if shared else sc
            pos=_propagar(g,z['utc'])
            # Não interpretar detecções fora do campo consultado como novas fontes.
            cx,cy=wref.world_to_pixel(coords)
            dentro=(cx>=0)&(cy>=0)&(cx<shape[1])&(cy<shape[0])
            known=np.vstack([pos,v])
            # Teste em coordenadas unitárias para evitar problemas de RA=0.
            tree=cKDTree(_xyz(known[:,0],known[:,1]))
            d,_=tree.query(_xyz(coords.ra.deg,coords.dec.deg))
            # Margem conservadora para registro relativo / deslocamento.
            lim=max(tol,3.)
            sep=2*np.arcsin(np.clip(d/2,0,1))*180/np.pi*3600
            obj=table.loc[table.banda.eq(key)&table.tipo.eq('obj'),['x','y']].to_numpy(float)
            for j in np.flatnonzero((sep>lim)&dentro):
                if len(obj) and np.min(np.linalg.norm(obj-xy[j],axis=1))<2*raio: continue
                if min(xy[j][0],xy[j][1],shape[1]-1-xy[j][0],shape[0]-1-xy[j][1])<raio+1: continue
                point=coords[j]
                if any(point.separation(SkyCoord(a['ra_prevista_deg']*u.deg,a['dec_prevista_deg']*u.deg)).arcsec
                       <= max(lim,a['raio_associacao_arcsec']) for a in mov if a['imagem']==f):
                    continue
                pairs=[t for t in targets if point.separation(t['coord']).arcsec<=lim and f not in t['seeds']]
                if len(pairs)>1: continue
                if pairs: t=pairs[0]
                else:
                    t=dict(identificacao=f'Candidato {len(targets)+1:03d}',classe='Sem contraparte',catalogo='Busca no campo',
                           vsx=False,seeds={},coord=point)
                    targets.append(t)
                t['seeds'][f]=xy[j]
                rows.append(dict(identificacao=t['identificacao'],imagem=f,UTC=z['utc'].isoformat(),
                                 x=xy[j][0],y=xy[j][1],ra_deg=point.ra.deg,dec_deg=point.dec.deg,
                                 separacao_catalogo_arcsec=sep[j],
                                 status='Sem associação catalogada; revisar imagem e referência histórica'))
        except (ValueError,KeyError,IndexError,TypeError) as exc:
            avisos.append(f'{f}: busca de candidatos incompleta: {exc}')
    return targets,rows,avisos


def investigar(pasta, datadir, wcs_path, raio, codigo='', convencao='', consulta_catalogo=None, skybot=None, fotometria=None):
    """Retorna Excel com catálogos conhecidos, por campo/instante, e diagnóstico."""
    pasta, wcs_path = Path(pasta), Path(wcs_path)
    codigo = str(codigo or '').strip().upper()
    if codigo and not re.fullmatch(r'[A-Z0-9]{3}',codigo):
        raise ValueError('Código MPC inválido.')
    obs = codigo or '500'
    if convencao not in ('','inicio','meio','fim'):
        raise ValueError('Convenção temporal inválida.')
    somente_variaveis=bool(fotometria and fotometria.get('somente_variaveis'))
    # Resultados: consultar móveis sem reabrir a investigação completa.
    buscar_moveis=not somente_variaveis or bool(fotometria and fotometria.get('moveis_conhecidos'))
    consulta_catalogo = consulta_catalogo or _catalogo
    skybot = skybot or consultar_skybot
    files = [(b.removeprefix('fits'),f) for b in ('fitsB','fitsV','fitsR') for f in datadir.get(b,[])]
    if not files or any(Path(f).name!=f for _,f in files):
        raise ValueError('Lista de FITS inválida.')
    ref = wcs_path.name.removesuffix(SUFIXO)
    if ref not in [f for _,f in files]:
        raise ValueError('A solução não corresponde a uma imagem da sessão.')
    refimg,refhdr = fits.getdata(pasta/ref,header=True)
    wref = _wcs(wcs_path,refimg.shape)
    c,radius,tol = _geometria(wref,refimg.shape)
    try:
        utc_ref,_ = instante_central(refhdr,convencao)
    except (ValueError,TypeError,OverflowError):
        utc_ref = None
    def detectar(img,w):
        try:
            return _deteccoes(img,w,raio),''
        except Exception as exc:
            return (np.empty((0,2)),None,None),str(exc)
    det,err = detectar(refimg,wref)
    refdados = wref,refimg.shape,det,tol,err,ref
    del refimg
    var,mov,status = [],[],[]
    catalogos_campo = {}
    imagens_fotometria = {}
    deadline = time.monotonic()+100
    def consultar_movel(filtro,filename,w,shape,c,radius,tol,utc,det,err,origem):
        if time.monotonic()>deadline:
            raise ValueError('Tempo reservado para consultas esgotado; resultado parcial.')
        if utc is None:
            raise ValueError('Horário central indisponível.')
        result = []
        for row in skybot(c,radius,utc,obs):
            ra,dec = row['ra_prevista_deg'],row['dec_prevista_deg']
            p = _visivel(w,shape,ra,dec)
            if p is None:
                continue
            unc = row.get('erro_efemeride_arcsec')
            # O erro informado é apenas uma margem de busca, não sigma de medida.
            rad = tol + max(unc or 0.,0.)
            row.update(imagem=filename,filtro=filtro,UTC=utc.isoformat(),observador=obs,
                       base_WCS=origem,x_previsto=p[0],y_previsto=p[1],raio_associacao_arcsec=rad)
            row.update(_associacao(det,ra,dec,rad,err))
            result.append(row)
        _ambiguidades(result,['imagem'])
        return result
    # Catálogos simultâneos; SkyBoT consultado por instante, sem iniciar nova
    # solução de placa. Nunca se usa WCS original dos headers.
    with ThreadPoolExecutor(max_workers=3) as pool:
        fs = [(label,pool.submit(consulta_catalogo,c,radius,table,cols))
              for label,table,cols in [('Gaia DR3','I/355/gaiadr3',GAIA),('AAVSO VSX','B/vsx/vsx',VSX)]]
        jobs = []
        for filtro,filename in files:
            if time.monotonic()>deadline:
                status.append(dict(servico='SkyBoT',imagem=filename,status='Não consultado',detalhe='Tempo reservado esgotado.'))
                continue
            try:
                img,hdr = fits.getdata(pasta/filename,header=True)
                try:
                    utc,_ = instante_central(hdr,convencao)
                except (ValueError,TypeError,OverflowError):
                    utc=None
                if filename==ref:
                    w,shape,det,tol,err,_ = refdados
                    origem='WCS própria (referência)'
                else:
                    w = None
                    for p in (pasta/(filename+'.astrometria-independente-wcs'),pasta/(filename+SUFIXO)):
                        if p.is_file():
                            try:
                                w = _wcs(p,img.shape)
                                break
                            except (ValueError,OSError,KeyError):
                                pass
                    if w is None:
                        w = _wcs(wcs_path,img.shape)
                        origem='WCS compartilhada (aproximada)'
                    else:
                        origem='WCS própria (já disponível)'
                    shape=img.shape
                    det,err=detectar(img,w)
                cc,rr,tt = _geometria(w,shape)
                if fotometria is not None:
                    imagens_fotometria[filename] = dict(w=w,det=det,utc=utc,hdr=hdr,origem=origem)
                if err:
                    status.append(dict(servico='Detecção',imagem=filename,status='Indisponível',detalhe=err))
                if buscar_moveis:
                    jobs.append((filename,pool.submit(consultar_movel,filtro,filename,w,shape,cc,rr,tt,utc,det,err,origem)))
            except Exception as exc:
                status.append(dict(servico='SkyBoT' if buscar_moveis else 'Detecção',imagem=filename,status='Não consultado',detalhe=str(exc)))
        for label,f in fs:
            try:
                cat,servidor = f.result()
                rows = _variaveis(label,cat,refdados,utc_ref)
                var.extend(rows)
                catalogos_campo[label]=cat
                status.append(dict(servico=label,imagem=ref,status='OK',fontes_no_campo=len(rows),detalhe=servidor))
            except Exception as exc:
                status.append(dict(servico=label,imagem=ref,status='Falha',detalhe=str(exc)))
        for filename,f in jobs:
            try:
                rows=f.result()
                mov.extend(rows)
                status.append(dict(servico='SkyBoT',imagem=filename,status='OK',fontes_no_campo=len(rows)))
            except Exception as exc:
                status.append(dict(servico='SkyBoT',imagem=filename,status='Falha',detalhe=str(exc)))
    notas = [
        ('Escopo','Variáveis, objetos móveis conhecidos e detecções sem contraparte catalogada. Não confirma transientes ou movimentos desconhecidos.'),
        ('Variáveis','Uma consulta Gaia e VSX na imagem de referência. Linhas dos dois catálogos podem representar a mesma estrela. VSX inclui suspeitas.'),
        ('Detecção','DAOStarFinder sobre a imagem, independente das seleções fotométricas. Fontes estendidas, saturadas ou fracas podem não ser detectadas.'),
        ('Associação','Proximidade posicional não equivale a identificação confirmada. Margem base: maior de 2 arcsec e 1,5 pixel; SkyBoT inclui o erro de efeméride informado.'),
        ('WCS','Apenas soluções já realizadas na sessão. Na ausência de WCS própria, as posições nas demais imagens são aproximadas pela referência.'),
        ('Observador',obs+(' (geocentro; código MPC não informado)' if obs=='500' else ' (código informado/confirmado)')),
        ('Magnitude','G_catalogo é Gaia G; V_prevista é predição SkyBoT, não fotometria medida.'),
        ('Tempo','Horários centrais UTC. Exposições com horário inválido não são consultadas.'),
        ('Serviços','Consulte a aba Consultas: falha/consulta não efetuada não significa ausência de objetos.'),
        ('Limitação','Não é confirmação de descoberta nem submissão automática; revise as imagens.'),
    ]
    medidas, linhas, alertas_foto = pd.DataFrame(), [], []
    candidatos_rows=[]
    if fotometria is not None:
        from fotometria_variaveis import medir_variaveis, COLUMNS
        medidas = pd.DataFrame(columns=COLUMNS)
        try:
            tabela = fotometria.get('tabela')
            if tabela is None or tabela.empty:
                raise ValueError('Salve/selecione as estrelas e o céu na página principal para medir as variáveis.')
            candidatos,candidatos_rows,avisos_candidatos = ([],[],[]) if somente_variaveis else _candidatos(catalogos_campo.get('Gaia DR3'),catalogos_campo.get('AAVSO VSX'),tabela,imagens_fotometria,refdados,mov,status,raio)
            medidas, linhas, alertas_foto = medir_variaveis(
                pasta,datadir,tabela,var,refdados,imagens_fotometria,raio,
                obs_code=fotometria.get('obs_code',''),mode=fotometria.get('mode','rgb'),
                ganho=fotometria.get('ganho'),centroide_fwhm=fotometria.get('centroide_fwhm'),
                resultados=fotometria.get('resultados'),mov=mov,candidatos=candidatos,
                vsx_ok=any(s['servico']=='AAVSO VSX' and s['status']=='OK' for s in status))
            alertas_foto.extend(avisos_candidatos)
        except (ValueError,TypeError,KeyError,OSError,OverflowError) as exc:
            alertas_foto.append(str(exc))
        notas.extend([
            ('Fotometria adicional','Mesma seleção de referências e mesmos coeficientes do objeto por exposição e catálogo. Sem ajuste novo ou check reservada.'),
            ('Filtros','Magnitudes BVR com as equações existentes. Magnitudes sem correção de cor, quando faltam bandas, são apenas diagnósticas.'),
            ('Incerteza','DP das estimativas por referência e erro estimado de fluxo e calibração. Sem ganho, não inclui Poisson da fonte; incerteza parcial informada.'),
            ('Candidatos','Detecções sem contraparte Gaia/VSX/SkyBoT, sujeitas a artefatos, incompletude e erros de posição. Não constitui busca validada de movimentos desconhecidos ou transientes; requer imagens de outras épocas.'),
            ('AAVSO','Rascunho para associações VSX; conferir filtros BVR; sem check independente. TXT somente com filtros confirmados e código AAVSO. Revisar antes de enviar; nenhuma submissão automática.')])
    if somente_variaveis:
        return None, medidas, linhas, alertas_foto, var, mov, status
    out=BytesIO()
    with pd.ExcelWriter(out,engine='openpyxl') as writer:
        quadros_objeto=dict(fotometria.get('quadros_objeto',{})) if fotometria is not None else {}
        if fotometria is not None:
            from fotometria_variaveis import COLUMNS
            principal=fotometria.get('principal',pd.DataFrame(columns=COLUMNS))
            quadros_objeto['Fotometria']=pd.concat([principal,medidas],ignore_index=True)
        for sheet,frame in list(quadros_objeto.items())+[('Variaveis' ,pd.DataFrame(var,columns=VAR_COLS)),
                            ('Objetos moveis',pd.DataFrame(mov,columns=MOV_COLS)),
                            ('Consultas',pd.DataFrame(status,columns=['servico','imagem','status','fontes_no_campo','detalhe'])),
                            ('Notas',pd.DataFrame(notas,columns=['Item','Descricao']))] + (
                            [('Candidatos campo',pd.DataFrame(candidatos_rows)),
                             ('AAVSO',pd.DataFrame(linhas,columns=__import__('fotometria_variaveis').AAVSO_COLUMNS)),
                             ('Alertas fotometria',pd.DataFrame({'alerta':alertas_foto}))] if fotometria is not None else []):
            # Não interpretar nomes externos como fórmulas no Excel.
            frame=frame.copy()
            for col in frame.select_dtypes(include='object'):
                if sheet in quadros_objeto and sheet != 'Fotometria': continue
                frame[col]=frame[col].map(lambda v: "'"+v if isinstance(v,str) and v.startswith(('=','+','-','@')) else v)
            frame.to_excel(writer,sheet_name=sheet,index=False)
            ws=writer.sheets[sheet]
            ws.freeze_panes='A2'
            ws.auto_filter.ref=ws.dimensions
    out.seek(0)
    if fotometria is not None:
        return out, medidas, linhas, alertas_foto, var, mov, status
    return out
