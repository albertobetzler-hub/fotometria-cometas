"""Fotometria das fontes adicionais com a própria calibração do objeto.
Não recalcula coeficientes nem escreve data.xlsx, FITS ou WCS.
"""
import re
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from metadados_fits import ganho_eletronico
from reducao_cientifica import _associar
from selecao_automatica import medir_fluxo
from centroides_gaussianos import ajustar_gaussiana
from centroides_janela import medir, experimental

BANDS = ('fitsB','fitsV','fitsR')
OK = 'Possível associação posicional'
COLUMNS = ['estrela','classe','catalogo','calibracao','grupo','imagem','filtro','filtro_FITS','JD_UTC','UTC','x','y',
           'fluxo_liquido_ADU','SNR','ganho_e_ADU','magnitude','incerteza_mag',
           'sigma_ceu_e_calibracao','dp_calibracao','sigma_coeficientes',
           'n_referencias','m_inst','mag_sem_cor',
           'airmass','status','alertas','B-V','DP(B-V)','V-R','DP(V-R)']
AAVSO_COLUMNS = ['NAME','DATE','MAG','MERR','FILT','TRANS','MTYPE','CNAME','CMAG',
                 'KNAME','KMAG','AMASS','GROUP','CHART','NOTES']


def _num(v):
    try:
        f = float(v)
        return f if np.isfinite(f) else None
    except (ValueError,TypeError,OverflowError):
        return None


def _targets(var):
    """Uma medida por detecção; preferir nome VSX, sem inventar AUID."""
    groups = {}
    for row in var:
        if row.get('associacao') == OK:
            groups.setdefault((row['x_detectado'],row['y_detectado']),[]).append(row)
    result = []
    amb = {(r.get('x_detectado'),r.get('y_detectado')) for r in var if str(r.get('associacao','')).startswith('Ambígua')}
    for xy, rows in groups.items():
        if xy in amb: continue
        vsx = [r for r in rows if r['catalogo']=='AAVSO VSX']
        # Não exportar associação duplicada/ambígua em um mesmo catálogo.
        if len(vsx)>1 or len([r for r in rows if r['catalogo']=='Gaia DR3'])>1:
            continue
        r = dict(vsx[0] if vsx else rows[0])
        r['vsx'] = bool(vsx)
        r['xy'] = xy
        result.append(r)
    return result


def _saturacao(img,x,y,r,h):
    cut = img[max(0,int(y-r-1)):int(y+r+2),max(0,int(x-r-1)):int(x+r+2)]
    lim = next((v for k in ('SATURATE','SATLEVEL','MAXLIN')
                if (v:=_num(h.get(k))) is not None and v>0),None)
    if lim is not None and np.max(cut)>=lim:
        raise ValueError('Possível saturação/limite de linearidade atingido.')
    # O limite representável pelo inteiro não equivale ao full well.
    bitpix = _num(h.get('BITPIX'))
    if bitpix in (8,16,32):
        bscale = _num(h.get('BSCALE',1))
        bzero = _num(h.get('BZERO',0))
        if bscale and bscale>0 and bzero is not None:
            top=(255 if bitpix==8 else 2**(int(bitpix)-1)-1)*bscale+bzero
            if np.max(cut)>=top:
                raise ValueError('Pixel no limite digital do FITS.')
    return '' if lim is not None else 'Limite de saturação não informado no FITS.'


def _sky(table, key):
    v=pd.to_numeric(table.loc[table.banda.eq(key)&table.tipo.eq('sky'),'flux'],
                    errors='coerce').dropna().to_numpy(float)
    if len(v)<12 or not np.isfinite(v).all():
        raise ValueError('Amostras de céu insuficientes.')
    # Ruído empírico de uma abertura inteira (inclui correlação de pixels).
    s=float(np.std(v,ddof=1))
    if s<=0:
        raise ValueError('Dispersão do céu inválida.')
    return float(np.median(v)),s,len(v)


def _noise(net,sky_sigma,nsky,gain):
    # Erro aproximado da mediana e ruído de uma abertura, sem dividir o
    # ruído do objeto pela quantidade de regiões de céu.
    var=sky_sigma**2*(1+np.pi/(2*nsky))
    if gain is not None:
        var+=net/gain
    if net<=0 or var<=0:
        raise ValueError('Fluxo líquido não positivo.')
    snr=net/np.sqrt(var)
    return float(snr),float((2.5/np.log(10))/snr)


def _flux(img,head,key,seed,det,table,r,gain,fwhm,centroid=True):
    xy = det[0]
    d=np.linalg.norm(xy-np.asarray(seed),axis=1)
    tol=max(1.5,min(3.5,r/2))
    ids=np.flatnonzero(d<=tol)
    if len(ids)>1:
        raise ValueError('Associação ambígua na exposição.')
    # Uma estrela já identificada na referência pode não passar os critérios
    # de forma do DAOStarFinder em outro filtro. Tentar ajuste local da PSF
    # no centro previsto; não procurar um novo pico fora da vizinhança.
    local=len(ids)==0
    x,y=map(float,seed if local else xy[ids[0]])
    if min(x,y,img.shape[1]-1-x,img.shape[0]-1-y)<r+1:
        raise ValueError('Abertura próxima da borda.')
    if centroid:
        g=None
        if not local and experimental():
            g,_=medir(img,x,y,r,fwhm)
        if g is None:
            g=ajustar_gaussiana(img,x,y,r)
        if g is not None:
            x,y=g['x'],g['y']
        elif local:
            raise ValueError('Sem detecção global nem ajuste local válido.')
    if np.hypot(x-seed[0],y-seed[1])>tol:
        raise ValueError('Centroide fora da tolerância de associação.')
    if min(x,y,img.shape[1]-1-x,img.shape[0]-1-y)<r+1:
        raise ValueError('Abertura próxima da borda.')
    near=np.linalg.norm(xy-[x,y],axis=1)
    if not local: near[ids[0]]=np.inf
    if len(near) and np.min(near)<r:
        raise ValueError('Outra fonte detectada dentro da abertura.')
    # Não medir uma variável contaminada pela abertura do cometa.
    objs=table.loc[table.banda.eq(key)&table.tipo.eq('obj'),['x','y']].to_numpy(float)
    if len(objs) and np.min(np.linalg.norm(objs-[x,y],axis=1))<2*r:
        raise ValueError('Proximidade do objeto principal.')
    sat=_saturacao(img,x,y,r,head)
    med,s,n=_sky(table,key)
    net=medir_fluxo(img,x,y,r)-med
    snr,err=_noise(net,s,n,gain)
    msg=[sat] if sat else []
    if local: msg.append('Centroide local na posição prevista; sem detecção global neste filtro.')
    if gain is None: msg.append('SNR e erro parciais: ganho desconhecido; Poisson da fonte ausente.')
    if snr<5: msg.append('SNR estimado inferior a 5; não exportar.')
    return dict(x=x,y=y,fluxo_liquido_ADU=net,SNR=snr,ganho_e_ADU=gain,
                inst=-2.5*np.log10(net),err_inst=err,alertas='; '.join(msg))


def _model(std,m,inst,T,mode):
    """As mesmas equações Gary de processar; RGB não transformado usa ZP por banda."""
    if mode=='rgb':
        return {b:inst[b]+std[b[-1]].to_numpy(float)-m[b] for b in inst}
    vo=inst['fitsV']; v=m['fitsV']; Vi=std.V.to_numpy(float)
    out={}
    if 'fitsR' in inst:
        vr=std['V-R'].to_numpy(float)
        vR=vr+T['Tvr']*((vo-inst['fitsR'])-(v-m['fitsR']))
        V=vo+(Vi-v)+T['Tv']*(vR-vr)
        out.update(fitsV=V,fitsR=V-vR)
    if 'fitsB' in inst:
        bv=std['B-V'].to_numpy(float)
        bV=bv+T['Tbv']*((inst['fitsB']-vo)-(m['fitsB']-v))
        if 'fitsR' in inst:
            out['fitsB']=out['fitsV']+bV
        else:
            B=inst['fitsB']+std.B.to_numpy(float)-m['fitsB']+T['Tb']*(bV-bv)
            out.update(fitsB=B,fitsV=B-bV)
    return out


def _reference_model(res,bands):
    std=res['Referencias'].reset_index(drop=True)
    med=res['Medicoes']
    v=med[(med.filtro=='fitsV')&(med.tipo=='src')]
    # Preserva exatamente a ordem das referências e o pareamento do redutor.
    v=v.reset_index(drop=True)
    lookup={(float(x),float(y)):i for i,x,y in zip(v.index,v.x,v.y)}
    idx=[lookup[(float(x),float(y))] for x,y in zip(std.x,std.y)]
    m={'fitsV':v.loc[idx,'m_inst'].to_numpy(float)}
    for b in bands:
        if b!='fitsV':
            m[b]=_associar(v,med[(med.filtro==b)&(med.tipo=='src')],b).iloc[idx].m_inst.to_numpy(float)
    co=res['Coeficientes'].set_index('coeficiente')
    T=co['T'].to_dict()
    # Jackknife é para a inclinação, e T é inversa em Tbv e Tvr.
    e={tag:float(row.dp_jackknife_inclinacao)*(float(row['T'])**2 if tag in ('Tbv','Tvr') else 1.)
       for tag,row in co.iterrows()}
    return std,m,T,e


def _mags(std,m,T,e,inst,err,mode):
    vals=_model(std,m,inst,T,mode)
    out={}
    for b,a in vals.items():
        center=float(np.median(a)); dp=float(np.std(a,ddof=1))
        # Jacobiano linear das magnitudes em relação aos fluxos instrumentais.
        terms=[]
        for k in inst:
            p=dict(inst); p[k]+=1e-4
            q=dict(inst); q[k]-=1e-4
            deriv=(_model(std,m,p,T,mode)[b]-_model(std,m,q,T,mode)[b])/(2e-4)
            terms.append((float(np.median(deriv))*err[k])**2)
        # Limite conservador para correlação desconhecida entre coeficientes:
        # soma das contribuições absolutas, não SEM das estrelas.
        sk=0.; valid=True
        if mode=='bvr':
            for k,unc in e.items():
                if not np.isfinite(unc): valid=False; continue
                p=dict(T); q=dict(T); h=1e-5*max(1.,abs(T[k])); p[k]+=h; q[k]-=h
                deriv=(np.median(_model(std,m,inst,p,mode)[b])-np.median(_model(std,m,inst,q,mode)[b]))/(2*h)
                sk+=abs(float(deriv))*unc
        sigma=float(np.sqrt(sum(terms)+dp**2+sk**2))
        out[b]=(center,dp,sk if valid else None,sigma,valid)
    return out


def deslocamento(table,ref,key):
    if key.endswith(':'+ref):
        return np.zeros(2)
    a=table.loc[table.banda.str.endswith(':'+ref)&table.tipo.eq('src'),['sid','x','y']]
    b=table.loc[table.banda.eq(key)&table.tipo.eq('src'),['sid','x','y']]
    pairs=a.merge(b,on='sid',suffixes=('_r','_i')).drop_duplicates('sid',keep=False)
    if len(pairs)<4:
        raise ValueError('Registro relativo insuficiente.')
    return np.median(pairs[['x_i','y_i']].to_numpy(float)-pairs[['x_r','y_r']].to_numpy(float),axis=0)


def medir_variaveis(pasta,datadir,table,var,refdados,images,r,obs_code='',mode='',
                    ganho=None,vsx_ok=True,centroide_fwhm=None,resultados=None,
                    mov=(),candidatos=()):
    """Medir todas as fontes associadas usando os resultados já calculados."""
    if not resultados:
        raise ValueError('A redução do objeto deve ser calculada primeiro.')
    if obs_code and not re.fullmatch(r'[A-Za-z0-9]{1,12}',obs_code):
        raise ValueError('Código de observador AAVSO inválido.')
    if ganho is not None and (_num(ganho) is None or float(ganho)<=0):
        raise ValueError('Ganho informado deve ser positivo.')
    targets=[dict(t,classe='Variável') for t in _targets(var)]
    for row in mov:
        if row.get('associacao') != OK:
            continue
        f=row['imagem']
        obj=table.loc[table.banda.str.endswith(':'+f)&table.tipo.eq('obj'),['x','y']].to_numpy(float)
        xy=np.array([row['x_detectado'],row['y_detectado']])
        if len(obj) and np.min(np.linalg.norm(obj-xy,axis=1))<2*r:
            continue   # Já consta como objeto principal, não duplicar.
        name=row['identificacao']
        target=next((t for t in targets if t['classe']=='Móvel conhecido' and t['identificacao']==name),None)
        if target is None:
            target=dict(identificacao=name,catalogo='SkyBoT',classe='Móvel conhecido',vsx=False,seeds={})
            targets.append(target)
        target['seeds'][f]=xy
    targets.extend(candidatos)
    _,_,_,tol,_,ref=refdados
    bandslist=[b for b in BANDS if datadir.get(b)]
    n=len(datadir.get('fitsV',[]))
    output=[]; aavso=[]; alerts=[]
    for info in images.values():
        info['gain']=float(ganho) if ganho is not None else ganho_eletronico(info['hdr'])
    for i in range(n):
        bands={b:datadir[b][i] for b in bandslist}
        try:
            shifts={}
            for b,f in bands.items():
                if f not in images:
                    continue
                z=images[f]
                z['img']=fits.getdata(pasta/f)
                if z['origem'].startswith('WCS compartilhada') or f==ref:
                    try: shifts[f]=deslocamento(table,ref,b+':'+f)
                    except ValueError: pass
            models={}
            for label,res in resultados.items():
                try:
                    sub={k:v.loc[v.exposicao.eq(i+1)].reset_index(drop=True) if 'exposicao' in v else v for k,v in res.items()}
                    std,m,T,e=_reference_model(sub,bands)
                    orig={b:float(sub['Medicoes'].loc[sub['Medicoes'].tipo.eq('obj')&sub['Medicoes'].filtro.eq(b),'m_inst'].iloc[0]) for b in bands}
                    for b,a in _model(std,m,orig,T,'bvr').items():
                        expected=sub['Estimativas'].loc[sub['Estimativas'].grandeza.eq(b[-1]),'estimativa_mag'].to_numpy(float)
                        if a.shape!=expected.shape or not np.allclose(a,expected,rtol=0,atol=1e-8):
                            raise ValueError('Não foi possível reproduzir a calibração do objeto.')
                    catalogo=str(sub['Catalogo'].iloc[0]['catalogo']) if 'Catalogo' in sub else label
                    models[label]=(std,m,T,e,catalogo)
                except (ValueError,KeyError,IndexError,TypeError) as exc:
                    alerts.append(f'Grupo {i+1}, {label}: {exc}')
            for target in targets:
                measured={}; problems={}
                for b,f in bands.items():
                    key=b+':'+f
                    try:
                        z=images[f]
                        if 'seeds' in target:
                            seed=target['seeds'][f]
                        elif f in shifts:
                            seed=np.asarray(target['xy'])+shifts[f]
                        elif not z['origem'].startswith('WCS compartilhada'):
                            seed=z['w'].all_world2pix([[target['ra_catalogo_deg'],target['dec_catalogo_deg']]],0)[0]
                        else:
                            raise ValueError('Registro relativo insuficiente.')
                        measured[b]=_flux(z['img'],z['hdr'],key,seed,z['det'],table,r,z['gain'],
                                          (centroide_fwhm or {}).get(key,3.))
                    except (ValueError,TypeError,KeyError,IndexError,OverflowError) as exc:
                        problems[b]=str(exc) or 'Sem detecção associada nesta imagem.'
                if 'seeds' in target and not any(f in target['seeds'] for f in bands.values()):
                    continue
                inst={b:v['inst'] for b,v in measured.items()}
                err={b:v['err_inst'] for b,v in measured.items()}
                for label,(std,m,T,e,catalogo) in models.items():
                    mags=_mags(std,m,T,e,inst,err,'bvr') if len(inst)==len(bands) else {}
                    cores={}
                    if mags:
                        estimativas=_model(std,m,inst,T,'bvr')
                        for a,c in (('fitsB','fitsV'),('fitsV','fitsR')):
                            if a in estimativas and c in estimativas:
                                diferenca=estimativas[a]-estimativas[c]
                                k=a[-1]+'-'+c[-1]
                                cores[k]=float(np.median(diferenca))
                                cores['DP('+k+')']=float(np.std(diferenca,ddof=1))
                    for b,f in bands.items():
                        z=images.get(f,{}); v=measured.get(b,{})
                        hdr=z.get('hdr',{})
                        utc=z.get('utc')
                        date=Time(utc).jd if utc is not None else None
                        airmass=_num(hdr.get('AIRMASS',hdr.get('SECZ')))
                        row=dict(estrela=target['identificacao'],classe=target['classe'],catalogo=target['catalogo'],
                                 calibracao=catalogo,grupo=i+1,imagem=f,filtro=b[-1],
                                 filtro_FITS=str(hdr.get('FILTER','')),JD_UTC=date,UTC=utc.isoformat() if utc else '',
                                 airmass=airmass,n_referencias=len(std),m_inst=v.get('inst'),
                                 **{k:val for k,val in v.items() if k not in ('inst','err_inst','alertas')})
                        msg=[v.get('alertas','')]
                        if b not in mags:
                            row['status']='Sem magnitude BVR'
                            msg.append(problems.get(b,'Cores incompletas; magnitude sem correção de cor apenas diagnóstica.'))
                            if b in inst:
                                row['mag_sem_cor']=float(np.median(inst[b]+std[b[-1]].to_numpy(float)-m[b]))
                        else:
                            mag,dp,coef,sigma,valid=mags[b]
                            row.update(magnitude=mag,incerteza_mag=sigma,sigma_ceu_e_calibracao=sigma,
                                       dp_calibracao=dp,sigma_coeficientes=coef)
                            if not valid: msg.append('Incerteza dos coeficientes incompleta.')
                            if any(vv['ganho_e_ADU'] is None for vv in measured.values()):
                                msg.append('Erro estimado sem termo Poisson da fonte.')
                            row['status']='Medido; revisar'
                            na_calibracao=False
                            if 'fitsV' in measured:
                                xyv=np.array([measured['fitsV']['x'],measured['fitsV']['y']])
                                na_calibracao=bool(np.any(np.linalg.norm(std[['x','y']].to_numpy(float)-xyv,axis=1)<2.))
                            if na_calibracao: msg.append('Fonte coincide com referência da redução original; magnitude não independente.')
                            name=target['identificacao']
                            # Rascunho na planilha; exportação TXT só em BVR confirmado.
                            # Na comparação, não gerar duas submissões da mesma exposição.
                            preferred='Gaia' if 'Gaia' in models else next(iter(models))
                            if (label==preferred and date is not None and not na_calibracao and target.get('vsx') and vsx_ok
                                and 0<len(name)<=30 and not any(c in name for c in ',|\r\n')
                                and all(vv['SNR']>=5 for vv in measured.values())):
                                aavso.append([name,f'{date:.8f}',f'{mag:.4f}',f'{sigma:.3f}',b[-1],
                                    'NO','STD','ENSEMBLE','na','na','na',
                                    f'{airmass:.3f}' if airmass is not None and airmass>=1 else 'na',
                                    str(i+1),catalogo,'Rascunho: mesmos coeficientes do objeto; erro estimado; sem check independente. '+('Filtros BVR confirmados pelo usuário.' if mode=='bvr' else 'Confirmar sistema dos filtros BVR.')+' Revisar antes de enviar.'])
                        if b=='fitsV': row.update(cores)
                        row['alertas']='; '.join(x for x in msg if x)
                        output.append(row)
        finally:
            for f in bands.values():
                if f in images: images[f].pop('img',None)
    return pd.DataFrame(output,columns=COLUMNS),aavso,alerts


def formato_aavso(rows,code):
    """Texto Extended. Não gerar arquivo para submissão sem código."""
    if not code or not rows:return None
    if not re.fullmatch(r'[A-Za-z0-9]{1,12}',code):raise ValueError('Código AAVSO inválido.')
    lines=['#TYPE=Extended','#OBSCODE='+code.upper(),'#SOFTWARE=Fotometria de cometas - variaveis 1.0',
           '#DELIM=,','#DATE=JD','#OBSTYPE=CCD','#'+','.join(AAVSO_COLUMNS)]
    for row in rows:
        if len(row)!=15:raise ValueError('Linha AAVSO inválida.')
        lines.append(','.join(str(x).replace(',',';').replace('\r',' ').replace('\n',' ') for x in row))
    import unicodedata
    return unicodedata.normalize('NFKD','\n'.join(lines)+'\n').encode('ascii',errors='ignore')
