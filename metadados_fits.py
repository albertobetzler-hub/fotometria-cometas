"""Sugestões conservadoras; nunca substituem a confirmação humana."""
import re

def sugerir(headers, ganho=''):
    conflitos=[]
    def unico(*keys):
        vals={str(h[k]).strip() for h in headers for k in keys if k in h and str(h[k]).strip()}
        if len(vals)>1: conflitos.append('/'.join(keys))
        return next(iter(vals)) if len(vals)==1 else ''
    objeto=unico('OBJECT'); telescopio=unico('TELESCOP'); instrumento=unico('INSTRUME')
    codigo=unico('MPCCODE','MPC-CODE','OBSCODE').upper()
    if not re.fullmatch(r'[A-Z0-9]{3}',codigo): codigo=''
    designacao=''; tipo_id=''
    m=re.match(r'^([1-9][0-9]*(?:[PDI](?:-[A-Z]{1,2})?)?)(?:$|\s*/)',objeto,re.I)
    if m: designacao=m.group(1).upper(); tipo_id='permID'
    elif re.fullmatch(r'(?:[CPDXAI]/)?[0-9]{4} [A-Z][A-Z0-9]{1,8}(?:-[A-Z]{1,2})?',objeto.upper()): designacao=objeto.upper(); tipo_id='provID'
    texto=(unico('TELTYPE')+' '+telescopio).lower()
    design='catadioptric' if re.search(r'catadiop|schmidt.cassegrain|maksutov',texto) else 'reflector' if re.search(r'reflector|newton|ritchey',texto) else 'refractor' if re.search(r'refractor|refrator',texto) else ''
    det=(unico('DETTYPE')+' '+instrumento).upper()
    detector='CMO' if 'CMOS' in det else 'CCD' if 'CCD' in det else ''
    abertura=unico('APERTURE','TELAPER')
    # Sem unidade explícita, não presumir metros ou milímetros.
    unidade=unico('APERUNIT').lower()
    try:
        abertura=str(float(abertura)*{'m':1,'cm':.01,'mm':.001}[unidade]) if float(abertura)>0 else ''
    except (ValueError,KeyError): abertura=''
    from astrometria_mpc import instante_central
    tempos=[]; precisa_convencao=False
    for h in headers:
        try:
            t,origem=instante_central(h,''); tempos.append(f'{t.isoformat()} ({origem})')
        except (ValueError,TypeError,OverflowError) as e:
            tempos.append(str(e)); precisa_convencao |= 'Confirme se' in str(e)
    return dict(objeto=objeto,telescopio=telescopio,instrumento=instrumento,codigo=codigo,designacao=designacao,tipo_id=tipo_id,observador=unico('OBSERVER'),medidor=unico('MEASURER'),design=design,detector=detector,abertura=abertura,ganho=unico('EGAIN') or ganho,conflitos=conflitos,tempos=tempos,precisa_convencao=precisa_convencao)
