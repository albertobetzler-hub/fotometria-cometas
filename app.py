from bokeh.plotting import figure
from bokeh.embed import components
from bokeh.events import ButtonClick
from bokeh.models import ColumnDataSource, DataTable, TableColumn, PointDrawTool, Spinner, WheelZoomTool,\
    RadioGroup, CustomJS, Paragraph, Button, Slider, Toggle, Div, Tabs, TabPanel, CDSView,\
    GroupFilter, Select, OpenURL, TextInput
from bokeh.layouts import column, row
from bokeh import __version__ as ver

import colorcet as cc

from flask import Flask, render_template, request, redirect, url_for,\
                  send_from_directory, jsonify, make_response, session, g
import json
from numpy.lib.function_base import gradient
from werkzeug.utils import secure_filename
import os

from astropy.io import fits
from astropy.visualization import HistEqStretch, ContrastBiasStretch
from astropy.table import Table
from astropy.time import Time

from astropy.coordinates import SkyCoord, match_coordinates_sky
from astropy.wcs import WCS
from bs4 import BeautifulSoup
from catalogo_gaia import consultar_2mass
from metadados_fits import ganho_eletronico

from astropy.stats import sigma_clipped_stats
from photutils.detection import DAOStarFinder
from photutils.aperture import CircularAperture, aperture_photometry
from selecao_automatica import (detectar_estrelas, selecionar_ceu, selecionar_equilibradas,
    snr_aproximado, medir_fluxo, selecionar_ceu_multibanda)

import statsmodels.formula.api as smf

import pandas as pd

import numpy as np

import base64


UPLOAD_FOLDER = './upfolder'
ALLOWED_EXTENSIONS = ['fit', 'fits','corr']
FITs = '[.fit|.fits]'
BANDAS = ['fitsB','fitsV','fitsR']


app = Flask(__name__)
app.secret_key = os.environ.get('SECRET_KEY', 'apenas-testes-locais-altere-no-servidor')
app.config['UPLOAD_FOLDER'] = UPLOAD_FOLDER
app.config.update(
    # SESSION_COOKIE_SECURE=True,
    SESSION_COOKIE_HTTPONLY=True,
    SESSION_COOKIE_SAMESITE='Lax',
)

def allowed_file(filename):
    return '.' in filename and \
           filename.rsplit('.', 1)[1].lower() in ALLOWED_EXTENSIONS


def normal(valores):
    import numpy as np

    valores = np.asarray(valores, dtype=float)
    a, b = np.nanmin(valores), np.nanmax(valores)
    if not np.isfinite(a) or not np.isfinite(b) or b <= a:
        return np.zeros_like(valores, dtype=float)
    return np.nan_to_num((valores-a)/(b-a), nan=0., posinf=1., neginf=0.)


@app.route("/")
def interface():
    '''
    Essa função irá renderizar a página html que tem o formulário
    que irá pegar os arquivos
    '''
    return render_template("interface.html")


# Caso precise transportar um arquivo no json abre ele com base64.b64decode(req['arquivo'])
# salva o arquivo usando 'wb' 


@app.route('/', methods=['POST'])
def upload_file():
    '''
    Essa função irá fazer upload dos arquivos e redirecionar para o
    plot dos gráficos.
    '''

    from uuid import uuid4
    refname = secure_filename(request.form.get('refname') or 'cometa')[:48]
    refname = f'{refname}-{uuid4().hex[:8]}'
    os.makedirs(app.config['UPLOAD_FOLDER'], exist_ok=True)
    pathname = os.path.join(app.config['UPLOAD_FOLDER'], refname)
    os.makedirs(pathname, exist_ok=False)

    # Definindo table da análise para serem salvos junto com os arquivos
    dirdata = dict(
        name = refname,
        wcsref = secure_filename(request.form.get('fileref') or ''),
        r = 8
    )

    # Upload de arquivos e salvando table da sessão para serem salvosjuntos
    for banda in BANDAS:
        dirdata[banda] = []
        for ffit in request.files.getlist(banda):
            if allowed_file(ffit.filename):
                filename = secure_filename(ffit.filename)
                ffit.save(os.path.join(pathname, filename))
                dirdata[banda].append(filename)

    if not dirdata['fitsV'] or not (dirdata['fitsB'] or dirdata['fitsR']):
        return 'Envie V e pelo menos B ou R.', 400
    if any(dirdata[b] and len(dirdata[b]) != len(dirdata['fitsV']) for b in ('fitsB','fitsR')):
        return 'Quantidade de FITS B/R diferente de V. Envie pares ou trios correspondentes.', 400
    if not dirdata['wcsref']:
        dirdata['wcsref'] = dirdata['fitsV'][0]
    if dirdata['wcsref'] not in sum([dirdata[b] for b in BANDAS], []):
        return 'Imagem de referência não encontrada entre os arquivos enviados.', 400
    with open(pathname+'/data.json', 'w') as f:
        json.dump(dirdata,f)

    return redirect(url_for('plotfits',dirname=dirdata['name']))


@app.route('/plot/<dirname>')
def plotfits(dirname):
    
    session.modified = True
    # session.samesite = 'Lax'
    session['pathname'] = app.config['UPLOAD_FOLDER']+'/'+secure_filename(dirname)+'/'
    session['stats'] = {}
    session['date'] = {} # pegar a data para converter em juliana e inserir nas análises

    with open(session['pathname']+'data.json') as f:
        dirdata = json.load(f)

    r = dirdata['r']
    session['r'] = r

    # O WCS original do FITS nunca é usado como solução astrométrica.
    session.pop('wcs', None)
    try:
        img, header = fits.getdata(session['pathname']+dirdata['wcsref'], header=True)
    except (FileNotFoundError, OSError):
        return f"Arquivo {dirdata['wcsref']} não corresponde a um nome válido, volte e corrija."

    # Faz logo algumas estatísticas da imagem
    for fil in BANDAS:
        for fname in dirdata[fil]:
            img, header = fits.getdata(session['pathname']+fname, header=True)
            session['stats'][f'{fil}:{fname}'] = tuple(float(z) for z in sigma_clipped_stats(img,sigma=3.0))

            # a data de observação de cada imagem    
            session['date'][f'{fil}:{fname}'] = float(Time(header['DATE-OBS']).jd) if 'DATE-OBS' in header else None

            # if not celestial:
            #     celestial = WCS(header).has_celestial
            #     session['wcs'] = session['pathname']+fname
                

    # Tabela com os dados de coordenadas
    source = ColumnDataSource(dict(
        ra=[],
        dec=[],
        x=[],
        y=[],
        flux = [],
        j = [],
        k = [],
        tipo=[], # se é obj, src ou sky
        banda=[], # o filtro da imagem e arquivo
        sid=[], # id da estrela copiada
        colors=[], # para colorir de acordo o tipo de objeto
    ))

    # Abrindo coordenadas se salvas
    try:
        cordata = pd.read_excel(session['pathname']+'data.xlsx').to_dict('list')

        if len(cordata) > 0:
            source.stream(cordata)
            print(f'Coordenadas carregadas com {len(cordata)}')
    except FileNotFoundError:
        print('Não há coordenadas salvas em %s' % session['pathname'])

    # Constrói a tabaela de table que poderá ser usada para designar as posições do objeto, estrela e céu
    tabela = DataTable(source=source,columns=[
        TableColumn(field='x',title='x'),
        TableColumn(field='y',title='y'),
        TableColumn(field='ra',title='ra'),
        TableColumn(field='dec',title='dec'),
        TableColumn(field='j',title='j'),
        TableColumn(field='k',title='k'),
        TableColumn(field='flux',title='flux'),
        TableColumn(field='tipo',title='tipo'),
        TableColumn(field='banda',title='banda'),
        TableColumn(field='sid',title='sid')
    ], editable=False)
    

    P = [] # lista de gráficos para o plot
    Nimg = [] # lista de imagens normalizadas para o contraste
    for fil in BANDAS:
        for fname in dirdata[fil]:
            img = fits.getdata(session['pathname']+fname)
            stretch = HistEqStretch(normal(img)) # Histograma, melhor função para granular a imagem
            h,w = img.shape # número de linhas e colunas da matriz da imagem
            nimg = stretch(normal(img))
            p = figure(width=700, output_backend="webgl", active_scroll='wheel_zoom')
            p.image(image=[nimg], x=0, y=0, dw=w, dh=h, palette='Greys256', level="image")
            p.x_range.range_padding = p.y_range.range_padding = 0
            p.grid.grid_line_width = 0

            view = CDSView(filter=GroupFilter(column_name='banda', group=fil+':'+fname))
            c = p.circle('x','y', source=source, view=view, color='colors', fill_color='colors', radius=r, line_width=2, alpha=0.3, line_alpha=1)
            cd = p.scatter('x','y', source=source, marker='circle_dot', view=view, color='colors', size=2)
            tool = PointDrawTool(renderers=[c,cd],empty_value='na')
            p.add_tools(tool)
            p.toolbar.active_tap = tool
            p.toolbar.active_inspect = None

            tab = TabPanel(child=p, title=fil+':'+fname)

            P.append(tab)
            Nimg.append(nimg)
    
    graficos = Tabs(tabs=P)
    # graficos.js_on_change('active', CustomJS(code='''
    # tabs_onchange(cb_obj);
    # '''))

    contrast = Slider(start=-1, end=36, width=250, value=1, step=0.5, title="Contraste")
    contrast.js_on_change('value',CustomJS(args = dict(tabs=graficos, im=Nimg), code = '''
    contrast_onchange(cb_obj,tabs,im);
    '''))

    # Selecionar o tipo de fonte luminosa: obj, src ou sky
    radio_title = Paragraph(text='Escolha o tipo:')
    LABELS = ['obj','src','sky']
    radio_group = RadioGroup(labels=LABELS, active=0)

    movimento = Select(title='Comportamento do objeto', value='fixo', options=[('fixo','Fixo na imagem'),('movel','Móvel entre exposições')])

    # # Evento de mudança da tabela de table, para inserir table padrão nas colunas inalteradas
    source.js_on_change('change:data', CustomJS(args=dict(radio=radio_group, graficos=graficos, movimento=movimento), code='''
    source_onchange(cb_obj, radio, graficos, movimento);
    '''))
    
    # Se a aba de destino ainda não tem referências manuais, copie automaticamente
    # as marcações de uma aba previamente marcada, sem alterar o optocentro.
    graficos.js_on_change('active', CustomJS(args=dict(source=source,graficos=graficos), code='''
    copiar_ao_mudar_aba(source,graficos);
    '''))

    # Muda o raio da abertura fotométrica
    spinner = Spinner(title="Raio", low=1, high=40, step=0.5, value=r, width=80)
    spinner.js_on_change('value', CustomJS(args=dict(source=source, tabs=graficos.tabs), code='''
    radius_onchange(cb_obj,source,tabs);
    '''))

    # Coluna de requisição
    text1 = Div(text='<b>Instruções:</b>')

    text2 = Div(text='''<p>1. Selecione qual imagem será usada como referência para a\
                solução astrométrica e para o cálculo das coordenadas celestes</p>''')
    seletor = Select(title='Escolha a imagem de referência', value='fitsV:'+dirdata['fitsV'][0], options=[*session['stats'].keys()])

    text3 = Div(text='2. Clique abaixo pra requisitar a correção WCS')
    send_astrometry = Toggle(label='Solução de placa', disabled=False)
    send_astrometry.js_on_click(CustomJS(args=dict(selected=seletor), code='''
    send_astrometry(cb_obj,selected);
    '''))

    # o Botão de salvar irá enviar um json para o servidor que irá ler e fazer os procedimentos posteriores
    text4 = Div(text='3. Salve a tabela de table clicando em salvar.')
    salvar = Button(label='Salvar tabela', button_type="success")
    salvar.js_on_click(CustomJS(args=dict(source=source), code='''
    salvar_onclick(source);
    '''))

    reset = Button(label='Reiniciar', button_type='success')
    reset.js_on_click(CustomJS(args=dict(source=source,tabela=tabela), code='''
    reset_onclick(source,tabela);
    '''))

    copiar = Button(label='Copiar estrelas e céu', button_type='success')
    copiar.js_on_click(CustomJS(args=dict(source=source, ref=seletor, radio=radio_group, active=graficos), code='''
    add_data(source,ref,radio,active,false);
    '''))
    
    auto = Button(label='Selecionar estrelas e céu automaticamente', button_type='primary')
    auto.js_on_click(CustomJS(args=dict(source=source,ref=seletor,movimento=movimento),code='''
    selecionar_automaticamente(source,ref,movimento);
    '''))

    catalogo_fotometrico = Select(title='Catálogo fotométrico', value='auto',
        options=[('auto','Automático (Gaia → 2MASS)'),('gaia','Comparar 2MASS e Gaia')])
    ganho_detector = TextInput(title='Ganho (e⁻/ADU, opcional)', value='',
                                placeholder='Se souber, ex.: 1,3')
    reduzir = Button(label='Resultados', button_type='primary')
    reduzir.js_on_click(CustomJS(args=dict(source=source,base=request.url_root, dirname=dirname,
                                           catalogo=catalogo_fotometrico,ganho=ganho_detector), code='''
    salvar_e_reduzir(source,base,dirname,catalogo.value,ganho.value);
    '''))
    print("URL: ", f"{request.url_root}reducao/{dirname}")
    div, script = components(row(column(contrast,spinner,radio_title,radio_group, reset,copiar,auto,salvar, width=300),\
        column(graficos, tabela, sizing_mode='scale_width'),\
        column(text1,text2,seletor,text3,send_astrometry,movimento,ganho_detector,text4,catalogo_fotometrico, reduzir, width=200)))

    return render_template('plot.html', the_div=div, the_script=script,filename=dirdata['name'],bokeh=ver,dirname=dirname)


@app.route('/copiar_marcacoes', methods=['POST'])
def copiar_marcacoes():
    """Replica estrelas e céu de uma imagem marcada para as demais FITS alinhadas.

    A referência fotométrica é independente da imagem usada na solução WCS.
    Para estrelas, as posições iniciais são refinadas por centroide local na
    imagem de destino; para céu, a região permanece exatamente na mesma posição.
    Os objetos-alvo já marcados são preservados, sem deslocamento automático.
    """
    try:
        req = request.get_json(silent=True) or {}
        dados = req.get('linhas')
        origem = req.get('origem')
        if not isinstance(dados, list) or not isinstance(origem, str):
            return jsonify(erro='Selecione uma imagem com estrelas e céu marcados.'), 400
        with open(os.path.join(session['pathname'], 'data.json'), encoding='utf-8') as handle:
            metadata = json.load(handle)
        validas = [f'{b}:{fname}' for b in BANDAS for fname in metadata.get(b, [])]
        if origem not in validas:
            return jsonify(erro='A imagem de referência não pertence à sessão atual.'), 400
        existentes = [d for d in dados if isinstance(d, dict) and d.get('banda') == origem
                      and d.get('tipo') in ('src', 'sky')]
        estrelas = [d for d in existentes if d['tipo'] == 'src']
        ceu = [d for d in existentes if d['tipo'] == 'sky']
        if not estrelas or not ceu:
            return jsonify(erro='Marque pelo menos uma estrela (src) e uma região de céu (sky) na imagem de referência.'), 400
        raio = float(req.get('raio', session.get('r', 8)))
        if not np.isfinite(raio) or not 1 <= raio <= 40:
            return jsonify(erro='Raio de abertura inválido.'), 400
        imagens = req.get('destinos')
        destinos = [b for b in validas if b != origem] if imagens is None else [b for b in imagens if b in validas and b != origem]
        if not destinos:
            return jsonify(erro='Não há outras imagens para receber as marcações.'), 400
        novos = []
        for banda in destinos:
            nome = banda.split(':', 1)[1]
            imagem = np.asarray(fits.getdata(os.path.join(session['pathname'], nome)), dtype=np.float64)
            if imagem.ndim != 2:
                return jsonify(erro=f'{nome}: FITS não contém imagem bidimensional.'), 400
            altura, largura = imagem.shape
            for idx, marcado in enumerate(existentes):
                try:
                    x = float(marcado['x']); y = float(marcado['y'])
                    if not (np.isfinite(x) and np.isfinite(y)):
                        raise ValueError('coordenadas não finitas')
                    if marcado['tipo'] == 'src':
                        xref, yref = x, y
                        x, y = centralizar(imagem, banda, x, y)
                        # Caso a busca local não seja confiável, preservar a posição inicial.
                        if not np.isfinite(x) or not np.isfinite(y) or np.hypot(x-xref,y-yref) > 5:
                            x, y = xref, yref
                    if not (raio <= x < largura-raio and raio <= y < altura-raio):
                        continue  # região não utilizável nesta banda; não bloquear as demais
                    valor = aperture_photometry(imagem, CircularAperture((x,y), raio))['aperture_sum'][0]
                    fluxo = float(valor)
                    if not np.isfinite(fluxo):
                        raise ValueError('fluxo não finito')
                except (ValueError, TypeError, KeyError, IndexError) as erro:
                    app.logger.warning('Região %s ignorada na imagem %s: %s',idx+1,nome,erro)
                    continue
                copia = dict(marcado)
                copia.update(x=float(x), y=float(y), fluxo_original=fluxo, flux=fluxo,
                             banda=banda, tipo=marcado['tipo'],
                             colors=('yellow' if marcado['tipo']=='src' else 'blue'))
                if not copia.get('sid') or str(copia['sid']) in ('na','None','nan'):
                    copia['sid'] = f'manual_{marcado["tipo"]}_{idx+1}'
                copia.pop('fluxo_original', None)
                novos.append(copia)
        return jsonify(linhas=novos, origem=origem, destinos=destinos,
                       estrelas=len(estrelas), ceu=len(ceu))
    except Exception:
        app.logger.exception('Falha em copiar_marcacoes')
        return jsonify(erro='Falha interna na cópia: consulte os logs do Render.'), 500


@app.route('/fluxes', methods=['POST'])
def recalc_fluxes():
    '''
    Nesta função o raio tem que vir pelo javascript pois ele é mudado num widget do bokeh
    '''

    req = request.get_json()

    data = pd.DataFrame(dict(
        x=req['x'],
        y=req['y'],
        flux=req['flux'],
        banda=req['banda']
    ))

    r = req['r']
    session.modified = True
    session['r'] = r

    # Salva o novo raio
    print(session['pathname']+'data.json')
    with open(session['pathname']+'data.json') as f:
        dirdata = json.load(f)
    dirdata['r'] = r
    with open(session['pathname']+'data.json','w') as f:
        json.dump(dirdata,f)

    for banda in data['banda'].unique():
        fname = banda.split(':',1)[1]
        img = fits.getdata(session['pathname']+fname)
        chosen = data['banda']==banda
        coords = data.loc[chosen, ['x','y']].to_numpy(float)
        if len(coords):
            aperture = CircularAperture(coords, r)
            fluxes = aperture_photometry(img,aperture)
            data.loc[chosen, 'flux'] = np.asarray(fluxes['aperture_sum'],dtype=float)


    res = make_response(data.to_json(),200)

    return res


def centralizar(img, banda, cx, cy):
    """Refina o optocentro dentro da abertura de raio configurado pelo usuário.

    Tenta o ajuste gaussiano circular; se inválido, usa o centro de luz anterior.
    O clique é a estimativa inicial; o cálculo utiliza somente os pixels
    internos ao círculo desse raio. Se não houver sinal confiável ou ocorrer
    deslocamento excessivo, preserva a posição indicada pelo observador.
    """
    from photutils.centroids import centroid_com
    cx, cy = float(cx), float(cy)
    r = float(session.get('r', 8))
    if not (np.isfinite(cx) and np.isfinite(cy) and np.isfinite(r) and r > 0):
        return cx, cy
    from centroides_gaussianos import ajustar_gaussiana
    from centroides_janela import experimental, medir
    if experimental():
        fwhm = session.get('centroide_fwhm', {}).get(banda, 3.)
        janela, _ = medir(img, cx, cy, r, fwhm)
        if janela is not None:
            return janela['x'], janela['y']
    ajuste = ajustar_gaussiana(img, cx, cy, r)
    if ajuste is not None:
        return ajuste['x'], ajuste['y']
    # Contingência: código anterior de centralização, sem mudanças.
    h, w = img.shape
    half = int(np.ceil(r))
    x1, x2 = max(0, int(np.floor(cx))-half), min(w, int(np.floor(cx))+half+2)
    y1, y2 = max(0, int(np.floor(cy))-half), min(h, int(np.floor(cy))+half+2)
    cut = np.asarray(img[y1:y2, x1:x2], dtype=float)
    if cut.size < 9:
        return cx, cy
    yy, xx = np.mgrid[y1:y2, x1:x2]
    inside = (xx-cx)**2 + (yy-cy)**2 <= r*r
    valid = inside & np.isfinite(cut)
    if valid.sum() < 3:
        return cx, cy
    # Remove o nível local de fundo antes de estimar o centro de luz.
    background = float(np.median(cut[valid]))
    signal = np.where(valid, np.maximum(np.nan_to_num(cut-background, nan=0.0), 0.0), 0.0)
    if signal.sum() <= 0:
        return cx, cy
    # Centro de massa, sem olhar fora da abertura selecionada.
    px, py = centroid_com(signal)
    nx, ny = x1+float(px), y1+float(py)
    if not (np.isfinite(nx) and np.isfinite(ny)):
        return cx, cy
    # Evita que uma fonte vizinha capture a abertura.
    if np.hypot(nx-cx, ny-cy) > r/2:
        return cx, cy
    return nx, ny


def query_2MASS(ra,dec):
    """Associa a fonte mais próxima; sem dados válidos retorna (None,None)."""
    import astropy.units as u
    center = SkyCoord(ra=float(ra)*u.deg, dec=float(dec)*u.deg)
    Q = consultar_2mass(center, 4*u.arcsec, limite=500)
    if Q is None or len(Q)==0:
        return None,None
    m = SkyCoord(ra=np.asarray(Q['ra'],float)*u.deg,dec=np.asarray(Q['dec'],float)*u.deg)
    idx,sep,_ = match_coordinates_sky(center,m)
    if sep > 2*u.arcsec:
        return None,None
    try:
        j,k = float(Q['j_m'][idx]),float(Q['k_m'][idx])
    except (TypeError,ValueError,IndexError):
        return None,None
    if not (np.isfinite(j) and np.isfinite(k) and -.1<j-k<1.):
        return None,None
    return j,k


@app.route('/add', methods=['POST'])
def add_radec():
    '''
    Ao adicionar uma marca no gráfico:

    1- Regula o centróide se for uma estrela ou objeto
    2- Calcula as coordenadas celestiais se houver correção astrométrica
    3- Calcula o fluxo
    '''
    
    req = request.get_json()
    fname = req['banda'].split(':')[1]
    img = fits.getdata(session['pathname']+fname)

    # Faz a fotometria de abertura
    if not req['tipo'] == 'sky':
        req['x'], req['y'] = centralizar(img,req['banda'],req['x'],req['y'])
    aperture = CircularAperture((req['x'],req['y']), session['r'])
    fluxes = aperture_photometry(img,aperture)
    req['flux'] = fluxes['aperture_sum'][0]

    # Pega as coordenadas celestes se houver correção
    w = WCS(fits.getheader(session['wcs'])) if session.get('wcs') else None
    if w is not None and w.has_celestial:
        ra, dec = w.all_pix2world([(req['x'],req['y'])],0)[0]
        req['ra'] = ra
        req['dec'] = dec
        if req['tipo'] == 'src':
            try:
                req['j'], req['k'] = query_2MASS(ra,dec)
            except Exception as exc:
                app.logger.warning('2MASS indisponível para a fonte: %s', exc)
                req['j'], req['k'] = None, None
        else:
            req['j'], req['k'] = 'na','na'

    return make_response(jsonify(req), 200)


def _valid_wcs(header, width, height):
    try:
        w = WCS(header)
        points = np.array([[0., 0.], [width-1., height-1.], [(width-1)/2, (height-1)/2]])
        return (w.has_celestial and np.isfinite(w.all_pix2world(points, 0)).all()
                and np.isfinite(w.pixel_scale_matrix).all()
                and abs(np.linalg.det(w.pixel_scale_matrix)) > 0)
    except Exception:
        return False


def solve_skysolver(filepath):
    import requests
    if os.path.getsize(filepath) > 20 * 1024 * 1024:
        return None
    with open(filepath, 'rb') as f:
        image = base64.b64encode(f.read()).decode('ascii')
    response = requests.post('https://skysolver.app/api/v1/solve/image',
                             json={'image': image, 'time_limit_ms': 12000},
                             timeout=(5, 25))
    response.raise_for_status()
    result = response.json()
    if not result.get('solved') or not result.get('fits_header'):
        return None
    h = fits.getheader(filepath)
    if (result.get('width'), result.get('height')) != (h['NAXIS1'], h['NAXIS2']):
        return None
    raw = result['fits_header']
    header = fits.Header.fromstring(raw, sep='\n' if '\n' in raw else '')
    if not _valid_wcs(header, h['NAXIS1'], h['NAXIS2']):
        return None
    app.logger.warning('SkySolver: %s', result.get('stats'))
    return header


def _submeter_seiza(filepath):
    """Envie uma cópia apenas para astrometria, sem aceitar WCS anterior."""
    import requests
    import tempfile
    from uuid import UUID

    with fits.open(filepath, memmap=False) as hdul, tempfile.TemporaryFile() as f:
        # Preserva os pixels. Não envia cartões WCS nem apontamentos presumidos.
        # O FITS original utilizado na fotometria não é alterado.
        hdr = fits.Header()
        for key in ('DATE-OBS', 'EXPTIME', 'FILTERS', 'TELESCOP', 'INSTRUME'):
            if key in hdul[0].header:
                hdr[key] = hdul[0].header[key]
        fits.PrimaryHDU(data=hdul[0].data, header=hdr).writeto(f)
        f.seek(0)
        response = requests.post(
            'https://seiza.fyi/api/v1/solves',
            files={'file': (os.path.basename(filepath), f, 'application/fits')},
            data={'options': '{}'},
            timeout=(20, 45),
        )
    response.raise_for_status()
    result = response.json()
    # A ID é mantida no servidor; o navegador nunca define a URL do serviço.
    job_id = str(UUID(result['id']))
    app.logger.warning('Seiza: submissão %s (%s)', job_id, result.get('status'))
    return job_id


def _consultar_seiza(job_id):
    import requests
    from uuid import UUID

    response = requests.get(
        'https://seiza.fyi/api/v1/solves/' + str(UUID(job_id)),
        timeout=(15, 20),
    )
    # Um identificador expirado não poderá ser retomado.
    if response.status_code in (404, 410):
        return {'status': 'failed', 'error': 'Submissão expirada ou indisponível.'}
    response.raise_for_status()
    return response.json()


def _header_seiza(result, width, height):
    """Converta o JSON real da API em WCS FITS (CRPIX de base 1)."""
    solution = result['solution']
    if (solution['image_width'], solution['image_height']) != (width, height):
        raise ValueError('Dimensões da solução Seiza incompatíveis com o FITS.')
    w = solution['wcs']
    h = fits.Header()
    h['WCSAXES'] = 2
    for i in range(2):
        h[f'CTYPE{i+1}'] = str(w['ctype'][i])
        h[f'CUNIT{i+1}'] = str(w['cunit'][i])
        h[f'CRVAL{i+1}'] = float(w['crval'][i])
        # A API nativa expressa CRPIX em pixels de base zero.
        h[f'CRPIX{i+1}'] = float(w['crpix'][i]) + 1.0
        for j in range(2):
            h[f'CD{i+1}_{j+1}'] = float(w['cd'][i][j])
    h['RADESYS'] = str(w.get('radesys', 'ICRS'))
    if w.get('equinox') is not None:
        h['EQUINOX'] = float(w['equinox'])
    if not _valid_wcs(h, width, height):
        raise ValueError('WCS inválido retornado pelo Seiza.')
    app.logger.warning('Seiza: %s estrelas; RMS=%s arcsec; tempo=%s ms',
                       solution.get('matched_stars'), solution.get('rms_arcsec'),
                       result.get('solve_time_ms'))
    return h


@app.route("/astrometry_net/<dirname>/<filename>", methods=["POST"])
def astrometrysolve(dirname,filename):
    import fcntl

    req = request.get_json() or {}
    if dirname != os.path.basename(session.get('pathname','').rstrip('/')):
        return jsonify(message='Sessão incompatível.'),403
    filepath = os.path.join(session['pathname'],secure_filename(filename))
    if not os.path.isfile(filepath):
        return jsonify(message='NO', detail='Imagem não encontrada.'),404
    original = fits.getheader(filepath)
    width, height = original['NAXIS1'], original['NAXIS2']
    session.pop('wcs', None)
    pending = filepath + '.seiza-job.json'

    def concluir(header, solver):
        # Mesmo armazenamento de WCS do aplicativo anterior.
        solution = WCS(header).to_header(relax=True)
        solution['SOLWID'] = width
        solution['SOLHEI'] = height
        solution_path = filepath + '.solved-wcs'
        fits.PrimaryHDU(header=solution).writeto(solution_path, overwrite=True)
        session['wcs'] = solution_path
        return jsonify(message='OK', solver=solver)

    # Protege a submissão única contra cliques/requisições simultâneos.
    # O lock e a ID ficam na pasta temporária desta redução.
    with open(pending + '.lock', 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if os.path.isfile(pending):
            try:
                with open(pending) as f:
                    job_id = json.load(f)['id']
            except (OSError, ValueError, KeyError) as exc:
                app.logger.warning('Seiza: estado pendente inválido: %s', exc)
                os.remove(pending)
                return jsonify(message='NO', detail='Consulta pendente inválida. Tente novamente.')
            try:
                result = _consultar_seiza(job_id)
            except Exception as exc:
                app.logger.warning('Seiza: consulta pendente: %s', exc)
                return jsonify(message='PENDING', solver='Seiza',
                               detail='Consulta temporariamente indisponível.')
            status = result.get('status')
            if status in ('queued', 'solving'):
                return jsonify(message='PENDING', solver='Seiza')
            if status == 'succeeded':
                try:
                    header = _header_seiza(result, width, height)
                    response = concluir(header, 'Seiza')
                    os.remove(pending)
                    return response
                except Exception as exc:
                    app.logger.warning('Seiza: solução rejeitada: %s', exc)
                    os.remove(pending)
                    return jsonify(message='NO', detail='Seiza retornou uma solução inválida.')
            os.remove(pending)
            app.logger.warning('Seiza: %s', result.get('error') or status)
            return jsonify(message='NO',
                           detail='SkySolver e Seiza não resolveram a imagem. '
                                  'Tente outra imagem de referência.')
        if req.get('poll'):
            # Uma consulta nunca deve criar uma segunda submissão.
            return jsonify(message='NO', detail='Consulta pendente não encontrada. Tente novamente.')

        # SkySolver continua sendo o primeiro e é mantido sem alterações.
        try:
            header = solve_skysolver(filepath)
        except Exception as exc:
            app.logger.warning('SkySolver: %s', exc)
            header = None
        if isinstance(header, fits.Header) and _valid_wcs(header, width, height):
            return concluir(header, 'SkySolver')

        # Contingência automática, sem chave e sem índices locais.
        try:
            job_id = _submeter_seiza(filepath)
            with open(pending + '.tmp', 'w') as f:
                json.dump({'id': job_id}, f)
            os.replace(pending + '.tmp', pending)
            return jsonify(message='PENDING', solver='Seiza')
        except Exception as exc:
            app.logger.warning('Seiza: falha na submissão: %s', exc)
            return jsonify(message='NO',
                           detail='SkySolver não resolveu e não foi possível enviar ao Seiza. '
                                  'Tente novamente.')


def _coluna_numerica_catalogo(coluna):
    """Converte colunas Astropy (incluindo máscaras/strings) em floats com NaN.

    Valores faltantes do 2MASS não devem entrar em funções numéricas ou WCS.
    """
    import numpy as _np
    out = _np.empty(len(coluna), dtype=float)
    out.fill(_np.nan)
    mascara = _np.ma.getmaskarray(coluna)
    for i, valor in enumerate(coluna):
        if mascara[i]:
            continue
        try:
            x = float(valor)
            if _np.isfinite(x):
                out[i] = x
        except (ValueError, TypeError, OverflowError):
            continue
    return out


@app.route('/selecionar_automaticamente',methods=['POST'])
def selecionar_automaticamente():
    """Detecta referências e refina seus centroides em cada FITS alinhado."""
    import astropy.units as u
    etapa = 'leitura da requisição'
    try:
        req=request.get_json(force=True)
        etapa = 'carregamento da sessão'
        pasta=session.get('pathname')
        if not pasta:
            return jsonify(erro='Sessão não inicializada.'),400
        with open(os.path.join(pasta,'data.json')) as fh:
            dd=json.load(fh)
        origem=req.get('referencia') or 'fitsV:'+dd['fitsV'][0]
        if ':' not in origem:
            return jsonify(erro='Escolha uma imagem de referência.'),400
        banda,nome=origem.split(':',1)
        if nome not in dd.get(banda,[]):
            return jsonify(erro='Imagem de referência inválida.'),400
        r=float(session.get('r',dd['r']))
        img,hdr=fits.getdata(os.path.join(pasta,nome),header=True)
        img=np.asarray(img,dtype=np.float64)
        if not session.get('wcs'):
            return jsonify(erro='Primeiro obtenha a solução WCS.'),400
        w=WCS(fits.getheader(session['wcs']))
        if not w.has_celestial:
            return jsonify(erro='Primeiro obtenha a solução WCS.'),400
        wcs_header=fits.getheader(session['wcs'])
        wx,wy=wcs_header.get('SOLWID'),wcs_header.get('SOLHEI')
        if wx is not None and wy is not None and (int(wx),int(wy)) != (img.shape[1],img.shape[0]):
            return jsonify(erro='A solução WCS refere-se a uma imagem de dimensões diferentes. Use uma referência astrométrica das imagens alinhadas.'),400
        objects=req.get('objetos',[])
        objs=[o for o in objects if o.get('tipo')=='obj']
        referencia_objs=[o for o in objs if o.get('banda')==origem]
        if len(referencia_objs)!=1:
            return jsonify(erro='Marque um único objeto na imagem de referência.'),400
        obj=(float(referencia_objs[0]['x']),float(referencia_objs[0]['y']))
        movel=req.get('movimento')=='movel'
        # No modo fixo, o centro clicado na referência serve apenas de ponto
        # inicial para a busca do centroide em CADA FITS.
        # No modo móvel, cada FITS deve ter seu próprio clique inicial.
        sementes={}
        if movel:
            for fil in BANDAS:
                for filename in dd[fil]:
                    bandkey=f'{fil}:{filename}'
                    marca=[o for o in objs if o.get('banda')==bandkey]
                    if len(marca)!=1:
                        return jsonify(erro=f'Objeto móvel: marque uma vez o objeto na imagem {bandkey}.'),400
                    sementes[bandkey]=(float(marca[0]['x']),float(marca[0]['y']))
        etapa = 'detecção de estrelas na referência'
        candidates, bg, noise = detectar_estrelas(img,r)
        if not candidates:
            return jsonify(erro='Nenhuma estrela detectada na imagem de referência.'),400
        # Sem coordenadas duplicadas: consultar 2MASS em lote, uma só vez.
        h,ww=img.shape
        center=w.pixel_to_world(ww/2,h/2)
        corners=w.pixel_to_world(np.array([0.,float(ww),0.,float(ww)]),np.array([0.,0.,float(h),float(h)]))
        separacoes = np.asarray(center.separation(corners).to_value(u.deg), dtype=float)
        if not np.isfinite(separacoes).all():
            return jsonify(erro='WCS inválido: cantos da imagem não possuem coordenadas finitas.'),400
        radius = (float(np.max(separacoes)) + 10/3600.) * u.deg
        etapa = 'consulta ao catálogo de posições'
        # A lista 2MASS original continua a propor estrelas e mascarar o céu
        # quando disponível. O catálogo CALIBRADOR é escolhido na redução.
        # Se 2MASS estiver indisponível, Gaia permite concluir a fotometria.
        limite_catalogo = 50000
        origem_catalogo = '2MASS'
        try:
            catalog = consultar_2mass(center, radius, limite=limite_catalogo)
            if catalog is None or len(catalog)==0:
                raise ValueError('Nenhuma fonte 2MASS encontrada no campo.')
            ra_cat = _coluna_numerica_catalogo(catalog['ra'])
            dec_cat = _coluna_numerica_catalogo(catalog['dec'])
            j_cat = _coluna_numerica_catalogo(catalog['j_m'])
            k_cat = _coluna_numerica_catalogo(catalog['k_m'])
            valido_cat = (np.isfinite(ra_cat) & np.isfinite(dec_cat)
                          & np.isfinite(j_cat) & np.isfinite(k_cat)
                          & ((j_cat-k_cat)>-.1) & ((j_cat-k_cat)<1.))
            if not np.any(valido_cat):
                raise ValueError('Nenhuma fonte 2MASS com J, K e cor válidos.')
            brilho_cat = j_cat
            catalogo_possivelmente_truncado = len(catalog) >= limite_catalogo
            fontes_mascara = np.isfinite(ra_cat) & np.isfinite(dec_cat)
        except ValueError as exc:
            app.logger.warning('2MASS indisponível para posições; tentando Gaia: %s', exc)
            from catalogo_gaia import _consultar_regiao
            origem_catalogo = 'Gaia'
            catalog = _consultar_regiao(float(center.ra.deg), float(center.dec.deg),
                                       float(radius.to_value(u.deg)))
            ra_cat = catalog.ra.to_numpy(float)
            dec_cat = catalog.dec.to_numpy(float)
            j_cat = np.full(len(catalog), np.nan)
            k_cat = np.full(len(catalog), np.nan)
            brilho_cat = catalog.v_jkc_mag.to_numpy(float)
            fontes_mascara = np.isfinite(ra_cat) & np.isfinite(dec_cat) & np.isfinite(brilho_cat)
            valido_cat = fontes_mascara.copy()
            for fil, letra in (('fitsB','b'), ('fitsV','v'), ('fitsR','r')):
                if dd.get(fil):
                    valido_cat &= (np.isfinite(catalog[f'{letra}_jkc_mag'].to_numpy(float))
                                   & (catalog[f'{letra}_jkc_flag'].to_numpy(float)==1))
            catalogo_possivelmente_truncado = False
            if not np.any(valido_cat):
                return jsonify(erro='Sem fontes Gaia GSPC válidas nas bandas solicitadas.'),400
        indices_cat=np.flatnonzero(valido_cat)
        # Associação por separação angular: vetores NumPy float64 explícitos.
        # Evita dtype object/colunas mascaradas em operações de coordenadas.
        ra_valid=np.deg2rad(np.asarray(ra_cat[indices_cat], dtype=np.float64))
        dec_valid=np.deg2rad(np.asarray(dec_cat[indices_cat], dtype=np.float64))
        cat_xyz=np.column_stack((np.cos(dec_valid)*np.cos(ra_valid),
                                 np.cos(dec_valid)*np.sin(ra_valid),
                                 np.sin(dec_valid))).astype(np.float64)
        limiar_rad=np.deg2rad(2.0/3600.0)
        cos_limiar=np.cos(limiar_rad)
        # É necessário usar a mesma seleção para TODOS os filtros e tempos.
        series=[]
        with open(os.path.join(pasta,'data.json')) as fh:
            names=json.load(fh)
        etapa = 'leitura das imagens e verificação do ganho eletrônico'
        for fil in BANDAS:
            for filename in names[fil]:
                bandkey=f'{fil}:{filename}'
                a, head=fits.getdata(os.path.join(pasta,filename),header=True)
                a=np.asarray(a,dtype=np.float64)
                if a.shape!=img.shape:
                    return jsonify(erro=f'{filename}: dimensões diferentes da referência.'),400
                # Sem ganho eletrônico confirmado, usa o ruído de céu.
                gain=ganho_eletronico(head)
                _,med,sig=sigma_clipped_stats(a,sigma=3)
                sat=head.get('SATURATE',head.get('SATLEVEL',head.get('MAXLIN')))
                try: sat=float(sat) if sat is not None else None
                except (ValueError,TypeError): sat=None
                series.append((bandkey,a,float(med),float(sig),gain,sat))
        from centroides_janela import experimental, seeing
        if experimental():
            refs = [(c['x'], c['y']) for c in candidates if np.hypot(c['x']-obj[0],c['y']-obj[1])>4*r]
            session['centroide_fwhm'] = {key: seeing(a, refs, r) for key,a,*_ in series}
        etapa = 'seleção das regiões de céu' 
        objetos_ceu = {chave: centralizar(a,chave,*(sementes[chave] if movel else obj))
                       for chave,a,_,_,_,_ in series}
        # Máscara de céu: todas as fontes 2MASS com coordenadas válidas,
        # independentemente das cores usadas na calibração.
        cat_ceu = fontes_mascara
        sx_ceu, sy_ceu = w.all_world2pix(ra_cat[cat_ceu], dec_cat[cat_ceu], 0)
        fontes_ceu = [{'x': float(x), 'y': float(y)}
                      for x, y in zip(sx_ceu, sy_ceu)
                      if np.isfinite(x) and np.isfinite(y)]
        sky_by_band = selecionar_ceu_multibanda(series,r,objetos_ceu,fontes_ceu)
        sky_per_band = {}
        for bandkey,a,med,sig,gain,sat in series:
            sky = sky_by_band[bandkey]
            if len(sky)<12:
                return jsonify(erro=f'{bandkey}: apenas {len(sky)} regiões de céu válidas; são necessárias pelo menos 12.'),400
            sky_per_band[bandkey]=float(np.median([medir_fluxo(a,x,y,r) for x,y in sky]))
        n_ceu = min(map(len,sky_by_band.values()))

        etapa = f'projeção das estrelas {origem_catalogo} e confirmação na imagem'
        # Usar 2MASS para propor posições e detectar localmente a estrela.
        # Evita perder fontes por associação angular rígida de 2 arcsec.
        # Cada fonte deve coincidir com uma detecção real (até 3.5 pixels).
        ra_jk=np.asarray(ra_cat[indices_cat],dtype=float)
        dec_jk=np.asarray(dec_cat[indices_cat],dtype=float)
        px,py=w.all_world2pix(ra_jk,dec_jk,0)
        px=np.asarray(px,dtype=float)
        py=np.asarray(py,dtype=float)
        height,width=img.shape
        margin=float(max(r+2,6))
        counters=dict(catalogo_recebidas=int(len(catalog)),
                      catalogo_possivelmente_truncado=bool(catalogo_possivelmente_truncado),
                      catalogo_com_jk=int(len(indices_cat)), fora_do_campo=0,
                      sem_deteccao=0, duplicadas=0, proximo_do_objeto=0,
                      fluxo_invalido=0, aceitas=0)
        selections=[]
        # Ordem por brilho do catálogo (J menor primeiro), sem limitar a quantidade.
        for ix_local in np.argsort(brilho_cat[indices_cat]):
            cat_idx=int(indices_cat[int(ix_local)])
            sx=float(px[int(ix_local)]);sy=float(py[int(ix_local)])
            if not(np.isfinite(sx) and np.isfinite(sy)) or not(margin<=sx<width-margin and margin<=sy<height-margin):
                counters['fora_do_campo']+=1;continue
            if np.hypot(sx-obj[0],sy-obj[1])<4*r:
                counters['proximo_do_objeto']+=1;continue
            nearby=[c for c in candidates if np.hypot(c['x']-sx,c['y']-sy)<=3.5]
            if not nearby:
                counters['sem_deteccao']+=1;continue
            # posição inicial do catálogo; centroide já determinado por DAOStarFinder
            candidate=min(nearby,key=lambda c:np.hypot(c['x']-sx,c['y']-sy))
            x=float(candidate['x']);y=float(candidate['y'])
            if any(np.hypot(x-c['x'],y-c['y'])<max(r,3.) for c in selections):
                counters['duplicadas']+=1;continue
            if np.hypot(x-obj[0],y-obj[1])<4*r:
                counters['proximo_do_objeto']+=1;continue
            measurements={}
            positions={}
            good=True
            for bandkey,a,med,sig,gain,sat in series:
                etapa=f'medição da estrela {origem_catalogo} {cat_idx}, imagem {bandkey}'
                try:
                    cx,cy=centralizar(a,bandkey,x,y)
                    flux=float(medir_fluxo(a,cx,cy,r))
                    net=flux-sky_per_band[bandkey]
                except (ValueError,TypeError,OverflowError):
                    good=False;break
                if not(np.isfinite(flux) and np.isfinite(net) and net>0):
                    good=False;break
                measurements[bandkey]=flux
                positions[bandkey]=(float(cx),float(cy))
            if not good:
                counters['fluxo_invalido']+=1;continue
            selections.append(dict(x=x,y=y,ra=float(ra_cat[cat_idx]),
                dec=float(dec_cat[cat_idx]),j=float(j_cat[cat_idx]) if origem_catalogo=='2MASS' else None,
                k=float(k_cat[cat_idx]) if origem_catalogo=='2MASS' else None,peak=float(candidate.get('peak',0.)),
                fluxes=measurements,positions=positions))
            counters['aceitas']+=1
        etapa='seleção final das referências'
        if not selections:
            return jsonify(erro=f'Nenhuma estrela {origem_catalogo} coincidiu com fontes detectadas e fluxos positivos. Verifique a solução WCS.',diagnostico=counters),400
        selected=(selecionar_equilibradas(selections) if origem_catalogo=='2MASS'
                  else sorted(selections, key=lambda c: -float(c.get('peak',0.))))
        if origem_catalogo == 'Gaia':
            counters['catalogo_com_fotometria_gaia'] = counters.pop('catalogo_com_jk')
        with open(os.path.join(pasta,'diagnostico_selecao.json'),'w',encoding='utf-8') as diagnostico_file:
            json.dump(counters,diagnostico_file,ensure_ascii=False,indent=2)
        # Os rejeitados não interrompem o processamento. Diagnóstico resumido
        # para uso no relatório, sem pop-ups intermediários.
        etapa = 'montagem das medições para a tabela'
        # Converter o retorno do WCS em escalares Python antes do JSON.
        # Astropy/NumPy podem devolver ndarrays mesmo para uma coordenada única.
        rows=[]
        for bandkey,a,med,sig,gain,sat in series:
            filename=bandkey.split(':',1)[1]
            filtro=bandkey.split(':',1)[0]
            indice=dd[filtro].index(filename)
            inicio = sementes[bandkey] if movel else obj
            ox,oy=centralizar(a,bandkey,*inicio)
            ora,odec=w.all_pix2world(float(ox),float(oy),0)
            ora=float(np.asarray(ora,dtype=float).item())
            odec=float(np.asarray(odec,dtype=float).item())
            if not (np.isfinite(ora) and np.isfinite(odec)):
                raise ValueError(f'WCS não forneceu coordenadas válidas para {filename}.')
            rows.append(dict(banda=bandkey,tipo='obj',x=float(ox),y=float(oy),ra=ora,dec=odec,flux=float(medir_fluxo(a,ox,oy,r)),j=None,k=None,colors='red',sid='obj'))
            for i,c in enumerate(selected):
                cx,cy=c['positions'][bandkey]
                rows.append(dict(banda=bandkey,tipo='src',x=cx,y=cy,ra=float(c['ra']),dec=float(c['dec']),j=c['j'],k=c['k'],flux=float(c['fluxes'][bandkey]),colors='yellow',sid=f'src{i+1}'))
            for i,(x,y) in enumerate(sky_by_band[bandkey]):
                rows.append(dict(banda=bandkey,tipo='sky',x=float(x),y=float(y),ra=None,dec=None,j=None,k=None,flux=float(medir_fluxo(a,x,y,r)),colors='blue',sid=f'sky{i+1}'))
        avisos=[]
        if catalogo_possivelmente_truncado:
            avisos.append('Consulta 2MASS atingiu 50.000 fontes; a cobertura do campo pode estar incompleta.')
        # Verificar cobertura espacial, sem descartar estrelas validas e sem bloquear a reducao.
        quadrantes={(int(c['x'] >= width/2), int(c['y'] >= height/2)) for c in selected}
        if len(selected)>=4 and len(quadrantes)<3:
            avisos.append(f'Estrelas de comparacao concentradas em {len(quadrantes)} quadrante(s); inspecione o ajuste.')
        if n_ceu<12: avisos.append(f'Apenas {n_ceu} regiões de céu; a dispersão do fundo pode ser pouco representativa.')
        if len(selected)<8: avisos.append(f'Apenas {len(selected)} estrelas válidas; confira a estabilidade dos coeficientes.')
        if origem_catalogo=='2MASS' and len(selected) and np.ptp([c['j']-c['k'] for c in selected])<0.2: avisos.append('Intervalo J-K estreito; ajuste de cor pode ser instável.')
        return jsonify(linhas=rows,estrelas=len(selected),ceu=n_ceu,imagens=len(series),avisos=avisos,
                       snr_metodo=('estimativa por ruído de céu (otimista; sem Poisson da fonte)'
                                    if any(item[4] is None for item in series)
                                    else 'céu + Poisson da fonte (ganho conhecido)'),
                       diagnostico_selecao=counters,
                       aviso_snr=('SNR sem ganho é aproximação otimista; não equivale a incerteza fotométrica completa.'
                                  if any(item[4] is None for item in series) else ''))
    except (ValueError,KeyError,TypeError,IndexError,OSError) as exc:
        app.logger.exception('Falha na seleção automática durante: %s', etapa)
        return jsonify(erro=f'{etapa}: {str(exc)}'),400
    except Exception as exc:
        app.logger.exception('Falha na seleção automática durante: %s', etapa)
        return jsonify(erro=f'{etapa}: {type(exc).__name__}: {str(exc)}'),502


@app.route("/resultado", methods=["POST"])
def create_entry():
    '''
    Rota para receber tabela de table a partir de um envio do navegador
    '''

    req = request.get_json()
    out = pd.DataFrame(req)
    print(out)
    if not out.empty:
        out.to_excel(session['pathname']+'data.xlsx',index=False)
        res = make_response(jsonify({"message": "Arquivo salvo"}), 200)

        return res
    
    return make_response(jsonify({'message': 'Tabela vazia'}), 200)


@app.route("/reiniciar", methods=["POST"])
def reset_data():
    '''
    Essa rota salva uma tabela vazia mesmo que uma já exista
    para que a análise seja reiniciada
    '''

    out = pd.DataFrame(dict(
        ra=[],
        dec=[],
        x=[],
        y=[],
        flux = [],
        j = [],
        k = [],
        tipo=[], # se é obj, src ou sky
        banda=[], # o filtro da imagem e arquivo
        sid=[], # id da estrela copiada
        colors=[], # para colorir de acordo o tipo de objeto
    ))

    out.to_excel(session['pathname']+'data.xlsx',index=False)
    
    return make_response(jsonify({"message": "Tabela reiniciada"}), 200)


@app.route("/busca",methods=['POST'])
def search_2MASS():
    '''
    Faz busca no catálogo 2MASS a partir das coordenadas celestes
    '''
    
    if not session.get('wcs'):
        return jsonify(erro='Primeiro obtenha a solução WCS.'),400
    w = WCS(fits.getheader(session['wcs']))
    r = session['r']
    o = SkyCoord(w.all_pix2world([(0,0)],0), unit='deg')
    opr = SkyCoord(w.all_pix2world([(r,r)],1), unit='deg')
    rw = o.separation(opr)[0]
    print('Separação',rw)

    req = request.get_json()

    data = pd.DataFrame(req)

    src = SkyCoord(ra=data['ra'], dec=data['dec'], unit='deg', frame='icrs')
    crval = SkyCoord(ra=np.mean(data['ra']), dec=np.mean(data['dec']), unit='deg', frame='icrs')
    r = 1.1*crval.separation(src).max()

    Q = consultar_2mass(crval, r, limite=500)[['ra','dec','j_m','k_m']].to_pandas()
    print(Q)
    m = SkyCoord(ra=Q['ra'],dec=Q['dec'], unit=('deg','deg'), frame='icrs')
    idx, d2, _ = match_coordinates_sky(src,m)

    Q.loc[idx[d2>=rw]] = None # retira estrela que não conseguiu chegar perto

    data[['j','k']] = Q[['j_m','k_m']].loc[idx].values
    print(data)
    res = make_response(data.to_json(), 200)

    return res


@app.route('/download/<pathname>/<filename>')
def uploaded_file(pathname,filename):
    return send_from_directory(app.config['UPLOAD_FOLDER']+'/'+pathname,
                               filename)


from reducao_cientifica import processar


def _fotometria_completa(pasta,datadir,table,quadros,resultados,opcoes,painel,dirname,consulta_variaveis=None):
    from io import BytesIO
    from flask import send_file
    from pathlib import Path
    from tempfile import NamedTemporaryFile
    from investigar_campo import investigar
    from fotometria_variaveis import COLUMNS,AAVSO_COLUMNS,formato_aavso,_noise,_num
    from astrometria_mpc import instante_central
    from metadados_fits import sugerir
    nome='comparacao_2mass_gaia.xlsx' if opcoes.get('catalogo')=='gaia' else 'reducao_reformulada.xlsx'
    gain=str(opcoes.get('ganho','') or '').strip().replace(',','.')
    ganho=float(gain) if gain else None
    if ganho is not None and (not np.isfinite(ganho) or ganho<=0):
        raise ValueError('Ganho eletrônico deve ser positivo.')
    code=opcoes.get('obs_code','').strip().upper()
    import re
    if code and not re.fullmatch(r'[A-Z0-9]{1,12}',code):
        raise ValueError('Código de observador AAVSO inválido.')
    modo=opcoes.get('mode','')
    if modo not in ('','rgb','bvr'):
        raise ValueError('Sistema de filtros inválido.')
    convencao=opcoes.get('convencao','')
    headers={f:fits.getheader(pasta/f) for b in BANDAS for f in datadir.get(b,[])}
    codigo=opcoes.get('codigo') or sugerir(list(headers.values()))['codigo']
    principal=[]
    for label,res in resultados.items():
        for _,row in res['Resumo'].iterrows():
            b=row.grandeza; i=int(row.exposicao)
            if b not in ('B','V','R'): continue
            f=datadir['fits'+b][i-1]
            h=headers[f]
            try:
                utc,_=instante_central(h,convencao)
                jd=Time(utc).jd
            except (ValueError,TypeError,OverflowError):
                utc=jd=None
            med=res['Medicoes'].loc[res['Medicoes'].exposicao.eq(i)&res['Medicoes'].filtro.eq('fits'+b)&res['Medicoes'].tipo.eq('obj')].iloc[0]
            g=ganho if ganho is not None else ganho_eletronico(h)
            snr=None
            try:
                snr,_=_noise(float(med.flux_liquido),float(med.ceu_dp_amostral),int(med.n_ceu),g)
            except (ValueError,TypeError): pass
            cat=res['Catalogo'].loc[res['Catalogo'].exposicao.eq(i),'catalogo'].iloc[0] if 'Catalogo' in res else label
            principal.append(dict(estrela=str(h.get('OBJECT','Objeto principal')),classe='Objeto principal',
                catalogo='Objeto selecionado',calibracao=cat,grupo=i,imagem=f,filtro=b,
                filtro_FITS=str(h.get('FILTER','')),JD_UTC=jd,UTC=utc.isoformat() if utc else '',
                x=med.x,y=med.y,fluxo_liquido_ADU=med.flux_liquido,m_inst=med.m_inst,
                SNR=snr,ganho_e_ADU=g,magnitude=row.mediana,dp_calibracao=row.dp_amostral,
                n_referencias=len(res['Referencias'].loc[res['Referencias'].exposicao.eq(i)]),
                status='Redução original',alertas='DP original das estimativas; '+('SNR parcial (ganho desconhecido).' if g is None else '')))
    principal=pd.DataFrame(principal,columns=COLUMNS)
    try:
        wcs_path=Path(session.get('wcs','')).resolve()
        if wcs_path.parent!=pasta or not wcs_path.name.endswith('.solved-wcs') or not wcs_path.is_file():
            raise ValueError('Solução de placa não disponível; investigação do campo não efetuada.')
        livro,medidas,linhas,avisos,variaveis,mov,consultas=investigar(
            pasta,datadir,wcs_path,float(session.get('r',datadir.get('r',8))),codigo,convencao,
            consulta_catalogo=consulta_variaveis,
            fotometria=dict(tabela=table,resultados=resultados,quadros_objeto=quadros,
                principal=principal,obs_code=code,mode=modo,ganho=ganho,somente_variaveis=not painel,
                moveis_conhecidos=not painel,
                centroide_fwhm=session.get('centroide_fwhm',{})))
    except Exception as exc:
        # Uma falha na investigação jamais impede a entrega da redução original.
        app.logger.exception('Investigação complementar indisponível')
        medidas=pd.DataFrame(columns=COLUMNS);linhas=[];variaveis=[];mov=[]
        avisos=[str(exc)];consultas=[dict(servico='Campo',status='Falha',detalhe=str(exc))]
        livro=BytesIO()
        with pd.ExcelWriter(livro,engine='openpyxl') as wr:
            for sheet,frame in {**quadros,'Fotometria':principal,'Consultas':pd.DataFrame(consultas),
                                'Alertas fotometria':pd.DataFrame({'alerta':avisos}),
                                'AAVSO':pd.DataFrame(columns=AAVSO_COLUMNS)}.items():
                frame.to_excel(wr,sheet_name=sheet,index=False)
        livro.seek(0)
    if not painel:
        # Empacota as saídas dos redutores já existentes. Não altera FITS/WCS,
        # seleção, coeficientes, centroides ou rotina de validação MPC.
        from resultados_integrados import montar
        meta=sugerir(list(headers.values()))
        for k in ('codigo','designacao','tipo_id','observador','medidor','design','abertura','detector','convencao'):
            if opcoes.get(k): meta[k]=opcoes[k]
        # Conflitos de instrumento ou metadados ausentes não são inventados.
        solucoes_validadas={}
        try:
            dados_astro=astrometria_mpc(dirname,opcoes=meta,como_buffer=True,
                                       solucoes_validadas=solucoes_validadas)
        except Exception as exc:
            app.logger.exception('Astrometria indisponível no relatório integrado')
            dados_astro=(str(exc),400)
        final=montar(datadir,resultados,principal,medidas,avisos,consultas,meta,dados_astro,
                     moveis=mov,solucoes_validadas=solucoes_validadas)
        return send_file(final,as_attachment=True,download_name='resultados.xlsx',
            mimetype='application/vnd.openxmlformats-officedocument.spreadsheetml.sheet')
    def gravar(nome,conteudo):
        with NamedTemporaryFile(dir=pasta,delete=False) as f:
            tmp=f.name
            f.write(conteudo)
        os.replace(tmp,pasta/nome)
    gravar(nome,livro.getvalue())
    arquivo=formato_aavso(linhas,code) if modo=='bvr' else None
    if arquivo is not None: gravar('aavso.txt',arquivo)
    elif (pasta/'aavso.txt').exists(): (pasta/'aavso.txt').unlink()
    todas=pd.concat([principal,medidas],ignore_index=True)
    return render_template('investigar_campo.html',dirname=dirname,resultado=True,nome_relatorio=nome,
        medidas=todas.astype(object).where(pd.notna(todas),None).to_dict('records'),
        alertas=avisos,exportaveis=len(linhas),tem_aavso=arquivo is not None,
        obs_code=code,variaveis=variaveis,mov=mov,consultas=consultas)


@app.route('/reducao/<dirname>')
def reducao(dirname, opcoes=None, painel=False):
    """Gera livro Excel com medições, diagnósticos e estatísticas."""
    from pathlib import Path
    from flask import send_file
    # A sessão é a fonte dos caminhos: não aceitar outra pasta indicada na URL.
    pasta = Path(session.get('pathname', '')).resolve()
    raiz = Path(app.config['UPLOAD_FOLDER']).resolve()
    if not session.get('pathname') or pasta.parent != raiz or pasta.name != dirname:
        return 'Sessão inválida; reabra a análise.', 403
    try:
        with open(pasta / 'data.json', encoding='utf-8') as fh:
            datadir = json.load(fh)
        table = pd.read_excel(pasta / 'data.xlsx')
        opcoes = request.args if opcoes is None else opcoes
        pedido_gaia = opcoes.get('catalogo') == 'gaia'
        # Os coeficientes só são ajustados após identificar as variáveis.
        from investigar_campo import preparar_variaveis
        consulta_variaveis = None
        wcs_path = Path(session.get('wcs','')).resolve()
        if wcs_path.parent == pasta and wcs_path.name.endswith('.solved-wcs') and wcs_path.is_file():
            table, consulta_variaveis = preparar_variaveis(
                pasta,datadir,wcs_path,table,opcoes.get('convencao',''))
            app.logger.info('Variáveis Gaia/VSX: %s marcações de comparação excluídas da calibração.',
                            int(table.variavel_catalogada.sum()))
        if pedido_gaia:
            from comparacao_gaia import comparar, quadros_comparacao
            comparacao = comparar(table, datadir)
            resultado = comparacao[0]['2MASS']
        else:
            from calibracao_automatica import calibrar
            resultado = calibrar(table, datadir)
        diagnostico = pasta / 'diagnostico_selecao.json'
        if diagnostico.is_file():
            with open(diagnostico,encoding='utf-8') as diagnostico_file:
                info = json.load(diagnostico_file)
            resultado['Selecao'] = pd.DataFrame([{'criterio':key,'quantidade':value} for key,value in info.items()])
        # Diagnóstico opcional e separado. Não altera as equações, as máscaras,
        # os coeficientes nem o Excel simplificado entregue por padrão.
        if request.args.get('diagnostico') == '1' and not pedido_gaia:
            from io import BytesIO
            from zipfile import ZipFile, ZIP_DEFLATED
            saidas = BytesIO()
            referencias = resultado['Referencias'].copy()
            # Índice preservado da ordem de registro das estimativas por estrela.
            referencias['indice_estrela'] = referencias.groupby('exposicao').cumcount() + 1
            estimativas = resultado['Estimativas'].pivot_table(
                index=['exposicao','indice_estrela'],
                columns='grandeza', values='estimativa_mag', aggfunc='first'
            ).reset_index()
            referencias = referencias.merge(
                estimativas, how='left', on=['exposicao','indice_estrela'],
                suffixes=('', '_objeto')
            )
            with ZipFile(saidas, 'w', ZIP_DEFLATED) as arquivo_zip:
                for nome, quadro in (
                    ('01_referencias_e_estimativas.csv', referencias),
                    ('02_coeficientes.csv', resultado['Coeficientes']),
                    ('03_residuos.csv', resultado['Residuos']),
                    ('04_resumo.csv', resultado['Resumo']),
                    ('05_medicoes.csv', resultado['Medicoes']),
                    ('06_alertas.csv', resultado['Alertas']),
                    ('07_catalogo.csv', resultado['Catalogo']),
                ):
                    arquivo_zip.writestr(nome, quadro.to_csv(index=False).encode('utf-8-sig'))
            saidas.seek(0)
            return send_file(saidas, mimetype='application/zip', as_attachment=True,
                             download_name='diagnostico_fotometria.zip')
        # Arquivo de entrega: somente JD, V, B-V, V-R e dispersões.
        # As tabelas diagnósticas continuam calculadas internamente.
        from astropy.time import Time
        por_exposicao = {}
        for numero, arquivo_v in enumerate(datadir['fitsV'], start=1):
            cabecalho = fits.getheader(pasta / arquivo_v)
            jd = None
            for campo, incremento in (('JD',0), ('JD-OBS',0), ('MJD-OBS',2400000.5), ('MJD',2400000.5)):
                try:
                    valor = float(cabecalho[campo]) + incremento
                    if np.isfinite(valor):
                        jd = valor
                        break
                except (KeyError, ValueError, TypeError):
                    pass
            if jd is None and cabecalho.get('DATE-OBS'):
                try:
                    jd = float(Time(str(cabecalho['DATE-OBS']), format='isot', scale='utc').jd)
                except (ValueError, TypeError):
                    try:
                        jd = float(Time(str(cabecalho['DATE-OBS'])).jd)
                    except (ValueError, TypeError):
                        pass
            por_exposicao[numero] = jd
        if pedido_gaia:
            quadros=quadros_comparacao(*comparacao,datadir,por_exposicao)
            return _fotometria_completa(pasta,datadir,table,quadros,comparacao[0],opcoes,painel,dirname,consulta_variaveis)
        res = resultado['Resumo']
        catalogos = resultado['Catalogo'].set_index('exposicao')
        registros = []
        criticas = resultado['Alertas']
        for numero in sorted(por_exposicao):
            exposicao = res[res['exposicao']==numero].set_index('grandeza')
            linha = {'JD (UTC)':por_exposicao[numero]}
            for indice in ('V','B-V','V-R'):
                linha[indice] = float(exposicao.loc[indice,'mediana']) if indice in exposicao.index else None
                linha['DP('+indice+')'] = float(exposicao.loc[indice,'dp_amostral']) if indice in exposicao.index else None
            for indice in ('V','B-V','V-R'):
                linha['Media('+indice+')'] = float(exposicao.loc[indice,'media']) if indice in exposicao.index else None
                linha['MADn('+indice+')'] = float(exposicao.loc[indice,'mad_normalizado']) if indice in exposicao.index else None
            linha['Catálogo'] = catalogos.loc[numero, 'catalogo']
            relevantes = criticas[(criticas.exposicao==numero) & (criticas.nivel=='Atenção')]
            linha['Alerta'] = '; '.join(relevantes.mensagem.astype(str)) if len(relevantes) else ''
            if linha['JD (UTC)'] is None:
                linha['Alerta'] = (linha['Alerta']+'; ' if linha['Alerta'] else '')+'JD ausente no cabeçalho FITS.'
            registros.append(linha)
        return _fotometria_completa(pasta,datadir,table,{'Resultados':pd.DataFrame(registros)},
            {'Automático':resultado},opcoes,painel,dirname,consulta_variaveis)
    except (ValueError, KeyError, FileNotFoundError, IndexError) as exc:
        return f'Não foi possível reduzir os dados: {str(exc)}', 400


@app.route('/astrometria_mpc/<dirname>', methods=['GET','POST'])
def astrometria_mpc(dirname,opcoes=None,como_buffer=False,solucoes_validadas=None):
    """Saída independente. Não modifica FITS, WCS ou a redução fotométrica."""
    from pathlib import Path
    from flask import send_file
    pasta = Path(session.get('pathname','')).resolve()
    raiz = Path(app.config['UPLOAD_FOLDER']).resolve()
    if not session.get('pathname') or pasta.parent != raiz or pasta.name != dirname:
        return 'Sessão inválida; reabra a análise.',403
    if not session.get('wcs'):
        return 'Obtenha primeiro a solução de placa pelo botão existente.',400
    wcs_path = Path(session['wcs']).resolve()
    if wcs_path.parent != pasta or not wcs_path.name.endswith('.solved-wcs') or not wcs_path.is_file():
        return 'Solução WCS da sessão não encontrada; resolva a placa novamente.',400
    try:
        with open(pasta/'data.json', encoding='utf-8') as fh:
            datadir=json.load(fh)
        tabela=pd.read_excel(pasta/'data.xlsx')
        if not {'tipo','banda','x','y'}.issubset(tabela.columns):
            return 'Tabela de marcações inválida; selecione novamente o objeto e as estrelas.',400
        if tabela.empty or not (tabela.tipo=='obj').any():
            return 'Marque o objeto e as estrelas de campo antes de exportar.',400
        if not (tabela.tipo=='src').any():
            return 'Selecione as estrelas de comparação antes de exportar.',400
        headers=[]
        for fil in ('fitsB','fitsV','fitsR'):
            for name in datadir.get(fil,[]):
                if name!=os.path.basename(name):
                    raise ValueError('Nome de FITS inválido.')
                headers.append(fits.getheader(pasta/name))
        if not headers:
            raise ValueError('Nenhum FITS encontrado.')
        h=headers[0]
        if request.method=='POST' or como_buffer:
            from astrometria_mpc import exportar
            # A WCS da sessão não é modificada. Reutiliza uma solução
            # independente já disponível ou chama apenas o resolvedor rápido
            # se a validação demonstrar necessidade. Sem polling Seiza na
            # requisição de exportação, que tem tempo limitado no Render.
            import time
            inicio_exportacao=time.monotonic()
            def resolver_independente(filepath):
                original=fits.getheader(filepath)
                width,height=original['NAXIS1'],original['NAXIS2']
                cache=filepath.with_name(filepath.name+'.astrometria-independente-wcs')
                previa=filepath.with_name(filepath.name+'.solved-wcs')
                for path in (cache,previa):
                    if path!=wcs_path and path.is_file():
                        try:
                            hdr=fits.getheader(path)
                            if (hdr.get('SOLWID'),hdr.get('SOLHEI'))==(width,height) and _valid_wcs(hdr,width,height):
                                return WCS(hdr).celestial
                        except (OSError,ValueError,KeyError):
                            pass
                if time.monotonic()-inicio_exportacao>100:
                    raise ValueError('Tempo reservado para solução independente esgotado.')
                hdr=solve_skysolver(filepath)
                if hdr is None or not _valid_wcs(hdr,width,height):
                    return None
                solution=WCS(hdr).to_header(relax=True)
                solution['SOLWID']=width
                solution['SOLHEI']=height
                # O cache opcional é isolado do arquivo .solved-wcs principal.
                try:
                    import tempfile
                    with tempfile.NamedTemporaryFile(dir=pasta,delete=False) as f:
                        temp=f.name
                        fits.PrimaryHDU(header=solution).writeto(f)
                    os.replace(temp,cache)
                except (OSError,ValueError) as exc:
                    app.logger.warning('Cache astrométrico não gravado: %s',exc)
                    if 'temp' in locals() and os.path.exists(temp):
                        try: os.remove(temp)
                        except OSError: pass
                return WCS(solution).celestial
            z=exportar(pasta,datadir,tabela,wcs_path,float(session.get('r',datadir.get('r',8))),
                       request.form if opcoes is None else opcoes,fwhm_map=session.get('centroide_fwhm', {}),
                       resolver_independente=resolver_independente,solucoes_validadas=solucoes_validadas)
            if como_buffer: return z
            return send_file(z,as_attachment=True,download_name='astrometria_mpc.zip',mimetype='application/zip')
        from metadados_fits import sugerir
        meta = sugerir(headers)
        return render_template('astrometria_mpc.html', dirname=dirname, **meta)
    except (ValueError,KeyError,FileNotFoundError,TypeError,OSError) as exc:
        return f'Não foi possível exportar a astrometria: {exc}',400,{'Content-Type':'text/plain; charset=utf-8'}


@app.route('/investigar_campo/<dirname>', methods=['GET','POST'])
def investigar_campo(dirname):
    """Inventário independente de fontes conhecidas, sem alterar a sessão de redução."""
    from pathlib import Path
    from flask import send_file
    pasta = Path(session.get('pathname','')).resolve()
    raiz = Path(app.config['UPLOAD_FOLDER']).resolve()
    if not session.get('pathname') or pasta.parent != raiz or pasta.name != dirname:
        return 'Sessão inválida; reabra a análise.',403
    if not session.get('wcs'):
        return 'Obtenha primeiro a solução de placa pelo botão existente.',400
    wcs_path = Path(session['wcs']).resolve()
    if wcs_path.parent != pasta or not wcs_path.name.endswith('.solved-wcs') or not wcs_path.is_file():
        return 'Solução WCS da sessão não encontrada; resolva a placa novamente.',400
    try:
        with open(pasta/'data.json', encoding='utf-8') as fh:
            datadir=json.load(fh)
        if request.method=='GET' and request.args.get('baixar'):
            nome=request.args['baixar']
            if nome not in ('reducao_reformulada.xlsx','comparacao_2mass_gaia.xlsx','aavso.txt'):
                return 'Arquivo inválido.',400
            if not (pasta/nome).is_file():
                return 'Relatório ainda não gerado nesta sessão.',404
            return send_file(pasta/nome,as_attachment=True,download_name=nome)
        if request.method=='POST':
            return reducao(dirname,opcoes=request.form,painel=True)
        from metadados_fits import sugerir
        headers=[]
        for b in BANDAS:
            for f in datadir.get(b,[]):
                if f!=os.path.basename(f):
                    raise ValueError('Nome de FITS inválido.')
                headers.append(fits.getheader(pasta/f))
        if not headers:
            raise ValueError('Nenhum FITS encontrado.')
        return render_template('investigar_campo.html',dirname=dirname,**sugerir(headers))
    except (ValueError, TypeError, KeyError, OSError, OverflowError) as exc:
        return f'Não foi possível investigar o campo: {exc}',400,{'Content-Type':'text/plain; charset=utf-8'}


def main():
    port = int(os.environ.get("PORT",5000))
    # app.run(host="0.0.0.0", port=port)
    app.run(debug=True)


if __name__ == "__main__":
    main()
