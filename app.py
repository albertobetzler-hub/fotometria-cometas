from bokeh.plotting import figure
from bokeh.embed import components
from bokeh.events import ButtonClick
from bokeh.models import ColumnDataSource, DataTable, TableColumn, PointDrawTool, Spinner, WheelZoomTool,\
    RadioGroup, CustomJS, Paragraph, Button, Slider, TextInput, Toggle, Div, Tabs, TabPanel, CDSView,\
    GroupFilter, Select, OpenURL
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
from astroquery.astrometry_net import AstrometryNet
from astroquery.exceptions import TimeoutError
from bs4 import BeautifulSoup
from catalogo_gaia import consultar_2mass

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

    # Não confiar no WCS do FITS enviado. Só uma solução obtida pelo
    # botão nesta análise pode fornecer coordenadas celestes.
    if session.get('wcs') != _arquivo_solucao_wcs():
        session.pop('wcs', None)
    try:
        fits.getdata(session['pathname']+dirdata['wcsref'], header=True)
    except (FileNotFoundError, OSError):
        return f"Arquivo {dirdata['wcsref']} não corresponde a um nome válido, volte e corrija."

    # Faz logo algumas estatísticas da imagem
    for fil in BANDAS:
        for fname in dirdata[fil]:
            img, header = fits.getdata(session['pathname']+fname, header=True)
            session['stats'][f'{fil}:{fname}'] = tuple(float(z) for z in sigma_clipped_stats(img,sigma=3.0))

            # a data de observação de cada imagem    
            session['date'][f'{fil}:{fname}'] = float(Time(header['DATE-OBS']).jd) if 'DATE-OBS' in header else None

                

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
    text1 = Div(text='<b>Instruções:</b><p>1. Chave do Astrometry.net (opcional, para contingência)')
    apikey_input = TextInput(title='Apikey do Astrometry.net', placeholder='digite a chave aqui')

    text2 = Div(text='''<p>2. Selecione qual imagem será usada como referência para a\
                solução astrométrica e para o cálculo das coordenadas celestes</p>''')
    seletor = Select(title='Escolha a imagem de referência', value='fitsV:'+dirdata['fitsV'][0], options=[*session['stats'].keys()])

    text3 = Div(text='3. Clique abaixo pra requisitar a correção WCS')
    send_astrometry = Toggle(label='Solução de placa', disabled=False)
    send_astrometry.js_on_click(CustomJS(args=dict(key=apikey_input, source=source, selected=seletor), code='''
    send_astrometry(cb_obj,key,source,selected);
    '''))

    ganho_input = TextInput(title='Ganho e-/ADU (opcional, se não constar nos FITS)', placeholder='Ex.: 1.5')

    # o Botão de salvar irá enviar um json para o servidor que irá ler e fazer os procedimentos posteriores
    text4 = Div(text='4. Salve a tabela de table clicando em salvar.')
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
    auto.js_on_click(CustomJS(args=dict(source=source,ref=seletor,ganho=ganho_input,movimento=movimento),code='''
    selecionar_automaticamente(source,ref,ganho,movimento);
    '''))

    catalogo_fotometrico = Select(title='Catálogo fotométrico', value='2mass',
        options=[('2mass','2MASS (atual)'),('gaia','Comparar 2MASS e Gaia')])
    reduzir = Button(label='Reduzir', button_type='primary')
    reduzir.js_on_click(CustomJS(args=dict(source=source,base=request.url_root, dirname=dirname,
                                           catalogo=catalogo_fotometrico), code='''
    salvar_e_reduzir(source,base,dirname,catalogo.value);
    '''))
    print("URL: ", f"{request.url_root}reducao/{dirname}")
    div, script = components(row(column(contrast,spinner,radio_title,radio_group, reset,copiar,auto,salvar, width=300),\
        column(graficos, tabela, sizing_mode='scale_width'),\
        column(text1,apikey_input,text2,seletor,text3,send_astrometry,ganho_input,movimento,text4,catalogo_fotometrico, reduzir, width=200)))

    return render_template('plot.html', the_div=div, the_script=script,filename=dirdata['name'],bokeh=ver)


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

    O clique é a estimativa inicial; o cálculo utiliza somente os pixels
    internos ao círculo desse raio. Se não houver sinal confiável ou ocorrer
    deslocamento excessivo, preserva a posição indicada pelo observador.
    """
    from photutils.centroids import centroid_com
    cx, cy = float(cx), float(cy)
    r = float(session.get('r', 8))
    if not (np.isfinite(cx) and np.isfinite(cy) and np.isfinite(r) and r > 0):
        return cx, cy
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
    wcs_header = _cabecalho_solucao_wcs()
    # Antes da solução, continuam disponíveis a marcação e a fotometria.
    req.update(ra=None, dec=None, j=None, k=None)
    if wcs_header is not None:
        w = WCS(wcs_header)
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


def _arquivo_solucao_wcs():
    """Arquivo interno, distinto dos FITS recebidos do usuário."""
    pasta = session.get('pathname')
    return os.path.join(pasta, '.solucao_astrometrica.fits') if pasta else None


def _cabecalho_solucao_wcs():
    """Nunca abrir WCS do FITS de entrada, inclusive em sessões antigas."""
    caminho = _arquivo_solucao_wcs()
    if not caminho or session.get('wcs') != caminho:
        return None
    try:
        header = fits.getheader(caminho)
        if header.get('SOLVER') not in ('SkySolver', 'Astrometry.net'):
            return None
        if _valid_wcs(header, int(header['SOLVW']), int(header['SOLVH'])):
            return header
    except (OSError, ValueError, TypeError, KeyError):
        pass
    return None


def _valid_wcs(header, width, height):
    try:
        w = WCS(header)
        points = np.array([[0., 0.], [width-1., height-1.], [(width-1)/2, (height-1)/2]])
        if not (w.has_celestial and np.isfinite(w.all_pix2world(points, 0)).all()
                and np.isfinite(w.pixel_scale_matrix).all()
                and abs(np.linalg.det(w.pixel_scale_matrix)) > 0):
            return False
        # Recusar também o WCS fictício encontrado nos FITS de 27/07/2023,
        # caso um serviço devolva esse mesmo cabeçalho sem resolver a placa.
        if (np.allclose(w.wcs.crval, [0., 0.], rtol=0, atol=1e-12)
                and np.allclose(np.linalg.svd(w.pixel_scale_matrix, compute_uv=False),
                                [1., 1.], rtol=0, atol=1e-12)):
            return False
        return True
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
    app.logger.warning('SkySolver: HTTP %s, solved=%s, stats=%s',
                       response.status_code, result.get('solved'), result.get('stats'))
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


def _astrometry_json(response, etapa):
    app.logger.warning('Astrometry.net %s: HTTP %s, tipo %s',
                       etapa, response.status_code, response.headers.get('Content-Type', ''))
    response.raise_for_status()
    result = response.json()
    if not isinstance(result, dict):
        raise ValueError(f'{etapa}: resposta JSON inválida')
    return result


def _astrometry_estado(filepath):
    """Estado da submissão no servidor, independente do cookie e da página."""
    try:
        with open(filepath + '.astrometry.json', encoding='utf-8') as f:
            return json.load(f)
    except FileNotFoundError:
        return {}


def _astrometry_salvar_estado(filepath, estado):
    caminho = filepath + '.astrometry.json'
    if not estado:
        try:
            os.remove(caminho)
        except FileNotFoundError:
            pass
        return
    # Chamado sob o lock da análise; publicação atômica do identificador.
    with open(caminho + '.tmp', 'w', encoding='utf-8') as f:
        json.dump(estado, f)
    os.replace(caminho + '.tmp', caminho)


def solveplateastrometry(key, filepath):
    """Somente login e upload. Não espera pela solução de placa."""
    import requests
    base = 'https://nova.astrometry.net'
    try:
        with requests.Session() as http:
            login = _astrometry_json(http.post(base + '/api/login',
                data={'request-json': json.dumps({'apikey': key})},
                timeout=(5, 15)), 'login')
            if login.get('status') != 'success' or not login.get('session'):
                app.logger.warning('Astrometry.net: autenticação não confirmada.')
                return jsonify(message='NO', detail='Autenticação não confirmada.')
            with open(filepath, 'rb') as f:
                # Se a resposta do upload se perder, não repetir automaticamente
                # uma submissão que pode já ter sido aceita pelo serviço.
                _astrometry_salvar_estado(filepath, {'upload_incerto': True})
                upload = _astrometry_json(http.post(base + '/api/upload',
                    data={'request-json': json.dumps({'session': login['session']})},
                    files={'file': (os.path.basename(filepath), f, 'application/octet-stream')},
                    timeout=(5, 25)), 'upload')
            if upload.get('status') == 'error':
                _astrometry_salvar_estado(filepath, {})
                return jsonify(message='NO', detail='Submissão rejeitada.')
            if upload.get('status') != 'success' or not upload.get('subid'):
                raise ValueError('Upload não confirmado')
            subid = int(upload['subid'])
            if subid <= 0:
                raise ValueError('Subid inválido')
            _astrometry_salvar_estado(filepath, {'subid': subid})
            app.logger.warning('Astrometry.net: submissão %s recebida.', subid)
            return jsonify(message='PENDING', subid=subid)
    except (requests.RequestException, ValueError, OSError, TypeError) as exc:
        app.logger.warning('Astrometry.net: falha na submissão (%s).', type(exc).__name__)
        if _astrometry_estado(filepath).get('upload_incerto'):
            return jsonify(message='UNKNOWN')
        return jsonify(message='NO')


def _astrometry_consultar(filepath, subid):
    """Uma consulta, sem espera ativa. Erros transitórios mantêm o subid."""
    import requests
    base = 'https://nova.astrometry.net'
    try:
        with requests.Session() as http:
            status = _astrometry_json(http.get(f'{base}/api/submissions/{subid}',
                timeout=(5, 8)), 'submissão')
            jobs = [int(j) for j in (status.get('jobs') or []) if j]
            estados = []
            for job in jobs:
                info = _astrometry_json(http.get(f'{base}/api/jobs/{job}',
                    timeout=(5, 8)), 'job')
                estado = info.get('status')
                estados.append(estado)
                app.logger.warning('Astrometry.net: submissão %s, job %s, status %s.',
                                   subid, job, estado)
                if estado == 'success':
                    r = http.get(f'{base}/wcs_file/{job}', timeout=(5, 8))
                    r.raise_for_status()
                    raw = r.content.decode('ascii')
                    header = fits.Header.fromstring(raw, sep='\n' if '\n' in raw else '')
                    h = fits.getheader(filepath)
                    if not _valid_wcs(header, h['NAXIS1'], h['NAXIS2']):
                        raise ValueError('WCS recebido não passou na validação')
                    # Manter o subid, inclusive se a resposta ao navegador se perder.
                    return _astrometry_confirmar(header, filepath, 'Astrometry.net')
            if (jobs and len(estados) == len(jobs)
                    and all(e == 'failure' for e in estados)
                    and status.get('processing_finished')
                    and not any(j is None for j in status.get('jobs', []))):
                _astrometry_salvar_estado(filepath, {})
                app.logger.warning('Astrometry.net: submissão %s terminou sem solução.', subid)
                return jsonify(message='NO', detail='Astrometry.net não resolveu a placa.')
    except (requests.RequestException, ValueError, OSError, TypeError, KeyError) as exc:
        app.logger.warning('Astrometry.net: consulta %s inconclusiva (%s).',
                           subid, type(exc).__name__)
    return jsonify(message='PENDING', subid=subid)


def _astrometry_confirmar(header, filepath, solver):
    original = fits.getheader(filepath)
    width, height = original['NAXIS1'], original['NAXIS2']
    # Guardar somente a solução externa, nunca o WCS original do FITS.
    solution = WCS(header).to_header(relax=True)
    solution['SOLVER'] = solver
    solution['SOLVW'] = width
    solution['SOLVH'] = height
    caminho = _arquivo_solucao_wcs()
    fits.PrimaryHDU(header=solution).writeto(caminho + '.tmp', overwrite=True)
    os.replace(caminho + '.tmp', caminho)
    session['wcs'] = caminho
    app.logger.info('Solução de placa confirmada: %s (%s)', solver, os.path.basename(filepath))
    return jsonify(message='OK')


def _astrometry_filepath(dirname, filename):
    pasta = session.get('pathname', '')
    if dirname != os.path.basename(pasta.rstrip('/')):
        return None
    if filename != secure_filename(filename) or not allowed_file(filename):
        return None
    filepath = os.path.join(pasta, filename)
    return filepath if os.path.isfile(filepath) else None


@app.route("/astrometry_net/<dirname>/<filename>", methods=["POST"])
def astrometrysolve(dirname,filename):
    import fcntl
    req = request.get_json() or {}
    key = str(req.get('api_key') or '').strip()
    filepath = _astrometry_filepath(dirname, filename)
    if not filepath:
        return jsonify(message='Sessão ou imagem incompatível.'),403
    # Serializar solicitações da mesma análise (inclusive cliques em abas
    # diferentes), sem prender o worker durante a espera pelo Astrometry.net.
    with open(os.path.join(session['pathname'], '.astrometry.lock'), 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        session.pop('wcs', None)
        pendente = _astrometry_estado(filepath)
        # Compatibilidade com uma submissão aceita pela versão precedente.
        anterior = session.get('astrometry_pending') or {}
        if not pendente and anterior.get('filepath') == filepath and anterior.get('subid'):
            pendente = {'subid': anterior['subid']}
            _astrometry_salvar_estado(filepath, pendente)
            session.pop('astrometry_pending', None)
        if pendente.get('subid'):
            app.logger.warning('Astrometry.net: retomando submissão %s.', pendente['subid'])
            return jsonify(message='PENDING', subid=pendente['subid'])
        if pendente.get('upload_incerto'):
            return jsonify(message='UNKNOWN')
        original = fits.getheader(filepath)
        width, height = original['NAXIS1'], original['NAXIS2']
        try:
            header = solve_skysolver(filepath)
        except Exception as exc:
            app.logger.warning('SkySolver: %s', exc)
            header = None
        if isinstance(header, fits.Header) and _valid_wcs(header, width, height):
            return _astrometry_confirmar(header, filepath, 'SkySolver')
        if not key:
            app.logger.warning('SkySolver sem solução; contingência não acionada (chave ausente).')
            return jsonify(message='NO', detail='Informe a chave do Astrometry.net para contingência.')
        app.logger.warning('SkySolver sem solução; iniciando contingência Astrometry.net.')
        return solveplateastrometry(key, filepath)


@app.route("/astrometry_status/<dirname>/<filename>", methods=["GET"])
def astrometry_status(dirname, filename):
    import fcntl
    filepath = _astrometry_filepath(dirname, filename)
    if not filepath:
        return jsonify(message='Sessão ou imagem incompatível.'),403
    with open(os.path.join(session['pathname'], '.astrometry.lock'), 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        pendente = _astrometry_estado(filepath)
        if pendente.get('subid'):
            return _astrometry_consultar(filepath, pendente['subid'])
        if pendente.get('upload_incerto'):
            return jsonify(message='UNKNOWN')
        return jsonify(message='NO', detail='Não há submissão pendente.')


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
        wcs_header = _cabecalho_solucao_wcs()
        if wcs_header is None:
            return jsonify(erro='Primeiro obtenha a solução WCS pelo botão Solução de placa.'),400
        w = WCS(wcs_header)
        wx,wy=wcs_header.get('SOLVW'),wcs_header.get('SOLVH')
        if wx is not None and wy is not None and (int(wx),int(wy)) != (img.shape[1],img.shape[0]):
            return jsonify(erro='A solução WCS refere-se a uma imagem de dimensões diferentes. Use uma referência astrométrica das imagens alinhadas.'),400
        # A caixa de ganho é opcional na interface: campo vazio não é 0 nem string válida.
        ganho_manual=req.get('ganho_manual')
        if ganho_manual is None or str(ganho_manual).strip() == '':
            ganho_manual=None
        else:
            try:
                ganho_manual=float(ganho_manual)
            except (ValueError,TypeError):
                return jsonify(erro='Ganho eletrônico inválido; informe um número positivo em e-/ADU.'),400
            if not np.isfinite(ganho_manual) or ganho_manual<=0:
                return jsonify(erro='Ganho eletrônico precisa ser positivo.'),400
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
        etapa = 'consulta ao catálogo 2MASS'
        # Manter o limite anterior, sem configurar estado global do cliente.
        limite_catalogo = 50000
        catalog = consultar_2mass(center, radius, limite=limite_catalogo)
        catalogo_possivelmente_truncado = catalog is not None and len(catalog) >= limite_catalogo
        if catalog is None or len(catalog)==0:
            return jsonify(erro='Nenhuma fonte 2MASS encontrada no campo.'),400
        etapa = 'conversão numérica das colunas 2MASS'
        ra_cat = _coluna_numerica_catalogo(catalog['ra'])
        dec_cat = _coluna_numerica_catalogo(catalog['dec'])
        j_cat = _coluna_numerica_catalogo(catalog['j_m'])
        k_cat = _coluna_numerica_catalogo(catalog['k_m'])
        valido_cat = (np.isfinite(ra_cat) & np.isfinite(dec_cat)
                      & np.isfinite(j_cat) & np.isfinite(k_cat)
                      & ((j_cat-k_cat)>-.1) & ((j_cat-k_cat)<1.))
        if not np.any(valido_cat):
            return jsonify(erro='2MASS consultado, mas sem fontes com J, K e coordenadas válidos no intervalo de cor.'),400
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
                gain=head.get('GAIN',head.get('EGAIN'))
                try:
                    gain=float(gain)
                    if not np.isfinite(gain) or gain<=0: gain=None
                except (ValueError,TypeError): gain=None
                if gain is None: gain=ganho_manual
                # O ganho permanece None quando ausente; o SNR será estimado
                # a partir da dispersão do céu, sem supor ganho eletrônico.
                if gain is not None:
                    try:
                        gain=float(gain)
                    except (TypeError, ValueError):
                        return jsonify(erro=f'{filename}: ganho (e-/ADU) inválido.'),400
                    if not np.isfinite(gain) or gain <= 0:
                        return jsonify(erro=f'{filename}: ganho (e-/ADU) inválido.'),400
                _,med,sig=sigma_clipped_stats(a,sigma=3)
                sat=head.get('SATURATE',head.get('SATLEVEL',head.get('MAXLIN')))
                try: sat=float(sat) if sat is not None else None
                except (ValueError,TypeError): sat=None
                series.append((bandkey,a,float(med),float(sig),gain,sat))
        etapa = 'seleção das regiões de céu'
        objetos_ceu = {chave: centralizar(a,chave,*(sementes[chave] if movel else obj))
                       for chave,a,_,_,_,_ in series}
        # Máscara de céu: todas as fontes 2MASS com coordenadas válidas,
        # independentemente das cores usadas na calibração.
        cat_ceu = np.isfinite(ra_cat) & np.isfinite(dec_cat)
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

        etapa = 'projeção das estrelas 2MASS e confirmação na imagem'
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
        for ix_local in np.argsort(j_cat[indices_cat]):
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
                etapa=f'medição da estrela 2MASS {cat_idx}, imagem {bandkey}'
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
                dec=float(dec_cat[cat_idx]),j=float(j_cat[cat_idx]),
                k=float(k_cat[cat_idx]),peak=float(candidate.get('peak',0.)),
                fluxes=measurements,positions=positions))
            counters['aceitas']+=1
        etapa='seleção final J-K'
        if not selections:
            return jsonify(erro='Nenhuma estrela 2MASS coincidiu com fontes detectadas e fluxos positivos. Verifique a solução WCS.',diagnostico=counters),400
        selected=selecionar_equilibradas(selections)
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
                rows.append(dict(banda=bandkey,tipo='src',x=cx,y=cy,ra=float(c['ra']),dec=float(c['dec']),j=float(c['j']),k=float(c['k']),flux=float(c['fluxes'][bandkey]),colors='yellow',sid=f'src{i+1}'))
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
        if len(selected) and np.ptp([c['j']-c['k'] for c in selected])<0.2: avisos.append('Intervalo J-K estreito; ajuste de cor pode ser instável.')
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
    
    wcs_header = _cabecalho_solucao_wcs()
    if wcs_header is None:
        return jsonify(erro='Primeiro obtenha a solução WCS pelo botão Solução de placa.'),400
    w = WCS(wcs_header)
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


@app.route('/reducao/<dirname>')
def reducao(dirname):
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
        pedido_gaia = request.args.get('catalogo') == 'gaia'
        if pedido_gaia:
            if _cabecalho_solucao_wcs() is None:
                return 'Primeiro obtenha a solução WCS pelo botão Solução de placa.', 400
            from comparacao_gaia import comparar, quadros_comparacao
            comparacao = comparar(table, datadir)
            resultado = comparacao[0]['2MASS']
        else:
            resultado = processar(table, datadir)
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
            from io import BytesIO
            livro = BytesIO()
            with pd.ExcelWriter(livro, engine='openpyxl') as writer:
                for nome, quadro in quadros_comparacao(*comparacao, datadir, por_exposicao).items():
                    quadro.to_excel(writer, sheet_name=nome, index=False)
            livro.seek(0)
            return send_file(livro, as_attachment=True, download_name='comparacao_2mass_gaia.xlsx',
                mimetype='application/vnd.openxmlformats-officedocument.spreadsheetml.sheet')
        res = resultado['Resumo']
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
            relevantes = criticas[(criticas.exposicao==numero) & (criticas.nivel=='Atenção')]
            linha['Alerta'] = '; '.join(relevantes.mensagem.astype(str)) if len(relevantes) else ''
            if linha['JD (UTC)'] is None:
                linha['Alerta'] = (linha['Alerta']+'; ' if linha['Alerta'] else '')+'JD ausente no cabeçalho FITS.'
            registros.append(linha)
        saida = pasta / 'reducao_reformulada.xlsx'
        with pd.ExcelWriter(saida, engine='openpyxl') as writer:
            pd.DataFrame(registros).to_excel(writer, sheet_name='Resultados', index=False)
        return send_file(saida, as_attachment=True, download_name='reducao_reformulada.xlsx')
    except (ValueError, KeyError, FileNotFoundError, IndexError) as exc:
        return f'Não foi possível reduzir os dados: {str(exc)}', 400


def main():
    port = int(os.environ.get("PORT",5000))
    # app.run(host="0.0.0.0", port=port)
    app.run(debug=True)


if __name__ == "__main__":
    main()
