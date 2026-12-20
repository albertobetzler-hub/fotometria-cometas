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
from astroquery.ipac.irsa import Irsa

from astropy.stats import sigma_clipped_stats
from photutils.detection import DAOStarFinder
from photutils.aperture import CircularAperture, aperture_photometry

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

    n, m = valores.shape
    b = float(np.max(valores))
    a = float(np.min(valores))
    ba = b-a

    imagem = np.zeros(valores.shape)
    for i in range(n):
        for j in range(m):
            imagem[i,j] = (float(valores[i,j])-a)/ba

    return imagem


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

    # Cabeçalho agora é especificado na entrada
    celestial = False
    try:
        img, header = fits.getdata(session['pathname']+dirdata['wcsref'], header=True)
        session['wcs'] = session['pathname']+dirdata['wcsref']
        celestial = WCS(header).has_celestial
    except (FileNotFoundError, OSError):
        celestial = False
        return f"Arquivo {dirdata['wcsref']} não corresponde a um nome válido, volte e corrija."

    # Faz logo algumas estatísticas da imagem
    for fil in BANDAS:
        for fname in dirdata[fil]:
            img, header = fits.getdata(session['pathname']+fname, header=True)
            session['stats'][f'{fil}:{fname}'] = sigma_clipped_stats(img,sigma=3.0)

            # a data de observação de cada imagem    
            session['date'][f'{fil}:{fname}'] = Time(header['DATE-OBS']).jd if 'DATE-OBS' in header else None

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
        print(cordata)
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

    # # Evento de mudança da tabela de table, para inserir table padrão nas colunas inalteradas
    source.js_on_change('change:data', CustomJS(args=dict(radio=radio_group, graficos=graficos), code='''
    source_onchange(cb_obj, radio, graficos);
    '''))
    
    # Muda o raio da abertura fotométrica
    spinner = Spinner(title="Raio", low=1, high=40, step=0.5, value=r, width=80)
    spinner.js_on_change('value', CustomJS(args=dict(source=source, tabs=graficos.tabs), code='''
    radius_onchange(cb_obj,source,tabs);
    '''))

    # Coluna de requisição
    text1 = Div(text='<b>Instruções:</b><p>1. Digite a chave do Astrometry.net')
    apikey_input = TextInput(title='Apikey do Astrometry.net', placeholder='digite a chave aqui')

    text2 = Div(text='''<p>2. Selecione qual imagem será usada como referência para o\
                astrometry.net e para o cálculo das coordenadas celestes</p>''')
    seletor = Select(title='Escolha a imagem de referência', options=[*session['stats'].keys()])

    text3 = Div(text='3. Clique abaixo pra requisitar a correção WCS')
    send_astrometry = Toggle(label='Solução de placa do astrometry.net', disabled=celestial)
    send_astrometry.js_on_click(CustomJS(args=dict(key=apikey_input, source=source, selected=seletor), code='''
    send_astrometry(cb_obj,key,source,selected);
    '''))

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

    copiar = Button(label='Copiar coordenadas', button_type='success')
    copiar.js_on_click(CustomJS(args=dict(source=source, ref=seletor, radio=radio_group, active=graficos), code='''
    add_data(source,ref,radio,active);
    '''))
    
    reduzir = Button(label='Reduzir', button_type='primary')
    reduzir.js_on_click(CustomJS(args=dict(base=request.url_root, dirname=dirname), code='''
    window.open(base+"reducao/"+dirname,"_self");
    '''))
    print("URL: ", f"{request.url_root}reducao/{dirname}")
    div, script = components(row(column(contrast,spinner,radio_title,radio_group, reset,copiar,salvar, width=300),\
        column(graficos, tabela, sizing_mode='scale_width'),\
        column(text1,apikey_input,text2,seletor,text3,send_astrometry,text4, reduzir, width=200)))

    return render_template('plot.html', the_div=div, the_script=script,filename=dirdata['name'],bokeh=ver)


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

    for banda in data['banda']:
        fname = banda.split(':')[1]
        img = fits.getdata(session['pathname']+fname)
        aperture = CircularAperture(data[['x','y']][data['banda']==banda], r)
        fluxes = aperture_photometry(img,aperture)
        data.loc[data['banda']==banda, 'flux'] = fluxes['aperture_sum']


    res = make_response(data.to_json(),200)

    return res


def centralizar(img, banda, cx, cy):
    '''
    Encontra uma fonte dentro de uma abertura com o raio definido pelo usuário
    '''

    xmax, ymax = img.shape
    dmin = np.sqrt(xmax*xmax+ymax*ymax)

    r = session['r']
    aperture = CircularAperture((cx,cy), r)
    mask = aperture.to_mask()
    print(mask)
    _, median, std = session['stats'][banda]
    find = DAOStarFinder(fwhm=3, threshold=3*std)
    cr = find((img-median)*mask.to_image(img.shape))
    if cr:
        print(cr)
        # Pega o índice mais próxima do ponto clicado
        for i in range(len(cr)):
            x = cr[i]['xcentroid']
            y = cr[i]['ycentroid']
            d = np.sqrt((x-cx)**2+(y-cy)**2)
            if d<dmin:
                dmin = d
                cx = cr[i]['xcentroid']
                cy = cr[i]['ycentroid']

    return cx,cy


def query_2MASS(ra,dec):
    '''
    Busca no 2MASS dado um campo com o raio definido pelo usuário
    '''

    w = WCS(fits.getheader(session['wcs']))
    r = session['r']
    orim = SkyCoord(w.wcs_pix2world([(0,0)],0), unit='deg')
    opr = SkyCoord(w.wcs_pix2world([(r,0)],0), unit='deg')
    rw = orim.separation(opr)[0]
    print('Separação',rw)

    crval = SkyCoord(ra=ra, dec=dec, unit='deg', frame='icrs')

    Q = Irsa.query_region(crval,catalog='fp_psc',spatial='Cone',\
                          radius=rw)[['ra','dec','j_m','k_m']].to_pandas()
    print(Q)
    m = SkyCoord(ra=Q['ra'],dec=Q['dec'], unit=('deg','deg'), frame='icrs')
    idx, _, _ = match_coordinates_sky(crval,m)

    j , k = Q.loc[idx][['j_m','k_m']]
    return j, k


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
    w = WCS(fits.getheader(session['wcs']))
    if w.has_celestial:
        ra, dec = w.wcs_pix2world([(req['x'],req['y'])],1)[0]
        req['ra'] = ra
        req['dec'] = dec
        if req['tipo'] == 'src':
            req['j'], req['k'] = query_2MASS(ra,dec)
        else:
            req['j'], req['k'] = 'na','na'
    print(req)
    print(jsonify(req))
    return make_response(jsonify(req), 200)


def solveplateastrometry(key,data=None,filepath=None):
    ast = AstrometryNet()
    ast.api_key = key

    try_again = True
    submission_id = None
    wcs_header = {}

    while try_again:
        try:
            if not submission_id:
                if not data:
                    print("Requisitando com upload da imagem: ", filepath)
                    wcs_header = ast.solve_from_image(filepath, force_image_upload=True,
                                 submission_id=submission_id, solve_timeout=120)
                    print('Com imagem\n',wcs_header)
                elif isinstance(data,pd.DataFrame) and isinstance(filepath,str):
                    print(data)
                    with fits.open(filepath) as f:
                        w, h = f[0].data.shape
                    wcs_header = ast.solve_from_source_list(data['x'], data['y'],
                                 submission_id=submission_id, image_width=w, image_height=h,
                                 solve_timeout=120)
                    print('Com table\n',wcs_header)
            else:
                wcs_header = ast.monitor_submission(submission_id,
                                 solve_timeout=120)
                print('Buscando algumas vezes\n',wcs_header)

        except TimeoutError as e:
            submission_id = e.args[1]

        else:
            # got a result, so terminate
            try_again = False
    
    return wcs_header


@app.route("/astrometry_net/<key>/<dirname>/<filename>", methods=["POST","GET"])
def astrometrysolve(key,dirname,filename):
    '''
    Essa função faz a requisição para o astrometry.net,
    tem espaço para usar o método get, possivelmente implementarei
    para fazer forçando o upload se a solução não existir e retornar
    á página do plot de table.
    '''
    if request.method=='POST':

        req = request.get_json()
        data = pd.DataFrame(req)
        sdata = data[data['tipo']=='src']
        filepath = UPLOAD_FOLDER+'/'+dirname+'/'+filename

        # Primeira tentativa apenas com a lista de estrelas
        if len(data):
            print('Tentando com a lista de coordenadas')
            wcs_header = solveplateastrometry(key,sdata[['x','y']],filepath)
        else:
            print('Tentando com a imagem do photutils')
            wcs_header = solveplateastrometry(key,filepath=filepath)
        print('Resultado 1\n', wcs_header)

        if not isinstance(wcs_header,fits.Header):
            print('Tentando com upload da imagem')
            wcs_header = solveplateastrometry(key,filepath=filepath)
            print('Resultado 2\n', wcs_header)

        if isinstance(wcs_header,fits.Header):
            with fits.open(filepath,'update') as f:
                f[0].header = f[0].header+wcs_header
            session['wcs'] = filepath
            
            return make_response({'message': 'OK'}, 200)

        return make_response(jsonify({'message': 'NO'}),200)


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
    
    w = WCS(fits.getheader(UPLOAD_FOLDER+'/'+session['name']))
    r = session['r']
    o = SkyCoord(w.wcs_pix2world([(0,0)],0), unit='deg')
    opr = SkyCoord(w.wcs_pix2world([(r,r)],1), unit='deg')
    rw = o.separation(opr)[0]
    print('Separação',rw)

    req = request.get_json()

    data = pd.DataFrame(req)

    src = SkyCoord(ra=data['ra'], dec=data['dec'], unit='deg', frame='icrs')
    crval = SkyCoord(ra=np.mean(data['ra']), dec=np.mean(data['dec']), unit='deg', frame='icrs')
    r = 1.1*crval.separation(src).max()

    Q = Irsa.query_region(crval,catalog='fp_psc',spatial='Cone',\
                          radius=r)[['ra','dec','j_m','k_m']].to_pandas()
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
        resultado = processar(table, datadir)
        saida = pasta / 'reducao_reformulada.xlsx'
        with pd.ExcelWriter(saida, engine='openpyxl') as writer:
            for nome, dados in resultado.items():
                dados.to_excel(writer, sheet_name=nome, index=False)
        return send_file(saida, as_attachment=True, download_name='reducao_reformulada.xlsx')
    except (ValueError, KeyError, FileNotFoundError, IndexError) as exc:
        return f'Não foi possível reduzir os dados: {str(exc)}', 400


def main():
    port = int(os.environ.get("PORT",5000))
    # app.run(host="0.0.0.0", port=port)
    app.run(debug=True)


if __name__ == "__main__":
    main()
