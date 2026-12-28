
function radius_onchange(cb_obj,source,tabs) {

    for(let i=0;i<tabs.length;i++) {
        tabs[i].child.renderers[1].glyph.radius = cb_obj.value
    }

    let data = source.data
    const n = data['x'].length
    let aux = `${window.location.pathname}`;
    aux = aux.slice(6,aux.length);
    
    let entry = {
        r: cb_obj.value,
        x: [].slice.call(data['x']), // converte os valores pra um array normal
        y: [].slice.call(data['y']),
        flux: [].slice.call(data['flux']),
        banda: data['banda']
    }
    console.log(entry)
    fetch(`${window.origin}/fluxes`, {
        method: "POST",
        credentials: "include",
        body: JSON.stringify(entry),
        cache: "no-cache",
        headers: new Headers({
            "content-type": "application/json"
        })
    })
    .then(function (response) {
        if (response.status !== 200) {
            console.log(`Looks like there was a problem. Status code: ${response.status}`);
            return;
        }
        response.json().then(function (table) {
            for(let i=0; i<n; i++) {
                data['flux'][i] = table['flux'][i];
            }
            source.change.emit()
            console.log('Deu certo')
        });
    })
    .catch(function (error) {
        console.log("Fetch error: " + error);
            cb_obj.label = 'Solução de placa (erro)';
            cb_obj.disabled = false;
            cb_obj.active = false;
            cb_obj.change.emit();
    });

}


const get_name = () => {
    let aux = `${window.location.pathname}`;
    aux = aux.slice(6,aux.length);

    return aux;
}


var activeTab = 'na'
const COLORS = ['red','yellow','blue'];
var N = 0;


var carregamentoAutomatico = false;
function source_onchange(cb_obj, radio=null, graficos=null, movimento=null) {
    if(carregamentoAutomatico) return;

    let data = cb_obj.data;

    const n = data['x'].length;
    // Obtendo o valor N, se o fluxo não foi calculado N é n-1, pois n é porque foi inserido ponto novo
    if(data['flux'][n-1]==='na' || data['flux'][n-1]===0) {
        N = n-1
    }
    else {
        N = n
    }
    console.log('data:', data)
    console.log(n,N)
    // Caso o comprimento é maior do que o atual comprimento de dados
    if(n>N) {
        if(data['flux'][n-1]==='na' || data['flux'][n-1]===0) {
            const active = graficos.active
            const banda = graficos.tabs[active].title
            if(radio !== null){
                const labels = radio.labels;
                data['tipo'][n-1] = labels[radio.active];
                data['colors'][n-1] = COLORS[radio.active];
            }
            data['banda'][n-1] = banda;
        }


        entry = {
            tipo: data['tipo'][n-1],
            x: data['x'][n-1],
            y: data['y'][n-1],
            ra: data['ra'][n-1],
            dec: data['dec'][n-1],
            flux: data['flux'][n-1],
            j: data['j'][n-1],
            k: data['k'][n-1],
            banda: data['banda'][n-1]
        }
        if (entry.tipo === 'obj' && movimento && movimento.value === 'fixo') {
            propagar_objeto_fixo(cb_obj, graficos, entry);
            return;
        }
        console.log('entry',entry)
        fetch(`${window.origin}/add`, {
            method: "POST",
            credentials: "include",
            body: JSON.stringify(entry),
            cache: "no-cache",
            headers: new Headers({
                "content-type": "application/json"
            })
        })
        .then(function (response) {
            if (response.status !== 200) {
                throw new Error(`HTTP ${response.status}`);
            }
            response.json().then(function (table) {
                data['tipo'][n-1] = table['tipo'];
                data['x'][n-1] = table['x'];
                data['y'][n-1] = table['y'];
                data['ra'][n-1] = table['ra'];
                data['dec'][n-1] = table['dec'];
                data['flux'][n-1] = table['flux'];
                if(radio!==null) {
                    data['j'][n-1] = table['j'];
                    data['k'][n-1] = table['k'];
                }
                data['banda'][n-1] = table['banda']

                cb_obj.change.emit()
                // Atualiza o comprimento da tabela
                N = n;
                console.log('Deu certo', table)
            });
        })
        .catch(function (error) {
            console.log("Fetch error: " + error);
        });
    };
}


// Um clique no modo fixo: mesma semente, centroide e fluxo independentes por FITS.
async function propagar_objeto_fixo(source, graficos, entry) {
    carregamentoAutomatico = true;
    try {
        const linhas = await Promise.all(graficos.tabs.map(async aba => {
            const resp = await fetch(`${window.origin}/add`, {
                method: 'POST', credentials: 'include', cache: 'no-cache',
                headers: {'Content-Type': 'application/json'},
                body: JSON.stringify({...entry, banda: aba.title})
            });
            if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
            return {...await resp.json(), sid: 'obj', colors: 'red'};
        }));
        const data = source.data;
        const keys = Object.keys(data);
        const manter = Array.from(data.x, (_, i) => i).filter(i => data.tipo[i] !== 'obj');
        const next = {};
        for (const k of keys) next[k] = manter.map(i => data[k][i]).concat(linhas.map(row => row[k] ?? null));
        source.data = next;
        source.change.emit();
        N = next.x.length;
    } catch (error) {
        console.log('Fetch error: ' + error);
        window.alert('Falha ao propagar o objeto fixo.');
    } finally {
        carregamentoAutomatico = false;
    }
}

const clip = (y) => {
    const ni = y.length
    const nj = y[0].length

    var max = 0 
    var min = 2**64-1

    for(let i=0;i<ni;i++) {
        for(let j=0;j<nj;j++) {
            if(max<y[i][j]) { max=y[i][j] }
            if(min>y[i][j]) { min=y[i][j] }
        }
    }
    for(let i=0;i<ni;i++) {
        for(let j=0;j<nj;j++) {
            y[i][j] = (y[i][j]-min)/(max-min)
        }
    }

    return y
}


function contrast_onchange(cb_obj, tabs, im) {

    let a = tabs.active;
    
    const x = im[a]
    const source = tabs.tabs[a].child.renderers[0].data_source

    let y = source.data.image;
    const ni = y.length
    const nj = y[0].length
    const c = cb_obj.value

    // console.log('x: ', x) 
    for(let i=0;i<ni;i++) {
        for(let j=0;j<nj;j++) {
            y[i][j] = Math.pow(x[i*ni+j]+1e-8,2**c)
        }
    }
    // Clip values
    y = clip(y)

    source.change.emit()
}



const make_entry = (data) => {
    return {
        sid: [].slice.call(data['sid']),
        banda: data['banda'],
        tipo: data['tipo'],
        colors: data['colors'],
        x: [].slice.call(data['x']),
        y: [].slice.call(data['y']),
        ra: [].slice.call(data['ra']),
        dec: [].slice.call(data['dec']),
        flux: [].slice.call(data['flux']),
        j: [].slice.call(data['j']),
        k: [].slice.call(data['k'])
    };
}


function salvar_onclick(source) {
    var data = source.data;
    var entry = make_entry(data);
    console.log(entry)

    fetch(`${window.origin}/resultado`, {
        method: "POST",
        credentials: "include",
        body: JSON.stringify(entry),
        cache: "no-cache",
        headers: new Headers({
            "content-type": "application/json"
        })
    })
    .then(function (response) {
        if (response.status !== 200) {
            console.log(`Looks like there was a problem. Status code: ${response.status}`);
            return;
        }
        response.json().then(function (res) {
            // Mudara essa resposta aqui
            console.log('Acabaou de chegar: ',res);
        });
    })
    .catch(function (error) {
        console.log("Fetch error: " + error);
    });

    // Fazer download
    url = `${window.origin}/download/${window.location.pathname.split('/')[2]}/data.xlsx`
    // fetch(url)
    console.log(url)
    var link = document.createElement("a");
    link.download = `${window.location.pathname.split('/')[2]}.xlsx`;
    link.href = url;
    link.click();

}

async function send_astrometry(cb_obj, selected) {
    if (!cb_obj.active) return;
    const name = window.location.pathname.split('/')[2] + '/' + selected.value.split(':')[1];
    const url = window.origin + '/astrometry_net/' + name;
    let solved = false;
    let polling = false;
    cb_obj.disabled = true;
    selected.disabled = true;
    cb_obj.label = 'Solução de placa (aguarde...)';
    cb_obj.change.emit();
    try {
        const query = async (poll) => {
            const response = await fetch(url, {
                method: "POST",
                credentials: "include",
                body: JSON.stringify({poll: poll}),
                cache: "no-cache",
                headers: new Headers({"content-type": "application/json"})
            });
            if (!response.ok) throw new Error('HTTP ' + response.status);
            return await response.json();
        };
        let data = await query(false);
        // Até 10 minutos de acompanhamento, sem bloquear um worker do Render.
        const deadline = Date.now() + 600000;
        while (data.message === 'PENDING' && Date.now() < deadline) {
            polling = true;
            cb_obj.label = 'Solução de placa (aguarde...)';
            cb_obj.change.emit();
            await new Promise(resolve => setTimeout(resolve, 5000));
            if (Date.now() >= deadline) break;
            try {
                data = await query(true);
            } catch (error) {
                // Consulta de status pode ser repetida; não se reenvia a imagem.
                console.log('Seiza: consulta pendente:', error);
            }
        }
        if (data.message === 'OK') {
            solved = true;
            cb_obj.label = 'Solução de placa (concluído)';
        } else if (data.message === 'PENDING') {
            cb_obj.label = 'Solução de placa (pendente)';
            alert('A solução ainda está pendente. Clique novamente para retomar a consulta.');
        } else {
            cb_obj.label = 'Solução de placa (erro)';
            alert(data.detail || 'Não foi possível resolver a imagem. Tente outra imagem de referência.');
        }
    } catch (error) {
        cb_obj.label = polling ? 'Solução de placa (pendente)' : 'Solução de placa (erro)';
        alert('Falha de conexão. Clique novamente para tentar ou retomar a solução.');
        console.log('Solução de placa:', error);
    } finally {
        if (!solved) cb_obj.active = false;
        cb_obj.disabled = solved;
        selected.disabled = false;
        cb_obj.change.emit();
    }
}


function send_2mass(source) {
    var data = source.data;
    const n = data['x'].length
    entry = {
        tipo: data['tipo'],
        ra: [].slice.call(data['ra']),
        dec: [].slice.call(data['dec'])
    }

    fetch(`${window.origin}/busca`, {
        method: "POST",
        credentials: "include",
        body: JSON.stringify(entry),
        cache: "no-cache",
        headers: new Headers({
            "content-type": "application/json"
        })
    })
    .then(function (response) {
        if (response.status !== 200) {
            console.log(`Looks like there was a problem. Status code: ${response.status}`);
            return;
        }
        response.json().then(function (table) {
            // Mudara essa resposta aqui
            for(let i=0; i<n; i++) {
                if(data['tipo'][i]=='src') {
                    data['j'][i] = table['j'][i]
                    data['k'][i] = table['k'][i]
                }
            }
            source.change.emit()
            console.log('ok')
        });
    })
    .catch(function (error) {
        console.log("Fetch error: " + error);
    });

}


function reset_onclick(source,tabela) {
    // Tentei remover os dados da tabela usando javascript
    // mas isso tá muito bugado no bokeh
    fetch(`${window.origin}/reiniciar`, {
        method: "POST",
        credentials: "include",
        body: "nobody",
        cache: "no-cache",
        headers: new Headers({
            "content-type": "application/json"
        })
    })
    .then(function (response) {
        if (response.status !== 200) {
            console.log(`Looks like there was a problem. Status code: ${response.status}`);
            return;
        }
        response.json().then(function (res) {
            // Mudara essa resposta aqui
            console.log('Acabaou de chegar: ',res);
        });
    })
    .catch(function (error) {
        console.log("Fetch error: " + error);
    });

    window.location.reload(true);

}


// O WCS selecionado para a astrometria NÃO define a imagem de fotometria manual.
// A referência é a aba que contém marcações do tipo src e sky.
let copiaManualEmAndamento = false;
function referenciaFotometrica(data, graficos) {
    const frequencias = new Map();
    for (const aba of graficos.tabs) frequencias.set(aba.title, {src:0,sky:0});
    for(let i=0;i<data.x.length;i++) {
        const f=frequencias.get(data.banda[i]);
        if(f && (data.tipo[i]==='src' || data.tipo[i]==='sky')) f[data.tipo[i]]++;
    }
    const candidatas=[...frequencias.entries()].filter(([,f])=>f.src>0 && f.sky>0);
    candidatas.sort((a,b)=> (b[1].src+b[1].sky)-(a[1].src+a[1].sky));
    return candidatas.length ? candidatas[0][0] : null;
}

async function add_data(source, ref, radio, graficos, somenteAbaVazia=false) {
    if(copiaManualEmAndamento) return;
    const dados=source.data;
    const origem=referenciaFotometrica(dados,graficos);
    if(!origem) {
        if(!somenteAbaVazia) window.alert('Marque estrelas (src) e regiões de céu (sky) em uma mesma imagem.');
        return;
    }
    const todas=graficos.tabs.map(t=>t.title).filter(t=>t!==origem);
    let destinos=todas;
    if(somenteAbaVazia) {
        const atual=graficos.tabs[graficos.active].title;
        if(atual===origem || dados.banda.some((b,i)=>b===atual && ['src','sky'].includes(dados.tipo[i]))) return;
        destinos=[atual];
    }
    if(!destinos.length) return;
    copiaManualEmAndamento=true;
    try {
        const linhas=dados.x.map((_,i)=>Object.fromEntries(Object.keys(dados).map(k=>[k,dados[k][i]])));
        const resp=await fetch(`${window.origin}/copiar_marcacoes`,{
            method:'POST',credentials:'include',headers:{'Content-Type':'application/json'},
            body:JSON.stringify({origem,linhas,destinos,raio:graficos.tabs[0].child.renderers[1].glyph.radius})
        });
        const saida=await resp.json();
        if(!resp.ok) throw new Error(saida.erro || 'Falha ao copiar marcações.');
        const keys=['ra','dec','x','y','flux','j','k','tipo','banda','sid','colors'];
        // Mantém objetos-alvo já identificados; refaz src e sky nas imagens de destino.
        const preservar=linhas.filter(row=>!destinos.includes(row.banda) || !['src','sky'].includes(row.tipo));
        const unidos=preservar.concat(saida.linhas);
        const next={};
        for(const k of keys) next[k]=unidos.map(row=>row[k] ?? null);
        carregamentoAutomatico=true;
        source.data=next;
        source.change.emit();
        carregamentoAutomatico=false;
        N=next.x.length;
        // Êxito: sem alerta modal durante a transferência.
    } catch(e) {
        carregamentoAutomatico=false;
        window.alert(e.message);
    } finally {
        copiaManualEmAndamento=false;
    }
}

function copiar_ao_mudar_aba(source,graficos) {
    add_data(source,null,null,graficos,true);
}


function f(cb_obj,radio,source,r) {
    console.log('Executado');
    cb_obj.label = 'Apertado';
    // cb_obj.active = false; // Se ativer o botão executa duas vezes no onclik
    cb_obj.change.emit();

    console.log('radio', radio);
    console.log('source', source);
    console.log('circulo', r);
}


async function selecionar_automaticamente(source, ref, movimento) {
    const data = source.data;
    const objetos = [];
    for(let i=0;i<data.x.length;i++) {
        if(data.tipo[i] === 'obj')
            objetos.push({tipo:'obj', banda:data.banda[i], x:data.x[i], y:data.y[i]});
    }
    if(objetos.filter(o=>o.banda===ref.value).length !== 1) {
        window.alert('Marque um único objeto na imagem de referência antes da seleção automática.');
        return;
    }
    // Seleção automática solicitada explicitamente: não pedir confirmação redundante.
    try {
        const response = await fetch(`${window.origin}/selecionar_automaticamente`,{
            method:'POST',credentials:'include',headers:{'Content-Type':'application/json'},
            body:JSON.stringify({referencia:ref.value,objetos,movimento:movimento.value})
        });
        const output = await response.json();
        if(!response.ok) throw new Error(output.erro || 'Falha na seleção automática');
        const keys = ['ra','dec','x','y','flux','j','k','tipo','banda','sid','colors'];
        const converted = {};
        keys.forEach(k => converted[k]=output.linhas.map(row => row[k] ?? null));
        carregamentoAutomatico = true;
        source.data = converted;
        carregamentoAutomatico = false;
        source.change.emit();
        // Êxito: redução e avisos de qualidade são apresentados no relatório final.
    } catch(error) {
        carregamentoAutomatico = false;
        window.alert(error.message);
    }
}


async function salvar_e_reduzir(source, base, dirname, catalogo) {
    const data=make_entry(source.data);
    if(!data.x.length) {window.alert('Marque o objeto e selecione estrelas e céu.');return;}
    try {
        const response=await fetch(`${window.origin}/resultado`,{
            method:'POST',credentials:'include',headers:{'Content-Type':'application/json'},
            body:JSON.stringify(data)
        });
        if(!response.ok) throw new Error('Falha ao salvar medições.');
        await mostrar_resultados(base, dirname, catalogo);
    } catch(err) {window.alert(err.message);} 
}

async function mostrar_resultados(base, dirname, catalogo) {
    const painel=document.getElementById('resultados-integrados');
    painel.hidden=false;
    document.getElementById('baixar-fotometria').textContent='Baixar Excel completo (objeto e campo)';
    document.getElementById('baixar-fotometria').href=base+'reducao/'+encodeURIComponent(dirname)+(catalogo==='gaia'?'?catalogo=gaia':'');
    const astro=document.getElementById('painel-astro');
    astro.textContent='Lendo metadados FITS…';
    abrir_aba_resultado('foto');
    painel.scrollIntoView({behavior:'smooth'});
    try {
        const r=await fetch(base+'astrometria_mpc/'+encodeURIComponent(dirname),{credentials:'include'});
        const t=await r.text();
        if(!r.ok) {astro.textContent=t;return;}
        const doc=new DOMParser().parseFromString(t,'text/html');
        const form=doc.querySelector('#form-astro');
        if(!form) throw new Error('Formulário astrométrico indisponível.');
        astro.replaceChildren(form);
    } catch(e) {astro.textContent=e.message;}
}
function abrir_aba_resultado(aba) {
    for(const k of ['foto','astro','campo']) {
        document.getElementById('painel-'+k).hidden=k!==aba;
        document.getElementById('aba-'+k).setAttribute('aria-selected',String(k===aba));
    }
}


async function salvar_e_investigar(source,base,dirname,catalogo) {
    const painel=document.getElementById('resultados-integrados');
    painel.hidden=false;
    abrir_aba_resultado('campo');
    painel.scrollIntoView({behavior:'smooth'});
    const div=document.getElementById('painel-campo');
    div.textContent='Lendo metadados FITS…';
    try {
        const data=make_entry(source.data);
        if(!data.x.length || !data.tipo.includes('src') || !data.tipo.includes('sky'))
            throw new Error('Selecione primeiro as estrelas e o céu para medir as variáveis.');
        const saved=await fetch(base+'resultado',{method:'POST',credentials:'include',
            headers:{'Content-Type':'application/json'},body:JSON.stringify(data)});
        if(!saved.ok) throw new Error('Não foi possível salvar as marcações.');
        // Inicializar as abas de resultado existentes sem recalcular nem
        // navegar; manter Campo / AAVSO selecionada.
        void mostrar_resultados(base,dirname,catalogo);
        abrir_aba_resultado('campo');
        const r=await fetch(base+'investigar_campo/'+encodeURIComponent(dirname),{credentials:'include'});
        const html=await r.text();
        if(!r.ok) throw new Error(html);
        const doc=new DOMParser().parseFromString(html,'text/html');
        const form=doc.querySelector('#form-campo');
        if(!form) throw new Error('Formulário de investigação indisponível.');
        div.replaceChildren(form);
        form.addEventListener('submit',async event=>{
            event.preventDefault();
            const botao=form.querySelector('button[type=submit]');
            const status=form.querySelector('[role=status]');
            botao.disabled=true;status.textContent='Consultando catálogos e medindo o campo…';
            const old=div.querySelector('#resultado-campo');if(old)old.remove();
            try {
                const dados=new FormData(form);dados.set('catalogo',catalogo);
                const res=await fetch(form.action,{method:'POST',body:dados,credentials:'include'});
                const text=await res.text();
                if(!res.ok)throw new Error(text);
                const doc=new DOMParser().parseFromString(text,'text/html');
                const result=doc.querySelector('#resultado-campo');
                if(!result)throw new Error('Relatório não recebido.');
                div.appendChild(result);
                const arquivo=result.querySelector('a[href*="baixar="]');
                if(arquivo) document.getElementById('baixar-fotometria').href=arquivo.href;
                status.textContent='Concluído.';
            } catch(err){status.textContent=err.message;}
            finally{botao.disabled=false;}
        });
    } catch(err){div.textContent=err.message;}
}
