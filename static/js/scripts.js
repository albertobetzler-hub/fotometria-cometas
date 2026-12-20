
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
function source_onchange(cb_obj, radio=null, graficos=null) {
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
                console.log(`Looks like there was a problem. Status code: ${response.status}`);
                return;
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

function send_astrometry(cb_obj, key, source, selected) {
    var entry = source.data;
    var name = `${window.location.pathname}`.split('/')[2];
    name = name + '/' + selected.value.split(':')[1];
    const url = window.origin + '/astrometry_net/'+name
    console.log(url)

    if(key.value==='') {
        cb_obj.label = 'Solução de placa do astrometry.net (sem chave)'
        cb_obj.active = false
        cb_obj.change.emit()
    }
    else {
        cb_obj.disabled = true
        cb_obj.label = 'Solução de placa do astrometry.net (aguarde...)'
        cb_obj.change.emit()
        fetch(url, {
            method: "POST",
            credentials: "include",
            body: JSON.stringify({api_key:key.value, table:entry}),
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
            response.json().then(function (data) {
                console.log(data)
                if(data['message']==='NO') {
                    cb_obj.label = 'Solução de placa do astrometry.net (erro)'
                    cb_obj.disabled = false
                    cb_obj.change.emit()
                }
                else {
                    cb_obj.label = 'Solução de placa do astrometry.net (concluído)'
                    cb_obj.disabled = true
                    cb_obj.change.emit()
                }
            });
        })
        .catch(function (error) {
            console.log("Fetch error: " + error);
        });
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


const add_data = async (source, ref, radio, graficos) => {
    const from = ref.value;
    const to = graficos.tabs[graficos.active].title;
    if(from === to) {window.alert('Selecione outra aba para copiar.');return;}
    const src = source.data;
    const labels = ['ra','dec','x','y','flux','j','k','tipo','banda','sid','colors'];
    const rows=[];
    const seen = new Set();
    for(let i=0;i<src.x.length;i++) {
        if(src.banda[i]===to) seen.add(String(src.sid[i]));
    }
    for(let i=0;i<src.x.length;i++) {
        if(src.banda[i]!==from) continue;
        const id = src.sid[i] === null || src.sid[i] === 'na' || src.sid[i] === undefined ?
             `${src.tipo[i]}:${i}` : String(src.sid[i]);
        if(seen.has(id)) continue;
        seen.add(id);
        const r={};
        for(const k of labels) r[k]=src[k][i];
        r.banda=to; r.sid=id; r.flux=0;
        rows.push(r);
    }
    if(!rows.length){window.alert('Nenhuma coordenada nova a copiar.');return;}
    try {
        // Recalcular fluxos no servidor na banda de destino antes de atualizar a interface.
        const resp=await fetch(`${window.origin}/fluxes`,{
            method:'POST',credentials:'include',headers:{'Content-Type':'application/json'},
            body:JSON.stringify({r: graficos.tabs[graficos.active].child.renderers[1].glyph.radius,
                x:rows.map(r=>r.x),y:rows.map(r=>r.y),flux:rows.map(r=>r.flux),banda:rows.map(r=>r.banda)})
        });
        if(!resp.ok) throw new Error('Falha ao medir os fluxos na banda destino');
        const measured=await resp.json();
        for(let i=0;i<rows.length;i++) rows[i].flux=measured.flux[i];
        const newdata={};
        for(const k of labels) newdata[k]=src[k].slice().concat(rows.map(r=>r[k]));
        carregamentoAutomatico=true;
        source.data=newdata;
        carregamentoAutomatico=false;
        source.change.emit();
        window.alert(`Copiados ${rows.length} pontos para ${to}.`);
    } catch(e) {carregamentoAutomatico=false;window.alert(e.message);}
};


function f(cb_obj,radio,source,r) {
    console.log('Executado');
    cb_obj.label = 'Apertado';
    // cb_obj.active = false; // Se ativer o botão executa duas vezes no onclik
    cb_obj.change.emit();

    console.log('radio', radio);
    console.log('source', source);
    console.log('circulo', r);
}


async function selecionar_automaticamente(source, ref, ganho, movimento) {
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
    if(!window.confirm('Substituir as marcações existentes pelas seleções automáticas em todas as imagens?')) return;
    try {
        const response = await fetch(`${window.origin}/selecionar_automaticamente`,{
            method:'POST',credentials:'include',headers:{'Content-Type':'application/json'},
            body:JSON.stringify({referencia:ref.value,objetos,ganho_manual:ganho.value,movimento:movimento.value})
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
        window.alert(`${output.estrelas} estrelas e ${output.ceu} regiões de céu em ${output.imagens} imagens. Confira e clique em Salvar tabela antes de Reduzir.`);
    } catch(error) {
        carregamentoAutomatico = false;
        window.alert(error.message);
    }
}


async function salvar_e_reduzir(source, base, dirname) {
    const data=make_entry(source.data);
    if(!data.x.length) {window.alert('Marque o objeto e selecione estrelas e céu.');return;}
    try {
        const response=await fetch(`${window.origin}/resultado`,{
            method:'POST',credentials:'include',headers:{'Content-Type':'application/json'},
            body:JSON.stringify(data)
        });
        if(!response.ok) throw new Error('Falha ao salvar medições.');
        window.location.href=base+'reducao/'+encodeURIComponent(dirname);
    } catch(err) {window.alert(err.message);} 
}
