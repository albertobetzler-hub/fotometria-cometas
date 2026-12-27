# Fotometria semiautomática — versão experimental (20/12/2026)

**Não substituir o deploy de produção sem testes reais com FITS BVR, BV e VR.**
Esta entrega preserva a base do aplicativo e acrescenta seleção semiautomática.

## Mudanças

- Seleção automática de **no mínimo 12** estrelas de comparação, com meta de **20**, `-0.1 < J-K < 1.0`, SNR estimado >= **30 por banda** e distribuição de cor entre cinco faixas.
- Consulta ao 2MASS por campo em uma requisição, com associação angular até 2 segundos de arco e rejeição de J/K não numéricos.
- Detecção de estrelas na imagem de referência; medição de fluxos usando as mesmas posições em todos os FITS já alinhados (sem alinhar novamente).
- Múltiplas regiões de céu: escolhe posições desocupadas, verifica o fundo em todas as bandas e reaproveita as coordenadas.
- Corrigida a cópia manual das coordenadas para outra aba, medindo os fluxos na imagem de destino.
- Correção da astrometria por lista de fontes (`if data is None`) e dimensões de FITS (altura/largura).
- Chave Astrometry.net não aparece mais na URL; é enviada por requisição POST.
- O botão **Reduzir** salva primeiro os dados da sessão, evitando corridas com o salvamento assíncrono.
- Os parâmetros da redução continuam incluindo as equações de Gary e os métodos estatísticos já presentes.
- O backend agora rejeita redução calibrada com menos de 12 estrelas aceitas em J-K.

## Utilização

1. Carregue imagens FITS BVR, BV ou VR com **V obrigatório**, já alinhadas e com mesmo campo. Para mais de um instante, forneça o mesmo número de arquivos por filtro, na ordem temporal correspondente.
2. Use WCS existente ou informe sua própria chave Astrometry.net e resolva a imagem de referência.
3. Defina o raio da abertura. Clique com **obj** no optocentro da imagem de referência e confira o ponto. Você também pode continuar marcando estrelas e céu manualmente.
4. Em **Comportamento do objeto**, escolha **Fixo na imagem** ou **Móvel entre exposições**. No caso móvel, indique **um optocentro em cada imagem V**; o programa aplicará esse centro às bandas da mesma exposição. A posição do objeto não será copiada cegamente entre épocas.
5. O ganho eletrônico é lido automaticamente do FITS (EGAIN ou GAIN com unidade e-/ADU confirmada). Se não estiver disponível, a redução prossegue com uma estimativa de ruído de céu, sem solicitar preenchimento manual.
6. Clique em **Selecionar estrelas e céu automaticamente**. O programa substitui as marcações anteriores **após confirmação**. Confira o resultado nas imagens e na tabela.
7. Clique em **Reduzir**. O aplicativo salva a tabela e produz o arquivo Excel.

## Limitações e validação pendente

- Esta versão passou nos **nove testes numéricos sintéticos de regressão/redução**. Não foi possível executar a interface Flask/Bokeh ou o acesso à rede 2MASS/Astrometry.net no ambiente de montagem, devido à ausência das bibliotecas astronômicas instaláveis e conectividade.
- A escolha de céu em campo contaminado ou com gradientes, centroids em coma assimétrica, mistura de estrelas e efeito de pontos cósmicos precisam de inspeção visual.
- O cálculo de SNR utiliza ganho e ruído de fundo; a expressão considera o ruído de fótons do objeto e o ruído de fundo medido, mas é uma **estimativa**. Sem calibração de ganho confiável, não se deve confiar no limiar SNR. Ajustes instrumentais e avaliação de saturação devem ser validados com FITS reais.
- São ignoradas fontes J/K incompletas e nenhuma transformação é estimada abaixo de 12 estrelas; campos com distribuição de cores muito estreita causam erro explícito.
- Para objetos móveis, o centro precisa ser selecionado uma vez em cada quadro V (por época). Para objetos fixos, uma posição é copiada para todos os quadros alinhados.
- BVR, BV e VR foram exercitados com testes **matemáticos**, mas ainda requerem testes operacionais completos do upload até o Excel em um ambiente com todas as dependências.
- A versão atual ainda representa todas as imagens no navegador, o que pode consumir muita memória em sequências longas. Evite lotes muito grandes no Render Free até que seja implementado processamento sequencial/visualização sob demanda.

## Publicação segura

Manter o aplicativo atual no Render. Criar uma **branch de teste** no GitHub, carregar os arquivos da versão experimental e executar o Render Preview/serviço de teste. Só substituir `main` após conferir resultados numéricos com imagens de referência, principalmente BV e VR.

Executar no ambiente com dependências:

```sh
pip install -r requirements.txt
python -m unittest -v testes_reducao
python app.py
```

Não inserir a chave do Astrometry.net no repositório ou em prints/logs.
