# Redução fotométrica de cometas — versão experimental 0.1

## O que mudou
- Preservados interface Bokeh, fotometria de abertura circular e amostragem de céu em diversas posições com **a mesma abertura**.
- Preservado uso da primeira imagem FITS escolhida como referência WCS e consulta 2MASS; aceitam-se dados BVR, BV, VR.
- Corrigida a fórmula de B na redução BV: deve-se usar **(B-V) padrão**, não (b-v) instrumental, no termo de cor com Tb.
- Cada objeto é calculado contra cada estrela de comparação, com associação entre filtros **por posição x,y** (tolerância 2 pixels), independentemente da ordem das linhas.
- Planilha única: Resumo (média, mediana, s amostral, erro padrão condicional), Estimativas, Coeficientes, Residuos, Referencias e Medicoes.
- Coeficientes via regressão quantílica q=0,5, incluindo número de estrelas, extensão de cores, intercepto, dispersão dos resíduos e jackknife leave-one-out.
- A planilha registra a dispersão das regiões de céu; não se calcula ainda erro fotônico completo, nem componentes sistemáticos do catálogo.
- Condições desta versão: **um cometa por exposição**, ao menos 4 estrelas válidas com -0,1 < J-K < 1 e 3 regiões de céu por banda; recomendadas 15–20 referências e dezenas de regiões de céu.

## Como testar localmente (Windows)
1. Instale Python 3.11, marque Add Python to PATH.
2. Extraia o ZIP. Abra o terminal na pasta que contém app.py.
3. Execute: `py -3.11 -m venv .venv`
4. Execute: `.venv\Scripts\activate`
5. Execute: `python -m pip install -r requirements.txt`
6. Execute: `python -m unittest -v testes_reducao`
7. Execute: `python wsgi.py`
8. No Chrome, abra http://localhost:8001

## Como testar pelo Chrome sem instalar Python no computador (Render gratuito)
1. Crie um **repositório privado** no GitHub e envie os arquivos DESTA pasta para a raiz (app.py, requirements.txt, render.yaml etc.). Não envie FITS reais ou planilhas de dados privados.
2. Em https://dashboard.render.com, escolha **New > Web Service** e conecte o repositório.
3. Configure: Language Python 3; Instance Type **Free**; Build Command `pip install -r requirements.txt`; Start Command `gunicorn --workers 1 --threads 2 --timeout 180 app:app`.
4. Em Environment, defina `PYTHON_VERSION=3.11.11` e `SECRET_KEY` com uma cadeia aleatória longa. Se usar Blueprint (render.yaml), estas opções já estão indicadas.
5. Após deploy bem-sucedido, abra o endereço `.onrender.com` no Chrome.
6. Carregue V e B/R (mesmo telescópio/CCD, alinhadas e recortadas). Referência WCS: digite o nome exato de um FITS ou deixe vazio para escolher a primeira imagem V.
7. Se o cabeçalho não tiver WCS, use a solução astrométrica existente na interface, com sua chave do Astrometry.net.
8. Marque **um cometa**, referências (`src`) e regiões independentes de céu (`sky`) para CADA imagem. Salve a tabela e clique em Reduzir; será baixado `reducao_reformulada.xlsx`.
9. **Baixe os resultados durante a sessão.** O plano Free suspende após 15 min sem acessos e perde arquivos locais ao reiniciar, suspender ou republicar.

## Antes de usar em publicação
- Verificar com imagens reais e dados de referência; os testes automáticos existentes são sintéticos e não testam toda a interface/astrometria nem a implantação em nuvem.
- A calibração BVR é estimada a partir de polinômios em J,K do 2MASS, sem propagar suas incertezas; os coeficientes de Gary estelares não necessariamente representam espectros cometários dominados por linhas de emissão.
- O erro padrão `s/sqrt(n)` mostrado é **condicional**, não um erro fotométrico total, porque as estimativas partilham o fluxo instrumental do cometa e possíveis erros sistemáticos.
- As medições em imagens diferentes devem usar **mesmas coordenadas reais em pixels** após alinhamento; o código rejeita associações ambíguas (tolerância 2 px).
- Para cada exposição, as listas B/V/R devem estar em ordem correspondente.
- O app requer um único objeto marcado `obj` por imagem; múltiplos cometas serão suportados em versão posterior.
- Ferramenta experimental. Não usar para dados sigilosos num serviço web público.
