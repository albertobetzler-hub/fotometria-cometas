# Correção da astrometria — versão 12

Base: fotometria-cometas-main (12).zip, commit 9f4e6ca17b46e1c8b131b7c1fa1d7da8547f7221.

## Instalação

Extraia o ZIP na raiz do repositório existente, preservando os caminhos
`static/js/` e `templates/`. Substitua os cinco arquivos de aplicação
(`app.py`, `astrometria_mpc.py`, `metadados_fits.py`, `static/js/scripts.js` e
`templates/astrometria_mpc.html`). O documento de instruções semiautomáticas
também foi atualizado. Adicione o teste e este documento. Não substitua
`centroides_janela.py`, `centroides_gaussianos.py`, as rotinas de redução ou
as dependências. Após o deploy, recarregue a página no navegador.

## Comportamento

- ADES exporta diretamente a WCS: `ra == ra_wcs` e `dec == dec_wcs` para
  os registros com validação concluída; divergências impedem a geração do PSV.
- Gaia DR3 permanece como validação, com movimento próprio, associação
  inequívoca e a mesma rejeição robusta, cobertura e mínimo de seis referências.
- `rms_ra`, `rms_dec` e `rms_fit` agora medem os resíduos sem translação das
  referências retidas. O limite de 1 segundo de arco incide sobre esse RMS,
  podendo mudar a quantidade de imagens validadas.
- `dx`, `dy`, `ra_gaia_diagnostico`, `dec_gaia_diagnostico` e
  `rms_*_gaia_loo` permitem avaliar a translação exclusivamente para
  diagnóstico, sem alterar a exportação.
- O ganho não é solicitado manualmente. EGAIN positivo e finito é aceito;
  GAIN só é interpretado como ganho eletrônico se o comentário confirma
  e-/ADU. Se não houver ganho válido, o ruído de céu é usado como aproximação,
  e os campos rmsRA/rmsDec são omitidos do ADES; o rmsFit continua disponível.
  Os demais requisitos de validação e metadados continuam necessários.
- A solução WCS comum, a janela gaussiana de 1 FWHM, as equações fotométricas
  e a seleção de referências não foram alteradas.

## Conferência

Execute na raiz do repositório:

    python -m unittest -v testes_astrometria_sem_translacao

Seis testes passaram no ambiente de preparação, com NumPy, SciPy e pandas
e interfaces simuladas de FITS/WCS. Foram exercitados o centroide real,
a associação ao catálogo sintético, os resíduos de validação e o PSV.
A sintaxe Python e JavaScript também foi verificada. Não houve teste
com FITS reais, consulta externa ao Gaia ou deploy no Render neste ambiente.

Após repetir os testes com FITS reais, verifique que ra/dec e ra_wcs/dec_wcs
coincidem e que o valor rms_fit corresponde à WCS sem translação. O estado
"Validada" depende também do limite de RMS, cobertura e demais critérios.
