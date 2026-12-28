# Astrometria adaptativa — correção v13

Base: correção v12 já implantada (astrometria sem translação celeste Gaia e
ganho automático pelo FITS).

## Instalação

Extraia o ZIP na raiz do repositório. Substitua `app.py`,
`astrometria_mpc.py` e `templates/astrometria_mpc.html`. Adicione
`registro_astrometrico.py` e o teste. Não altere outros arquivos.
O teste anterior é incluído, sem mudanças, para permitir a execução da suíte.

Não alteramos o centroide, a fotometria, a seleção de estrelas, o ganho,
os horários, os metadados MPC, as dependências ou o resolvedor principal.
Não há novo campo para o usuário preencher.

## Seleção automática, por imagem

1. Medir os centroides estelares em cada FITS como antes.
2. Usar como referência o FITS que originou o arquivo .solved-wcs da sessão,
   independentemente do filtro.
3. Para outros FITS, emparelhar estrelas comuns com centroides bem sucedidos,
   por vizinhança recíproca inequívoca (raio até 5 px). No mínimo seis
   referências de treino e seis de teste; divisão aproximadamente meio a meio.
   Estimar a translação mediana robusta somente no treino (sem usar o Gaia
   ou o cometa); exigir cobertura do objeto e consenso no treino.
4. Se o registro apresentar RMS de teste <= 0,5 px e não houver tendência
   afim relevante, avaliar o registro composto com a WCS original
   (p_referencia = p_imagem - deslocamento, sem modificar os pixels ou FITS).
   A tendência afim é avaliada no grupo de teste; diferença > 0,5 px,
   melhora de RMS > 0,08 px e > 20% indica geometria não translacional.
5. Comparar os resíduos Gaia-WCS no MESMO conjunto de estrelas reservadas,
   não usadas para estimar a translação (mínimo seis associações retidas).
   A solução registrada precisa ter RMS total e de teste <= 1 arcsec.
   Se a original já é válida, exigir melhora de teste superior a 0,05 arcsec
   e 10%, e melhora do RMS total. Se a original falha, exigir melhora de
   teste positiva, além dos limites de qualidade.
6. Se não houver solução válida ou houver evidência de rotação/escala/
   cisalhamento, tentar solução independente naquele FITS, reutilizando a
   WCS em cache ou chamando SkySolver. Validar com o Gaia na mesma região.
   Preservar a original válida se a independente não demonstrar melhora
   suficiente. Se nenhuma passar, não exportar a imagem em ADES.
   A contingência Seiza da solução inicial permanece inalterada. A exportação
   síncrona não aguarda Seiza; se o SkySolver falhar, o CSV registra o problema.
   Para controlar o tempo no Render, não iniciar nova chamada remota depois
   de 100 s contados do início da exportação; o cache ainda pode ser usado.
7. A WCS selecionada transforma o optocentro e é usada na propagação de
   incertezas e na exportação ADES. A translação Gaia antiga continua apenas
   como diagnóstico; **não** é aplicada à posição exportada.

Parâmetros conservadores acima são decisões da implementação, não limites
universais do MPC. A validação Gaia preserva os critérios anteriores,
incluindo cobertura, rejeição robusta e RMS <= 1 arcsec. Os pares de teste do
registro não entram no ajuste do deslocamento; já a origem da solução externa
pode ter utilizado o próprio catálogo Gaia (não se presume independência
absoluta da validação do resolvedor). Essa escolha não utiliza O−C do alvo.

## Diagnóstico no CSV

- `metodo_wcs`, `motivo_escolha_wcs`, `imagem_wcs_referencia`: decisão.
- `ra_wcs_original`, `dec_wcs_original`, `rms_fit_original`: WCS não registrada.
- `registro_dx_px`, `registro_dy_px`: deslocamento imagem menos referência.
- `registro_n_treino`, `registro_n_teste`, `registro_rms_teste_px`: registro.
- `registro_rms_afim_px`, `registro_tendencia_afim_px`: diagnóstico de geometria.
- `rms_teste_original`, `rms_teste_registrada`, `n_gaia_teste`: comparação das
  mesmas referências Gaia reservadas.
- `rms_fit_registrada`, `rms_fit_independente`, contagens e métricas de teste:
  candidatos quando avaliados.
- `ra_wcs`, `dec_wcs`, `ra`, `dec`, `rms_fit`: solução efetivamente escolhida.
  ADES só é gerado quando os demais requisitos também são cumpridos.
  As posições alternativas de centroide também são projetadas pela WCS escolhida.
- Os campos históricos de translação Gaia e leave-one-out continuam diagnósticos.

## Conferência

    python -m unittest -v testes_astrometria_sem_translacao testes_astrometria_adaptativa

16 testes passaram com NumPy, SciPy, pandas e interfaces FITS/WCS simuladas:
registro em ambos os sentidos, teste reservado, preservação da solução
melhor, não remoção de movimento próprio do alvo, rotação acionando o
resolvedor, falha de resolvedor, orientação da WCS, três filtros com R
como referência, igualdade CSV–ADES e os seis testes anteriores de regressão.

Teste adicional com pixels reais de cca1, cca2 e cca3 (29P):
113 picos estelares comuns detectados independentemente das marcações do app.
Usando o centroide atual e V como referência:

| Filtro | dx (px) | dy (px) | RMS de teste (px) |
| -- | --: | --: | --: |
| B | -0,744 | -0,295 | 0,224 |
| R | +0,811 | +0,292 | 0,197 |

54 pares de treino retidos e 56 de teste em cada filtro.
A validação de seleção no teste local adicional usou catálogo simulado,
não dados Gaia reais. Com Jacobiano local estimado das coordenadas e
centroides da exportação anterior, e as efemérides Horizons já consultadas,
o RMS O−C estimado passou de 1,369 para 0,773 arcsec (aproximação,
não uma nova redução WCS/Gaia). Não houve deploy nem chamada real ao
SkySolver/Gaia neste ambiente; repetir o teste no app para confirmar.
