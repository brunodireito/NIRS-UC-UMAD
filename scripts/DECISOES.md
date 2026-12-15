# Registo de decisões — fNIRS DM e Stroop

## 2026-12-03 — Desenho GLM DM v02 (F-DM.87)

Estado: decidido, a confirmar. Anula as partes
da especificação v1.9 (2026-11-30) sobre o regressor de decisão.

### 1. Omissões
- Omissão = tentativa sem resposta, identificada por 130→150 ≥ 5,9 s (SNIRF) em todas as runs.
- Onde existe CSV do PsychoPy, verificar que a classificação coincide com a ausência de RT.
- Regressor próprio `omissao`, de não-interesse, com a duração observada (~6 s).
- As omissões saem de `decisao` e de `decisao_rt`. Mantêm-se em `video`.
- Sensibilidade: omissões mantidas no regressor de decisão.
- Justificação: o ecrã de decisão fica 6 s em cada omissão; modelar só 1 s deixaria
  5 s sem regressor. As 8 tentativas ≥ 5,9 s coincidem com as 8 omissões do PsychoPy.

### 2. Modulador de RT
- `decisao_rt` = duração 130→150 do SNIRF, centrada na média da run (só tentativas sem omissão), em segundos.
- Não se usa o RT do PsychoPy: correlação 1,000 (n = 944), diferença constante de 0,026 s,
  que desaparece ao centrar. O SNIRF existe nas 102 runs; o CSV falta em 6.
- Centrar torna o modulador ortogonal a `decisao`. O beta de decisão passa a ser a
  resposta ao RT médio da run.
- Sensibilidades: Winsorização do RT, log(RT), variante A_piloto (duração observada).

### 3. Vídeo (fecha F-DM.83)
- Onset em 120, duração 120→130 (vídeo inteiro, com o último fotograma).
- O início do clip coincide com o trigger 120 (diferença < 0,05 s). Sem correção.
- O fim estático não se separa (r = 0,81, VIF 3,7, SE da decisão +86%).

### Correção múltipla (confirma o plano v2.0)
- Holm (m = 2) nos co-primários: beta_video e beta_decisao, HbO, AR40, DLPFC esquerdo e direito.
- FDR de Benjamini–Hochberg na família secundária.
- A nota anterior que dava FDR para tudo (v1.9) fica anulada.

## 2026-12-03 — Validação do módulo (F-REG.02 e F-REG.05)
- `preprocess.py` reproduz os derivados do piloto: erro máximo 0,0 µM nas 4 runs.
- `glm.py` reproduz os ajustes AR40 (A_piloto) do F-DM.69: diferença máxima 2,1e-7 µM.
- Versão do módulo: nirs_pipeline_v1.1_spec_dm_v2.0 (a etiqueta mudou de v1.9 para v2.0 depois da validação; o código numérico não mudou, e o Run All do notebook 12 confirmou os mesmos resultados).

## 2026-12-03 — Piloto DM com o módulo (notebook 20)
- GLM v02 (AR40) nas 4 runs do piloto: posto completo, covariância válida e AR estacionário em todos os ajustes.
- Correlação decisao–decisao_rt < 0,001 (centragem por run).
- Comparação v02 vs A_piloto (78 canais HbO): r = 0,999 (vídeo) e 0,965 (decisão).
- Agregação por ROI: média simples dos canais válidos (provisório); sensibilidade ponderada pelo inverso da variância a decidir antes do lote.

## 2026-12-03 — Piloto DM: épocas (notebook 21)
- Concordância épocas–GLM (24 pontos ROI×run): vídeo HbO r = 0,88 (centrado por run: 0,88); decisão HbO r = 0,73 (centrado: 0,20).
- Leitura: no vídeo há acordo regional; na decisão o acordo vem sobretudo da componente comum à run.
- Limitação confirmada: baseline da decisão = último segundo do vídeo, ainda dentro da resposta ao vídeo. A queda de HbO após o fim do vídeo aparece como resposta negativa de decisão (sub-002 run 1).
- Sub-002 run 1 e sub-001 run 2: HbO e HbR a mover-se no mesmo sentido em várias ROI (compatível com componente sistémica; sem SSR). Sinalizado para QC; sem exclusões.
- GLM é a medida de referência para a fase de decisão; épocas como complemento com a limitação declarada.
- A discutir com o Professor: sensibilidade com baseline pré-vídeo na decisão.

## 2026-12-03 — Auditoria dos dados brutos (notebook 10)
- Coorte analítica: 51 participantes (excluídos sub-014, sub-023, sub-032 nas duas tarefas).
- DM: 102 runs com SNIRF e CSV; 10 tentativas por run; 8 omissões; único desvio crítico: sub-015 run 1 (6 tentativas completas; incluída com sensibilidade sem a run).
- Stroop: 54 participantes × 2 runs, todas com SNIRF e CSV; blocos de 10,0 s com intervalo de 25,51 s; único desvio: sub-024 run 1 (sem marcadores; exclusão principal, reconstrução só como sensibilidade).
- Desvios sem regra: 0.

## 2026-12-03 — Fisiologia do piloto DM (notebook 22)
- Auxiliares SNIRF (GSR, FC, PPG, SpO2) das 4 runs batem com F-DM.37A; preparação temporal (GSR reamostrado, FC última observação) equivalente a F-DM.39B.3.
- Médias de janela (baseline −1 a 0 s; vídeo 5-15 s, decisão 3-11 s): GSR desce no vídeo e sobe na decisão nas 4 runs; FC com o mesmo sinal, mas fraca.
- O sub-002 run 1 não se distingue das restantes nas médias de GSR/FC. A hipótese de componente sistémica não é confirmada nem excluída; GSR/FC como sensibilidade no GLM mantêm-se.
- Limitação: baseline do vídeo pode conter recuperação do GSR da decisão anterior; n = 2, descritivo.

## 2026-12-03 — Stroop piloto: pré-processamento e GLM (notebook 30)
- `preprocessar_run` (módulo DM, sem alterações) reproduz os resumos do 3.c1 nas 4 runs (pares maus 9/6/8/8, longos válidos 19/19/20/20, curtos válidos 0/3/0/0, 56 canais).
- GLM Stroop v0.1: HRF SPM, deriva cosine 0,005 Hz (regra: maior intervalo da mesma condição 76,5 s → corte 0,0065 Hz), AR40, sinal sem filtro hemodinâmico. Resíduos quase brancos (pico ACF mediano 0,049–0,073).
- Contraste Incongruente − Congruente por canal calculado em `ajustar_canais(contrastes=...)`. Piloto n = 2, descritivo, sem interpretação do efeito.
- Sensibilidades: duração PsychoPy desprezável; deriva 0,01 Hz e HRF Glover alteram o contraste (HRF mais). Reportar SPM e Glover no desfecho primário do lote.
- sub-001 run 1: HbO↓ e HbR↑ na touca inteira; hipótese de componente sistémica, a verificar com GSR/FC (notebook 32).

## 2026-12-04 — Stroop piloto: épocas por bloco (notebook 31)
- Módulo `epochs_stroop.py`, separado do `epochs.py` do DM (que depende das tentativas 120/130/150). Baseline −1 a 0 s, janela 5–15 s, sinal 0,01–0,5 Hz, época −5 a +24 s, sem rejeição. 10 épocas por run (5 + 5), sem perdas.
- Concordância épocas–GLM (78 canais-run), HbO: congruente r = 0,835, incongruente r = 0,820, contraste r = −0,114 (centrado por run 0,408). As condições concordam; o contraste por run é dominado por ruído.
- Sensibilidade da baseline (−5 a 0 s contra −1 a 0 s): mediana |Δ| HbO 0,05–0,17 µM. Baseline de −1 a 0 s mantida por pré-especificação (DM); GLM é a referência.
- Curvas sem ROI. No sub-002 run 1, HbO↑ e HbR↑ nas duas condições (padrão não canónico); hipótese sistémica a testar nos notebooks 32 e 34.

## 2026-12-04 — Stroop piloto: fisiologia por bloco (notebook 32)
- `physio_stroop.py` reutiliza `physio.py` (DM, sem alterações). Leitura e grelha iguais ao 3.c1 (4000/3823/3938/3691 amostras); marcadores 1 e 2; diferenças MNE-SNIRF ≤ 1,8e-7 s; preparação 125/3072, 1–2 amostras fora de cobertura.
- Validade: 40/40 blocos com GSR e FC válidos; as 4 runs têm FC e GSR (≥ 3 blocos por condição). SpO2 com mínimos de 75–80% em duas runs; PPG e SpO2 só inventariados.
- Médias de janela (5–15 s, baseline −1–0 s): sem resposta autonómica específica de condição (diferença incong. − cong. com sinais mistos, dentro do DP entre blocos). FC desacelera 2,5–4,5 bpm nas duas condições no sub-001. Um bloco (sub-001 run 2, bloco 4: +3,4 µS) domina a média incongruente de GSR; no lote usar mediana entre blocos e mostrar blocos individuais.
- Hipótese sistémica do sub-001 run 1 (efeito de condição): nem apoiada nem afastada.

## 2026-12-04 — Stroop piloto: sensibilidade com GSRz e HRz (notebook 34)
- Replica F-DM.39C/40B: z-score por run (ddof = 1), sem atrasos, detrending nem ortogonalização, AR40 estimado por desenho, mesmas amostras e canais. Referência na cobertura comum igual à do notebook 30 (|Δ| mediano ≤ 0,0005 µM).
- Desenhos de posto completo e VIF < 1,5; condicionamento normalizado 3,2–3,6 em três runs e 9,9 no sub-001 run 1 (caso análogo no DM, mantido). Resíduos com pico da ACF equivalente (≈ 0,05–0,075).
- Efeito no contraste HbO: |Δ| mediano 0,006–0,045 µM (máximo 0,12), 0–4 inversões por run, razão SE 0,90–0,97; HbR desprezável. Sensibilidade menor do que na decisão do DM.
- O padrão global do sub-001 run 1 não é explicado por GSR e FC. A sensibilidade maior no sub-001 run 2 coincide com o pico de GSR do bloco 4 (hipótese; GSR e FC não foram separados).
- Fisiologia como sensibilidade pré-especificada; primário sem GSR e FC (decisão D3 do DM). SSR por avaliar com os canais curtos de todas as runs.

## 2026-12-04 — QC do SCI em lote (notebook 35), DM e Stroop, 51 participantes
- Regra igual à Etapa 4 do 3.c1. Piloto reproduzido (dif. SCI dos curtos ≤ 4,8e-5; longos válidos e curtos elegíveis iguais). 204 runs, 0 erros, 28 pares (20 longos + 8 curtos) em todas.
- Pares longos válidos por run: DM mínimo 14, mediana 20; Stroop mínimo 15, mediana 20. Nenhuma run < 12 nem < 10: a regra de run processável não exclui nenhuma run.
- Curtos elegíveis (SCI ≥ 0,7): DM em 3 de 102 runs, Stroop em 7 de 102. 7 de 51 participantes têm algum curto elegível (44 nenhum). SCI mediano dos curtos ≈ 0,03; fração com SCI ≥ 0,7/0,5/0,3: DM 1,0/3,3/7,4%, Stroop 2,6/4,7/9,3%.
- Proposta: SSR não viável como sensibilidade (cobertura de 3–7% das runs, concentrada em poucos participantes; ausência não aleatória). Fisiologia como sensibilidade: GSRz e HRz (F-DM.40B, notebook 34). Causa do SCI baixo nos curtos por esclarecer (célula 8).
- Diagnóstico dos curtos: os 8 pares falham de forma semelhante (elegíveis 0–2,5% por par; SCI mediano 0,016–0,035). Curtos não elegíveis: intensidade média mediana 0,077 (elegíveis 0,335), CV mediano 37% (longos 2,8%) e fração cardíaca ≈ 0,37 (≈ espetro plano). Compatível com sinal no limite do ruído e sem pulsação coerente; saturação improvável. Unidades dos detetores curtos podem diferir dos longos (comparação absoluta de intensidade cautelosa).
- Elegibilidade varia entre tarefas na mesma sessão (sub-005: 7 curtos elegíveis no Stroop, 0 no DM). Só 6 runs de 4 participantes têm ≥ 2 curtos elegíveis. SSR não viável como sensibilidade; limiar de 0,7 mantido (relaxar tornaria o regressor ruído).
- Sinal bruto (Stroop run 1, sub-002 e sub-005): par curto S1_D8 com intensidade média 0,006–0,059 (longo S1_D1: 492–735), CV de 52% (sub-002) e 363–377% (sub-005), espetro plano sem pico cardíaco; longo com pico a ~1 Hz e CV de 1,3–3,1%. Sem saturação (1 amostra no máximo e 1 no mínimo); sem quantização grosseira no sub-002 (3473 valores únicos em 3938). No sub-005 o par tem 437–535 valores únicos em 4279, perto do piso, com um transiente isolado a ~72 s. O par S1_D8 do sub-005 provavelmente não é elegível (não verificado). Causa (configuração ou ganho dos detetores curtos contra contacto) por esclarecer.

## 2026-12-07 — QC fisiológico em lote (notebook 36) e registo de anomalias
- Auditoria de 204 runs (51 elegíveis × 2 tarefas × 2 runs), qc_fisio v0.2. GSR e PPG `ok` em todas. HR: o dispositivo escreve 511 quando não calcula. HR fora de `ok` em 11 runs (DM 7, Stroop 4) de 6 participantes (sub-005, 015, 020, 042, 047, 051).
- Emenda v0.1 → v0.2 antes de qualquer análise de HR, cega ao grupo: inválido = fora de 40–180 bpm (inclui 511); congelado = constante ≥ 60 s (antes 30 s, falsos positivos em HR baixo e pouco variável); saltos > 20 bpm só como métrica.
- Emenda à regra de janela do HR (DM e Stroop, physio v0.2): válida só sem amostras inválidas entre −1 s e o fim da janela (Stroop −1 a +15 s; DM vídeo −1 a +15 s e decisão −1 a +11 s) e, no DM, sem sobreposição com HR congelado ≥ 60 s (só sub-051 DM run 1; no Stroop nenhuma run tem HR válido congelado). Antes: ≥ 80% da janela com 40–180 bpm. Motivo: a média de janela incluía os valores inválidos. A media_janela da FC inválida passa a NaN; a média original fica em media_janela_bruta.
- Sensibilidade GSRz+HRz: entra a run `ok`, ou `parcial` com ≥ 95% válido, lacunas ≤ 5 s (interpoladas) e sem congelado. Resultado: DM 95 runs (49 participantes), Stroop 98 runs (50 participantes). A função physio.reparar_hr_lacunas_curtas ainda não está ligada ao regressor HRz; só afeta sub-047 Stroop run 1.
- sub-042: HR falha na run 1 das duas tarefas; PPG intacto. sub-047 Stroop run 1: 511 durante 2,7 s a ~185 s, entre blocos, sem falha no final no SNIRF (nota de recolha por confirmar contra o WINGS). sub-015 DM run 1: NIRS interrompido (362 s); GLM e épocas só com as 6 tentativas completas; comportamento com as 10. sub-024 Stroop run 1: sem marcadores e sem .tri (única run sem .tri em 204); excluir fNIRS e fisiologia, sem reconstrução.
- Ficam sem efeito os scripts em lote antigos com listas de exclusão por participante (SUJEITOS_SEM_HR).
- Registo: registo/registo_anomalias.csv (19 linhas), gerado pelo notebook 36.
- Substitui a nota de 2026-12-03 sobre o sub-024 (reconstrução como sensibilidade): sem .tri e sem referência independente de relógio, a reconstrução não é possível; a run 1 do Stroop fica excluída de fNIRS e fisiologia.
- Verificação com physio v0.2 e physio_stroop v0.2: o piloto reproduz-se. Notebook 22: n = 10 por fase e sinal, mesmas médias e DP. Notebook 32: 40/40 blocos válidos, mesmas médias e diferenças entre condições.

## 2026-12-09 — Conferência das notas de recolha e lote Stroop (teste no piloto)
- HR no ficheiro WINGS vs auxiliares do SNIRF: sub-047 Stroop run 1 tem 2,7 s de HR inválido (185,2 a 187,9 s) e os últimos 30 s válidos; a nota de recolha "falhou no final" não se confirma. sub-042 Stroop run 1: sem HR válido entre 127,6 s e o fim (224,8 s), 91,8% inválido; run 2: lacuna de 26 s (128,0 a 154,3 s). Ambos coincidem com o SNIRF.
- sub-042: HR em falha ou parcial em 3 de 4 runs (DM run 1 e Stroop run 1 em falha, Stroop run 2 parcial; DM run 2 ok). PPG com pico cardíaco claro em todas as runs (razão cardíaca ≥ 3365): falha do HR calculado pelo dispositivo, não do PPG em bruto. SpO2 com mínimo de 73% nas runs 1. Entra na sensibilidade GSRz+HRz só o DM run 2.
- sub-015: HR parcial no DM run 1 e run 2 (lacunas de 61 s e 69 s) e no Stroop run 1 (25 s); Stroop run 2 ok. SpO2 anormal no DM run 1 (mínimo 59%). Entra na sensibilidade GSRz+HRz só o Stroop run 2.
- O critério do PPG (razão cardíaca ≥ 10) não discrimina (mínimo observado 3365). PPG e SpO2 ficam só inventariados.
- Lote Stroop (nirs_pipeline_lote_v0.1), teste no piloto: 4 runs, 0 falhas, 0 anomalias sem registo; pares maus 9/6/8/8, longos válidos 19/19/20/20, curtos válidos 0/3/0/0, 40/40 blocos fisiológicos válidos, ajustes válidos. Variantes do GLM: SPM com deriva 0,005 Hz (primário), Glover 0,005 Hz e SPM 0,01 Hz.

## 2026-12-09 — Lote DM com os módulos: teste de regressão contra o lote de 2026-12-03 (F-DM.75)
- Critério fixado antes de ver os resultados: diferença máxima de cada beta inferior a 1% do erro-padrão do legado (relSE < 0,01).
- 5 runs (piloto e sub-015 run 1), 196 canais, GLM v02 AR40: maior relSE 0,0020 (decisao_rt, sub-002 run 2, S8_D7 HbR), 0,0015 na decisão, 0,0002 no vídeo e 3e-6 na omissão. Mediana das diferenças absolutas de 1e-8 a 7e-6 µM.
- As diferenças maiores concentram-se no sub-002 run 2, em canais HbR fora das ROI (S8_D6 e S8_D7); causa não identificada, compatível com sensibilidade numérica da estimação AR40. Sem efeito sobre as inferências.
- Aceite. A comparação repete-se nas 102 runs no lote completo com o mesmo critério.

## 2026-12-09 — Lote Stroop completo (nirs_pipeline_lote_v0.1): anomalias detetadas
- 102 runs; fNIRS (GLM e épocas), HR e GSR por bloco e sensibilidade GSRz+HRz (98 runs). Conjunto de tabelas oficial: o gerado após o passo seguinte (substitui o de 20261209_083934).
- sub-050 run 1: gravação começa 3,7 s antes do bloco 1; épocas com tmin = -1 s (só baseline -1 a 0 s; sem sensibilidade de -5 a 0 s para essa run). GLM normal.
- Regra a priori de validade do ajuste (cega ao grupo): válido se cov_ok e ar_estacionario; os inválidos saem da agregação por ROI, por canal e run, sem excluir a run. Coluna ajuste_valido nas tabelas do GLM e da sensibilidade.
- sub-036 run 2: S6_D4 HbR e S6_D6 HbR (frontopolar direito) com AR não estacionário e ACF residual elevada (pico até 0,82); HbO dos mesmos pares válido.
- SpO2 anormal em sub-005 run 2 e sub-041 run 1: só informativo (sinal não usado).

- Lote Stroop final: ajustes excluídos por variante (de 3874): spm_0.005 15 (0,39%), glover_0.005 17, spm_0.01 15; 47 ajustes no total, em 4 runs (sub-007 run 2: 13 canais e 37 ajustes; sub-036 run 2: 3 canais; sub-036 run 1 e sub-051 run 2: 1 canal cada). Nenhuma run perde a validade da ROI por esta regra. Conjunto de tabelas oficial: o gravado após esta regra (substitui 20261209_083934 e 20261209_131651).

## 2026-12-09 — Plano a priori da comparação de grupos (Stroop): proposta a confirmar
Estado: fixado antes de qualquer saída com rótulos de grupo. Adapta o plano v2.0 do DM.
- Grupos: A (n = 28, federados em modalidades coletivas) vs C (n = 23, não federados). Exploratório, família própria: AB (n = 22) vs C.
- Unidade de análise: participante; runs 1 e 2 com pesos iguais; um participante com uma só run válida contribui com essa (dados em falta tratados como aleatórios).
- Desfecho primário: contraste Incongruente − Congruente em HbO, GLM variante SPM com deriva 0,005 Hz, só ajustes utilizáveis. ROI DLPFC esquerdo (S1_D2, S3_D2, S4_D2) e direito (S4_D5, S6_D5, S7_D5); ROI válida com pelo menos 2 canais utilizáveis; valor da ROI = média simples dos canais utilizáveis. Co-primários: esquerdo e direito, correção de Holm (m = 2).
- Modelo: misto linear, beta ~ grupo × hemisfério (codificação soma) + run + idade + sexo, com efeito aleatório de participante; mesmo modelo do DM sem a covariável de RT. Reportar efeito de grupo com IC 95% e tamanho de efeito.
- Secundários (FDR de Benjamini–Hochberg): ROI frontopolar e IFG; HbR; beta de cada condição; médias de janela por bloco (5 a 15 s, baseline −1 a 0 s); HR e GSR por bloco; comportamento.
- Curvas: média dos canais utilizáveis da ROI, por bloco, baseline −1 a 0 s; média entre blocos e runs, depois entre participantes (± erro-padrão). Descritivas, sem testes ponto a ponto; a inferência é a do GLM.
- Sensibilidades: HRF Glover; deriva 0,01 Hz; GSRz+HRz; excluir os 6 de "outras coletivas" no contraste A vs C; AB vs C.
- Nenhuma ROI, janela, variante ou limiar muda depois de ver resultados por grupo; qualquer alteração fica registada com data, motivo e versão.

## 2026-12-09 — Mapas por canal (exploratório) A vs C (Stroop)
Estado: fixado antes de abrir os mapas com o pipeline novo. Rastreio exploratório; não substitui a análise primária por ROI.
- Dados: betas do GLM (SPM, deriva 0,005 Hz), só ajustes utilizáveis; um valor por participante e canal = média das runs utilizáveis; HbO principal e HbR complementar; desfechos Congruente, Incongruente e contraste Incongruente − Congruente.
- Teste: t de Welch bilateral, A (n = 28) vs C (n = 23), por canal (20 canais longos); mínimo de 10 participantes por grupo, abaixo disso a célula fica sem teste.
- Correção: FDR de Benjamini–Hochberg entre os 20 canais, separadamente por desfecho e cromóforo; Holm reportado em paralelo. Sem covariáveis (idade e sexo entram só no modelo misto por ROI).
- Reportar sempre a diferença A − C com IC 95% e g de Hedges, não só p.
- Os mapas por canal não entram nos testes confirmatórios.

## 2026-12-09 — Mapas por canal A vs C (Decision Making), exploratório
Estado: fixado antes de abrir os grupos do lote DM. Segue o plano de análise v1.8; não substitui a análise primária por ROI (DLPFC bilateral, fase de decisão).
- Dados: betas do GLM (SPM, deriva 0,005 Hz), só ajustes utilizáveis; um valor por participante e canal = média das runs utilizáveis; desfechos Vídeo e Decisão, estimados separadamente; HbO principal, HbR e HbD (HbO − HbR) complementares.
- Teste: Welch bilateral, A (n = 28) vs C (n = 23), 20 canais longos; mínimo de 10 participantes por grupo; FDR de Benjamini–Hochberg entre os 20 canais, família própria por fase e cromóforo; sem covariáveis.
- Runs incompletas: sub-015 run 1 e sub-012 run 2 incluídas como no plano; sensibilidade sem elas.
- Reportar diferença A − C com IC 95% e g de Hedges.

## 2026-12-09 — Lote DM (102 runs) fechado
- Código: commit eb73657, sem alterações por gravar. Versões: lote nirs_pipeline_lote_v0.1, preprocess nirs_pipeline_v1.1_spec_dm_v2.0, GLM nirs_pipeline_glm_v1.0_dm_v02.
- 102/102 runs concluídas em 27,1 min; nenhuma run com erro; nenhuma anomalia sem registo.
- Comparação com o lote de 2026-12-03: 3918 ajustes comparados, sem ajustes só no novo ou só no legado. Diferença máxima absoluta dos betas: decisão 1,0e-3 µM, decisão com RT 2,4e-3 µM, vídeo 2,9e-5 µM, omissão 5e-6 µM. relSE máximo 0,0021 (decisão com RT), abaixo do critério de 0,01.
- Fluxos incluir/parcial/excluir: fnirs_glm 101/1/0; fnirs_epocas 101/1/0; comportamento 102/0/0; fisio_gsr 101/1/0; fisio_hr 95/6/1; sens_gsr_hr 95/0/7.
- Ficheiros: lote_dm_*_20261209_201421 em 08_Processamento_DM_N51/checkpoints.

## 2026-12-10 — Curvas por ROI A vs C (Decision Making), descritivo
Estado: fixado antes de abrir as curvas por grupo; segue a análise por epochs do plano v1.8, com o mesmo estatuto do GLM.
- Entrada: sinal filtrado 0,01–0,5 Hz do pipeline do lote DM; só canais com ajuste utilizável na variante v02; ROI válida com o mínimo de pares do estudo (rois.MIN_VALIDOS).
- Épocas: vídeo alinhado ao marcador 120 (janela de análise 5–15 s) e decisão alinhada ao 130 (janela 3–11 s); baseline de 1 s antes do evento; curva por run = média das tentativas; omissões excluídas da decisão e mantidas no vídeo.
- Participante = média com pesos iguais das runs; grupo = média ± erro-padrão entre participantes; A (n = 28) vs C (n = 23).
- Descritivo: sem testes ponto a ponto; HbO, HbR e HbD (HbO − HbR); ROI DLPFC esquerdo e direito em destaque.
- Limitações: o baseline da decisão é o último segundo do vídeo (resposta do vídeo ainda ativa); o baseline do vídeo pode conter resposta residual da tentativa anterior.

## 2026-12-10 — ROI por ROI A vs C (Stroop e Decision Making), betas do GLM
Estado: registado antes de abrir os resultados por ROI. Decidido depois de os mapas por canal (20 canais) não mostrarem nenhum canal significativo após FDR nas duas tarefas e depois de ver as curvas por ROI do DM. Estas circunstâncias ficam declaradas.
- Dados: betas do GLM (Stroop SPM 0,005 Hz; DM v02, AR40), só ajustes utilizáveis. ROI de cada run = média dos canais utilizáveis, válida com o mínimo de pares (rois.MIN_VALIDOS); participante = média das runs.
- ROI: DLPFC, frontopolar e frontal inferior, esquerdo e direito (6), e DLPFC bilateral (média E e D, só quando ambos válidos).
- Família confirmatória (plano v1.8): DLPFC bilateral, HbO e HbR, A vs C, por fase (DM) ou desfecho (Stroop); Holm com m = 2. A hipótese primária do Stroop (contraste Incongruente − Congruente) está por confirmar com o orientador.
- Família secundária: as 6 ROI hemisféricas, por fase/desfecho e cromóforo; Holm com m = 6; BH reportado em paralelo.
- HbD: exploratório, 6 ROI, por fase/desfecho.
- Modelo: diferença A − C ajustada para idade e sexo (OLS sobre o beta do participante), IC 95 %; Welch não ajustado em paralelo; g de Hedges.
- Não se escolhem janelas, ROI ou variantes a partir das curvas ou dos resultados. Qualquer alteração fica registada com data e motivo.

## 2026-12-15 — Registo de execução: curvas e análise por ROI (Stroop e Decision Making)
Estado: registo de factos; sem interpretação. A análise por ROI foi decidida depois de os mapas por canal (20 canais) não mostrarem nenhum canal significativo após FDR e depois de ver as curvas descritivas do DM (ver entrada de 2026-12-10).

Execuções
- Curvas DM por run (notebook 45, commit ce9eb0d): 102 runs, 51 participantes, 0 falhas; ficheiro lote_dm_curvas_roi_20261210_073801.csv.
- Curvas e figuras DM por grupo (notebook 46, commit 3ae063b): A n = 28, C n = 23; pasta dm_curvas_A_vs_C_20261210_074240.
- Análise por ROI e mapas (notebook 47, commit [hash]): pasta roi_A_vs_C_20261210_224335. Betas do GLM (Stroop spm_0.005; DM v02), ROI = média dos canais utilizáveis, participante = média das runs; diferença A − C ajustada para idade e sexo (OLS), Welch e g de Hedges em paralelo.

Famílias de testes (Holm; BH em paralelo)
- Confirmatória: DLPFC bilateral, HbO e HbR, por desfecho (Stroop: Congruente, Incongruente, Contraste; DM: Visualização, Decisão): 10 testes, Holm com m = 2 por desfecho.
- Secundária: 6 ROI hemisféricas, HbO e HbR, por desfecho e cromóforo: 60 testes, Holm com m = 6.
- Exploratória: HbD nas 6 ROI: 30 testes.

Resultados
- Confirmatória: nenhum teste com p < 0,05 (menor p ajustado = 0,13: Stroop Contraste, HbR). DM, Decisão, HbO: Δ A − C = +0,247 µM (IC 95 % −0,081 a +0,575), p = 0,137, p Holm = 0,273, g = 0,40 (n = 23 e 22); HbR: p = 0,88. DM, Visualização: p = 0,95 (HbO) e 0,72 (HbR).
- Secundária: 1 teste com p < 0,05 sem correção e com p Holm < 0,05: IFG esquerdo, Stroop, Contraste, HbR (Δ = −0,017 µM, IC 95 % −0,029 a −0,005; p = 0,0072; Holm = 0,043; g = −0,80). ROI de um único canal (S1_D1); o Holm foi aplicado só dentro da família de 6 ROI, não entre as 10 famílias secundárias. Tratado como achado exploratório, não confirmado. O teste seguinte tem p = 0,0504.
- Exploratória (HbD): nenhum teste com p Holm < 0,05 (menor = 0,45).

Controlo de qualidade registado
- DM: a correlação temporal média HbO × HbR por ROI foi positiva (0,29 a 0,65 nas ROI do DLPFC), o que contraria a direção esperada em respostas neurovasculares. Diagnóstico no Stroop e sensibilidade com GSR e FC: pendentes.

Pendente
- Diagnóstico HbO × HbR no Stroop; sensibilidade com GSR e FC; sensibilidades do plano (AR20, sem o sub-015 run 1, sem as 6 "outras coletivas", sem canais de 45 mm, AB vs C); registos manuais do notebook 36; correlação cérebro-comportamento (a declarar antes de correr).

## 2026-12-15 — Sensibilidades e controlos da análise ROI A vs C (notebook 48)
Estado: análises de robustez decididas depois de ver a análise ROI por ROI (2026-12-10). Descritivas; sem correção de múltiplos testes; não alteram as famílias confirmatória, secundária e exploratória já registadas.
Código: notebook 48_sensibilidades_A_vs_C.ipynb, commit [hash]; pasta de saída [pasta sensibilidades_A_vs_C_AAAAMMDD_HHMMSS]. Entradas: lote_dm_glm_fits_20261209_201421.csv (v02), lote Stroop (spm_0.005), demografia 01_Dataset_Demografia_MIQ-3_Comportamentais.xlsx. Medida: diferença A − C ajustada por idade e sexo, DLPFC bilateral, salvo indicação.

1. Correlação HbO × HbR (curvas, 0–15 s): positiva em ambas as tarefas e em todas as ROI (DM: média 0,22 a 0,60; Stroop: 0,11 a 0,45), com 8 a 51 % dos participantes com correlação negativa. Limita a interpretação do HbR.
2. GSR e FC no GLM: elegibilidade Stroop 98/102 runs (sem sensibilidade: sub-015 run 1, sub-024 run 1, sub-042) e DM 95/102 (sub-005, sub-015 sem sensibilidade; sub-020 r1, sub-042 r1, sub-051 r1 excluídas). Variação aumentada − referência ≤ 0,004 µM (HbO, exceto DM Decisão: −0,017) e ≤ 0,001 µM (HbR); sinal mantido em 9 de 10; aumentada dentro do IC da referência em 10 de 10. DM Decisão HbO: +0,247 (primária, n = 45), +0,166 (referência refitada, n = 43), +0,149 µM (aumentada); decomposição: participantes −0,079, fatia de amostras −0,002, GSR e FC −0,017.
3. Influência individual (DM Decisão HbO): leave-one-out +0,159 a +0,284 µM; sem sub-015 (A, beta +1,415) +0,185; sem sub-005 e sub-015 +0,184 (IC 95 % −0,127 a +0,495; p = 0,238). Médias dos betas: A +0,080 µM (DP 0,50; n = 23), C −0,141 µM (DP 0,58; n = 22).
4. Sem sub-015 run 1: DM Decisão HbO +0,247 → +0,233 µM (p 0,136 → 0,145); Stroop Contraste HbO +0,010 → +0,018 µM; restantes variações ≤ 0,005 µM.
5. AB vs C (AB n = 22, C n = 23; as 6 "outras coletivas" excluídas): DM Decisão HbO +0,223 µM (p = 0,201; n = 39); Stroop HbO sem direção estável (−0,026 a +0,016 µM). Em 70 testes por ROI, 1 com p < 0,05 não corrigido: IFG direito, Stroop Contraste HbO (+0,095 µM; IC 95 % 0,008 a 0,182; p = 0,033). IFG esquerdo Stroop Contraste HbR: −0,017 µM (p = 0,007; n = 51) em A vs C e −0,012 µM (p = 0,060; n = 45) em AB vs C.
6. Sem canais de 45 mm (S3_D2 e S6_D5, ambos no DLPFC): DM Decisão HbO +0,155 µM (n = 39); primária nos mesmos 39 participantes +0,144 µM. A queda vem sobretudo da perda de 6 participantes com ROI inválida.
Leitura: nenhuma sensibilidade altera o padrão de ausência de diferenças confirmadas; achados do IFG tratados como exploratórios.
Pendente: AR20 (exige parâmetro `modelos` em lote.py; GLM por defeito AR40); registos manuais do notebook 36; comportamento e fisiologia como resultados próprios; correlação cérebro-comportamento (a declarar antes de correr).

## 2026-12-15 — QC fisiológico v0.2 (notebook 36)
Regras (nirs_pipeline_qc_fisio_v0.2, cegas ao grupo; sinalizam, não excluem): HR inválido = fora de 40–180 bpm (inclui o código 511 do dispositivo); HR congelado = constante ≥ 60 s. Alteração face à v0.1 (constante ≥ 30 s; saltos > 20 bpm): feita depois de ver o resultado da v0.1 mas antes de qualquer análise de HR, por dar falsos positivos em HR baixo e pouco variável (por exemplo, sub-050, mediana de 46 a 49 bpm). Critério fisiológico, não baseado em desfecho.
Resultado: HR ok em 95 de 102 runs no DM e 98 de 102 no Stroop; GSR ok em todas; SpO2 anormal em 3 (DM) e 2 (Stroop) runs; PPG ok em todas. Participantes com HR fora de "ok": A 4 de 28, C 2 de 23 (descritivo).
Ocorrências comunicadas: sub-042 (falha de HR nas runs 1 de DM e Stroop; Stroop run 2 parcial), sub-047 (Stroop run 1 reparável, 511 bpm durante ~2,7 s), sub-015 (511 bpm nas runs 1 e 2 do DM e no Stroop run 1).
Elegibilidade da sensibilidade GSR e FC: DM 95 runs (49 participantes); Stroop 98 runs (97 elegíveis mais 1 reparável; sub-024 run 1 sem fNIRS). Confirmado que a sensibilidade usou estas runs. Registo central: 19 linhas (8 manuais e 11 de auditoria).

## 2026-12-15 — Comportamento e fisiologia A vs C (notebook 49): plano a priori
Estado: fixado antes de abrir resultados por grupo. Família secundária do plano de 2026-12-09 (HR, GSR e comportamento). Descritivo.
Fisiologia (tabelas do lote: DM fisio_janelas, Stroop fisio_blocos; physio v0.2, HR inválido = NaN):
- Valor = média de janela relativa ao baseline de −1 a 0 s (DM: vídeo 5–15 s, decisão 3–11 s; Stroop: 5–15 s). GSR em µS, HR em bpm.
- Só tentativas ou blocos válidos (DM: valido; Stroop: gsr_valido e hr_valido). Por run, fase ou condição e sinal: mediana das tentativas ou blocos válidos, com mínimo de 3. Participante = média das runs válidas.
- Desfechos: DM fase (vídeo, decisão) × sinal (GSR, HR) = 4; Stroop (Congruente, Incongruente, Incongruente − Congruente) × sinal = 6. Sem filtro adicional por HR_estado_sens.
Comportamento (01_Dataset_Demografia_MIQ-3_Comportamentais.xlsx, 51 participantes; sub-024 Stroop run 1 incluído, sem dependência do fNIRS):
- Acertos (%): média de R1 e R2 (Acc_Perc). TR: média de respostas corretas das duas runs (RT_Medio_Total_seg). Contagens totais como complemento. Por tarefa: 4 desfechos.
Modelo: diferença A − C ajustada para idade e sexo (OLS), IC 95 %, g de Hedges; Welch em paralelo; medianas e intervalo interquartil por grupo. FDR de Benjamini–Hochberg por família (fisiologia: 10 testes; comportamento: 4).
Sem janelas, sinais, limiares ou mínimos alternativos depois de ver os resultados por grupo. O efeito de congruência no TR do Stroop fica fora (não há TR por condição nas tabelas do lote nem no Excel).

## 2026-12-15 — Resultados: fisiologia e comportamento A vs C (notebook 49)
Estado: registo de factos; sem interpretação. Plano de 2026-12-15 ("Comportamento e fisiologia A vs C"). Código commit c35d462; pasta fisio_comportamento_A_vs_C_20261215_120042. A n = 28, C n = 23 em todos os testes.
Fisiologia (10 testes; BH): nenhum com q < 0,05 (menor q = 0,263). DM vídeo, FC: A − C = −0,78 bpm (IC 95 % −1,49 a −0,07; p = 0,033; g = −0,59). DM vídeo, GSR: +0,137 µS (IC −0,002 a +0,276; p = 0,053; g = 0,56). DM decisão: GSR −0,101 µS (p = 0,133), FC +0,18 bpm (p = 0,536). Stroop: todos os p ≥ 0,38 (contraste GSR p = 0,70; contraste FC p = 0,46).
Comportamento (4 testes; BH): DM acertos A 55 % [50, 60] vs C 50 % [40, 60], diferença ajustada +7,76 pontos (IC 95 % 1,89 a 13,62; p = 0,0107; q = 0,043; g = 0,64; Welch p = 0,033). DM TR (corretas): −0,099 s (IC −0,333 a +0,136; p = 0,402; q = 0,613). Stroop acertos −3,09 pontos (IC −11,43 a +5,25; p = 0,460); Stroop TR +0,020 s (IC −0,065 a +0,105; p = 0,635).
Notas: exatidão do DM em passos de 5 pontos (20 tentativas); medianas e médias ajustadas divergem no TR do DM, na exatidão do Stroop e na GSR do vídeo (assimetria ou caudas). O resultado da exatidão do DM é secundário e descritivo.

- Sensibilidade post hoc (notebook 49): Mann–Whitney bilateral, sem ajuste, nos 14 desfechos, com probabilidade de superioridade e Hodges–Lehmann (IC 95 % por bootstrap, 2000 réplicas); BH por família. Motivo: exatidão do DM em passos de 5 pontos e diferenças entre mediana e média.
- Resultado: nenhum desfecho com q < 0,05 (menor q = 0,261). DM acertos: p = 0,065, probabilidade de superioridade de A 0,65 (IC 0,49 a 0,79), HL +5 pontos (IC 0 a +15); o OLS ajustado dava p = 0,011 e q = 0,043, de modo que o resultado depende do método. DM FC no vídeo: p = 0,060 (OLS 0,033). DM GSR na decisão: p = 0,057 (OLS 0,13). Restantes sem diferença de conclusão. A exatidão do DM e os dois casos limítrofes ficam como descritivos.
- Exclusão por incumprimento da tarefa (Stroop, comportamento), decidida depois de ver os resultados: critério = exatidão abaixo do nível de acaso em ambas as runs. Só o sub-015 cumpre (3,3 % e 1,7 %; 3 acertos em 120 tentativas; todos os outros ≥ 74 %). [Evidência verificada: notas de recolha, questionário e/ou ficheiro PsychoPy.] Exatidão e TR do Stroop analisados sem o sub-015 (n = 27 A, 23 C) como análise primária do comportamento do Stroop; resultado com todos os participantes reportado em paralelo. fNIRS e fisiologia do Stroop: plano a priori mantido; sensibilidade sem o sub-015 em [resultado].
- Critério (aplicado a todos os participantes): exatidão significativamente abaixo do acaso (teste binomial unilateral, p < 0,001). Stroop (acaso 50 %, 120 tentativas): só o sub-015 cumpre (3 acertos; p = 2,2e-31); os restantes têm p ≈ 1 (mínimo de acertos 89/120). DM (acaso 1/3, 20 tentativas; [confirmar nº de opções de resposta]): nenhum cumpre (menor p = 0,15, sub-024, 4/20).
- Resultado do comportamento do Stroop sem o sub-015 (critério de incumprimento da tarefa; n = 27 A, 23 C): exatidão +0,14 pontos (IC 95 % −3,38 a +3,66; p = 0,938; g = 0,09); TR das corretas +0,033 s (IC −0,049 a +0,114; p = 0,420; g = 0,26). Com todos os participantes: exatidão −3,09 pontos (IC −11,43 a +5,25; p = 0,460) e TR +0,020 s (p = 0,635). BH na família de comportamento (4 testes), com o Stroop sem o sub-015: DM acertos q = 0,043; DM TR q = 0,56; Stroop acertos q = 0,94; Stroop TR q = 0,56.
- Sensibilidade sem o sub-015 (Stroop inteiro; A n = 27, C n = 23): fisiologia, nenhum desfecho com p < 0,2 (menor p = 0,212, GSR incongruente); contraste GSR −0,037 µS (p = 0,484), contraste FC +0,42 bpm (p = 0,437). fNIRS, DLPFC bilateral (n = 45): variações ≤ 0,005 µM face à análise com todos; p entre 0,129 e 0,923 (HbO contraste +0,013 µM, p = 0,555; HbR contraste −0,009 µM, p = 0,129). Decisão: o sub-015 mantém-se no fNIRS e na fisiologia do Stroop; excluído só da exatidão e do TR.

## 2026-12-15 — Associação cérebro-comportamento (DM), plano a priori
Estado: fixado antes de correr; exploratório, sem hipótese direcional.
- Pares (2): beta de decisão em HbO, DLPFC bilateral, por participante (como no notebook 47) × (1) acertos do DM (n de 20) e (2) TR médio das respostas corretas do DM.
- Método: correlação de Spearman nos 51 participantes (ou nos que têm beta e comportamento), com intervalo de confiança por bootstrap; correlação parcial controlada por grupo (A/C) como complemento; resultado por grupo apenas descritivo.
- Correção: Holm (m = 2). Sem outros desfechos, ROI ou cromóforos.
- Sensibilidade: sem sub-005 e sem sub-015 (influentes no beta de decisão).
- Limitação: n pequeno e beta de decisão com sinal fraco; a associação não prova relação causal.

## 2026-12-15 — Associação cérebro-comportamento e interferência no TR (Stroop)
Estado: fixado antes de correr; exploratório, sem hipótese direcional.

Desfecho comportamental novo (post hoc): interferência no TR do Stroop = mediana do TR das respostas corretas incongruentes − congruentes, por run (mínimo 10 acertos por condição), média das duas runs. Calculado dos CSV do PsychoPy porque o Excel não tem TR por condição. Sub-015 excluído (critério de exatidão abaixo do acaso); sub-045: cópias manuais idênticas ignoradas. n = 50. Validação: TR congruente correlaciona 0,959 com o TR médio do Excel. Efeito médio +0,120 s (DP 0,096).
- Comparação A vs C da interferência: reportada à parte, como post hoc, sem entrar na família BH dos 4 desfechos já registados.

Correlações (família de 3, correção de Holm):
1. DM: beta de decisão (HbO, DLPFC bilateral) × acertos do DM.
2. DM: beta de decisão (HbO, DLPFC bilateral) × TR das corretas do DM.
3. Stroop: contraste incongruente − congruente (HbO, DLPFC bilateral) × interferência no TR.
- Método: Spearman com IC por bootstrap, nos participantes com ambas as medidas; correlação parcial controlada por grupo como complemento; por grupo só descritivo.
- Sensibilidades: DM sem sub-005 e sem sub-015; Stroop sem sub-015 (já excluído do comportamento).
- Limitações: o beta individual de fNIRS tem fiabilidade modesta, o que atenua as correlações; um resultado nulo não prova ausência de associação.

## 2026-12-15 — Plano da fase final: comparações entre grupos e associações
Estado: fixado antes de correr as análises de G2–G4 e A1–A3; exploratório quanto à direção (sem hipóteses direcionais).

### Correção para testes múltiplos
- Primária: Holm dentro de cada família (substitui o BH usado antes no comportamento; resultado principal inalterado: DM acertos, p = 0,0107 → ajustado 0,043 em ambos).
- Sensibilidade: q de BH reportado no suplemento.
- Justificação: famílias pequenas (2–6 testes), sem pressuposto de dependência entre desfechos, e cada resultado vira uma afirmação do artigo.

### Comparações entre grupos (A vs C)
- G1 comportamento (4): acertos e TR, DM e Stroop (Stroop sem sub-015; resultado com todos em paralelo).
- G2 fNIRS (2): HbO, DLPFC bilateral: beta de decisão (DM) e contraste incongruente − congruente (Stroop). HbR no suplemento.
- G3 autonómica (4): GSR e FC × (DM, contraste Stroop).
- G4 MIQ-3 (4): total e 3 subescalas (visual interna, visual externa, cinestésica).
- Interferência no TR do Stroop (post hoc, calculada dos CSV): reportada à parte, fora das famílias.
- Nulos: reportar IC e teste de equivalência (TOST) com efeito mínimo de interesse declarado antes de correr.

### Associações (amostra global, n ≈ 50)
- A1 fNIRS × comportamento (3): beta DM × acertos e × TR; contraste Stroop × interferência no TR. Secundário: incongruente × TR incongruente.
- A2 autonómica × comportamento (6): GSR e FC × (acertos DM, TR DM, interferência Stroop).
- A3 fNIRS × MIQ-3 (2): pontuação total × (beta DM, contraste Stroop). Subescalas exploratórias, no suplemento.
- Método: Spearman com IC por bootstrap; correlação parcial controlada por grupo como complemento; por grupo só descritivo.
- Sensibilidades: DM sem sub-005 e sem sub-015.
- Limitações: poder só para r ≈ 0,39 (n = 50) e d ≈ 0,8 (28 vs 23), valores aproximados; correlações tratadas como exploratórias; fiabilidade individual do beta de fNIRS modesta.

### Narrativa dos Resultados
1. Amostra, exclusões e verificações de manipulação (efeito de Stroop +0,120 s).
2. Forest plot único (g com IC 95%) das famílias G1–G4.
3. Mapa de correlações com IC por família (A1–A3), rotulado como exploratório.
- Esclarecimento do plano A2 (2026-12-15, antes da execução): a fisiologia do DM é a da fase de decisão (`DM decisao GSR`, `DM decisao HR`), alinhada com o beta de decisão do fNIRS e com o desempenho. A fase de visualização do vídeo não entra nas famílias primárias.
- Resultado das correlações (notebook 50, 2026-12-15): nenhuma associação primária (HbO) com Holm < 0,05; contraste Stroop × interferência ρ = −0,01 [−0,28; 0,28]; MIQ-3 total × betas de HbO ρ ≈ 0,01. Exploratórias: DM beta de HbR × TR (ρ = −0,38; Holm 0,033 na família suplementar) e DM FC × TR (ρ = 0,34; Holm 0,098); 2 de 29 testes com p < 0,05 (valor esperado pelo acaso ≈ 1,5). Sinais de HbO e HbR em sentidos fisiologicamente opostos e correlação da FC com o TR: possível componente sistémica; reportar como gerador de hipóteses, sem inferência de mecanismo.
- Sensibilidade binomial dos acertos do DM (notebook 51, 2026-12-15): GLM binomial (sucessos em 20 tentativas; A vs C; ajuste para idade e sexo; erros robustos HC3): OR = 1,37 (IC 95% 1,08 a 1,73; p = 0,0089), concordante com o modelo linear primário (p ajustado = 0,0107; Holm 0,043 na família de 4). Mann–Whitney (p = 0,065) menos concordante, compatível com a escala discreta (0–20) e muitos empates. Modelo primário mantido; o binomial é sensibilidade.