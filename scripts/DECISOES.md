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
- 204 runs (51 participantes × 2 tarefas × 2 runs). GSR e PPG `ok` em todas (v0.1). HR: o dispositivo escreve 511 quando não calcula; 511 em 10 runs de 5 participantes (sub-005, 015, 020, 042, 047). Sub-042 run 1: 511 durante 307 s (DM) e 225 s (Stroop); PPG intacto.
- sub-047 Stroop run 1: 511 durante 2,7 s a ~185 s, entre blocos; sem falha no fim da run no SNIRF (nota de recolha por confirmar contra o WINGS).
- Emenda v0.1 → v0.2 (antes de qualquer análise de HR, cega ao grupo): inválido = fora de 40–180 bpm (inclui 511); congelado = constante ≥ 60 s (antes 30 s, falsos positivos em HR baixo e pouco variável); saltos > 20 bpm só como métrica. Run na sensibilidade GSRz+HRz: `ok` ou ≥ 95% válido com lacunas ≤ 5 s (interpoladas). Bloco Stroop: HR válido se nenhuma amostra inválida entre −1 e +15 s.
- Stroop sub-024 run 1: sem marcadores e sem .tri (única run sem .tri em 204); excluir fNIRS e fisiologia; sem reconstrução.
- Efeito por fluxo: ver registo/registo_anomalias.csv (gerado por este notebook).

## 2026-12-07 — QC fisiológico em lote (notebook 36) e registo de anomalias
- Auditoria de 204 runs (51 elegíveis × 2 tarefas × 2 runs), qc_fisio v0.2. GSR e PPG `ok` em todas. HR: o dispositivo escreve 511 quando não calcula. HR fora de `ok` em 11 runs (DM 7, Stroop 4) de 6 participantes (sub-005, 015, 020, 042, 047, 051).
- Emenda v0.1 → v0.2 antes de qualquer análise de HR, cega ao grupo: inválido = fora de 40–180 bpm (inclui 511); congelado = constante ≥ 60 s (antes 30 s, falsos positivos em HR baixo e pouco variável); saltos > 20 bpm só como métrica.
- Emenda à regra de bloco do HR (Stroop; DM pendente): válido só sem amostras inválidas entre −1 e +15 s (antes ≥ 80% da janela com 40–180 bpm). Motivo: a média de janela incluía os valores inválidos.
- Sensibilidade GSRz+HRz: entra a run `ok`, ou `parcial` com ≥ 95% válido, lacunas ≤ 5 s (interpoladas) e sem congelado. Resultado: DM 95 runs (49 participantes), Stroop 98 runs (50 participantes).
- sub-042: HR falha na run 1 das duas tarefas; PPG intacto. sub-047 Stroop run 1: 511 durante 2,7 s a ~185 s, entre blocos, sem falha no final no SNIRF (nota de recolha por confirmar contra o WINGS). sub-015 DM run 1: NIRS interrompido (362 s); GLM e épocas só com as 6 tentativas completas; comportamento com as 10. sub-024 Stroop run 1: sem marcadores e sem .tri (única run sem .tri em 204); excluir fNIRS e fisiologia, sem reconstrução.
- Ficam sem efeito os scripts em lote antigos com listas de exclusão por participante (SUJEITOS_SEM_HR).
- Registo: registo/registo_anomalias.csv (19 linhas), gerado pelo notebook 36.