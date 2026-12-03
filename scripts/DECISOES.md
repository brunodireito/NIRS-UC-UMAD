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