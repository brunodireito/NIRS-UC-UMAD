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
- Versão do módulo: nirs_pipeline_v1.1_spec_dm_v1.9.