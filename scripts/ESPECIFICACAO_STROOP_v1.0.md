# Especificação de análise: Stroop (rascunho v1.0, 2026-12-07)

## Já decidido (DECISOES.md)
- Coorte: 51 participantes (excluídos sub-014, 023, 032). Sub-024 run 1 excluída de fNIRS e fisiologia; run 2 mantida.
- Eventos: marcadores 1 (Congruente) e 2 (Incongruente); 10 blocos por run (5 + 5), 10,0 s anotados no SNIRF, intervalo de 25,51 s.
- QC fNIRS: SCI ≥ 0,7 na banda 0,7–1,5 Hz antes do TDDR; par mau se uma das séries é má; run processável com ≥ 12 pares longos válidos. Sem SSR (curtos elegíveis em 7 de 102 runs).
- GLM: HRF SPM, deriva cosine 0,005 Hz, AR40, sinal sem filtro hemodinâmico; contraste Incongruente − Congruente por canal, HbO e HbR. Sensibilidades: HRF Glover (reportar SPM e Glover no desfecho primário), deriva 0,01 Hz, duração PsychoPy.
- Épocas (complemento): baseline −1 a 0 s, janela 5–15 s, banda 0,01–0,5 Hz, época −5 a +24 s, sem rejeição. O GLM é a medida de referência.
- Fisiologia: primário sem GSR e FC. Sensibilidade GSRz+HRz (z por run, AR40). Por bloco: janela 5–15 s, FC válida só sem amostras inválidas entre −1 e +15 s, run com ≥ 3 blocos válidos por condição, mediana entre blocos.
- Anomalias: registo/registo_anomalias.csv decide, por fluxo, quais runs entram.

## A decidir (propostas, por confirmar)
1. Desfecho primário: HbO Incongruente > Congruente, em que ROI (BA46/9 e DLPFC esquerdo e direito?). Mapa canal→ROI depende da tabela fOLD. Proposta: limiar de especificidade 0,50.
2. Duas runs por participante: ajustar por run e combinar por média ponderada pelo inverso da variância (efeitos fixos); com uma só run, usar essa.
3. Correção para comparações múltiplas: Holm nos co-primários e FDR (Benjamini–Hochberg) na família secundária, como no DM. Modelo de grupo e covariáveis: a definir.
4. Comportamento (RT e erros): métricas e tratamento de erros por definir.