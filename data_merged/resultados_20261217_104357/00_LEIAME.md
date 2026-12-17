# Resultados do notebook 53 (2026-12-17 10:46:32)

Base: `data_merged/base_analise.csv` (MD5 `819fcc4746addcd950f32f95561decc3`). A = 28, AB = 22, C = 23.

## Estrutura
- `01_tabelas/`: tabelas em CSV e `tabelas_suplementares.xlsx` (primeira folha = índice).
- `02_figuras_grupos/`: figuras das diferenças entre grupos (Q1).
- `03_figuras_correlacoes/`: figuras das associações (Q2).
- `indice_ficheiros.csv` e `parametros.json`: índice e parâmetros desta execução.

## Índice por pergunta

### Amostra
- `01_tabelas/T1_amostra_por_grupo.csv`: Dimensão e descrição da amostra (A, AB, C e A + C).

### Q1a, Q1c, Q1d
- `01_tabelas/T2_grupos_apresentacao.csv`: Comportamento, fisiologia e MIQ-3: M ± DP, diferença [IC], t Welch, p, Holm por família, g de Hedges, Mann–Whitney, δ de Cliff e diferença ajustada (se houver covariáveis).
- `01_tabelas/T2_grupos_completa.csv`: Versão numérica completa (medianas, Shapiro, Levene, etc.).

### Q1a · Desempenho comportamental (acertos e TR)
- `02_figuras_grupos/fig_Q1a_comportamento.png (+ .pdf)`: Boxplots com pontos individuais, g de Hedges [IC 95%], p (Welch) e p Holm (família Comportamento). Stroop sem sub-015.

### Q1b · Resposta hemodinâmica pré-frontal (fNIRS)
- `02_figuras_grupos/fig_Q1b_fnirs_DLPFC_bilateral.png (+ .pdf)`: Boxplots dos betas por participante no DLPFC bilateral (ROI primária). Holm do notebook 47.
- `02_figuras_grupos/fig_Q1b_forest_fnirs_hbo.png (+ .pdf)`: Forest de g (A − C) por ROI e desfecho, HBO. Holm e famílias do notebook 47.
- `02_figuras_grupos/fig_Q1b_forest_fnirs_hbr.png (+ .pdf)`: Forest de g (A − C) por ROI e desfecho, HBR. Holm e famílias do notebook 47.
- `02_figuras_grupos/fig_Q1b_forest_fnirs_hbd.png (+ .pdf)`: Forest de g (A − C) por ROI e desfecho, HBD. Holm e famílias do notebook 47.
- `01_tabelas/T3_fnirs_apresentacao.csv`: fNIRS A vs C em todas as ROI, cromóforos e desfechos; Holm e BH do notebook 47.
- `01_tabelas/T3_fnirs_completa.csv`: Versão numérica completa do fNIRS, com validação face ao notebook 47 (colunas *_ref).

### Q1c · Ativação autonómica (GSR e FC)
- `02_figuras_grupos/fig_Q1c_fisiologia_principal.png (+ .pdf)`: Boxplots; família Fisiologia (decisão e contraste).
- `02_figuras_grupos/fig_Q1c_fisiologia_suplemento.png (+ .pdf)`: Fases e condições suplementares (exploratório).

### Q1d · Imagética motora (MIQ-3)
- `02_figuras_grupos/fig_Q1d_miq3.png (+ .pdf)`: Boxplots do total e das subescalas; família MIQ-3.

### Q1 · Visão global (forest de g)
- `02_figuras_grupos/fig_Q1_forest_global.png (+ .pdf)`: Forest de g com IC 95% de todas as famílias (comportamento, fNIRS DLPFC bilateral, fisiologia, MIQ-3).

### Q2a, Q2b, Q2c
- `01_tabelas/T4_correlacoes_notebook50.csv`: Spearman com IC bootstrap, Holm, BH, ρ parcial controlado por grupo e sensibilidade.

### Q2a · fNIRS × desempenho
- `03_figuras_correlacoes/fig_Q2a_fnirs_desempenho.png (+ .pdf)`: Dispersões na amostra global (A e C); ρ de Spearman [IC bootstrap], Holm e ρ parcial controlado por grupo (tabela T4). Linha tracejada: ajuste linear ilustrativo.
- `03_figuras_correlacoes/fig_Q2a_fnirs_desempenho.png (+ .pdf)`: Dispersões na amostra global (A e C); ρ de Spearman [IC bootstrap], Holm e ρ parcial controlado por grupo (tabela T4). Linha tracejada: ajuste linear ilustrativo.

### Q2b · Ativação autonómica × desempenho
- `03_figuras_correlacoes/fig_Q2b_fisiologia_desempenho.png (+ .pdf)`: Dispersões na amostra global; estatísticas da tabela T4.
- `03_figuras_correlacoes/fig_Q2b_fisiologia_desempenho.png (+ .pdf)`: Dispersões na amostra global; estatísticas da tabela T4.

### Q2c · fNIRS × imagética motora (MIQ-3)
- `03_figuras_correlacoes/fig_Q2c_fnirs_miq3.png (+ .pdf)`: Dispersões na amostra global; HbR é suplemento.
- `03_figuras_correlacoes/fig_Q2c_fnirs_miq3.png (+ .pdf)`: Dispersões na amostra global; HbR é suplemento.

### Q2 · Visão global (forest de ρ e varrimento por ROI)
- `03_figuras_correlacoes/fig_Q2_forest_correlacoes.png (+ .pdf)`: ρ com IC 95% bootstrap e Holm por família (notebook 50).
- `03_figuras_correlacoes/fig_Q2_varrimento_ROI_heatmap.png (+ .pdf)`: Mapa de calor do ρ por ROI e par de variáveis; análise exploratória; Holm entre ROI.
- `03_figuras_correlacoes/fig_Q2_forest_correlacoes.png (+ .pdf)`: ρ com IC 95% bootstrap e Holm por família (notebook 50).
- `03_figuras_correlacoes/fig_Q2_varrimento_ROI_heatmap.png (+ .pdf)`: Mapa de calor do ρ por ROI e par de variáveis; análise exploratória; Holm entre ROI.
- `01_tabelas/T5_correlacoes_ROI_exploratorio.csv`: Varrimento exploratório por ROI (HbO e HbR); Holm entre ROI de cada par.
- `01_tabelas/T5_correlacoes_ROI_completa.csv`: Versão numérica do varrimento por ROI.

## Métodos
- Comparações: t de Welch (primário), g de Hedges com IC aproximado, Mann–Whitney e δ de Cliff (sensibilidade), diferença ajustada por idade e sexo (HC3) quando disponível.
- Multiplicidade: Holm por família e contraste; no fNIRS, Holm e BH do notebook 47.
- Correlações: Spearman, IC bootstrap, ρ parcial controlado por grupo (ranks), sensibilidade, Holm por família; o varrimento por ROI é exploratório.
- Sub-015: mantido na base e no fNIRS/fisiologia; excluído do Stroop comportamental (colunas `st_*` sem sufixo `_todos`).