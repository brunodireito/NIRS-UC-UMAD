"""Comparacao de grupos (A vs C): curvas medias por ROI, janelas e figuras. Descritivo.

So aqui os rotulos de grupo se juntam aos dados: o lote e o QC sao cegos ao grupo.
A inferencia (modelo misto, Holm/FDR) segue o plano a priori do DECISOES.md e faz-se fora do pipeline.
"""
import numpy as np
import pandas as pd


LISTA_A = "sub-003; sub-007; sub-008; sub-010; sub-012; sub-013; sub-015; sub-016; sub-029; sub-030; sub-033; sub-035; sub-036; sub-037; sub-038; sub-041; sub-042; sub-043; sub-044; sub-046; sub-047; sub-048; sub-049; sub-050; sub-051; sub-052; sub-053; sub-054"
LISTA_AB = "sub-003; sub-008; sub-016; sub-030; sub-033; sub-035; sub-036; sub-037; sub-038; sub-041; sub-042; sub-043; sub-044; sub-046; sub-047; sub-048; sub-049; sub-050; sub-051; sub-052; sub-053; sub-054"
LISTA_C = "sub-001; sub-002; sub-004; sub-005; sub-006; sub-009; sub-011; sub-017; sub-018; sub-019; sub-020; sub-021; sub-022; sub-024; sub-025; sub-026; sub-027; sub-028; sub-031; sub-034; sub-039; sub-040; sub-045"


def tabela_grupos(elegiveis):
    a, ab, c = (set(x.replace(" ", "").split(";")) for x in (LISTA_A, LISTA_AB, LISTA_C))
    if not ab <= a or a & c or (a | c) != set(elegiveis):
        raise ValueError("listas de grupos inconsistentes com os elegiveis")
    g = pd.DataFrame({"sujeito": list(elegiveis)})
    g["grupo"] = np.where(g["sujeito"].isin(a), "A", "C")
    g["AB"] = g["sujeito"].isin(ab)
    g["grupo_AB_vs_C"] = np.where(g["AB"], "AB", np.where(g["grupo"] == "C", "C", None))
    n = g["grupo"].value_counts().to_dict()
    if n != {"A": 28, "C": 23} or int(g["AB"].sum()) != 22:
        raise ValueError(f"contagens inesperadas: {n}, AB = {int(g['AB'].sum())}")
    return g


def curva_participante(curvas):
    """Media entre as runs validas de cada participante, por ROI, cromoforo, condicao e instante."""
    c = curvas.copy()
    c["t_s"] = c["t_s"].round(3)
    return c.groupby(["sujeito", "roi", "cromoforo", "condicao", "t_s"], as_index=False).agg(
        media_uM=("media_uM", "mean"), n_runs=("run", "nunique"))


def curva_diferenca(cp):
    p = cp.pivot_table(index=["sujeito", "roi", "cromoforo", "t_s"], columns="condicao", values="media_uM").reset_index()
    p["condicao"] = "Incongruente_menos_Congruente"
    p["media_uM"] = p["Incongruente"] - p["Congruente"]
    return p[["sujeito", "roi", "cromoforo", "condicao", "t_s", "media_uM"]]


def curva_grupo(cp, grupos, coluna="grupo"):
    d = cp.merge(grupos[["sujeito", coluna]], on="sujeito", validate="many_to_one").dropna(subset=[coluna])
    d = d.rename(columns={coluna: "grupo"})
    out = d.groupby(["grupo", "roi", "cromoforo", "condicao", "t_s"], as_index=False)["media_uM"].agg(
        media="mean", dp="std", n="count")
    out["sem"] = out["dp"] / np.sqrt(out["n"])
    return out


def media_janela_participante(cp, janela=(5.0, 15.0)):
    d = cp[(cp["t_s"] >= janela[0]) & (cp["t_s"] <= janela[1])]
    return d.groupby(["sujeito", "roi", "cromoforo", "condicao"], as_index=False).agg(media_uM=("media_uM", "mean"))


def resumo_janela(jp, grupos, coluna="grupo"):
    d = jp.merge(grupos[["sujeito", coluna]], on="sujeito", validate="many_to_one").dropna(subset=[coluna])
    d = d.rename(columns={coluna: "grupo"})
    return d.groupby(["roi", "cromoforo", "condicao", "grupo"], as_index=False)["media_uM"].agg(
        n="count", media="mean", dp="std", mediana="median")


def figura_curvas_grupo(cg, roi, cromoforo="hbo", cores=None, janela=(5.0, 15.0), duracao_bloco=10.0, titulo=None):
    import matplotlib.pyplot as plt
    cores = cores or {"A": "tab:red", "C": "tab:blue"}
    conds = ["Congruente", "Incongruente", "Incongruente_menos_Congruente"]
    nomes = {"Congruente": "Congruente", "Incongruente": "Incongruente", "Incongruente_menos_Congruente": "Incongruente − Congruente"}
    fig, axs = plt.subplots(1, 3, figsize=(15, 4), sharex=True)
    for ax, cond in zip(axs, conds):
        ax.axvspan(janela[0], janela[1], color="0.93", zorder=0)
        ax.axvspan(0, duracao_bloco, color="0.97", zorder=0)
        for gr, cor in cores.items():
            d = cg[(cg["roi"] == roi) & (cg["cromoforo"] == cromoforo) & (cg["condicao"] == cond) & (cg["grupo"] == gr)].sort_values("t_s")
            if d.empty:
                continue
            ax.plot(d["t_s"], d["media"], color=cor, lw=1.8, label=f"{gr} (n = {int(d['n'].max())})")
            ax.fill_between(d["t_s"], d["media"] - d["sem"], d["media"] + d["sem"], color=cor, alpha=0.2, lw=0)
        ax.axhline(0, color="0.5", lw=0.6)
        ax.axvline(0, color="k", ls="--", lw=0.8)
        ax.set_title(nomes[cond])
        ax.set_xlabel("tempo desde o início do bloco (s)")
    axs[0].set_ylabel(f"{cromoforo.upper()} (µM), média ± EP entre participantes")
    axs[0].legend(frameon=False)
    fig.suptitle(titulo or f"{roi}, {cromoforo.upper()}")
    fig.tight_layout()
    return fig

def curva_hbd(cp, condicoes=None):
    """HbD = HbO - HbR por participante, ROI, condicao e instante (so onde existem ambos os cromoforos)."""
    d = cp[cp["cromoforo"].isin(["hbo", "hbr"])]
    if condicoes is not None:
        d = d[d["condicao"].isin(condicoes)]
    p = d.pivot_table(index=["sujeito", "roi", "condicao", "t_s"], columns="cromoforo", values="media_uM").dropna(subset=["hbo", "hbr"]).reset_index()
    p["cromoforo"] = "hbd"
    p["media_uM"] = p["hbo"] - p["hbr"]
    return p[["sujeito", "roi", "cromoforo", "condicao", "t_s", "media_uM"]]


def correlacao_hbo_hbr(cp, condicoes=None):
    """Correlacao temporal HbO x HbR por participante, ROI e condicao (esperada negativa)."""
    d = cp if condicoes is None else cp[cp["condicao"].isin(condicoes)]
    d = d.pivot_table(index=["sujeito", "roi", "condicao", "t_s"], columns="cromoforo", values="media_uM").dropna(subset=["hbo", "hbr"]).reset_index()
    linhas = [(*k, x["hbo"].corr(x["hbr"])) for k, x in d.groupby(["roi", "condicao", "sujeito"])]
    return pd.DataFrame(linhas, columns=["roi", "condicao", "sujeito", "r"])


def figura_curvas_fases(cg, roi, cromoforo="hbo", fases=("Visualização", "Decisão"), janelas=None, cores=None, titulo=None):
    """Curvas medias por grupo (A, C) para as fases do DM; cada fase alinhada ao seu proprio evento (t = 0)."""
    import matplotlib.pyplot as plt
    janelas = janelas or {"Visualização": (5.0, 15.0), "Decisão": (3.0, 11.0)}
    cores = cores or {"A": "tab:red", "C": "tab:blue"}
    alinhamento = {"Visualização": "início do vídeo", "Decisão": "início do ecrã de decisão"}
    fig, axs = plt.subplots(1, len(fases), figsize=(5.2 * len(fases), 4), squeeze=False)
    for ax, fase in zip(axs[0], fases):
        if fase in janelas:
            ax.axvspan(*janelas[fase], color="0.93", zorder=0)
        for gr, cor in cores.items():
            d = cg[(cg["roi"] == roi) & (cg["cromoforo"] == cromoforo) & (cg["condicao"] == fase) & (cg["grupo"] == gr)].sort_values("t_s")
            if d.empty:
                continue
            ax.plot(d["t_s"], d["media"], color=cor, lw=1.8, label=f"{gr} (n = {int(d['n'].max())})")
            ax.fill_between(d["t_s"], d["media"] - d["sem"], d["media"] + d["sem"], color=cor, alpha=0.2, lw=0)
        ax.axhline(0, color="0.5", lw=0.6)
        ax.axvline(0, color="k", ls="--", lw=0.8)
        ax.set_title(fase)
        ax.set_xlabel(f"tempo desde o {alinhamento.get(fase, 'evento')} (s)")
    axs[0][0].set_ylabel(f"{cromoforo.upper()} (µM), média ± EP entre participantes")
    axs[0][0].legend(frameon=False)
    fig.suptitle(titulo or f"{roi}, {cromoforo.upper()}")
    fig.tight_layout()
    return fig