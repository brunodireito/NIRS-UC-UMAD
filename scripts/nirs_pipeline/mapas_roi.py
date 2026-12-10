"""Mapas 2D por ROI sobre a montagem fNIRS (esquema da sonda, nao anatomico)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import cm, colors
from matplotlib.patches import Circle, Ellipse, Polygon
from scipy.spatial import ConvexHull

from . import rois

COR_ROI = {"DLPFC_E": "#c0392b", "DLPFC_D": "#e67e22", "FP_E": "#1f77b4", "FP_D": "#17becf", "IFG_E": "#2ca02c", "IFG_D": "#9467bd"}
NOME_ROI = {"DLPFC_E": "DLPFC esq.", "DLPFC_D": "DLPFC dir.", "FP_E": "Frontopolar esq.", "FP_D": "Frontopolar dir.",
            "IFG_E": "IFG esq.", "IFG_D": "IFG dir."}


def carregar_sonda(caminho):
    """Le o probeInfo.json (nirsite): posicoes 2D de fontes, detetores e canais; canais curtos marcados."""
    p = json.loads(Path(caminho).read_text(encoding="utf-8"))["probeInfo"]["probes"]
    idx = [tuple(int(v) for v in x) for x in p["index_c"]]
    curtos = {tuple(int(v) for v in x) for x in p["sdd_pairs"]}
    mid = np.asarray(p["coords_c2"], float)
    assert len(idx) == len(mid), "index_c e coords_c2 com tamanhos diferentes"
    canais = pd.DataFrame({"canal": [f"S{s}_D{d}" for s, d in idx], "s": [s for s, _ in idx], "d": [d for _, d in idx],
                           "x": mid[:, 0], "y": mid[:, 1], "curto": [i in curtos for i in idx]})
    return dict(src=np.asarray(p["coords_s2"], float), det=np.asarray(p["coords_d2"], float), canais=canais,
                labels_s=p["labels_s"], labels_d=p["labels_d"], raio=float(abs(p["coords_o2"][0][1])))


def _cabeca(ax, R):
    ax.add_patch(Circle((0, 0), R, fill=False, lw=1.5, color="0.35"))
    ax.plot([-0.12 * R, 0, 0.12 * R], [R, 1.13 * R, R], color="0.35", lw=1.5)
    for s in (-1, 1):
        ax.add_patch(Ellipse((s * R, 0), 0.12 * R, 0.32 * R, fill=False, lw=1.5, color="0.35"))
    ax.text(-R * 1.08, 0, "esquerda", rotation=90, va="center", ha="right", fontsize=8, color="0.4")
    ax.text(R * 1.08, 0, "direita", rotation=270, va="center", ha="left", fontsize=8, color="0.4")
    ax.text(0, 1.17 * R, "frente", ha="center", fontsize=8, color="0.4")


def _canais_roi(sonda):
    c = sonda["canais"][~sonda["canais"]["curto"]]
    return {roi: c[c["canal"].isin(lista)] for roi, lista in rois.ROIS.items()}


def _forma(ax, pts, cor, alpha=0.28, face=None):
    pts = np.asarray(pts, float)
    face = cor if face is None else face
    if len(pts) == 1:
        ax.add_patch(Circle(pts[0], 0.6, facecolor=face, edgecolor=cor, alpha=alpha, lw=1.5))
        return
    poly = pts
    if len(pts) >= 3:
        try:
            poly = pts[ConvexHull(pts).vertices]
        except Exception:
            pass
    ax.add_patch(Polygon(poly, closed=True, facecolor=face, edgecolor=face, alpha=alpha, lw=16, joinstyle="round"))


def _base(ax, sonda, rotulos_canais=True, optodos=True):
    R = sonda["raio"]
    _cabeca(ax, R)
    canais = sonda["canais"][~sonda["canais"]["curto"]]
    por_roi = _canais_roi(sonda)
    em_roi = set().union(*[set(v["canal"]) for v in por_roi.values()])
    for _, r in canais.iterrows():
        s, d = sonda["src"][r["s"] - 1], sonda["det"][r["d"] - 1]
        cor = next((COR_ROI[k] for k, v in por_roi.items() if r["canal"] in set(v["canal"])), "0.7")
        ax.plot([s[0], d[0]], [s[1], d[1]], color=cor, lw=2.2 if r["canal"] in em_roi else 1.0,
                ls="-" if r["canal"] in em_roi else "--", zorder=2)
        if rotulos_canais:
            ax.text(r["x"], r["y"], r["canal"], fontsize=6.5, ha="center", va="center", zorder=5,
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))
    if optodos:
        ls = sonda["labels_s"]
        for i, (x, y) in enumerate(sonda["src"], 1):
            ax.scatter(x, y, marker="s", s=70, c="#d62728", zorder=4)
            ax.text(x, y + 0.3, f"S{i}\n{ls[i - 1]}", fontsize=6.5, ha="center", va="bottom", color="#d62728", zorder=6)
        ld = sonda["labels_d"]
        for i in sorted(set(canais["d"])):
            x, y = sonda["det"][i - 1]
            ax.scatter(x, y, marker="o", s=60, c="#1f77b4", zorder=4)
            ax.text(x, y - 0.3, f"D{i}" + (f"\n{ld[i - 1]}" if ld[i - 1] else ""), fontsize=6.5, ha="center", va="top", color="#1f77b4", zorder=6)
    ax.set_aspect("equal")
    ax.set_xlim(-1.35 * R, 1.35 * R)
    ax.set_ylim(0.15 * R, 1.3 * R)
    ax.axis("off")
    return por_roi, em_roi


def figura_roi_montagem(sonda, titulo="Montagem fNIRS e ROI (esquema 2D da sonda)"):
    fig, ax = plt.subplots(figsize=(10, 6.2))
    por_roi, em_roi = _base(ax, sonda)
    for roi, c in por_roi.items():
        if len(c):
            _forma(ax, c[["x", "y"]].to_numpy(), COR_ROI[roi])
    fora = sorted(set(sonda["canais"].loc[~sonda["canais"]["curto"], "canal"]) - em_roi)
    handles = [plt.Line2D([0], [0], color=COR_ROI[k], lw=6, alpha=0.6, label=f"{NOME_ROI[k]}: {', '.join(rois.ROIS[k])}") for k in rois.ROIS]
    handles.append(plt.Line2D([0], [0], color="0.7", lw=1.5, ls="--", label=f"fora das ROI: {', '.join(fora)}"))
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7, frameon=False)
    ax.set_title(titulo, fontsize=11)
    ax.text(0.5, -0.02, "Esquema 2D da sonda (nirsite); posições aproximadas, sem escala anatómica. Canais curtos omitidos.",
            transform=ax.transAxes, ha="center", fontsize=7, color="0.4")
    fig.tight_layout()
    return fig


def _desenhar_valores(ax, sonda, tab, valor, norm, cmap, marca_p="p_aj"):
    por_roi, _ = _base(ax, sonda, rotulos_canais=False, optodos=False)
    linhas = tab.set_index("roi")
    for roi, c in por_roi.items():
        if roi not in linhas.index or not len(c) or pd.isna(linhas.loc[roi, valor]):
            if len(c):
                _forma(ax, c[["x", "y"]].to_numpy(), "0.6", alpha=0.15)
            continue
        v = float(linhas.loc[roi, valor])
        pts = c[["x", "y"]].to_numpy()
        _forma(ax, pts, cmap(norm(v)), alpha=0.9)
        p = linhas.loc[roi, marca_p]
        ph = linhas.loc[roi, "p_holm"] if "p_holm" in linhas.columns else np.nan
        marca = "†" if (pd.notna(ph) and ph < 0.05) else ("*" if p < 0.05 else "")
        ax.text(pts[:, 0].mean(), pts[:, 1].mean(), f"{roi}\n{v:+.2f}\np={p:.2f}{marca}", ha="center", va="center", fontsize=7, zorder=6,
                color="white" if abs(norm(v) - 0.5) > 0.32 else "black")


def figura_mapa_roi(sonda, tab, valor="g_hedges", titulo="", vmax=None, rotulo="Hedges g (A − C)"):
    """Mapa 2D: cada ROI colorida pelo valor (por defeito g de Hedges, A - C), com p; * p<0,05; † p Holm<0,05."""
    vmax = vmax or max(0.3, float(np.nanmax(np.abs(tab[valor]))))
    norm = colors.Normalize(-vmax, vmax)
    cmap = plt.get_cmap("RdBu_r")
    fig, ax = plt.subplots(figsize=(6.5, 4.6), layout="constrained")
    _desenhar_valores(ax, sonda, tab, valor, norm, cmap)
    fig.colorbar(cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, shrink=0.6, label=rotulo)
    ax.set_title(titulo, fontsize=10)
    return fig


def painel_mapas_roi(sonda, res, tarefa, valor="g_hedges", cromoforos=("hbo", "hbr"), rotulo="Hedges g (A − C)"):
    """Painel: linhas = desfechos da tarefa, colunas = cromoforos; escala comum."""
    d = res[(res["tarefa"] == tarefa) & res["roi"].isin(rois.ROIS) & res["cromoforo"].isin(cromoforos)]
    desfechos = list(dict.fromkeys(d["desfecho"]))
    vmax = max(0.3, float(np.nanmax(np.abs(d[valor]))))
    norm = colors.Normalize(-vmax, vmax)
    cmap = plt.get_cmap("RdBu_r")
    fig, axs = plt.subplots(len(desfechos), len(cromoforos), figsize=(5.2 * len(cromoforos), 3.9 * len(desfechos)), squeeze=False, layout="constrained")
    for i, desf in enumerate(desfechos):
        for j, crom in enumerate(cromoforos):
            t = d[(d["desfecho"] == desf) & (d["cromoforo"] == crom)]
            _desenhar_valores(axs[i][j], sonda, t, valor, norm, cmap)
            axs[i][j].set_title(f"{tarefa} — {desf} — {crom.upper()}", fontsize=9)
    fig.colorbar(cm.ScalarMappable(norm=norm, cmap=cmap), ax=axs, shrink=0.5, label=rotulo)
    return fig