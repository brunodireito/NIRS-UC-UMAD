"""Mapas por canal: beta médio de A e de C e teste t bilateral A vs C. Exploratório.

Unidade de análise: participante (média das runs utilizáveis), não a run.
A inferência primária é o modelo misto por ROI do plano a priori; aqui há um rastreio por canal com FDR.
"""
import numpy as np
import pandas as pd
from scipy import stats


def _chave_par(par):
    return tuple(int(x[1:]) for x in par.split("_"))


def beta_canal_participante(fits, coluna, variante="spm_0.005", cromoforo="hbo", fase=None):
    """Beta por participante e canal: média das runs com ajuste utilizável (fase opcional, formato longo)."""
    if coluna not in fits.columns:
        raise KeyError(f"coluna {coluna!r} inexistente; colunas: {list(fits.columns)}")
    g = fits[(fits["variante"] == variante) & fits["ajuste_utilizavel"] & (fits["cromoforo"] == cromoforo)].copy()
    if fase is not None:
        g = g[g["fase"] == fase]
    g["par"] = g["canal"].str.split().str[0]
    return g.groupby(["sujeito", "par"], as_index=False).agg(beta=(coluna, "mean"), n_runs=("run", "nunique"))


def beta_canal_participante_hbd(fits, coluna, variante="spm_0.005", fase=None):
    """Beta de HbD (HbO − HbR) por canal e run, só onde ambos os ajustes são utilizáveis; média das runs por participante."""
    g = fits[(fits["variante"] == variante) & fits["ajuste_utilizavel"] & fits["cromoforo"].isin(["hbo", "hbr"])].copy()
    if fase is not None:
        g = g[g["fase"] == fase]
    g["par"] = g["canal"].str.split().str[0]
    w = g.pivot_table(index=["sujeito", "run", "par"], columns="cromoforo", values=coluna, aggfunc="mean").dropna(subset=["hbo", "hbr"])
    w["beta"] = w["hbo"] - w["hbr"]
    w = w.reset_index()
    return w.groupby(["sujeito", "par"], as_index=False).agg(beta=("beta", "mean"), n_runs=("run", "nunique"))

def _bh(p):
    p = np.asarray(p, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    m = pv.size
    if m == 0:
        return out
    ordem = np.argsort(pv)
    aj = np.minimum.accumulate((pv[ordem] * m / (np.arange(m) + 1))[::-1])[::-1]
    tmp = np.empty(m)
    tmp[ordem] = np.minimum(aj, 1.0)
    out[ok] = tmp
    return out


def _holm(p):
    p = np.asarray(p, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    m = pv.size
    if m == 0:
        return out
    ordem = np.argsort(pv)
    aj = np.maximum.accumulate((m - np.arange(m)) * pv[ordem])
    tmp = np.empty(m)
    tmp[ordem] = np.minimum(aj, 1.0)
    out[ok] = tmp
    return out


def teste_canais(bp, grupos, coluna_grupo="grupo", a="A", c="C", min_n=10, equal_var=False):
    """t bilateral por canal (Welch por defeito), diferença a - c com IC 95%, g de Hedges e p corrigido (BH, Holm)."""
    d = bp.merge(grupos[["sujeito", coluna_grupo]], on="sujeito", validate="many_to_one")
    linhas = []
    for par, x in d.groupby("par"):
        va = x.loc[x[coluna_grupo] == a, "beta"].dropna().to_numpy(float)
        vc = x.loc[x[coluna_grupo] == c, "beta"].dropna().to_numpy(float)
        lin = {"par": par, "n_A": va.size, "n_C": vc.size,
               "media_A": va.mean() if va.size else np.nan, "media_C": vc.mean() if vc.size else np.nan,
               "dp_A": va.std(ddof=1) if va.size > 1 else np.nan, "dp_C": vc.std(ddof=1) if vc.size > 1 else np.nan,
               "t": np.nan, "gl": np.nan, "p": np.nan, "dif_A_menos_C": np.nan, "ic95_inf": np.nan, "ic95_sup": np.nan, "g_hedges": np.nan}
        if va.size >= min_n and vc.size >= min_n:
            r = stats.ttest_ind(va, vc, equal_var=equal_var)
            sa, sc = va.var(ddof=1), vc.var(ddof=1)
            na, nc = va.size, vc.size
            dif = va.mean() - vc.mean()
            if equal_var:
                gl = na + nc - 2
                se = np.sqrt(((na - 1) * sa + (nc - 1) * sc) / gl * (1 / na + 1 / nc))
            else:
                se = np.sqrt(sa / na + sc / nc)
                gl = se ** 4 / ((sa / na) ** 2 / (na - 1) + (sc / nc) ** 2 / (nc - 1))
            tc = stats.t.ppf(0.975, gl)
            sp = np.sqrt(((na - 1) * sa + (nc - 1) * sc) / (na + nc - 2))
            j = 1 - 3 / (4 * (na + nc) - 9)
            lin.update(t=float(r.statistic), gl=float(gl), p=float(r.pvalue), dif_A_menos_C=float(dif),
                       ic95_inf=float(dif - tc * se), ic95_sup=float(dif + tc * se),
                       g_hedges=float(dif / sp * j) if sp > 0 else np.nan)
        linhas.append(lin)
    tab = pd.DataFrame(linhas)
    tab["p_fdr_bh"] = _bh(tab["p"])
    tab["p_holm"] = _holm(tab["p"])
    return tab.sort_values("par", key=lambda s: s.map(_chave_par)).reset_index(drop=True)


def figura_mapa(tab, titulo, unidade="µM", alpha=0.05, cmap_beta="RdBu_r", cmap_t="PRGn"):
    """Três colunas: beta médio de A, beta médio de C, t bilateral A vs C (t > 0: A maior)."""
    import matplotlib.pyplot as plt
    tab = tab.set_index("par")
    pares = list(tab.index)
    n = len(pares)
    med = np.column_stack([tab["media_A"], tab["media_C"]]).astype(float)
    ns = np.column_stack([tab["n_A"], tab["n_C"]])
    t = tab["t"].to_numpy(float).reshape(-1, 1)
    vb = np.nanmax(np.abs(med)) if np.isfinite(med).any() else 1.0
    vt = np.nanmax(np.abs(t)) if np.isfinite(t).any() else 1.0
    fig = plt.figure(figsize=(10.5, 12), layout="constrained")
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.035])
    axs = [fig.add_subplot(gs[0, i]) for i in range(3)]
    cb_b = fig.add_subplot(gs[1, 0:2])
    cb_t = fig.add_subplot(gs[1, 2])
    cm_b = plt.get_cmap(cmap_beta).copy(); cm_b.set_bad("0.85")
    cm_t = plt.get_cmap(cmap_t).copy(); cm_t.set_bad("0.85")
    im_b = None
    for j in range(2):
        ax = axs[j]
        im_b = ax.imshow(np.ma.masked_invalid(med[:, [j]]), cmap=cm_b, vmin=-vb, vmax=vb, aspect="auto")
        for i in range(n):
            v = med[i, j]
            txt = "sem dados" if not np.isfinite(v) else f"{v:.2f}"
            cor = "white" if np.isfinite(v) and abs(v) / vb > 0.6 else "black"
            ax.text(0, i, f"{txt}\n(n={ns[i, j]})", ha="center", va="center", fontsize=8, color=cor)
    ax = axs[2]
    im_t = ax.imshow(np.ma.masked_invalid(t), cmap=cm_t, vmin=-vt, vmax=vt, aspect="auto")
    for i, par in enumerate(pares):
        r = tab.loc[par]
        if not np.isfinite(r["t"]):
            ax.text(0, i, "n < mín.", ha="center", va="center", fontsize=8, color="black")
            continue
        marca = "†" if r["p_fdr_bh"] < alpha else ("*" if r["p"] < alpha else "")
        cor = "white" if abs(r["t"]) / vt > 0.6 else "black"
        ax.text(0, i, f"t = {r['t']:.2f}\np = {r['p']:.3f}{marca}", ha="center", va="center", fontsize=8, color=cor)
    rot = ["Atletas\ncoletivos (A)", "Atualmente\nnão federados (C)", "Teste t bilateral\nA vs C"]
    for j, ax in enumerate(axs):
        ax.set_xticks([0]); ax.set_xticklabels([rot[j]], fontsize=9)
        ax.set_yticks(range(n))
        ax.set_yticklabels([p.replace("_", "-") for p in pares] if j == 0 else [], fontsize=9)
        ax.set_xticks([-0.5, 0.5], minor=True); ax.set_yticks(np.arange(-0.5, n, 1), minor=True)
        ax.grid(which="minor", color="white", lw=1); ax.tick_params(which="both", length=0)
        for s in ax.spines.values():
            s.set_visible(False)
    axs[0].set_ylabel("Canal fonte-detetor")
    fig.colorbar(im_b, cax=cb_b, orientation="horizontal", label=f"Média do beta ({unidade})")
    fig.colorbar(im_t, cax=cb_t, orientation="horizontal", label="t (positivo: A > C)")
    fig.suptitle(titulo, fontsize=14, fontweight="bold")
    fig.text(0.5, -0.01,
             "Células A e C: beta médio por participante (média das runs utilizáveis) e n válido | Cinzento: sem dados ou n < mínimo por grupo.\n"
             "Coluna do teste: t de Welch bilateral, A − C; * p < 0,05 não corrigido; † q < 0,05 (FDR de Benjamini–Hochberg entre canais).\n"
             "Rastreio exploratório sem covariáveis; a cor das colunas A e C não indica significância.",
             ha="center", va="top", fontsize=8)
    return fig


# ---------------------------------------------------------------- mapa da cabeça em vista superior (A | C | t)
def figura_cabeca_2d(tab, caminho_probe, titulo, unidade="µM", vista="frontal", idioma="pt", alpha=0.05,
                     cmap_beta="RdBu_r", cmap_t="PRGn", valores=True, figsize=None):
    """Vista superior esquemática: círculos no ponto médio de cada canal longo; colunas A, C e t bilateral (A − C).
    vista = 'frontal' (zoom na montagem) ou 'completa' (cabeça inteira). Sem interpolação entre canais."""
    import matplotlib.pyplot as plt
    import matplotlib.patheffects as pe
    from matplotlib import cm, colors
    from matplotlib.patches import Circle, Ellipse, Polygon
    L, R = ("E", "D") if idioma == "pt" else ("L", "R")
    mont = carregar_montagem(caminho_probe)
    pos = {c["par"]: (c["xs"] + c["xd"]) / 2 for c in mont["canais"] if not c["curto"]}
    tab = tab.set_index("par")
    med = tab[["media_A", "media_C"]].to_numpy(float)
    vb = np.nanmax(np.abs(med)) if np.isfinite(med).any() else 1.0
    tv = tab["t"].to_numpy(float)
    vt = np.nanmax(np.abs(tv)) if np.isfinite(tv).any() else 1.0
    vt = max(np.ceil(vt * 2) / 2, 0.5)
    nb, nt = colors.Normalize(-vb, vb), colors.Normalize(-vt, vt)
    cb_, ct_ = plt.get_cmap(cmap_beta).copy(), plt.get_cmap(cmap_t).copy()
    raio_cab = 9.75
    if vista == "frontal":
        xlim, ylim, figsize = (-6.9, 6.9), (2.2, 11.6), figsize or (13, 6.4)
    else:
        xlim, ylim, figsize = (-11.4, 11.4), (-11.2, 12.2), figsize or (13, 6.4)
    fig, axs = plt.subplots(1, 3, figsize=figsize, layout="constrained")
    halo = [pe.withStroke(linewidth=1.6, foreground="white")]
    rc_ = 0.52
    nomes_col = ["Atletas coletivos (A)" if idioma == "pt" else "Collective-sport athletes (A)",
                 "Atualmente não federados (C)" if idioma == "pt" else "Currently non-federated (C)",
                 "Teste t bilateral, A vs C" if idioma == "pt" else "Two-tailed t-test, A vs C"]
    for k, ax in enumerate(axs):
        ax.add_patch(Circle((0, 0), raio_cab, facecolor="#f7f7f7", edgecolor="0.35", lw=1.4, zorder=0))
        ax.add_patch(Polygon([(-1.1, raio_cab - 0.05), (0, raio_cab + 1.15), (1.1, raio_cab - 0.05)], closed=False,
                             facecolor="white", edgecolor="0.35", lw=1.4, zorder=0))
        if vista == "completa":
            for sx in (-1, 1):
                ax.add_patch(Ellipse((sx * (raio_cab + 0.5), 0), 1.2, 3.6, facecolor="white", edgecolor="0.35", lw=1.2, zorder=0))
            ax.text(-(raio_cab + 2.2), 0, L, fontsize=9, fontweight="bold", ha="center", va="center")
            ax.text(raio_cab + 2.2, 0, R, fontsize=9, fontweight="bold", ha="center", va="center")
        else:
            ax.text(xlim[0] + 0.2, ylim[0] + 0.3, L, fontsize=10, fontweight="bold", ha="left", va="bottom")
            ax.text(xlim[1] - 0.2, ylim[0] + 0.3, R, fontsize=10, fontweight="bold", ha="right", va="bottom")
        ax.text(0, raio_cab + 1.5, "Anterior", fontsize=8, ha="center", va="bottom")
        ax.set_title(nomes_col[k], fontsize=11, pad=8)
        for par, (x, y) in pos.items():
            r = tab.loc[par] if par in tab.index else None
            if k < 2:
                v = np.nan if r is None else r["media_A" if k == 0 else "media_C"]
                n = 0 if r is None else int(r["n_A" if k == 0 else "n_C"])
                cor = "0.85" if not np.isfinite(v) else cb_(nb(v))
                txt_in = "" if not np.isfinite(v) else f"{v:.2f}"
                abaixo = f"n={n}"
            else:
                v = np.nan if r is None else r["t"]
                cor = "0.85" if not np.isfinite(v) else ct_(nt(v))
                marca = ""
                if r is not None and np.isfinite(v):
                    marca = "†" if r["p_fdr_bh"] < alpha else ("*" if r["p"] < alpha else "")
                txt_in = "" if not np.isfinite(v) else f"{v:.1f}"
                abaixo = "n < mín." if (r is None or not np.isfinite(v)) else f"p={r['p']:.3f}{marca}"
            ax.add_patch(Circle((x, y), rc_, facecolor=cor, edgecolor="0.25", lw=0.9, zorder=3))
            if valores and txt_in:
                ax.text(x, y, txt_in, fontsize=5.2, ha="center", va="center", zorder=5, path_effects=halo)
            ax.text(x, y + rc_ + 0.12, par.replace("_", "-"), fontsize=5, ha="center", va="bottom", zorder=5)
            ax.text(x, y - rc_ - 0.12, abaixo, fontsize=4.8, ha="center", va="top", zorder=5)
        ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.set_aspect("equal"); ax.axis("off")
    cbar_b = fig.colorbar(cm.ScalarMappable(norm=nb, cmap=cb_), ax=axs[:2], orientation="horizontal", fraction=0.05, pad=0.02, aspect=45)
    cbar_b.set_label(f"Média do beta HbO ({unidade})" if idioma == "pt" else f"Mean HbO beta ({unidade})", fontsize=9)
    cbar_t = fig.colorbar(cm.ScalarMappable(norm=nt, cmap=ct_), ax=axs[2], orientation="horizontal", fraction=0.05, pad=0.02, aspect=22)
    cbar_t.set_label("t (A − C; positivo: A > C)" if idioma == "pt" else "t (A − C; positive: A > C)", fontsize=9)
    fig.suptitle(titulo, fontsize=14, fontweight="bold")
    nota = ("Vista superior esquemática; E/D = esquerda/direita do participante. Posições 2D da montagem ICBM152; não representa reconstrução cortical.\n"
            "Círculos: beta médio por canal (média das runs utilizáveis por participante); cinzento: sem dados ou n < 10 por grupo. Sem interpolação entre canais.\n"
            "Coluna t: Welch bilateral sem covariáveis; * p < 0,05 não corrigido; † q < 0,05 (FDR-BH entre canais). Cor das colunas A e C não indica significância."
            if idioma == "pt" else
            "Schematic top view; L/R = participant's left/right. 2D positions of the ICBM152 montage; not a cortical reconstruction.\n"
            "Circles: mean beta per channel (mean of usable runs per participant); grey: no data or n < 10 per group. No interpolation between channels.\n"
            "t column: two-tailed Welch, unadjusted; * p < .05 uncorrected; † q < .05 (BH-FDR across channels). Colour in columns A and C does not indicate significance.")
    fig.text(0.5, -0.01, nota, ha="center", va="top", fontsize=7.5)
    return fig


# ---------------------------------------------------------------- montagem 2D (leitura da geometria e gravação)
def carregar_montagem(caminho):
    """Lê o probeInfo.json (coordenadas 2D) e devolve fontes, detetores e canais longos."""
    import json
    from pathlib import Path
    p = json.loads(Path(caminho).read_text(encoding="utf-8-sig"))["probeInfo"]["probes"]
    s2 = np.array(p["coords_s2"], dtype=float)
    d2 = np.array(p["coords_d2"], dtype=float)
    curtos = {tuple(x) for x in p["sdd_pairs"]}
    canais = [{"par": f"S{s}_D{d}", "curto": (s, d) in curtos, "xs": s2[s - 1], "xd": d2[d - 1]} for s, d in p["index_c"]]
    longos_d = [i for i, lab in enumerate(p["labels_d"]) if lab]
    return {"s2": s2, "d2": d2, "canais": canais, "labels_s": p["labels_s"], "labels_d": p["labels_d"], "longos_d": longos_d}


def guardar_figura(fig, base, dpi=300):
    """Grava PNG (dpi) e PDF vetorial com o mesmo nome base (sem extensão)."""
    for ext in ("png", "pdf"):
        fig.savefig(f"{base}.{ext}", dpi=dpi, bbox_inches="tight")