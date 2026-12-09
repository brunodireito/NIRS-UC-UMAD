"""Mapas por canal: beta médio de A e de C e teste t bilateral A vs C. Exploratório.

Unidade de análise: participante (média das runs utilizáveis), não a run.
A inferência primária é o modelo misto por ROI do plano a priori; aqui há um rastreio por canal com FDR.
"""
import numpy as np
import pandas as pd
from scipy import stats


def _chave_par(par):
    return tuple(int(x[1:]) for x in par.split("_"))


def beta_canal_participante(fits, coluna, variante="spm_0.005", cromoforo="hbo"):
    """Beta por participante e canal: média das runs com ajuste utilizável."""
    if coluna not in fits.columns:
        raise KeyError(f"coluna {coluna!r} inexistente; colunas: {list(fits.columns)}")
    g = fits[(fits["variante"] == variante) & fits["ajuste_utilizavel"] & (fits["cromoforo"] == cromoforo)].copy()
    g["par"] = g["canal"].str.split().str[0]
    return g.groupby(["sujeito", "par"], as_index=False).agg(beta=(coluna, "mean"), n_runs=("run", "nunique"))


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