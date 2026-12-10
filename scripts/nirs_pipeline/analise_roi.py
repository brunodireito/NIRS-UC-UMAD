"""Comparacao A vs C por ROI (betas do GLM): agregacao, teste de Welch, modelo ajustado e correcao por familias.

Unidade de analise: participante (media das runs). A ROI de cada run e a media dos canais utilizaveis
(valida com o minimo de pares definido em rois.MIN_VALIDOS).
"""
import numpy as np
import pandas as pd
from scipy import stats

from . import rois
from .mapas import _bh, _holm


def beta_roi_run(fits, coluna, variante, cromoforo):
    """Beta por run e ROI: media dos canais utilizaveis (HbD = HbO - HbR emparelhados por canal e run)."""
    if coluna not in fits.columns:
        raise KeyError(f"coluna {coluna!r} inexistente; colunas: {list(fits.columns)}")
    g = fits[(fits["variante"] == variante) & fits["ajuste_utilizavel"] & fits["cromoforo"].isin(["hbo", "hbr"])].copy()
    g["par"] = g["canal"].str.split().str[0]
    if cromoforo == "hbd":
        w = g.pivot_table(index=["sujeito", "run", "par"], columns="cromoforo", values=coluna, aggfunc="mean").dropna(subset=["hbo", "hbr"])
        c = (w["hbo"] - w["hbr"]).rename("beta").reset_index()
    else:
        c = g.loc[g["cromoforo"] == cromoforo, ["sujeito", "run", "par", coluna]].rename(columns={coluna: "beta"})
    partes = []
    for roi, lista in rois.ROIS.items():
        x = c[c["par"].isin(lista)].groupby(["sujeito", "run"], as_index=False).agg(beta=("beta", "mean"), n_canais=("par", "nunique"))
        x = x[x["n_canais"] >= rois.MIN_VALIDOS[roi]]
        x.insert(2, "roi", roi)
        partes.append(x)
    return pd.concat(partes, ignore_index=True)


def adicionar_bilateral(b_run, bases=("DLPFC",)):
    """ROI bilateral por run = media das ROI esquerda e direita, so quando ambas sao validas."""
    partes = [b_run]
    for base in bases:
        e = b_run[b_run["roi"] == f"{base}_E"].set_index(["sujeito", "run"])["beta"].rename("e")
        d = b_run[b_run["roi"] == f"{base}_D"].set_index(["sujeito", "run"])["beta"].rename("d")
        j = pd.concat([e, d], axis=1).dropna()
        if len(j):
            m = j.mean(axis=1).rename("beta").reset_index()
            m["n_canais"] = np.nan
            m["roi"] = f"{base}_bilateral"
            partes.append(m[["sujeito", "run", "roi", "beta", "n_canais"]])
    return pd.concat(partes, ignore_index=True)


def beta_roi_participante(b_run):
    return b_run.groupby(["sujeito", "roi"], as_index=False).agg(beta=("beta", "mean"), n_runs=("run", "nunique"))


def carregar_demografia(caminho, folha="Merge Dataset"):
    d = pd.read_excel(caminho, sheet_name=folha)
    for c in ("ID", "Sexo", "Chronological Age"):
        if c not in d.columns:
            raise KeyError(f"coluna {c!r} em falta no ficheiro de demografia")
    out = pd.DataFrame({"sujeito": d["ID"].astype(str).str.strip(), "idade": pd.to_numeric(d["Chronological Age"], errors="raise"),
                        "sexo_masc": d["Sexo"].astype(str).str.strip().str.lower().map({"masculino": 1.0, "feminino": 0.0})})
    if out["sexo_masc"].isna().any() or out["idade"].isna().any():
        raise ValueError("idade ou sexo em falta ou nao reconhecidos")
    return out


def _welch(va, vc):
    na, nc = len(va), len(vc)
    sa, sc = va.var(ddof=1), vc.var(ddof=1)
    r = stats.ttest_ind(va, vc, equal_var=False)
    dif = va.mean() - vc.mean()
    se = np.sqrt(sa / na + sc / nc)
    gl = se ** 4 / ((sa / na) ** 2 / (na - 1) + (sc / nc) ** 2 / (nc - 1))
    tc = stats.t.ppf(0.975, gl)
    sp = np.sqrt(((na - 1) * sa + (nc - 1) * sc) / (na + nc - 2))
    g = dif / sp * (1 - 3 / (4 * (na + nc) - 9)) if sp > 0 else np.nan
    return dict(t=float(r.statistic), gl=float(gl), p=float(r.pvalue), dif_A_menos_C=float(dif),
                ic95_inf=float(dif - tc * se), ic95_sup=float(dif + tc * se), g_hedges=float(g))


def _ols_grupo(y, grp, cov):
    X = np.column_stack([np.ones(len(y)), grp, cov]) if cov is not None and cov.size else np.column_stack([np.ones(len(y)), grp])
    n, k = X.shape
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    gl = n - k
    s2 = float(res @ res) / gl
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    t = beta[1] / se[1]
    tc = stats.t.ppf(0.975, gl)
    return dict(dif_aj=float(beta[1]), ic95_aj_inf=float(beta[1] - tc * se[1]), ic95_aj_sup=float(beta[1] + tc * se[1]),
                t_aj=float(t), gl_aj=int(gl), p_aj=float(2 * stats.t.sf(abs(t), gl)), n_aj=int(n))


def teste_roi(bp, grupos, demog=None, covariaveis=("idade", "sexo_masc"), min_n=10):
    """Por ROI: Welch A vs C e, se houver demografia, diferenca ajustada (OLS: beta ~ grupo + covariaveis)."""
    d = bp.merge(grupos[["sujeito", "grupo"]], on="sujeito", validate="many_to_one")
    if demog is not None:
        d = d.merge(demog, on="sujeito", how="left", validate="many_to_one")
    linhas = []
    for roi, x in d.groupby("roi"):
        va = x.loc[x["grupo"] == "A", "beta"].to_numpy(float)
        vc = x.loc[x["grupo"] == "C", "beta"].to_numpy(float)
        lin = {"roi": roi, "n_A": len(va), "n_C": len(vc),
               "media_A": va.mean() if len(va) else np.nan, "media_C": vc.mean() if len(vc) else np.nan,
               "dp_A": va.std(ddof=1) if len(va) > 1 else np.nan, "dp_C": vc.std(ddof=1) if len(vc) > 1 else np.nan}
        if len(va) >= min_n and len(vc) >= min_n:
            lin.update(_welch(va, vc))
            if demog is not None:
                xx = x.dropna(subset=list(covariaveis))
                if (xx["grupo"] == "A").sum() >= min_n and (xx["grupo"] == "C").sum() >= min_n:
                    lin.update(_ols_grupo(xx["beta"].to_numpy(float), (xx["grupo"] == "A").to_numpy(float),
                                          xx[list(covariaveis)].to_numpy(float)))
        linhas.append(lin)
    return pd.DataFrame(linhas)


def corrigir(tab, por, coluna_p="p_aj"):
    """Holm e BH dentro de cada familia definida por 'por' (lista de colunas)."""
    tab = tab.reset_index(drop=True).copy()
    tab["p_holm"] = np.nan
    tab["p_fdr_bh"] = np.nan
    for _, idx in tab.groupby(por).groups.items():
        tab.loc[idx, "p_holm"] = _holm(tab.loc[idx, coluna_p].to_numpy(float))
        tab.loc[idx, "p_fdr_bh"] = _bh(tab.loc[idx, coluna_p].to_numpy(float))
    return tab


def figura_floresta(tab, titulo, coluna="aj", unidade="µM"):
    """Diferenca A - C com IC 95% por ROI (ajustada por defeito); * p < 0,05 nao corrigido; † p_holm < 0,05."""
    import matplotlib.pyplot as plt
    c = {"aj": ("dif_aj", "ic95_aj_inf", "ic95_aj_sup", "p_aj"), "bruta": ("dif_A_menos_C", "ic95_inf", "ic95_sup", "p")}[coluna]
    d = tab.dropna(subset=[c[0]]).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(6, 0.45 * len(d) + 1.4))
    y = np.arange(len(d))[::-1]
    for yi, (_, r) in zip(y, d.iterrows()):
        marca = "†" if r["p_holm"] < 0.05 else ("*" if r[c[3]] < 0.05 else "")
        ax.errorbar(r[c[0]], yi, xerr=[[r[c[0]] - r[c[1]]], [r[c[2]] - r[c[0]]]], fmt="o", color="k", capsize=3, lw=1.2)
        ax.text(1.02, yi, f"p={r[c[3]]:.3f}{marca}", transform=ax.get_yaxis_transform(), va="center", fontsize=8)
    ax.axvline(0, color="0.5", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['roi']} (A {int(r['n_A'])}, C {int(r['n_C'])})" for _, r in d.iterrows()], fontsize=8)
    ax.set_xlabel(f"diferença A − C ({unidade}), IC 95%" + (" ajustada para idade e sexo" if coluna == "aj" else ""))
    ax.set_title(titulo, fontsize=10)
    fig.tight_layout()
    return fig

def figura_heatmap_roi(tab, titulo, nome_A="Grupo A", nome_C="Grupo C", casas=None):
    """Mapa de calor por ROI (formato do mapa por canal): media A, media C e teste A - C ajustado.
    tab: linhas de uma combinacao tarefa/desfecho/cromoforo (colunas de teste_roi + corrigir)."""
    import matplotlib.pyplot as plt
    from matplotlib import cm, colors
    from matplotlib.patches import Rectangle

    ordem = ["DLPFC_E", "DLPFC_D", "FP_E", "FP_D", "IFG_E", "IFG_D", None, "DLPFC_bilateral"]
    t = tab.drop_duplicates("roi").set_index("roi")
    linhas = [r for r in ordem if r is None or r in t.index]
    n = len(linhas)
    pc = "p_aj" if "p_aj" in t.columns and t["p_aj"].notna().any() else "p"
    tc = "t_aj" if pc == "p_aj" else "t"
    dc = ("dif_aj", "ic95_aj_inf", "ic95_aj_sup") if pc == "p_aj" else ("dif_A_menos_C", "ic95_inf", "ic95_sup")

    def col(nome):
        return np.array([t.at[r, nome] if (r is not None and nome in t.columns) else np.nan for r in linhas], float)

    mA, mC, T = col("media_A"), col("media_C"), col(tc)
    nA, nC = col("n_A"), col("n_C")
    vb = max(float(np.nanmax(np.abs(np.r_[mA, mC]))), 1e-6)
    vt = max(float(np.nanmax(np.abs(T))), 1.0) if np.isfinite(T).any() else 1.0
    casas = casas or (3 if vb < 0.1 else 2)
    nb, nt = colors.Normalize(-vb, vb), colors.Normalize(-vt, vt)
    cb, ct = plt.get_cmap("RdBu_r"), plt.get_cmap("PRGn")

    altura = 0.78 * n
    fig = plt.figure(figsize=(12, altura + 3.2))
    gs = fig.add_gridspec(3, 3, height_ratios=[altura, 0.45, 0.2], hspace=0.05, wspace=0.03,
                          left=0.16, right=0.98, top=1 - 0.8 / (altura + 3.2), bottom=1.55 / (altura + 3.2))
    axs = [fig.add_subplot(gs[0, j]) for j in range(3)]
    for j, (ax, vals, nome) in enumerate(zip(axs, (mA, mC, T), (nome_A, nome_C, "Diferença A − C\najustada para idade e sexo"))):
        cmap, norm = (cb, nb) if j < 2 else (ct, nt)
        for i, r in enumerate(linhas):
            if r is None:
                continue
            v = vals[i]
            y = n - 1 - i
            if not np.isfinite(v):
                ax.add_patch(Rectangle((0, y), 1, 1, fc="0.85", ec="white", lw=1.5))
                continue
            ax.add_patch(Rectangle((0, y), 1, 1, fc=cmap(norm(v)), ec="white", lw=1.5))
            cor = "white" if abs(norm(v) - 0.5) > 0.30 else "black"
            if j < 2:
                nn = nA[i] if j == 0 else nC[i]
                ax.text(0.5, y + 0.5, f"{v:+.{casas}f}\n(n={int(nn)})", ha="center", va="center", fontsize=8, color=cor)
            else:
                p, ph = t.at[r, pc], (t.at[r, "p_holm"] if "p_holm" in t.columns else np.nan)
                marca = "†" if (pd.notna(ph) and ph < 0.05) else ("*" if p < 0.05 else "")
                h = f"Holm = {ph:.2f}" if pd.notna(ph) else "Holm —"
                d, lo, hi = (t.at[r, k] for k in dc)
                ax.text(0.5, y + 0.5, f"t = {v:+.2f}   p = {p:.3f}{marca}\n{h}\nΔ = {d:+.{casas}f} [{lo:+.{casas}f}; {hi:+.{casas}f}]",
                        ha="center", va="center", fontsize=7.5, color=cor)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, n)
        ax.set_xticks([])
        ax.set_xlabel(nome, fontsize=9)
        ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
    axs[0].set_yticks([n - 1 - i + 0.5 for i, r in enumerate(linhas) if r is not None])
    nomes = {"DLPFC_bilateral": "DLPFC bilateral\n(média E + D)"}
    axs[0].set_yticklabels([nomes.get(r, f"{r}\n{' '.join(rois.ROIS.get(r, []))}") for r in linhas if r is not None], fontsize=7.5)
    axs[0].tick_params(length=0)
    axs[0].set_ylabel("ROI (canais)", fontsize=9)
    cax1, cax2 = fig.add_subplot(gs[2, 0:2]), fig.add_subplot(gs[2, 2])
    fig.colorbar(cm.ScalarMappable(norm=nb, cmap=cb), cax=cax1, orientation="horizontal").set_label("Média do beta (µM)", fontsize=9)
    fig.colorbar(cm.ScalarMappable(norm=nt, cmap=ct), cax=cax2, orientation="horizontal").set_label("t (positivo: A > C)", fontsize=9)
    fig.suptitle(titulo, fontsize=13, fontweight="bold", y=1 - 0.15 / (altura + 3.2))
    fig.text(0.5, 0.012,
             "Células A e C: beta médio por participante (ROI = média dos canais utilizáveis por run; média das runs) e n válido | Cinzento: sem dados ou n < mínimo por grupo.\n"
             "Coluna do teste: t da diferença A − C ajustada para idade e sexo (OLS); Δ em µM com IC 95 %; * p < 0,05 não corrigido; † p Holm < 0,05.\n"
             "DLPFC bilateral: família confirmatória (Holm entre HbO e HbR). Restantes ROI: família secundária (Holm entre as 6 ROI). A cor das colunas A e C não indica significância.",
             ha="center", va="bottom", fontsize=7)
    return fig