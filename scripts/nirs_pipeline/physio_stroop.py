"""Fisiologia (GSR e FC) do Stroop por bloco: epocas, janelas e validade.

Reutiliza a leitura (ler_snirf_fisio), a preparacao temporal (preparar_gsr_hr) e as funcoes de epocas do
physio.py do DM, que nao se alteram. Janela e baseline iguais as das epocas fNIRS do Stroop.
So leitura: nada e escrito em disco por este modulo.
v0.2 (2026-12-07): bloco com FC valida so se nao houver nenhuma amostra fora de 40-180 bpm (inclui o codigo 511 do
dispositivo) entre -1 e +15 s do inicio do bloco.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

from . import physio as ph

VERSAO_FISIO_STROOP = "nirs_pipeline_fisio_stroop_v0.2"
CONDICOES = {"1": "Congruente", "2": "Incongruente"}
BASELINE_S = ph.BASELINE_S
JANELA_S = (5.0, 15.0)
TMIN_S, TMAX_S = -5.0, 24.0
HR_MIN_BPM, HR_MAX_BPM = 40.0, 180.0
FRACAO_VALIDA_MIN = 0.8
MIN_BLOCOS_VALIDOS = 3


def blocos_stroop_fisio(stims, esperado=5):
    """Blocos a partir dos marcadores 1 (Congruente) e 2 (Incongruente), no relogio do SNIRF."""
    n = {c: len(np.asarray(stims.get(c, []), dtype=float)) for c in CONDICOES}
    if any(v != esperado for v in n.values()):
        raise ValueError(f"marcadores fora do esperado ({esperado} por condicao): {n}")
    linhas = [{"codigo": c, "condicao": nome, "onset": float(o)}
              for c, nome in CONDICOES.items() for o in np.asarray(stims[c], dtype=float)]
    b = pd.DataFrame(linhas).sort_values("onset").reset_index(drop=True)
    b.insert(0, "bloco", np.arange(1, len(b) + 1))
    return b


def epocas_blocos(preparado, blocos, fs):
    t = preparado.index.to_numpy(dtype=float)
    saida = {"blocos": blocos}
    for sinal in ("GSR", "HR"):
        saida[sinal] = ph.extrair_epocas(t, preparado[sinal].to_numpy(), blocos["onset"].to_numpy(),
                                         TMIN_S, TMAX_S, fs, baseline=BASELINE_S)
    return saida


def _valores_janela(t, y, onset, janela, fs):
    rel = np.arange(janela[0], janela[1] + 0.5 / fs, 1.0 / fs)
    tt = onset + rel
    ok = (tt >= t[0]) & (tt <= t[-1])
    v = np.full(rel.size, np.nan)
    v[ok] = np.interp(tt[ok], t, y)
    return v


def tabela_blocos(epocas, preparado, sujeito, run, fs):
    """Media na janela por bloco (GSR e FC, apos baseline) e validade.
    GSR valido: cobertura da janela >= 80%. FC valida: nenhuma amostra fora de 40-180 bpm entre -1 e +15 s (baseline e janela)."""
    blocos = epocas["blocos"]
    rel, mat_g = epocas["GSR"]
    _, mat_h = epocas["HR"]
    mg = ph.media_janela(rel, mat_g, JANELA_S)
    mh = ph.media_janela(rel, mat_h, JANELA_S)
    t = preparado.index.to_numpy(dtype=float)
    hr = preparado["HR"].to_numpy(dtype=float)
    gsr = preparado["GSR"].to_numpy(dtype=float)
    linhas = []
    for i, b in blocos.iterrows():
        vh = _valores_janela(t, hr, b["onset"], (BASELINE_S[0], JANELA_S[1]), fs)
        vg = _valores_janela(t, gsr, b["onset"], JANELA_S, fs)
        cob_h, cob_g = float(np.mean(np.isfinite(vh))), float(np.mean(np.isfinite(vg)))
        plaus = float(np.mean(np.isfinite(vh) & (vh >= HR_MIN_BPM) & (vh <= HR_MAX_BPM)))
        linhas.append({
            "sujeito": sujeito, "run": run, "bloco": int(b["bloco"]), "condicao": b["condicao"],
            "GSR_media_janela": float(mg[i]), "HR_media_janela": float(mh[i]),
            "cobertura_gsr": cob_g, "cobertura_hr": cob_h, "frac_hr_plausivel": plaus,
            "gsr_valido": bool(cob_g >= FRACAO_VALIDA_MIN and np.isfinite(mg[i])),
            "hr_valido": bool(plaus >= 1.0 - 1e-9 and np.isfinite(mh[i])),
        })
    return pd.DataFrame(linhas)


def resumo_run(tab):
    """Por run e condicao: blocos validos e media/DP das medias de janela (so blocos validos). Run com FC: >= 3 validos por condicao."""
    linhas = []
    for (suj, run, cond), g in tab.groupby(["sujeito", "run", "condicao"]):
        gv, hv = g[g["gsr_valido"]], g[g["hr_valido"]]
        linhas.append({
            "sujeito": suj, "run": run, "condicao": cond,
            "n_gsr_validos": len(gv), "GSR_media": gv["GSR_media_janela"].mean(), "GSR_dp": gv["GSR_media_janela"].std(ddof=1),
            "n_hr_validos": len(hv), "HR_media": hv["HR_media_janela"].mean(), "HR_dp": hv["HR_media_janela"].std(ddof=1),
        })
    r = pd.DataFrame(linhas)
    r["run_com_fc"] = r.groupby(["sujeito", "run"])["n_hr_validos"].transform(lambda x: bool((x >= MIN_BLOCOS_VALIDOS).all()))
    r["run_com_gsr"] = r.groupby(["sujeito", "run"])["n_gsr_validos"].transform(lambda x: bool((x >= MIN_BLOCOS_VALIDOS).all()))
    return r


def figura_curvas_blocos(epocas, titulo, unidades):
    import matplotlib.pyplot as plt
    cores = {"Congruente": "tab:blue", "Incongruente": "tab:orange"}
    b = epocas["blocos"]
    fig, axs = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
    for ax, sinal in zip(axs, ("GSR", "HR")):
        rel, mat = epocas[sinal]
        for cond, cor in cores.items():
            m = mat[(b["condicao"] == cond).to_numpy()]
            for k in range(m.shape[0]):
                ax.plot(rel, m[k], color=cor, alpha=0.2, lw=0.7)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                med = np.nanmean(m, axis=0)
            ax.plot(rel, med, color=cor, lw=2, label=f"{cond} (média de {m.shape[0]} blocos)")
        ax.axvspan(0, 10, color="0.92", zorder=0)
        ax.axvline(JANELA_S[0], color="0.5", ls=":", lw=0.8)
        ax.axvline(JANELA_S[1], color="0.5", ls=":", lw=0.8)
        ax.axhline(0, color="0.6", lw=0.6)
        ax.set_ylabel(f"{sinal} ({unidades.get(sinal, '')})")
    axs[0].legend(fontsize=8)
    axs[-1].set_xlabel("tempo desde o início do bloco (s)")
    fig.suptitle(titulo)
    fig.tight_layout()
    return fig


def figura_run_blocos(preparado, blocos, titulo, unidades):
    import matplotlib.pyplot as plt
    cores = {"Congruente": "tab:blue", "Incongruente": "tab:orange"}
    fig, axs = plt.subplots(2, 1, figsize=(11, 5), sharex=True)
    for ax, sinal in zip(axs, ("GSR", "HR")):
        ax.plot(preparado.index, preparado[sinal], lw=0.8, color="k")
        for _, b in blocos.iterrows():
            ax.axvspan(b["onset"], b["onset"] + 10.0, color=cores[b["condicao"]], alpha=0.2, zorder=0)
        ax.set_ylabel(f"{sinal} ({unidades.get(sinal, '')})")
    axs[-1].set_xlabel("tempo (s); sombreado = bloco de 10 s (azul congruente, laranja incongruente)")
    fig.suptitle(titulo)
    fig.tight_layout()
    return fig