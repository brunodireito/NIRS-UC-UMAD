"""Fisiologia (GSR e FC) do DM: leitura dos auxiliares do SNIRF, preparação na grelha fNIRS e épocas.


Base no 3.b1 atualizado: F-DM.37A (leitura dos auxiliares), F-DM.39A/39B.1-39B.3 (especificação, cobertura e
preparação temporal), F-FIS.01 (nomes dos canais auxiliares e QC).
Só leitura: nada é escrito em disco por este módulo.
v0.2 (2026-12-07): validade da FC por janela (sem amostras fora de 40-180 bpm, incluindo o código de erro 511 do
dispositivo, entre o início do baseline e o fim da janela, e sem sobreposição com FC constante durante 60 s ou mais);
a média de janela da FC inválida passa a NaN (a média original fica em media_janela_bruta); reparação de lacunas
curtas de FC para a sensibilidade GSRz+HRz.
"""
from __future__ import annotations


import re
import warnings
from fractions import Fraction


import numpy as np
import pandas as pd
from scipy.signal import resample_poly


VERSAO_PHYSIO = "nirs_pipeline_physio_v0.2"

REGRAS_ROTULO = [("GSR", r"gsr"), ("PPG", r"ppg"), ("SpO2", r"spo2"), ("HR", r"hr|heart")]
FALLBACK_ROTULO = {"aux7": "GSR", "aux8": "PPG", "aux9": "SpO2", "aux10": "HR"}


BASELINE_S = (-1.0, 0.0)
JANELA_VIDEO_S = (5.0, 15.0)
JANELA_DECISAO_S = (3.0, 11.0)
LIMIAR_OMISSAO_S = 5.9

HR_MIN_BPM, HR_MAX_BPM = 40.0, 180.0
HR_CONGELADO_MIN_S = 60.0
LACUNA_REPARAVEL_S = 5.0



def _texto(ds):
    v = np.asarray(ds).reshape(-1)
    if v.size != 1:
        raise ValueError(f"{getattr(ds, 'name', '?')}: esperado um valor textual único")
    x = v[0]
    return x.decode("utf-8") if isinstance(x, bytes) else str(x)



def _tempos(grupo, n):
    t = np.asarray(grupo["time"], dtype=float).reshape(-1)
    if t.size == 2 and n != 2:
        t = t[0] + np.arange(n) * t[1]
    if t.size != n:
        raise ValueError(f"{grupo.name}: {t.size} tempos para {n} valores")
    return t



def _rotulo(chave, nome):
    for r, padrao in REGRAS_ROTULO:
        if re.search(padrao, nome, re.I):
            return r
    return FALLBACK_ROTULO.get(chave)



def ler_snirf_fisio(caminho):
    """Lê grelha fNIRS, auxiliares (GSR, PPG, SpO2, HR) e marcadores (stim) do SNIRF, no mesmo relógio."""
    import h5py


    with h5py.File(caminho, "r") as f:
        grupos = [g for k, g in f.items() if k.startswith("nirs") and isinstance(g, h5py.Group)]
        if len(grupos) != 1:
            raise ValueError(f"{caminho}: esperado um único grupo NIRS")
        nirs = grupos[0]
        n_amostras = nirs["data1"]["dataTimeSeries"].shape[0]
        t_fnirs = _tempos(nirs["data1"], n_amostras)
        aux = {}
        for nome, g in nirs.items():
            if not nome.startswith("aux") or not isinstance(g, h5py.Group):
                continue
            nome_orig = _texto(g["name"]).strip() if "name" in g else nome
            sinal = _rotulo(nome, nome_orig)
            if sinal is None:
                continue
            if sinal in aux:
                raise ValueError(f"{caminho}: auxiliar duplicado para {sinal}")
            y = np.asarray(g["dataTimeSeries"], dtype=float)
            if y.ndim == 2 and y.shape[1] == 1:
                y = y[:, 0]
            elif y.ndim != 1:
                raise ValueError(f"{caminho}: {sinal} com formato {y.shape}")
            aux[sinal] = {
                "t": _tempos(g, y.size), "y": y,
                "unidade": _texto(g["dataUnit"]).strip() if "dataUnit" in g else "",
                "nome_original": nome_orig,
            }
        stims = {}
        for nome, g in nirs.items():
            if nome.startswith("stim") and isinstance(g, h5py.Group) and "data" in g:
                cod = _texto(g["name"]).strip() if "name" in g else nome
                d = np.atleast_2d(np.asarray(g["data"], dtype=float))
                stims[cod] = np.sort(d[:, 0])
    return {"t_fnirs": t_fnirs, "aux": aux, "stims": stims}



def preparar_gsr_hr(aux, t_alvo):
    """GSR: grelha uniforme (passo mediano) + reamostragem polifásica com antialiasing (Kaiser 5.0, padtype=line),
    alinhada por interpolação linear aos tempos fNIRS. HR: última observação disponível, sem suavização.
    Sem extrapolação. Devolve (DataFrame GSR/HR indexado ao tempo, máscara, parâmetros)."""
    t_alvo = np.asarray(t_alvo, dtype=float)
    dtg = np.diff(t_alvo)
    if not np.all(dtg > 0) or not np.allclose(dtg, np.median(dtg), rtol=1e-3, atol=1e-6):
        raise ValueError("grelha fNIRS sem passo uniforme")
    fs_alvo = 1.0 / float(np.median(dtg))


    gsr, hr = aux["GSR"], aux["HR"]
    t, x = gsr["t"], gsr["y"]
    th, xh = hr["t"], hr["y"]
    for nome, ts, xs in (("GSR", t, x), ("HR", th, xh)):
        if ts.size < 2 or not np.isfinite(ts).all() or not np.isfinite(xs).all() or np.any(np.diff(ts) <= 0):
            raise ValueError(f"{nome}: entrada inválida (não finita ou tempos não crescentes)")
    dt = float(np.median(np.diff(t)))
    if np.any(np.diff(t) > 1.5 * dt):
        raise ValueError("lacuna no GSR (> 1,5 × passo mediano): requer revisão")
    fs_aux = 1.0 / dt


    n_uniforme = int(np.floor((t[-1] - t[0]) / dt)) + 1
    tu = t[0] + np.arange(n_uniforme) * dt
    tu = tu[tu <= t[-1]]
    xu = np.interp(tu, t, x)
    razao = Fraction(2.0 * fs_alvo / fs_aux).limit_denominator(10000)
    up, down = razao.numerator, razao.denominator
    fs_inter = fs_aux * up / down
    xr = resample_poly(xu, up, down, window=("kaiser", 5.0), padtype="line")
    tr = tu[0] + np.arange(len(xr)) / fs_inter
    dentro = (tr >= tu[0]) & (tr <= tu[-1])
    tr, xr = tr[dentro], xr[dentro]
    if len(tr) < 2 or not np.isfinite(xr).all():
        raise ValueError("reamostragem do GSR inválida")


    cobertura_original = (t_alvo >= t[0]) & (t_alvo <= t[-1]) & (t_alvo >= th[0]) & (t_alvo <= th[-1])
    mascara = cobertura_original & (t_alvo >= tr[0]) & (t_alvo <= tr[-1])
    if mascara.sum() < 2:
        raise ValueError("cobertura final insuficiente")
    tempos = t_alvo[mascara]
    gsr_al = np.interp(tempos, tr, xr)
    idx = np.searchsorted(th, tempos, side="right") - 1
    if np.any(idx < 0):
        raise ValueError("transporte da FC fora da cobertura")
    hr_al = xh[idx]
    df = pd.DataFrame({"GSR": gsr_al, "HR": hr_al}, index=pd.Index(tempos, name="tempo_s"))
    parametros = {
        "fs_aux_uniforme_hz": fs_aux, "fs_fnirs_hz": fs_alvo, "fs_intermedia_hz": fs_inter, "up": up, "down": down,
        "janela": "kaiser_5.0", "padtype": "line",
        "n_grelha_fnirs": int(t_alvo.size), "n_cobertura_original": int(cobertura_original.sum()),
        "n_preparadas": int(mascara.sum()), "n_adicionais_fora_cobertura": int(cobertura_original.sum() - mascara.sum()),
        "primeiro_indice_retido": int(np.flatnonzero(mascara)[0]), "ultimo_indice_retido": int(np.flatnonzero(mascara)[-1]),
        "gsr_sd": float(df["GSR"].std(ddof=1)), "hr_sd": float(df["HR"].std(ddof=1)),
    }
    return df, mascara, parametros



def tentativas_dm(stims):
    """Tentativas a partir dos marcadores 120 (vídeo), 130 (decisão) e 150 (fim da decisão)."""
    o120, o130, o150 = (np.asarray(stims.get(c, []), dtype=float) for c in ("120", "130", "150"))
    if not (len(o120) == len(o130) == len(o150)) or len(o120) == 0:
        raise ValueError(f"contagens 120/130/150 diferentes: {len(o120)}/{len(o130)}/{len(o150)}")
    t = pd.DataFrame({"tentativa": np.arange(1, len(o120) + 1), "t120": o120, "t130": o130, "t150": o150})
    t["dur_decisao_s"] = t["t150"] - t["t130"]
    t["omissao"] = t["dur_decisao_s"] >= LIMIAR_OMISSAO_S
    return t



def extrair_epocas(t, y, onsets, tmin, tmax, fs, baseline=BASELINE_S):
    """Matriz (tentativas × tempo relativo) por interpolação linear, sem extrapolar; baseline subtraído por tentativa."""
    rel = np.arange(tmin, tmax + 0.5 / fs, 1.0 / fs)
    mat = np.full((len(onsets), rel.size), np.nan)
    for i, o in enumerate(onsets):
        tt = o + rel
        ok = (tt >= t[0]) & (tt <= t[-1])
        mat[i, ok] = np.interp(tt[ok], t, y)
    b = (rel >= baseline[0] - 1e-9) & (rel <= baseline[1] + 1e-9)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        base = np.nanmean(mat[:, b], axis=1)
    return rel, mat - base[:, None]



def media_janela(rel, mat, janela):
    j = (rel >= janela[0] - 1e-9) & (rel <= janela[1] + 1e-9)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(mat[:, j], axis=1)



def segmentos_congelados(t, y, min_s=HR_CONGELADO_MIN_S):
    """Intervalos (início, fim), em segundos, em que y é constante durante min_s ou mais."""
    t = np.asarray(t, dtype=float)
    y = np.asarray(y, dtype=float)
    if y.size < 2:
        return []
    lim = np.r_[0, np.flatnonzero(np.diff(y) != 0) + 1, y.size]
    return [(float(t[a]), float(t[b - 1])) for a, b in zip(lim[:-1], lim[1:]) if t[b - 1] - t[a] >= min_s]



def hr_janela_valida(t, hr, onset, janela, congelados, baseline=BASELINE_S):
    """FC válida numa janela: intervalo [onset + início do baseline, onset + fim da janela] coberto pela série, todas as
    amostras finitas e entre 40 e 180 bpm (o 511 do dispositivo é inválido), e sem sobreposição com FC congelada."""
    a, b = onset + baseline[0], onset + janela[1]
    if a < t[0] - 1e-9 or b > t[-1] + 1e-9:
        return False
    m = (t >= a - 1e-9) & (t <= b + 1e-9)
    if m.sum() < 2:
        return False
    v = hr[m]
    if not (np.isfinite(v).all() and (v >= HR_MIN_BPM).all() and (v <= HR_MAX_BPM).all()):
        return False
    return not any(ini <= b and fim >= a for ini, fim in congelados)



def reparar_hr_lacunas_curtas(t, hr, max_s=LACUNA_REPARAVEL_S):
    """Para a sensibilidade GSRz+HRz: interpola linearmente as lacunas de FC inválida (fora de 40-180 bpm) com duração
    até max_s. Lacunas mais longas, ou no início/fim da série, ficam como estão. Devolve (hr_reparado, n_reparadas, n_nao_reparadas)."""
    t = np.asarray(t, dtype=float)
    y = np.asarray(hr, dtype=float).copy()
    ok = np.isfinite(y) & (y >= HR_MIN_BPM) & (y <= HR_MAX_BPM)
    dt = float(np.median(np.diff(t)))
    borda = np.diff(np.r_[0, (~ok).astype(int), 0])
    ini, fim = np.flatnonzero(borda == 1), np.flatnonzero(borda == -1)
    reparadas = nao_reparadas = 0
    for i, f in zip(ini, fim):
        if i == 0 or f == y.size or (f - i) * dt > max_s:
            nao_reparadas += 1
            continue
        y[i:f] = np.interp(t[i:f], [t[i - 1], t[f]], [y[i - 1], y[f]])
        reparadas += 1
    return y, reparadas, nao_reparadas



def epocas_run(preparado, tent, fs):
    """Épocas de vídeo (marcador 120) e decisão (marcador 130, sem omissões) para GSR e HR.
    Acrescenta HR_valido (uma entrada por tentativa) calculado sobre a série preparada."""
    t = preparado.index.to_numpy(dtype=float)
    hr = preparado["HR"].to_numpy(dtype=float)
    congelados = segmentos_congelados(t, hr)
    saida = {}
    for fase, col_t, (a, b), excluir_omissoes in (
        ("video", "t120", JANELA_VIDEO_S, False),
        ("decisao", "t130", JANELA_DECISAO_S, True),
    ):
        sel = tent if not excluir_omissoes else tent.loc[~tent["omissao"]]
        onsets = sel[col_t].to_numpy()
        saida[fase] = {
            sinal: extrair_epocas(t, preparado[sinal].to_numpy(), onsets, BASELINE_S[0] - 4.0, b + 1.0, fs)
            for sinal in ("GSR", "HR")
        }
        saida[fase]["tentativas"] = sel["tentativa"].to_numpy()
        saida[fase]["HR_valido"] = np.array([hr_janela_valida(t, hr, o, (a, b), congelados) for o in onsets], dtype=bool)
    return saida



def tabela_janelas(epocas, sujeito, run):
    """Uma linha por sujeito, run, fase, sinal e tentativa. media_janela da FC inválida é NaN (media_janela_bruta guarda a
    média original); valido indica se a média é utilizável."""
    linhas = []
    for fase, janela in (("video", JANELA_VIDEO_S), ("decisao", JANELA_DECISAO_S)):
        for sinal in ("GSR", "HR"):
            rel, mat = epocas[fase][sinal]
            medias = media_janela(rel, mat, janela)
            validos = epocas[fase].get("HR_valido") if sinal == "HR" else None
            if validos is None:
                validos = np.ones(len(medias), dtype=bool)
            for tent, v, ok in zip(epocas[fase]["tentativas"], medias, validos):
                util = bool(ok) and bool(np.isfinite(v))
                linhas.append({"sujeito": sujeito, "run": run, "fase": fase, "sinal": sinal,
                               "tentativa": int(tent), "media_janela": float(v) if util else np.nan,
                               "media_janela_bruta": float(v), "valido": util})
    return pd.DataFrame(linhas)



def figura_curvas(epocas, titulo, unidades):
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 2, figsize=(10, 6), sharex="col")
    for j, (fase, janela, rot) in enumerate((("video", JANELA_VIDEO_S, "Vídeo (marcador 120)"),
                                              ("decisao", JANELA_DECISAO_S, "Decisão (marcador 130)"))):
        for i, sinal in enumerate(("GSR", "HR")):
            ax = axs[i, j]
            rel, mat = epocas[fase][sinal]
            n = np.sum(np.isfinite(mat), axis=0)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                m = np.nanmean(mat, axis=0)
                se = np.where(n > 1, np.nanstd(mat, axis=0, ddof=1) / np.sqrt(np.maximum(n, 1)), np.nan)
            ax.plot(rel, m, color="#c0392b" if sinal == "GSR" else "#1f77b4", lw=1.6)
            ax.fill_between(rel, m - se, m + se, color="#c0392b" if sinal == "GSR" else "#1f77b4", alpha=0.2, lw=0)
            ax.axvline(0, color="k", ls="--", lw=0.8)
            ax.axhline(0, color="0.6", lw=0.6)
            ax.axvspan(janela[0], janela[1], color="0.93", zorder=0)
            ax.set_ylabel(f"{sinal} ({unidades.get(sinal, '')})")
            if i == 0:
                ax.set_title(f"{rot}, n = {len(epocas[fase]['tentativas'])}")
            if i == 1:
                ax.set_xlabel("tempo (s)")
    fig.suptitle(titulo)
    fig.tight_layout()
    return fig



def figura_run(preparado, stims, titulo, unidades):
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 1, figsize=(11, 5), sharex=True)
    for ax, sinal in zip(axs, ("GSR", "HR")):
        ax.plot(preparado.index, preparado[sinal], lw=0.8, color="#c0392b" if sinal == "GSR" else "#1f77b4")
        for a, b in zip(stims.get("120", []), stims.get("130", [])):
            ax.axvspan(a, b, color="0.92", zorder=0)
        ax.set_ylabel(f"{sinal} ({unidades.get(sinal, '')})")
    axs[-1].set_xlabel("tempo (s); sombreado = vídeo (120 a 130)")
    fig.suptitle(titulo)
    fig.tight_layout()
    return fig