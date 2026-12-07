"""QC de GSR, HR, PPG e SpO2 por run, a partir dos auxiliares do SNIRF (saida de physio.ler_snirf_fisio). So leitura.

Regras operacionais declaradas a priori e cegas ao grupo: sinalizam, nao excluem. O que fazer com cada estado
fica no registo de anomalias (registo.py), nao aqui.
GSR: fora de 0,05-60 uS e declive acima de 10 uS/s (Kleckner et al., 2018). HR: invalido fora de 40-180 bpm (inclui o
codigo de erro 511 do dispositivo); congelado = constante >= 60 s. PPG: razao pico cardiaco/ruido. SpO2: fracao abaixo de 90%.
v0.2 (2026-12-07): HR sem criterio de salto nem de constante >= 30 s (falsos positivos em HR baixo e pouco variavel).
"""
import numpy as np
from scipy.signal import welch

VERSAO_QC_FISIO = "nirs_pipeline_qc_fisio_v0.2"
GSR_MIN_US, GSR_MAX_US, GSR_DECLIVE_MAX = 0.05, 60.0, 10.0
HR_MIN, HR_MAX, HR_SALTO_MAX, HR_CONSTANTE_MAX_S = 40.0, 180.0, 20.0, 60.0
LACUNA_REPARAVEL_S = 5.0
SPO2_MIN, PPG_RAZAO_MIN = 90.0, 10.0
FRAC_OK, FRAC_FALHA = 0.95, 0.50


def _maior_constante_s(t, y):
    if y.size < 2:
        return 0.0
    lim = np.r_[0, np.flatnonzero(np.diff(y) != 0) + 1, y.size]
    return float((t[lim[1:] - 1] - t[lim[:-1]]).max())


def _cauda_invalida_s(ok, dt):
    idx = np.flatnonzero(ok)
    return float(ok.size * dt) if idx.size == 0 else float((ok.size - 1 - idx[-1]) * dt)


def _lacunas_invalidas_s(t, ok):
    inv = ~ok
    if not inv.any():
        return []
    dt = float(np.median(np.diff(t)))
    borda = np.diff(np.r_[0, inv.astype(int), 0])
    return [float((f - i) * dt) for i, f in zip(np.flatnonzero(borda == 1), np.flatnonzero(borda == -1))]


def qc_hr(t, y):
    dt = float(np.median(np.diff(t)))
    ok = np.isfinite(y) & (y >= HR_MIN) & (y <= HR_MAX)
    frac = float(ok.mean())
    lac = _lacunas_invalidas_s(t, ok)
    maior = max(lac) if lac else 0.0
    v = y[np.r_[True, np.diff(y) != 0]]
    saltos = float(np.mean(np.abs(np.diff(v)) > HR_SALTO_MAX)) if v.size > 1 else 0.0
    const = _maior_constante_s(t, y)
    if frac < FRAC_FALHA:
        estado = "falha"
    elif ok.all() and const < HR_CONSTANTE_MAX_S:
        estado = "ok"
    else:
        estado = "parcial"
    if estado == "ok":
        sens = "ok"
    elif estado == "parcial" and frac >= FRAC_OK and maior <= LACUNA_REPARAVEL_S and const < HR_CONSTANTE_MAX_S:
        sens = "reparavel"
    else:
        sens = "excluir"
    return {"HR_estado": estado, "HR_estado_sens": sens, "HR_frac_plausivel": frac, "HR_n_lacunas": len(lac),
            "HR_maior_lacuna_s": maior, "HR_frac_511": float(np.mean(y == 511)), "HR_cauda_invalida_s": _cauda_invalida_s(ok, dt),
            "HR_frac_saltos_gt20": saltos, "HR_constante_max_s": const, "HR_mediana": float(np.nanmedian(y)),
            "HR_min": float(np.nanmin(y)), "HR_max": float(np.nanmax(y)), "HR_n_valores": int(np.unique(y).size)}


def _declive(t, y, alvo_hz=8.0):
    fs = 1.0 / float(np.median(np.diff(t)))
    nb = max(int(round(fs / alvo_hz)), 1)
    n = (y.size // nb) * nb
    return np.diff(y[:n].reshape(-1, nb).mean(axis=1)) * (fs / nb)


def qc_gsr(t, y):
    fora = ~np.isfinite(y) | (y < GSR_MIN_US) | (y > GSR_MAX_US)
    frac_fora = float(fora.mean())
    frac_declive = float(np.mean(np.abs(_declive(t, np.nan_to_num(y))) > GSR_DECLIVE_MAX))
    dp = float(np.nanstd(y, ddof=1))
    estado = ("falha" if (frac_fora >= FRAC_FALHA or dp < 0.01) else
              "ok" if (frac_fora <= 1 - FRAC_OK and frac_declive <= 1 - FRAC_OK) else "parcial")
    return {"GSR_estado": estado, "GSR_frac_fora_0.05_60": frac_fora, "GSR_frac_declive_gt10": frac_declive,
            "GSR_min": float(np.nanmin(y)), "GSR_max": float(np.nanmax(y)), "GSR_dp": dp}


def qc_ppg(t, y, fs):
    if not np.isfinite(y).all() or np.std(y) <= 0:
        return {"PPG_estado": "anormal", "PPG_razao_cardiaca": np.nan}
    f, p = welch(y - y.mean(), fs=fs, nperseg=min(y.size, 2 ** 15))
    num = p[(f >= 0.7) & (f <= 2.5)].max()
    den = np.median(p[(f >= 5) & (f <= 15)])
    razao = float(num / den) if den > 0 else np.nan
    return {"PPG_estado": "ok" if (np.isfinite(razao) and razao >= PPG_RAZAO_MIN) else "anormal", "PPG_razao_cardiaca": razao}


def qc_spo2(y):
    frac = float(np.mean(np.isfinite(y) & (y < SPO2_MIN))) if np.isfinite(y).any() else 1.0
    return {"SpO2_estado": "ok" if (np.isfinite(y).all() and frac <= 1 - FRAC_OK) else "anormal",
            "SpO2_frac_abaixo_90": frac, "SpO2_min": float(np.nanmin(y)), "SpO2_n_valores": int(np.unique(y).size)}


def qc_run(aux, t_fnirs):
    out = {"dur_fnirs_s": float(t_fnirs[-1])}
    for sinal, fn in (("GSR", qc_gsr), ("HR", qc_hr), ("PPG", None), ("SpO2", None)):
        a = aux.get(sinal)
        if a is None:
            out[f"{sinal}_estado"] = "ausente"
            continue
        t, y = np.asarray(a["t"], float), np.asarray(a["y"], float)
        if sinal in ("GSR", "HR"):
            out.update(fn(t, y))
        elif sinal == "PPG":
            out.update(qc_ppg(t, y, 1.0 / float(np.median(np.diff(t)))))
        else:
            out.update(qc_spo2(y))
    return out