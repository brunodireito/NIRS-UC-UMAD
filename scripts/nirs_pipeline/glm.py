"""GLM de primeiro nivel (nilearn) por canal para fNIRS.

Validado contra o piloto (F-REG.05): desenho A_piloto, AR40, diferenca maxima 2,1e-7 uM.
O desenho v02 (desenho_v02) ainda nao tem teste de regressao.
"""
import warnings
from dataclasses import dataclass

import numpy as np
import pandas as pd
from nilearn.glm.first_level import make_first_level_design_matrix, run_glm
from scipy.signal import correlate

VERSAO_GLM = "nirs_pipeline_glm_v1.0_dm_v02"


@dataclass(frozen=True)
class ConfigGLM:
    hrf: str = "spm"
    deriva: str = "cosine"
    high_pass_hz: float = 0.01
    oversampling: int = 50
    inicio_diag_amostras: int = 40
    acf_ate_s: float = 20.0
    limiar_omissao_s: float = 5.9
    random_state: int = 0


CFG_GLM = ConfigGLM()
MODELOS_PADRAO = (("AR40", 40),)


def tentativas_completas(raw):
    desc = np.array([str(d).strip() for d in raw.annotations.description])
    ons = np.asarray(raw.annotations.onset, float) - float(raw.first_time)
    o = np.argsort(ons, kind="stable")
    desc, ons = desc[o], ons[o]
    tri = []
    for i in np.flatnonzero(desc == "120"):
        j = next((k for k in range(i + 1, len(desc)) if desc[k] in ("120", "130")), None)
        if j is None or desc[j] != "130":
            continue
        m = next((k for k in range(j + 1, len(desc)) if desc[k] in ("120", "130", "150")), None)
        if m is None or desc[m] != "150":
            continue
        tri.append((ons[i], ons[j], ons[m]))
    return np.array(tri, dtype=float).reshape(-1, 3)


def _montar_desenho(tempos, eventos, cfg):
    d = make_first_level_design_matrix(
        frame_times=tempos, events=eventos, hrf_model=cfg.hrf,
        drift_model=cfg.deriva, high_pass=cfg.high_pass_hz, oversampling=cfg.oversampling,
    )
    if not np.array_equal(d.index.to_numpy(float), np.asarray(tempos, float)):
        raise RuntimeError("Indice do desenho fora da grelha do sinal.")
    if not np.isfinite(d.to_numpy(float)).all():
        raise RuntimeError("Desenho com valores nao finitos.")
    return d


def desenho_a_piloto(tempos, tri, cfg=CFG_GLM):
    t120, t130, t150 = tri[:, 0], tri[:, 1], tri[:, 2]
    eventos = pd.concat([
        pd.DataFrame({"trial_type": "video", "onset": t120, "duration": t130 - t120}),
        pd.DataFrame({"trial_type": "decisao", "onset": t130, "duration": t150 - t130}),
    ], ignore_index=True)
    return _montar_desenho(tempos, eventos, cfg), eventos


def desenho_v02(tempos, tri, cfg=CFG_GLM):
    t120, t130, t150 = tri[:, 0], tri[:, 1], tri[:, 2]
    dur = t150 - t130
    om = dur >= cfg.limiar_omissao_s
    ok = ~om
    partes = [
        pd.DataFrame({"trial_type": "video", "onset": t120, "duration": t130 - t120, "modulation": 1.0}),
        pd.DataFrame({"trial_type": "decisao", "onset": t130[ok], "duration": 1.0, "modulation": 1.0}),
        pd.DataFrame({"trial_type": "decisao_rt", "onset": t130[ok], "duration": 1.0,
                      "modulation": dur[ok] - dur[ok].mean()}),
    ]
    if om.any():
        partes.append(pd.DataFrame({"trial_type": "omissao", "onset": t130[om], "duration": dur[om], "modulation": 1.0}))
    eventos = pd.concat(partes, ignore_index=True)
    return _montar_desenho(tempos, eventos, cfg), eventos


def _acf(valores, inicio, lagmax):
    z = np.asarray(valores, float).reshape(-1)[inicio:]
    z = z - z.mean()
    energia = float(np.dot(z, z))
    if not np.isfinite(energia) or energia <= 0:
        raise RuntimeError("Residuos sem variabilidade.")
    c = correlate(z, z, mode="full", method="fft")
    return c[len(z) - 1: len(z) + lagmax] / energia


def ajustar_canais(raw_long, desenho, modelos=MODELOS_PADRAO, cfg=CFG_GLM):
    nomes = list(desenho.columns)
    tarefa = [n for n in nomes if not n.startswith("drift") and n != "constant"]
    X = desenho.to_numpy(float)
    if not np.array_equal(desenho.index.to_numpy(float), raw_long.times):
        raise RuntimeError("Grelhas do desenho e do sinal diferentes.")
    tipos = dict(zip(raw_long.ch_names, raw_long.get_channel_types()))
    Y = raw_long.get_data().T * 1e6
    if not np.isfinite(Y).all():
        raise RuntimeError("Sinal com valores nao finitos.")
    sfreq = float(raw_long.info["sfreq"])
    lagmax = min(int(round(cfg.acf_ate_s * sfreq)), len(Y) - cfg.inicio_diag_amostras - 2)
    lag1s = int(round(sfreq))
    linhas = []
    for k, canal in enumerate(raw_long.ch_names):
        y = Y[:, k].reshape(-1, 1)
        for modelo, ordem in modelos:
            with warnings.catch_warnings(record=True) as cap:
                warnings.simplefilter("always")
                labels, ajustes = run_glm(
                    Y=y, X=X, noise_model="ols" if ordem == 0 else f"ar{ordem}",
                    bins=1, n_jobs=1, random_state=cfg.random_state,
                )
            if len(labels) != 1 or len(ajustes) != 1:
                raise RuntimeError(f"{canal} {modelo}: saida inesperada do run_glm.")
            res = ajustes[labels[0]]
            theta = np.asarray(res.theta, float).reshape(-1)
            cov = np.asarray(res.vcov(), float)
            if cov.ndim == 3:
                cov = cov[..., 0]
            p = X.shape[1]
            if theta.shape != (p,) or cov.shape != (p, p) or not np.isfinite(theta).all() or not np.isfinite(cov).all():
                raise RuntimeError(f"{canal} {modelo}: betas ou covariancia invalidos.")
            if ordem == 0:
                resid = y.reshape(-1) - X @ theta
                raiz, estac = np.nan, None
            else:
                resid = np.asarray(res.whitened_residuals, float).reshape(-1)
                rho = np.asarray(res.model.rho, float).reshape(-1)
                raiz = float(np.max(np.abs(np.roots(np.r_[1.0, -rho]))))
                estac = bool(raiz < 1.0)
            acf = _acf(resid, cfg.inicio_diag_amostras, lagmax)
            d = np.diag(cov)
            cov_ok = bool(
                np.allclose(cov, cov.T, rtol=1e-6, atol=1e-12)
                and np.linalg.eigvalsh((cov + cov.T) / 2).min() >= -1e-9 * np.abs(d).max()
                and (d > 0).all()
            )
            linha = {"canal": canal, "cromoforo": tipos[canal], "modelo": modelo}
            for n in tarefa:
                i = nomes.index(n)
                linha[f"beta_{n}_uM"] = float(theta[i])
                linha[f"se_{n}_uM"] = float(np.sqrt(cov[i, i]))
            if "video" in nomes and "decisao" in nomes:
                linha["cov_video_decisao_uM2"] = float(cov[nomes.index("video"), nomes.index("decisao")])
            linha.update({
                "cov_ok": cov_ok, "acf_lag1": float(acf[1]), "abs_acf_1s": float(abs(acf[lag1s])),
                "pico_abs_acf_ate_20s": float(np.max(np.abs(acf[1:]))), "raiz_max": raiz,
                "ar_estacionario": estac, "n_avisos": len(cap),
            })
            linhas.append(linha)
    return pd.DataFrame(linhas)