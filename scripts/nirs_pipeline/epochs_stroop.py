"""Epocas por bloco do Stroop (Congruente e Incongruente).

Sem equivalente no 3.c1. Base: especificacao DM (baseline de 1 s, janela 5-15 s) e notebook 21.
Epocas sem rejeicao; o GLM e a referencia e as epocas sao complemento descritivo.
"""
import mne
import numpy as np
import pandas as pd

VERSAO_EPOCAS_STROOP = "nirs_pipeline_epocas_stroop_v0.1"
CONDICOES = {1: "Congruente", 2: "Incongruente"}
BASELINE_S = (-1.0, 0.0)
BASELINE_SENS_S = (-5.0, 0.0)
JANELA_S = (5.0, 15.0)
TMIN_S, TMAX_S = -5.0, 24.0


def epocas_blocos(raw, esperado=5):
    """Uma epoca por bloco, sem baseline aplicada (aplica-se depois, por baseline escolhida)."""
    ev, ev_id = mne.events_from_annotations(raw, event_id={"1": 1, "2": 2}, verbose=False)
    if len(ev) > 1 and np.diff(ev[:, 0]).min() / raw.info["sfreq"] < JANELA_S[1] + 1.0:
        raise RuntimeError("Blocos demasiado proximos para a janela de analise.")
    ep = mne.Epochs(raw, ev, event_id=ev_id, tmin=TMIN_S, tmax=TMAX_S, baseline=None,
                    picks=raw.ch_names, preload=True, reject=None, flat=None, detrend=None, proj=False,
                    reject_by_annotation=True, event_repeated="error", verbose=False)
    perdidas = sum(len(x) > 0 for x in ep.drop_log)
    cod = ep.events[:, 2]
    if perdidas or int((cod == 1).sum()) != esperado or int((cod == 2).sum()) != esperado:
        raise RuntimeError(f"Epocas fora do esperado: {int((cod == 1).sum())} congruentes, "
                           f"{int((cod == 2).sum())} incongruentes, {perdidas} perdidas.")
    return ep


def media_janela(ep, baseline=BASELINE_S, janela=JANELA_S):
    """Media na janela por bloco e canal, em uM, depois de subtrair a baseline."""
    e = ep.copy().apply_baseline(baseline, verbose=False).crop(*janela)
    d = e.get_data().mean(axis=2) * 1e6
    n_ep, n_ch = d.shape
    cond = np.where(e.events[:, 2] == 1, "Congruente", "Incongruente")
    return pd.DataFrame({
        "bloco": np.repeat(np.arange(1, n_ep + 1), n_ch),
        "condicao": np.repeat(cond, n_ch),
        "canal": np.tile(e.ch_names, n_ep),
        "cromoforo": np.tile(e.get_channel_types(), n_ep),
        "media_janela_uM": d.ravel(),
    })


def curvas_blocos(ep, baseline=BASELINE_S):
    """Curva por bloco (mediana entre canais), em uM: {(condicao, cromoforo): array (n_blocos, n_tempos)}."""
    e = ep.copy().apply_baseline(baseline, verbose=False)
    X = e.get_data() * 1e6
    tipos = np.array(e.get_channel_types())
    cod = e.events[:, 2]
    saida = {}
    for crom in ("hbo", "hbr"):
        idx = tipos == crom
        for c, nome in CONDICOES.items():
            saida[(nome, crom)] = np.median(X[cod == c][:, idx, :], axis=1)
    return e.times, saida