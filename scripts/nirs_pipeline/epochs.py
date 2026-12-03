"""Analise por epocas (complementar ao GLM): media de amplitude em janelas a priori."""
import numpy as np
import pandas as pd
import mne

FASES = {
    "video": {"coluna_onset": 0, "janela_s": (5.0, 15.0)},
    "decisao": {"coluna_onset": 1, "janela_s": (3.0, 11.0)},
}
BASELINE_S = 1.0
LIMIAR_OMISSAO_S = 5.9


def medias_janela(raw_f, tri, fase, baseline_s=BASELINE_S, janela_s=None, limiar_omissao_s=LIMIAR_OMISSAO_S):
    cfg = FASES[fase]
    t0, t1 = janela_s or cfg["janela_s"]
    onsets = tri[:, cfg["coluna_onset"]]
    idx = raw_f.time_as_index(onsets, use_rounding=True)
    eventos = np.column_stack([idx + raw_f.first_samp, np.zeros(len(idx), int), np.ones(len(idx), int)]).astype(int)
    ep = mne.Epochs(
        raw_f, eventos, event_id={fase: 1}, tmin=-baseline_s, tmax=t1, baseline=(-baseline_s, 0.0),
        picks=raw_f.ch_names, preload=True, reject=None, flat=None, detrend=None, proj=False,
        reject_by_annotation=True, event_repeated="error", verbose=False,
    )
    if len(ep) != len(tri):
        raise RuntimeError(f"{fase}: {len(tri) - len(ep)} epoca(s) perdida(s); verificar limites da gravacao.")
    limite = tri[:, 1] if fase == "video" else np.r_[tri[1:, 0], np.inf]
    janela_ok = (onsets + ep.times[-1]) < limite
    ec = ep.copy().crop(tmin=t0, tmax=t1)
    dados = ec.get_data() * 1e6
    if not np.isfinite(dados).all():
        raise RuntimeError(f"{fase}: valores nao finitos na janela.")
    medias = dados.mean(axis=-1)
    omissao = (tri[:, 2] - tri[:, 1]) >= limiar_omissao_s
    n_ep, n_ch = medias.shape
    df = pd.DataFrame({
        "fase": fase,
        "tentativa": np.repeat(np.arange(1, n_ep + 1), n_ch),
        "canal": np.tile(ep.ch_names, n_ep),
        "cromoforo": np.tile(ep.get_channel_types(), n_ep),
        "media_janela_uM": medias.ravel(),
        "omissao": np.repeat(omissao, n_ch),
        "janela_ok": np.repeat(janela_ok, n_ch),
        "baseline_s": baseline_s,
        "janela_ini_s": t0,
        "janela_fim_s": t1,
        "n_amostras_janela": dados.shape[-1],
    })
    df["par"] = df["canal"].str.split().str[0]
    return df


def resumir_run(df_tentativas, excluir_omissoes_na_decisao=True):
    d = df_tentativas.copy()
    if excluir_omissoes_na_decisao:
        d = d[~((d["fase"] == "decisao") & d["omissao"])]
    return d.groupby(["fase", "canal", "par", "cromoforo"], as_index=False).agg(
        media_uM=("media_janela_uM", "mean"),
        dp_uM=("media_janela_uM", "std"),
        n_tentativas=("media_janela_uM", "size"),
    )
def curvas_roi(raw_f, tri, fase, pares_roi, baseline_s=BASELINE_S, pre_s=5.0, tmax_s=None):
    cfg = FASES[fase]
    tmax = tmax_s if tmax_s is not None else cfg["janela_s"][1]
    onsets = tri[:, cfg["coluna_onset"]]
    idx = raw_f.time_as_index(onsets, use_rounding=True)
    eventos = np.column_stack([idx + raw_f.first_samp, np.zeros(len(idx), int), np.ones(len(idx), int)]).astype(int)
    ep = mne.Epochs(
        raw_f, eventos, event_id={fase: 1}, tmin=-pre_s, tmax=tmax, baseline=(-baseline_s, 0.0),
        picks=raw_f.ch_names, preload=True, reject=None, flat=None, detrend=None, proj=False,
        reject_by_annotation=True, event_repeated="error", verbose=False,
    )
    if len(ep) != len(tri):
        raise RuntimeError(f"{fase}: {len(tri) - len(ep)} epoca(s) perdida(s).")
    dados = ep.get_data() * 1e6
    omissao = (tri[:, 2] - tri[:, 1]) >= LIMIAR_OMISSAO_S
    tipos = np.array(ep.get_channel_types())
    pares = np.array([n.split()[0] for n in ep.ch_names])
    saida = {}
    for crom in ("hbo", "hbr"):
        sel = np.isin(pares, pares_roi) & (tipos == crom)
        if sel.any():
            saida[crom] = dados[:, sel, :].mean(axis=1)
    return ep.times, saida, omissao