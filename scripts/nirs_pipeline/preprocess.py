from dataclasses import dataclass

import mne
import numpy as np
import pandas as pd
from mne.preprocessing.nirs import (
    beer_lambert_law,
    optical_density,
    scalp_coupling_index,
    source_detector_distances,
    temporal_derivative_distribution_repair,
)


@dataclass(frozen=True)
class ConfigNIRS:
    sci_limiar: float = 0.7
    sci_banda_hz: tuple = (0.7, 1.5)
    sci_transicao_hz: float = 0.3
    curto_max_m: float = 0.010
    longo_min_m: float = 0.015
    ppf: float = 6.0
    filtro_hz: tuple = (0.01, 0.50)
    filtro_ordem: int = 4
    min_pares_longos_validos: int = 12
    versao: str = "nirs_pipeline_v1.1_spec_dm_v1.9"


CFG = ConfigNIRS()


def parametros_iir(cfg=CFG):
    return dict(order=cfg.filtro_ordem, ftype="butter", output="sos")


def _par(nome):
    return nome.split()[0]


def _selecionar_longos(haemo, cfg):
    dist = source_detector_distances(haemo.info, picks=np.arange(len(haemo.ch_names)))
    selecao = pd.DataFrame({
        "canal": haemo.ch_names,
        "par": [_par(n) for n in haemo.ch_names],
        "cromoforo": haemo.get_channel_types(),
        "distancia_mm": dist * 1000,
        "marcado_mau": [n in haemo.info["bads"] for n in haemo.ch_names],
    })
    selecao["incluido"] = (~selecao["marcado_mau"]) & (dist > cfg.longo_min_m)
    return selecao


def preprocessar_run(caminho_snirf, cfg=CFG):
    raw = mne.io.read_raw_snirf(str(caminho_snirf), preload=True, verbose=False)
    if any(t != "fnirs_cw_amplitude" for t in raw.get_channel_types()):
        raise RuntimeError("O SNIRF nao contem so intensidade otica continua.")

    nomes0 = list(raw.ch_names)
    dist0 = dict(zip(nomes0, source_detector_distances(raw.info)))
    intensidade = raw.get_data()
    invalido = (~np.isfinite(intensidade) | (intensidade <= 0)).any(axis=1)
    pares_invalidos = sorted({_par(n) for n, i in zip(nomes0, invalido) if i})
    removidos = [n for n in nomes0 if _par(n) in pares_invalidos]
    if removidos:
        if any(dist0[n] > cfg.curto_max_m for n in removidos):
            raise RuntimeError(f"Intensidade invalida fora de pares curtos: {pares_invalidos}")
        raw.drop_channels(removidos)

    od = optical_density(raw, verbose=False)
    bads_previos = list(od.info["bads"])
    calculo = od.copy()
    calculo.info["bads"] = []
    sci = np.asarray(
        scalp_coupling_index(
            calculo,
            l_freq=cfg.sci_banda_hz[0],
            h_freq=cfg.sci_banda_hz[1],
            l_trans_bandwidth=cfg.sci_transicao_hz,
            h_trans_bandwidth=cfg.sci_transicao_hz,
            verbose=False,
        ),
        dtype=float,
    )
    dist = source_detector_distances(od.info)
    tabela = pd.DataFrame({
        "canal": od.ch_names,
        "par": [_par(n) for n in od.ch_names],
        "SCI": sci,
        "distancia_mm": dist * 1000,
        "mau_previamente": [n in bads_previos for n in od.ch_names],
    })
    tabela["tipo_distancia"] = np.select(
        [dist < cfg.curto_max_m, dist > cfg.longo_min_m], ["curto", "longo"], default="intermedio")
    tabela["sinalizado_SCI"] = ~np.isfinite(sci) | (np.isfinite(sci) & (sci < cfg.sci_limiar))
    pares_maus = set(tabela.loc[tabela["sinalizado_SCI"] | tabela["mau_previamente"], "par"])
    tabela["marcado_mau"] = tabela["par"].isin(pares_maus)
    tabela["motivo_extra"] = ""
    if removidos:
        extra = pd.DataFrame({
            "canal": removidos,
            "par": [_par(n) for n in removidos],
            "SCI": np.nan,
            "distancia_mm": [dist0[n] * 1000 for n in removidos],
            "mau_previamente": False,
            "tipo_distancia": "curto",
            "sinalizado_SCI": True,
            "marcado_mau": True,
            "motivo_extra": "intensidade invalida; par removido do calculo",
        })
        tabela = pd.concat([tabela, extra], ignore_index=True)
    od.info["bads"] = tabela.loc[tabela["marcado_mau"] & tabela["canal"].isin(od.ch_names), "canal"].tolist()

    od = temporal_derivative_distribution_repair(od.copy(), verbose=False)
    haemo_nf = beer_lambert_law(od, ppf=cfg.ppf)
    haemo_f = haemo_nf.copy().filter(
        l_freq=cfg.filtro_hz[0], h_freq=cfg.filtro_hz[1],
        picks=np.arange(len(haemo_nf.ch_names)),
        method="iir", iir_params=parametros_iir(cfg), phase="zero", pad="reflect_limited",
        verbose=False,
    )

    selecao = _selecionar_longos(haemo_nf, cfg)
    incluidos = selecao[selecao["incluido"]]
    for par, g in incluidos.groupby("par", sort=False):
        if len(g) != 2 or set(g["cromoforo"]) != {"hbo", "hbr"}:
            raise RuntimeError(f"Par incompleto apos selecao: {par}")
    if incluidos.empty:
        raise RuntimeError("Nenhum par longo valido nesta run.")
    canais = incluidos["canal"].tolist()
    long_nf = haemo_nf.copy().pick(canais)
    long_f = haemo_f.copy().pick(canais)

    n_longos = int(incluidos["par"].nunique())
    resumo = {
        "n_pares": int(tabela["par"].nunique()),
        "n_pares_maus": int(tabela.loc[tabela["marcado_mau"], "par"].nunique()),
        "n_longos_validos": n_longos,
        "run_processavel": bool(n_longos >= cfg.min_pares_longos_validos),
        "n_curtos_validos": int(tabela[(tabela["tipo_distancia"] == "curto") & (~tabela["marcado_mau"])]["par"].nunique()),
        "pares_removidos_intensidade": pares_invalidos,
        "fs_hz": float(haemo_nf.info["sfreq"]),
        "n_amostras": int(haemo_nf.n_times),
    }
    return {"haemo_nf": haemo_nf, "haemo_f": haemo_f, "long_nf": long_nf, "long_f": long_f,
            "tabela_sci": tabela, "selecao": selecao, "resumo": resumo, "cfg": cfg}