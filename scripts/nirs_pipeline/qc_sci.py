"""QC do acoplamento optico (SCI) por par fonte-detetor, para auditoria em lote. So leitura: nada e escrito em disco.

Mesma regra da Etapa 4 do 3.c1 (Stroop) e do DM: densidade optica a partir da intensidade bruta, SCI na gravacao completa,
antes do TDDR, banda 0,7-1,5 Hz com transicoes de 0,3 Hz; par marcado mau se alguma serie ja estava ma, ou se o SCI e
nao finito ou inferior a 0,7. Distancia fonte-detetor: curto <= 10 mm, longo >= 15 mm, intermedio nos restantes.
Cego ao grupo: nao usa nenhuma informacao sobre os participantes.
"""
import warnings

import numpy as np
import pandas as pd
from scipy.signal import welch

VERSAO_QC_SCI = "nirs_pipeline_qc_sci_v0.1"
LIMIAR_SCI = 0.7
BANDA_SCI_HZ = (0.7, 1.5)
TRANSICAO_HZ = 0.3
CURTO_MAX_M, LONGO_MIN_M = 0.010, 0.015
PADRAO_PASTA = {"DM": "tk-dm_run-{run}", "Stroop": "tk-stroop_run-{run}"}


def localizar_snirf(raiz, sujeito, tarefa, run):
    base = raiz / sujeito / "nirs"
    padrao = PADRAO_PASTA[tarefa].format(run=run)
    pastas = sorted(p for p in base.iterdir() if p.is_dir() and padrao in p.name.lower())
    if len(pastas) != 1:
        raise RuntimeError(f"{sujeito} {tarefa} run {run}: {len(pastas)} pastas")
    snirfs = sorted(pastas[0].glob("*.snirf"))
    if len(snirfs) != 1:
        raise RuntimeError(f"{sujeito} {tarefa} run {run}: {len(snirfs)} SNIRF")
    return snirfs[0]


def fracao_cardiaca(x, fs, banda=BANDA_SCI_HZ):
    """Fracao da potencia (0,01-2 Hz) que cai na banda cardiaca; diagnostico, nao entra na regra de qualidade."""
    x = np.asarray(x, dtype=float)
    f, p = welch(x - x.mean(), fs=fs, nperseg=min(x.size, int(round(60 * fs))))
    total = p[(f >= 0.01) & (f <= 2.0)].sum()
    if not np.isfinite(total) or total <= 0:
        return np.nan
    return float(p[(f >= banda[0]) & (f <= banda[1])].sum() / total)


def agregar_pares(serie, tarefa, sujeito, run):
    """De uma tabela por serie (canal) para uma linha por par, aplicando a regra de qualidade."""
    s = serie.copy()
    s["tipo"] = np.select([s["dist_m"] <= CURTO_MAX_M, s["dist_m"] >= LONGO_MIN_M], ["curto", "longo"], default="intermedio")
    s["sinalizado"] = s["sci_nao_finito"] | s["sci_abaixo"]
    maus = set(s.loc[s["sinalizado"] | s["mau_previo"], "par"])
    g = s.groupby("par", sort=False)
    p = g.agg(distancia_mm=("dist_m", "first"), tipo=("tipo", "first"), n_tipos=("tipo", "nunique"), n_series=("canal", "size"),
              sci_min=("sci", "min"), sci_max=("sci", "max"), sci_nao_finito=("sci_nao_finito", "any"),
              mau_previo=("mau_previo", "any"), int_media=("int_media", "mean"), cv_medio=("cv", "mean"),
              frac_cardiaca=("frac_cardiaca", "mean")).reset_index()
    p["distancia_mm"] = p["distancia_mm"] * 1000.0
    if not p["n_series"].eq(2).all() or not p["n_tipos"].eq(1).all():
        raise RuntimeError(f"{sujeito} {tarefa} run {run}: pares sem duas series ou com classificacao divergente")
    p["valido"] = ~p["par"].isin(maus)
    p = p.drop(columns=["n_tipos", "n_series"])
    p.insert(0, "run", int(run))
    p.insert(0, "sujeito", sujeito)
    p.insert(0, "tarefa", tarefa)
    return p


def auditar_raw(raw, tarefa, sujeito, run):
    import mne
    if set(raw.get_channel_types()) != {"fnirs_cw_amplitude"}:
        raise ValueError("esperava apenas series de intensidade fNIRS")
    x = raw.get_data()
    with warnings.catch_warnings(record=True) as avisos:
        warnings.simplefilter("always")
        od = mne.preprocessing.nirs.optical_density(raw.copy(), verbose=False)
        if not np.isfinite(od.get_data()).all():
            raise ValueError("densidade optica nao finita")
        calc = od.copy()
        calc.info["bads"] = []
        sci = np.asarray(mne.preprocessing.nirs.scalp_coupling_index(
            calc, l_freq=BANDA_SCI_HZ[0], h_freq=BANDA_SCI_HZ[1], l_trans_bandwidth=TRANSICAO_HZ,
            h_trans_bandwidth=TRANSICAO_HZ, verbose=False), dtype=float)
    dist = np.asarray(mne.preprocessing.nirs.source_detector_distances(od.info), dtype=float)
    nomes = od.ch_names
    if sci.shape != (len(nomes),) or dist.shape != (len(nomes),):
        raise RuntimeError("SCI ou distancias nao correspondem as series")
    if not np.isfinite(dist).all() or (dist <= 0).any():
        raise ValueError("distancias nao finitas ou nao positivas")
    fs = float(od.info["sfreq"])
    xod = od.get_data()
    media = x.mean(axis=1)
    serie = pd.DataFrame({
        "canal": nomes, "par": [n.split(" ")[0] for n in nomes], "dist_m": dist, "sci": sci,
        "sci_nao_finito": ~np.isfinite(sci), "sci_abaixo": np.isfinite(sci) & (sci < LIMIAR_SCI),
        "mau_previo": [n in set(od.info["bads"]) for n in nomes],
        "int_media": media, "cv": np.where(media > 0, x.std(axis=1, ddof=1) / np.where(media > 0, media, 1.0), np.nan),
        "frac_cardiaca": [fracao_cardiaca(v, fs) for v in xod],
    })
    return agregar_pares(serie, tarefa, sujeito, run), "; ".join(dict.fromkeys(str(a.message) for a in avisos))


def auditar_run(caminho, tarefa, sujeito, run):
    import mne
    raw = mne.io.read_raw_snirf(str(caminho), preload=True, verbose=False)
    return auditar_raw(raw, tarefa, sujeito, run)


def resumo_runs(pares):
    linhas = []
    for (tarefa, sujeito, run), g in pares.groupby(["tarefa", "sujeito", "run"], sort=True):
        c, l = g[g["tipo"] == "curto"], g[g["tipo"] == "longo"]
        linhas.append({
            "tarefa": tarefa, "sujeito": sujeito, "run": int(run), "n_pares": len(g), "n_curtos": len(c),
            "n_curtos_elegiveis": int(c["valido"].sum()), "n_longos": len(l), "n_longos_validos": int(l["valido"].sum()),
            "n_intermedios": int((g["tipo"] == "intermedio").sum()),
            "sci_curtos_max": float(c["sci_min"].max()) if len(c) else np.nan,
            "sci_curtos_mediano": float(c["sci_min"].median()) if len(c) else np.nan,
        })
    return pd.DataFrame(linhas)