"""Orquestracao dos lotes DM e Stroop com os modulos validados (nao altera nenhum deles).


Cada processar_* trata UMA run e devolve um dict de DataFrames; gravar_run/consolidar tratam do disco.
O registo (registo.py) decide o que cada run alimenta; as anomalias automaticas sinalizam, nao excluem.
Cego ao grupo: nenhuma funcao usa informacao sobre os participantes alem do identificador.
"""
import json
import subprocess
import time
import zipfile
from dataclasses import replace
from datetime import datetime
from pathlib import Path


import numpy as np
import pandas as pd


from . import config, epochs, epochs_stroop, glm, physio, physio_stroop, preprocess, qc_fisio, qc_sci, registo, rois, sensibilidades


VERSAO_LOTE = "nirs_pipeline_lote_v0.1"
ELEGIVEIS = [f"sub-{i:03d}" for i in range(1, 55) if i not in (14, 23, 32)]
PILOTO = [("sub-001", 1), ("sub-001", 2), ("sub-002", 1), ("sub-002", 2)]
TESTE_DM = PILOTO + [("sub-015", 1)]
MIN_TENTATIVAS_DM = 8
TRIGGERS_DM = {"100": 1, "110": 10, "120": 10, "130": 10, "150": 10, "160": 1}
TRIGGERS_STROOP = {"1": 5, "2": 5}
MAX_INTERVALO_DERIVA_S = 50.0
LIMIAR_ACF_SUSPEITO = 0.30


def marca_tempo():
    return datetime.now().strftime("%Y%m%d_%H%M%S")



def runs_a_processar(runs=None, sujeitos=ELEGIVEIS):
    return list(runs) if runs is not None else [(s, r) for s in sujeitos for r in (1, 2)]



def carimbo_lote():
    c = config.carimbo()
    try:
        sujo = bool(subprocess.check_output(["git", "status", "--porcelain", "--", "."], cwd=Path(__file__).parent, text=True).strip())
    except Exception:
        sujo = None
    c["codigo_com_alteracoes"] = sujo
    c.update({
        "versao_lote": VERSAO_LOTE, "versao_preprocess": preprocess.CFG.versao, "versao_glm": glm.VERSAO_GLM,
        "versao_glm_stroop": glm.VERSAO_GLM_STROOP, "versao_physio": physio.VERSAO_PHYSIO,
        "versao_fisio_stroop": physio_stroop.VERSAO_FISIO_STROOP, "versao_qc_fisio": qc_fisio.VERSAO_QC_FISIO,
        "versao_qc_sci": qc_sci.VERSAO_QC_SCI, "versao_epocas_stroop": epochs_stroop.VERSAO_EPOCAS_STROOP,
        "versao_sensibilidades": sensibilidades.VERSAO_SENSIBILIDADES,
    })
    return c



# ---------------------------------------------------------------- auxiliares
def _info(tarefa, sujeito, run, reg):
    info = {"tarefa": tarefa, "sujeito": sujeito, "run": int(run), "versao_lote": VERSAO_LOTE, "anomalias_auto": []}
    for f in registo.FLUXOS:
        info[f"reg_{f}"] = registo.estado(reg, tarefa, sujeito, run, f)
    return info



def _fechar(info):
    d = dict(info)
    d["anomalias_auto"] = ";".join(d["anomalias_auto"])
    return pd.DataFrame([d])



def _ident(df, tarefa, sujeito, run):
    d = df.copy()
    d.insert(0, "run", int(run))
    d.insert(0, "sujeito", sujeito)
    d.insert(0, "tarefa", tarefa)
    return d



def _tentar(info, nome, fn):
    try:
        return fn()
    except Exception as e:
        info[f"erro_{nome}"] = f"{type(e).__name__}: {str(e)[:200]}"
        info["anomalias_auto"].append(f"erro_{nome}")
        return None



def _preproc(caminho, info):
    pre = preprocess.preprocessar_run(caminho)
    r = dict(pre["resumo"])
    removidos = r.pop("pares_removidos_intensidade")
    info["pares_removidos_intensidade"] = ",".join(removidos)
    info.update(r)
    if removidos:
        info["anomalias_auto"].append("intensidade_invalida:" + ",".join(removidos))
    if not r["run_processavel"]:
        info["anomalias_auto"].append("run_nao_processavel")
    return pre



def _contagens(stims, esperado, info):
    for cod, n in esperado.items():
        obtido = len(np.asarray(stims.get(cod, []), dtype=float))
        if obtido != n:
            info["anomalias_auto"].append(f"trigger_{cod}:{obtido}/{n}")



def _fisio_base(caminho, info, esperado):
    d = physio.ler_snirf_fisio(caminho)
    q = qc_fisio.qc_run(d["aux"], d["t_fnirs"])
    info.update(q)
    for s in ("GSR", "HR", "PPG", "SpO2"):
        if q.get(f"{s}_estado") != "ok":
            info["anomalias_auto"].append(f"{s}_{q.get(f'{s}_estado')}")
    _contagens(d["stims"], esperado, info)
    prep, mask, par = physio.preparar_gsr_hr(d["aux"], d["t_fnirs"])
    info.update({f"prep_{k}": par[k] for k in ("n_preparadas", "n_adicionais_fora_cobertura", "up", "down")})
    return d, q, prep, mask, par



def _resumo_fits(f, prefixo):
    return {f"{prefixo}n_ajustes": int(len(f)), f"{prefixo}n_cov_invalida": int((~f["cov_ok"].astype(bool)).sum()),
            f"{prefixo}n_ar_nao_estacionario": int(f["ar_estacionario"].eq(False).sum()),
            f"{prefixo}pico_acf_mediano": float(f["pico_abs_acf_ate_20s"].median())}



def _flag_fits(info, resumo):
    if resumo["glm_n_cov_invalida"] or resumo["glm_n_ar_nao_estacionario"]:
        info["anomalias_auto"].append("glm_ajustes_invalidos")



def auditoria_desenho(des, nome):
    A = des.to_numpy(float)
    An = A / np.linalg.norm(A, axis=0)
    out = {"desenho": nome, "n_amostras": int(A.shape[0]), "n_colunas": int(A.shape[1]), "posto": int(np.linalg.matrix_rank(A)),
           "condicionamento_normalizado": float(np.linalg.cond(An))}
    for c in des.columns:
        if not c.startswith("drift") and c != "constant":
            out[f"VIF_{c}"] = sensibilidades.vif(des, c)
    return out



def diagnostico_desenho_dm(des, ev, tri, cfg=None):
    cfg = cfg or glm.CFG_GLM
    dur = tri[:, 2] - tri[:, 1]
    om = dur >= cfg.limiar_omissao_s
    A = des.to_numpy(float)
    An = A / np.linalg.norm(A, axis=0)
    cols = list(des.columns)
    t = des.index.to_numpy(float)
    fim = (ev["onset"] + ev["duration"]).to_numpy(float)
    posto = int(np.linalg.matrix_rank(A))

    def corr(a, b):
        return float(np.corrcoef(des[a], des[b])[0, 1]) if a in cols and b in cols else np.nan

    return {"n_tentativas": int(len(tri)), "n_omissoes": int(om.sum()), "excluida_regra_8": bool(len(tri) < MIN_TENTATIVAS_DM),
            "rt_mediano_s": float(np.median(dur[~om])) if (~om).any() else np.nan,
            "rt_medio_s": float(dur[~om].mean()) if (~om).any() else np.nan,
            "n_colunas": int(A.shape[1]), "posto": posto, "posto_completo": bool(posto == A.shape[1]),
            "condicionamento_normalizado": float(np.linalg.cond(An)),
            "r_decisao_decisao_rt": corr("decisao", "decisao_rt"), "r_video_decisao": corr("video", "decisao"),
            "eventos_dentro_da_gravacao": bool(ev["onset"].min() >= t[0] and fim.max() <= t[-1] + 1e-9)}



def tentativas_dm_completas(stims):
    """Tentativas completas (120 -> 130 -> 150) a partir dos marcadores do SNIRF, no relogio da fisiologia."""
    ev = sorted((float(o), c) for c in ("120", "130", "150") for o in np.asarray(stims.get(c, []), dtype=float))
    cod, ons = [c for _, c in ev], [o for o, _ in ev]
    tri = []
    for i, c in enumerate(cod):
        if c != "120":
            continue
        j = next((k for k in range(i + 1, len(cod)) if cod[k] in ("120", "130")), None)
        if j is None or cod[j] != "130":
            continue
        m = next((k for k in range(j + 1, len(cod)) if cod[k] in ("120", "130", "150")), None)
        if m is None or cod[m] != "150":
            continue
        tri.append((ons[i], ons[j], ons[m]))
    t = pd.DataFrame(tri, columns=["t120", "t130", "t150"])
    t.insert(0, "tentativa", np.arange(1, len(t) + 1))
    t["dur_decisao_s"] = t["t150"] - t["t130"]
    t["omissao"] = t["dur_decisao_s"] >= physio.LIMIAR_OMISSAO_S
    return t



def hr_para_sensibilidade(prep):
    """FC para o HRz: repara lacunas curtas (<= 5 s) antes do z-score; falha se restar qualquer valor invalido."""
    t = prep.index.to_numpy(float)
    hr, n_rep, n_nao = physio.reparar_hr_lacunas_curtas(t, prep["HR"].to_numpy(float))
    if n_nao or not ((hr >= physio.HR_MIN_BPM) & (hr <= physio.HR_MAX_BPM)).all():
        raise ValueError("FC com valores invalidos que a reparacao nao resolve")
    out = prep.copy()
    out["HR"] = hr
    out.attrs["hr_lacunas_reparadas"] = int(n_rep)
    return out



def _aplicar_registo_fisio_dm(tab, gsr_on, hr_on):
    t = tab.copy()
    for sinal, on in (("GSR", gsr_on), ("HR", hr_on)):
        if not on:
            m = t["sinal"] == sinal
            t.loc[m, "valido"] = False
            t.loc[m, "media_janela"] = np.nan
    return t



def _sens(raw, mask, prep, montar_desenho, cfg, contrastes, efeitos):
    idx = sensibilidades.indices_comuns(mask)
    fatia = sensibilidades.FatiaRaw(raw, idx)
    prep_s = hr_para_sensibilidade(prep)
    if not np.allclose(prep_s.index.to_numpy(float), fatia.times, rtol=0, atol=1e-6):
        raise ValueError("grelha da fisiologia diferente da do fNIRS")
    ref_des = montar_desenho(fatia.times)
    aum_des = sensibilidades.desenho_aumentado(ref_des, prep_s)
    ref = glm.ajustar_canais(fatia, ref_des, cfg=cfg, contrastes=contrastes)
    aum = glm.ajustar_canais(fatia, aum_des, cfg=cfg, contrastes=contrastes)
    efeitos = {k: v for k, v in efeitos.items() if v[0] in ref.columns and v[0] in aum.columns}
    comp = sensibilidades.comparar(ref, aum, efeitos)
    fits = pd.concat([ref.assign(desenho="referencia"), aum.assign(desenho="aumentado")], ignore_index=True)
    aud = pd.DataFrame([auditoria_desenho(ref_des, "referencia"), auditoria_desenho(aum_des, "aumentado")])
    return fits, comp, aud, prep_s.attrs["hr_lacunas_reparadas"], int(len(idx))



# ---------------------------------------------------------------- Stroop
def variantes_stroop():
    base = glm.CFG_GLM_STROOP
    return {"spm_0.005": base, "glover_0.005": replace(base, hrf="glover"), "spm_0.01": replace(base, high_pass_hz=0.01)}



def _epocas_stroop_blocos(raw, esperado=5):
    """Epocas por bloco; se a gravacao comeca menos de 5 s antes do 1.o bloco, repete com tmin = -1 s."""
    try:
        return epochs_stroop.epocas_blocos(raw, esperado), epochs_stroop.TMIN_S
    except RuntimeError:
        import mne
        ev, ev_id = mne.events_from_annotations(raw, event_id={"1": 1, "2": 2}, verbose=False)
        ep = mne.Epochs(raw, ev, event_id=ev_id, tmin=-1.0, tmax=epochs_stroop.TMAX_S, baseline=None, picks=raw.ch_names,
                        preload=True, reject=None, flat=None, detrend=None, proj=False, reject_by_annotation=True,
                        event_repeated="error", verbose=False)
        cod = ep.events[:, 2]
        perdidas = sum(len(x) > 0 for x in ep.drop_log)
        if perdidas or int((cod == 1).sum()) != esperado or int((cod == 2).sum()) != esperado:
            raise RuntimeError(f"Epocas fora do esperado mesmo com tmin=-1 s: {int((cod == 1).sum())} congruentes, "
                               f"{int((cod == 2).sum())} incongruentes, {perdidas} perdidas.")
        return ep, -1.0



def processar_stroop(sujeito, run, reg, raiz, com_sens=True):
    saida, info = {}, _info("Stroop", sujeito, run, reg)
    glm_on, ep_on = info["reg_fnirs_glm"] != "excluir", info["reg_fnirs_epocas"] != "excluir"
    gsr_on, hr_on = info["reg_fisio_gsr"] != "excluir", info["reg_fisio_hr"] != "excluir"
    if not (glm_on or ep_on or gsr_on or hr_on):
        info["motivo"] = "excluida pelo registo em todos os fluxos"
        saida["run"] = _fechar(info)
        return saida
    caminho = qc_sci.localizar_snirf(raiz, sujeito, "Stroop", run)
    info["snirf"] = caminho.name
    pre = blocos = None
    if glm_on or ep_on:
        pre = _preproc(caminho, info)
        saida["sci"] = _ident(pre["tabela_sci"], "Stroop", sujeito, run)
        if pre["resumo"]["run_processavel"]:
            blocos = _tentar(info, "blocos", lambda: glm.blocos_stroop(pre["long_nf"]))
    if blocos is not None:
        info.update(glm.regra_deriva(blocos))
        if not info["cumpre_regra"]:
            info["anomalias_auto"].append("deriva_fora_da_regra")
        if glm_on:
            def _glm():
                fits, aud = [], []
                for nome, cfg in variantes_stroop().items():
                    des, _ = glm.desenho_stroop(pre["long_nf"].times, blocos, cfg)
                    f = glm.ajustar_canais(pre["long_nf"], des, cfg=cfg, contrastes=glm.CONTRASTES_STROOP)
                    fits.append(f.assign(variante=nome))
                    a = auditoria_desenho(des, nome)
                    a["variante"] = a.pop("desenho")
                    aud.append(a)
                return pd.concat(fits, ignore_index=True), pd.DataFrame(aud)
            r = _tentar(info, "glm", _glm)
            if r is not None:
                saida["glm_fits"], saida["glm_desenhos"] = _ident(r[0], "Stroop", sujeito, run), _ident(r[1], "Stroop", sujeito, run)
                resumo = _resumo_fits(r[0][r[0]["variante"] == "spm_0.005"], "glm_")
                info.update(resumo)
                _flag_fits(info, resumo)
        if ep_on:
            def _ep():
                ep, tmin = _epocas_stroop_blocos(pre["long_f"])
                info["epocas_tmin_s"] = tmin
                partes = [epochs_stroop.media_janela(ep).assign(baseline="-1_0")]
                if tmin <= epochs_stroop.BASELINE_SENS_S[0]:
                    partes.append(epochs_stroop.media_janela(ep, baseline=epochs_stroop.BASELINE_SENS_S).assign(baseline="-5_0"))
                else:
                    info["anomalias_auto"].append("epocas_sem_baseline_-5_0")
                return pd.concat(partes, ignore_index=True)
            e = _tentar(info, "epocas", _ep)
            if e is not None:
                saida["epocas"] = _ident(e, "Stroop", sujeito, run)
    base = _tentar(info, "fisio", lambda: _fisio_base(caminho, info, TRIGGERS_STROOP)) if (gsr_on or hr_on) else None
    if base is not None:
        d, q, prep, mask, par = base
        fs = par["fs_fnirs_hz"]

        def _tab():
            bl = physio_stroop.blocos_stroop_fisio(d["stims"])
            tab = physio_stroop.tabela_blocos(physio_stroop.epocas_blocos(prep, bl, fs), prep, sujeito, run, fs)
            tab.insert(0, "tarefa", "Stroop")
            if not gsr_on:
                tab["gsr_valido"] = False
            if not hr_on:
                tab["hr_valido"] = False
            return tab
        tab = _tentar(info, "fisio_blocos", _tab)
        if tab is not None:
            saida["fisio_blocos"] = tab
        ok = q.get("GSR_estado") == "ok" and q.get("HR_estado_sens") in ("ok", "reparavel")
        info["sens_elegivel"] = bool(ok and info["reg_sens_gsr_hr"] != "excluir")
        if com_sens and info["sens_elegivel"] and blocos is not None and pre is not None and glm_on:
            cfg0 = glm.CFG_GLM_STROOP
            s = _tentar(info, "sens", lambda: _sens(pre["long_nf"], mask, prep, lambda t: glm.desenho_stroop(t, blocos, cfg0)[0],
                                                    cfg0, glm.CONTRASTES_STROOP, sensibilidades.EFEITOS_STROOP))
            if s is not None:
                saida["sens_fits"], saida["sens_comparacao"], saida["sens_desenhos"] = (_ident(x, "Stroop", sujeito, run) for x in s[:3])
                info["sens_hr_lacunas_reparadas"], info["sens_n_amostras"] = s[3], s[4]
    saida["run"] = _fechar(info)
    return saida



# ---------------------------------------------------------------- DM
def processar_dm(sujeito, run, reg, raiz, com_sens=True):
    saida, info = {}, _info("DM", sujeito, run, reg)
    glm_on, ep_on = info["reg_fnirs_glm"] != "excluir", info["reg_fnirs_epocas"] != "excluir"
    gsr_on, hr_on = info["reg_fisio_gsr"] != "excluir", info["reg_fisio_hr"] != "excluir"
    if not (glm_on or ep_on or gsr_on or hr_on):
        info["motivo"] = "excluida pelo registo em todos os fluxos"
        saida["run"] = _fechar(info)
        return saida
    caminho = qc_sci.localizar_snirf(raiz, sujeito, "DM", run)
    info["snirf"] = caminho.name
    pre = tri = None
    if glm_on or ep_on:
        pre = _preproc(caminho, info)
        saida["sci"] = _ident(pre["tabela_sci"], "DM", sujeito, run)
        if pre["resumo"]["run_processavel"]:
            tri = glm.tentativas_completas(pre["long_nf"])
            info["n_tentativas_completas"] = int(len(tri))
            if len(tri) < 10:
                info["anomalias_auto"].append(f"tentativas_completas:{len(tri)}/10")
            if len(tri) == 0:
                info["anomalias_auto"].append("sem_tentativas_completas")
                tri = None
    if tri is not None:
        corte, pior = rois.regra_deriva_hz([tri[:, 0], tri[:, 1]])
        info["maior_intervalo_mesma_condicao_s"] = float(pior)
        info["cumpre_regra_deriva"] = bool(corte >= glm.CFG_GLM.high_pass_hz - 1e-12)
        if pior >= MAX_INTERVALO_DERIVA_S or not info["cumpre_regra_deriva"]:
            info["anomalias_auto"].append("deriva_fora_da_regra")
        if glm_on:
            def _glm():
                t = pre["long_nf"].times
                des, ev = glm.desenho_v02(t, tri)
                info.update(diagnostico_desenho_dm(des, ev, tri))
                if not info["posto_completo"]:
                    info["anomalias_auto"].append("desenho_sem_posto_completo")
                des_a, _ = glm.desenho_a_piloto(t, tri)
                f = glm.ajustar_canais(pre["long_nf"], des).assign(variante="v02")
                fa = glm.ajustar_canais(pre["long_nf"], des_a).assign(variante="A_piloto")
                aud = pd.DataFrame([{**auditoria_desenho(des, "v02")}, {**auditoria_desenho(des_a, "A_piloto")}])
                aud["variante"] = aud.pop("desenho")
                return pd.concat([f, fa], ignore_index=True), aud
            r = _tentar(info, "glm", _glm)
            if r is not None:
                saida["glm_fits"], saida["glm_desenhos"] = _ident(r[0], "DM", sujeito, run), _ident(r[1], "DM", sujeito, run)
                resumo = _resumo_fits(r[0][r[0]["variante"] == "v02"], "glm_")
                info.update(resumo)
                _flag_fits(info, resumo)
        if ep_on:
            def _ep():
                return pd.concat([epochs.medias_janela(pre["long_f"], tri, fase) for fase in epochs.FASES], ignore_index=True)
            e = _tentar(info, "epocas", _ep)
            if e is not None:
                saida["epocas"] = _ident(e, "DM", sujeito, run)
    base = _tentar(info, "fisio", lambda: _fisio_base(caminho, info, TRIGGERS_DM)) if (gsr_on or hr_on) else None
    if base is not None:
        d, q, prep, mask, par = base
        fs = par["fs_fnirs_hz"]
        tent = tentativas_dm_completas(d["stims"])
        if tri is not None and len(tent) == len(tri):
            info["dif_max_tri_snirf_s"] = float(np.abs(tent[["t120", "t130", "t150"]].to_numpy() - tri).max())

        def _tab():
            tab = physio.tabela_janelas(physio.epocas_run(prep, tent, fs), sujeito, run)
            tab.insert(0, "tarefa", "DM")
            return _aplicar_registo_fisio_dm(tab, gsr_on, hr_on)
        tab = _tentar(info, "fisio_janelas", _tab)
        if tab is not None:
            saida["fisio_janelas"] = tab
        ok = q.get("GSR_estado") == "ok" and q.get("HR_estado_sens") in ("ok", "reparavel")
        info["sens_elegivel"] = bool(ok and info["reg_sens_gsr_hr"] != "excluir")
        if com_sens and info["sens_elegivel"] and tri is not None and pre is not None and glm_on:
            efeitos = {n: (f"beta_{n}_uM", f"se_{n}_uM") for n in ("video", "decisao", "decisao_rt", "omissao")}
            s = _tentar(info, "sens", lambda: _sens(pre["long_nf"], mask, prep, lambda t: glm.desenho_v02(t, tri)[0],
                                                    glm.CFG_GLM, None, efeitos))
            if s is not None:
                saida["sens_fits"], saida["sens_comparacao"], saida["sens_desenhos"] = (_ident(x, "DM", sujeito, run) for x in s[:3])
                info["sens_hr_lacunas_reparadas"], info["sens_n_amostras"] = s[3], s[4]
    saida["run"] = _fechar(info)
    return saida



# ---------------------------------------------------------------- disco
def pasta_run(pasta, tarefa, sujeito, run):
    return Path(pasta) / tarefa / f"{sujeito}_run-{int(run)}"



def gravar_run(p, saida, carimbo):
    p.mkdir(parents=True, exist_ok=True)
    for nome, df in saida.items():
        df.to_csv(p / f"{nome}.csv", index=False, encoding="utf-8-sig")
    (p / "carimbo.json").write_text(json.dumps(carimbo, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    (p / "OK").write_text("ok")



def correr(tarefa, runs, reg, raiz, pasta, carimbo, refazer=False, **kw):
    processar = {"DM": processar_dm, "Stroop": processar_stroop}[tarefa]
    falhas, t0 = [], time.time()
    for n, (s, r) in enumerate(runs, 1):
        p = pasta_run(pasta, tarefa, s, r)
        if (p / "OK").exists() and not refazer:
            print(f"{n}/{len(runs)} {s} run {r}: ja feita")
            continue
        try:
            saida = processar(s, r, reg, raiz, **kw)
        except Exception as e:
            falhas.append({"tarefa": tarefa, "sujeito": s, "run": r, "erro": f"{type(e).__name__}: {str(e)[:300]}"})
            print(f"{n}/{len(runs)} {s} run {r}: FALHOU - {falhas[-1]['erro'][:120]}")
            continue
        gravar_run(p, saida, carimbo)
        print(f"{n}/{len(runs)} {s} run {r}: concluida ({(time.time() - t0) / 60:.1f} min)")
    return pd.DataFrame(falhas, columns=["tarefa", "sujeito", "run", "erro"])



def consolidar(pasta, tarefa):
    dirs = sorted(d for d in (Path(pasta) / tarefa).glob("sub-*") if (d / "OK").exists())
    nomes = sorted({f.stem for d in dirs for f in d.glob("*.csv")})
    tabelas = {n: pd.concat([pd.read_csv(d / f"{n}.csv", encoding="utf-8-sig") for d in dirs if (d / f"{n}.csv").exists()], ignore_index=True)
               for n in nomes}
    for nome in ("glm_fits", "sens_fits"):
        if nome in tabelas:
            t = tabelas[nome]
            t["ajuste_valido"] = t["cov_ok"].astype(bool) & t["ar_estacionario"].eq(True)
            t["ajuste_suspeito"] = t["pico_abs_acf_ate_20s"] > LIMIAR_ACF_SUSPEITO
            t["ajuste_utilizavel"] = t["ajuste_valido"] & ~t["ajuste_suspeito"]
    return tabelas



def gravar_consolidado(tabelas, destino, tarefa, marca, carimbo):
    destino = Path(destino)
    destino.mkdir(parents=True, exist_ok=True)
    caminhos = [destino / f"lote_{tarefa.lower()}_{n}_{marca}.csv" for n in tabelas] + [destino / f"lote_{tarefa.lower()}_carimbo_{marca}.json"]
    existentes = [c for c in caminhos if c.exists()]
    if existentes:
        raise FileExistsError(f"ja existe, nada sobrescrito: {existentes}")
    for (n, df), c in zip(tabelas.items(), caminhos):
        df.to_csv(c, index=False, encoding="utf-8-sig")
    caminhos[-1].write_text(json.dumps(carimbo, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    return caminhos



# ---------------------------------------------------------------- relatorio e verificacoes
def anomalias_sem_registo(runs, reg):
    linhas = []
    for _, r in runs.iterrows():
        a = r.get("anomalias_auto")
        if not isinstance(a, str) or not a:
            continue
        m = reg[(reg["sujeito"] == r["sujeito"]) & reg["tarefa"].isin([r["tarefa"], "*"]) & reg["run"].isin([str(int(r["run"])), "*"])]
        if m.empty:
            linhas.append({k: r[k] for k in ("tarefa", "sujeito", "run", "anomalias_auto")})
    return pd.DataFrame(linhas, columns=["tarefa", "sujeito", "run", "anomalias_auto"])



def relatorio(tabelas, reg):
    runs = tabelas["run"]
    fluxos = pd.DataFrame([{"fluxo": f, **runs[f"reg_{f}"].value_counts().reindex(["incluir", "parcial", "excluir"], fill_value=0).to_dict()}
                           for f in registo.FLUXOS])
    erros = [c for c in runs.columns if c.startswith("erro_")]
    com_erro = runs.loc[runs[erros].notna().any(axis=1), ["tarefa", "sujeito", "run"] + erros] if erros else pd.DataFrame()
    return {"fluxos_registo": fluxos, "runs_com_erro": com_erro, "anomalias_sem_registo": anomalias_sem_registo(runs, reg)}



def comparar_com_legado(novo, caminho, variante="v02", chave=("sujeito", "run", "canal")):
    leg = pd.read_csv(caminho, encoding="utf-8-sig")
    n = novo[novo["variante"] == variante]
    par = {}
    for c in n.columns:
        if c.startswith(("beta_", "se_")):
            for cand in (c, c.replace("_uM", "")):
                if cand in leg.columns:
                    par[c] = cand
                    break
    if not par:
        raise ValueError(f"nenhuma coluna beta/se em comum; colunas do legado: {list(leg.columns)}")
    leg2 = leg[list(chave) + sorted(set(par.values()))].rename(columns={v: v + "__leg" for v in set(par.values())})
    m = n.merge(leg2, on=list(chave), validate="one_to_one")
    linhas = [{"coluna": c, "n_comparados": len(m), "max_abs_dif": float(np.nanmax(np.abs(m[c] - m[v + "__leg"]))),
               "mediana_abs_dif": float(np.nanmedian(np.abs(m[c] - m[v + "__leg"])))} for c, v in par.items()]
    chaves_l = set(map(tuple, leg[list(chave)].to_numpy()))
    chaves_n = set(map(tuple, n[list(chave)].to_numpy()))
    linhas.append({"coluna": "(cobertura)", "n_comparados": len(m), "max_abs_dif": np.nan, "mediana_abs_dif": np.nan,
                   "novo_sem_legado": len(chaves_n - chaves_l), "legado_sem_novo_nas_runs_do_novo":
                   len({k for k in chaves_l - chaves_n if k[:2] in {x[:2] for x in chaves_n}})})
    return pd.DataFrame(linhas)



def verificar_fisio(sujeitos, raiz, tarefas=("DM", "Stroop"), runs=(1, 2)):
    """QC fisiologico de runs concretas, para conferir as notas de recolha."""
    cols = ["dur_fnirs_s", "GSR_estado", "HR_estado", "HR_estado_sens", "HR_frac_511", "HR_frac_plausivel", "HR_cauda_invalida_s",
            "HR_maior_lacuna_s", "HR_constante_max_s", "PPG_estado", "PPG_razao_cardiaca", "SpO2_estado", "SpO2_frac_abaixo_90",
            "SpO2_min", "SpO2_n_valores"]
    linhas = []
    for s in sujeitos:
        for t in tarefas:
            for r in runs:
                linha = {"sujeito": s, "tarefa": t, "run": r}
                try:
                    d = physio.ler_snirf_fisio(qc_sci.localizar_snirf(raiz, s, t, r))
                    q = qc_fisio.qc_run(d["aux"], d["t_fnirs"])
                    linha.update({c: q.get(c) for c in cols})
                except Exception as e:
                    linha["erro"] = f"{type(e).__name__}: {str(e)[:150]}"
                linhas.append(linha)
    return pd.DataFrame(linhas)



def _ler_wings(pasta):
    f = sorted(pasta.rglob("*.wings"))
    if f:
        df = pd.read_csv(f[0], sep=";", skiprows=1)
    else:
        z = sorted(pasta.glob("*.zip"))
        if not z:
            raise FileNotFoundError(f"sem .wings nem .zip em {pasta}")
        with zipfile.ZipFile(z[0]) as zf:
            nome = next((n for n in zf.namelist() if n.lower().endswith(".wings")), None)
            if nome is None:
                raise FileNotFoundError("sem .wings no zip")
            with zf.open(nome) as h:
                df = pd.read_csv(h, sep=";", skiprows=1)
    df.columns = df.columns.str.strip()
    return df



def verificar_wings_hr(sujeito, tarefa, run, raiz, cauda_s=30.0):
    """HR no ficheiro WINGS (fonte independente do SNIRF): onde ha 511 e se o fim da run tem HR valido."""
    df = _ler_wings(qc_sci.localizar_snirf(raiz, sujeito, tarefa, run).parent)
    t, hr = df["SecondsSinceRunStart"].to_numpy(float), df["HR"].to_numpy(float)
    validos = (hr >= physio.HR_MIN_BPM) & (hr <= physio.HR_MAX_BPM)
    fim = t >= t[-1] - cauda_s
    ult = float(t[validos][-1]) if validos.any() else np.nan
    inv = np.flatnonzero(~validos)
    return {"sujeito": sujeito, "tarefa": tarefa, "run": run, "duracao_wings_s": float(t[-1]), "HR_frac_invalida_total": float(1 - validos.mean()),
            f"HR_frac_invalida_ultimos_{int(cauda_s)}s": float(1 - validos[fim].mean()), "ultimo_HR_valido_s": ult,
            "s_sem_HR_valido_no_fim": float(t[-1] - ult) if np.isfinite(ult) else np.nan,
            "primeira_invalida_s": float(t[inv[0]]) if inv.size else np.nan, "ultima_invalida_s": float(t[inv[-1]]) if inv.size else np.nan}

# ---------------------------------------------------------------- curvas e betas por ROI (cegos ao grupo)
def canais_utilizaveis(glm_fits, variante="spm_0.005"):
    g = glm_fits[(glm_fits["variante"] == variante) & glm_fits["ajuste_utilizavel"]]
    return {(s, int(r)): set(x["canal"]) for (s, r), x in g.groupby(["sujeito", "run"])}



def curvas_roi_stroop(long_f, canais_ok, baseline=None):
    """Curva media por bloco e condicao (uM), por ROI e cromoforo; so canais utilizaveis; ROI valida com o minimo de pares."""
    baseline = baseline or epochs_stroop.BASELINE_S
    raw = long_f.copy().pick([c for c in long_f.ch_names if c in canais_ok])
    ep, tmin = _epocas_stroop_blocos(raw)
    e = ep.copy().apply_baseline(baseline, verbose=False)
    X = e.get_data() * 1e6
    cod = e.events[:, 2]
    tipos = np.array(e.get_channel_types())
    pares = np.array([n.split()[0] for n in e.ch_names])
    partes = []
    for roi, lista in rois.ROIS.items():
        for crom in ("hbo", "hbr"):
            sel = np.isin(pares, lista) & (tipos == crom)
            if int(sel.sum()) < rois.MIN_VALIDOS[roi]:
                continue
            for c, nome in epochs_stroop.CONDICOES.items():
                por_bloco = X[cod == c][:, sel, :].mean(axis=1)
                partes.append(pd.DataFrame({"roi": roi, "cromoforo": crom, "condicao": nome, "t_s": e.times,
                                            "media_uM": por_bloco.mean(axis=0), "n_blocos": int(por_bloco.shape[0]),
                                            "n_canais": int(sel.sum()), "tmin_s": tmin}))
    if not partes:
        raise RuntimeError("nenhuma ROI valida nesta run")
    return pd.concat(partes, ignore_index=True)



def curvas_stroop_lote(runs, reg, raiz, pasta, glm_fits, carimbo, refazer=False):
    ok = canais_utilizaveis(glm_fits)
    falhas = []
    for n, (s, r) in enumerate(runs, 1):
        p = pasta_run(Path(pasta) / "curvas", "Stroop", s, r)
        if (p / "OK").exists() and not refazer:
            continue
        if registo.estado(reg, "Stroop", s, r, "fnirs_epocas") == "excluir" or (s, int(r)) not in ok:
            print(f"{n}/{len(runs)} {s} run {r}: sem curvas (excluida ou sem canais utilizaveis)")
            continue
        try:
            pre = preprocess.preprocessar_run(qc_sci.localizar_snirf(raiz, s, "Stroop", r))
            c = curvas_roi_stroop(pre["long_f"], ok[(s, int(r))])
            gravar_run(p, {"curvas": _ident(c, "Stroop", s, r)}, carimbo)
            print(f"{n}/{len(runs)} {s} run {r}: curvas gravadas")
        except Exception as e:
            falhas.append({"tarefa": "Stroop", "sujeito": s, "run": r, "erro": f"{type(e).__name__}: {str(e)[:300]}"})
            print(f"{n}/{len(runs)} {s} run {r}: FALHOU - {falhas[-1]['erro'][:120]}")
    return pd.DataFrame(falhas, columns=["tarefa", "sujeito", "run", "erro"])



def betas_roi(fits, coluna="contraste_Incongruente_menos_Congruente_uM", variante="spm_0.005", cromoforo="hbo"):
    """Beta medio por ROI e run (media simples dos canais utilizaveis; ROI valida com o minimo de pares)."""
    g = fits[(fits["variante"] == variante) & fits["ajuste_utilizavel"] & (fits["cromoforo"] == cromoforo)].copy()
    g["par"] = g["canal"].str.split().str[0]
    partes = []
    for roi, lista in rois.ROIS.items():
        r = g[g["par"].isin(lista)].groupby(["sujeito", "run"], as_index=False).agg(beta=(coluna, "mean"), n_canais=("canal", "nunique"))
        r = r[r["n_canais"] >= rois.MIN_VALIDOS[roi]]
        r.insert(2, "roi", roi)
        partes.append(r)
    return pd.concat(partes, ignore_index=True)


# ---------------------------------------------------------------- curvas por ROI do DM (descritivas, cegas ao grupo)
def curvas_roi_dm(long_f, tri, canais_ok, baseline_s=None):
    """Curva media por tentativa, fase e ROI (uM). Usa epochs.curvas_roi; so canais utilizaveis; ROI valida com o minimo de pares.
    Na decisao excluem-se as omissoes; no video mantem-se todas as tentativas."""
    baseline_s = epochs.BASELINE_S if baseline_s is None else baseline_s
    raw = long_f.copy().pick([c for c in long_f.ch_names if c in canais_ok])
    tipos = np.array(raw.get_channel_types())
    pares = np.array([n.split()[0] for n in raw.ch_names])
    partes = []
    for fase in epochs.FASES:
        for roi, lista in rois.ROIS.items():
            n_canais = {c: int((np.isin(pares, lista) & (tipos == c)).sum()) for c in ("hbo", "hbr")}
            if max(n_canais.values()) == 0:
                continue
            tempos, saida, omissao = epochs.curvas_roi(raw, tri, fase, lista, baseline_s=baseline_s)
            usar = ~np.asarray(omissao, dtype=bool) if fase == "decisao" else np.ones(len(omissao), dtype=bool)
            if not usar.any():
                continue
            for crom, dados in saida.items():
                if n_canais[crom] < rois.MIN_VALIDOS[roi]:
                    continue
                partes.append(pd.DataFrame({"fase": fase, "roi": roi, "cromoforo": crom, "t_s": tempos,
                                            "media_uM": dados[usar].mean(axis=0), "n_tentativas": int(usar.sum()),
                                            "n_canais": n_canais[crom], "baseline_s": baseline_s}))
    if not partes:
        raise RuntimeError("nenhuma ROI valida nesta run")
    return pd.concat(partes, ignore_index=True)


def curvas_dm_lote(runs, reg, raiz, pasta, glm_fits, carimbo, variante="v02", baseline_s=None, refazer=False):
    ok = canais_utilizaveis(glm_fits, variante)
    falhas = []
    for n, (s, r) in enumerate(runs, 1):
        p = pasta_run(Path(pasta) / "curvas", "DM", s, r)
        if (p / "OK").exists() and not refazer:
            continue
        info = _info("DM", s, r, reg)
        if info["reg_fnirs_epocas"] == "excluir" or (s, int(r)) not in ok:
            print(f"{n}/{len(runs)} {s} run {r}: sem curvas (excluida ou sem canais utilizaveis)")
            continue
        try:
            pre = _preproc(qc_sci.localizar_snirf(raiz, s, "DM", r), info)
            if not pre["resumo"]["run_processavel"]:
                raise RuntimeError("run nao processavel")
            tri = glm.tentativas_completas(pre["long_nf"])
            if len(tri) == 0:
                raise RuntimeError("sem tentativas completas")
            c = curvas_roi_dm(pre["long_f"], tri, ok[(s, int(r))], baseline_s)
            gravar_run(p, {"curvas": _ident(c, "DM", s, r)}, carimbo)
            print(f"{n}/{len(runs)} {s} run {r}: curvas gravadas ({len(tri)} tentativas)")
        except Exception as e:
            falhas.append({"tarefa": "DM", "sujeito": s, "run": r, "erro": f"{type(e).__name__}: {str(e)[:300]}"})
            print(f"{n}/{len(runs)} {s} run {r}: FALHOU - {falhas[-1]['erro'][:120]}")
    return pd.DataFrame(falhas, columns=["tarefa", "sujeito", "run", "erro"])