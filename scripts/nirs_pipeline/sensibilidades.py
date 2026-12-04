"""Sensibilidade fisiologica (GSRz e HRz) do GLM: desenho aumentado nas mesmas amostras que o de referencia.

Especificacao como F-DM.39C e F-DM.40B (3.b1 atualizado): GSR e FC preparados na grelha fNIRS (physio.preparar_gsr_hr),
z-score por run (DP com ddof = 1), sem atrasos, sem detrending e sem ortogonalizacao; AR40 estimado separadamente por desenho.
Nao separa a contribuicao de GSR e FC nem demonstra remocao de contaminacao fisiologica. So calculo: nada e escrito em disco.
"""
import numpy as np
import pandas as pd

VERSAO_SENSIBILIDADES = "nirs_pipeline_sensibilidades_v0.1"
EFEITOS_STROOP = {
    "Congruente": ("beta_Congruente_uM", "se_Congruente_uM"),
    "Incongruente": ("beta_Incongruente_uM", "se_Incongruente_uM"),
    "Contraste": ("contraste_Incongruente_menos_Congruente_uM", "se_contraste_Incongruente_menos_Congruente_uM"),
}


class FatiaRaw:
    """Vista de um Raw em indices contiguos, com a interface que glm.ajustar_canais usa."""

    def __init__(self, raw, indices):
        idx = np.asarray(indices, dtype=int)
        if idx.ndim != 1 or idx.size < 2 or np.any(np.diff(idx) != 1) or idx[0] < 0 or idx[-1] >= raw.n_times:
            raise ValueError("indices invalidos para a fatia")
        self._raw, self._idx = raw, idx
        self.times = np.asarray(raw.times, dtype=float)[idx]
        self.ch_names = list(raw.ch_names)
        self.info = raw.info

    def get_channel_types(self):
        return self._raw.get_channel_types()

    def get_data(self):
        return self._raw.get_data()[:, self._idx]


def indices_comuns(mascara):
    idx = np.flatnonzero(np.asarray(mascara, dtype=bool))
    if idx.size < 2 or np.any(np.diff(idx) != 1):
        raise ValueError("cobertura fisiologica nao contigua")
    return idx


def padronizar(preparado):
    z = {}
    for sinal in ("GSR", "HR"):
        x = preparado[sinal].to_numpy(dtype=float)
        sd = x.std(ddof=1)
        if not np.isfinite(sd) or sd <= 0:
            raise ValueError(f"{sinal} sem variabilidade")
        z[f"{sinal}z"] = (x - x.mean()) / sd
    return pd.DataFrame(z, index=preparado.index)


def desenho_aumentado(desenho_fatia, preparado, tol=1e-6):
    z = padronizar(preparado)
    if len(z) != len(desenho_fatia) or not np.allclose(z.index.to_numpy(dtype=float),
                                                      desenho_fatia.index.to_numpy(dtype=float), rtol=0, atol=tol):
        raise ValueError("grelhas da fisiologia e do desenho diferentes")
    n_tarefa = sum(not (c.startswith("drift") or c == "constant") for c in desenho_fatia.columns)
    aum = desenho_fatia.copy()
    aum.insert(n_tarefa, "GSRz", z["GSRz"].to_numpy())
    aum.insert(n_tarefa + 1, "HRz", z["HRz"].to_numpy())
    return aum


def vif(X, alvo):
    y = X[alvo].to_numpy(dtype=float)
    Z = X.drop(columns=[alvo]).to_numpy(dtype=float)
    e = y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
    return float(np.sum((y - y.mean()) ** 2) / np.sum(e ** 2))


def auditoria_desenho(desenho, nome):
    A = desenho.to_numpy(dtype=float)
    An = A / np.linalg.norm(A, axis=0)
    return {"desenho": nome, "n_amostras": A.shape[0], "n_colunas": A.shape[1], "posto": int(np.linalg.matrix_rank(A)),
            "condicionamento_normalizado": float(np.linalg.cond(An)),
            "VIF_Congruente": vif(desenho, "Congruente"), "VIF_Incongruente": vif(desenho, "Incongruente")}


def comparar(ref, aum, efeitos=EFEITOS_STROOP):
    ids = ["canal", "cromoforo"]
    partes = []
    for nome, (b, s) in efeitos.items():
        m = ref[ids + [b, s]].merge(aum[ids + [b, s]], on=ids, suffixes=("_ref", "_aum"), validate="one_to_one")
        m["delta"] = m[b + "_aum"] - m[b + "_ref"]
        m["inversao"] = (m[b + "_ref"] * m[b + "_aum"]) < 0
        m["razao_se"] = m[s + "_aum"] / m[s + "_ref"]
        m["efeito"] = nome
        partes.append(m[ids + ["efeito", "delta", "inversao", "razao_se"]].assign(beta_ref=m[b + "_ref"], beta_aum=m[b + "_aum"]))
    return pd.concat(partes, ignore_index=True)