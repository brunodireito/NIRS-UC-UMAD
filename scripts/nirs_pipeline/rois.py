"""Mapa canal-ROI (fOLD, especificidade >= 0,50) e regras de validade e de deriva."""
import numpy as np

ROIS = {
    "DLPFC_E": ["S1_D2", "S3_D2", "S4_D2"],
    "DLPFC_D": ["S4_D5", "S6_D5", "S7_D5"],
    "IFG_E": ["S1_D1"],
    "IFG_D": ["S7_D7"],
    "FP_E": ["S3_D3", "S3_D4", "S5_D3"],
    "FP_D": ["S5_D6", "S6_D4", "S6_D6"],
}
FORA_DAS_ROI_HEMISFERICAS = ["S4_D4", "S5_D4", "S2_D1", "S2_D3", "S8_D6", "S8_D7"]
MIN_VALIDOS = {"DLPFC_E": 2, "DLPFC_D": 2, "IFG_E": 1, "IFG_D": 1, "FP_E": 2, "FP_D": 2}


def pares_validos_da_roi(roi, pares_validos):
    validos = set(pares_validos)
    return [p for p in ROIS[roi] if p in validos]


def roi_valida(roi, pares_validos):
    return len(pares_validos_da_roi(roi, pares_validos)) >= MIN_VALIDOS[roi]


def regra_deriva_hz(onsets_mesma_condicao_s, maximo_hz=0.01):
    gaps = []
    for ons in onsets_mesma_condicao_s:
        ons = np.sort(np.asarray(ons, float))
        if len(ons) > 1:
            gaps.append(np.max(np.diff(ons)))
    if not gaps:
        return maximo_hz, np.nan
    pior = float(np.max(gaps))
    return min(maximo_hz, 1.0 / (2.0 * pior)), pior