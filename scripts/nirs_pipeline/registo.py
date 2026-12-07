"""Registo central de anomalias e exclusoes por tarefa, participante e run, com o efeito em cada fluxo de analise.

Principio: indisponibilidade por modalidade, nao exclusao do participante. So a elegibilidade exclui o participante inteiro.
Valores por fluxo: incluir | parcial | excluir. Tarefa e run podem ser '*' (todas). Em varias linhas, vale o mais restritivo.
"""
import pandas as pd

FLUXOS = ["fnirs_glm", "fnirs_epocas", "comportamento", "fisio_gsr", "fisio_hr", "sens_gsr_hr"]
ORDEM = {"incluir": 0, "parcial": 1, "excluir": 2}
COLUNAS = ["tarefa", "sujeito", "run", "tipo", "origem", "descricao"] + FLUXOS + ["estado_decisao", "nota", "data_registo"]
ESTADOS_DECISAO = {"fixo", "proposta"}


def validar(df):
    falta = [c for c in COLUNAS if c not in df.columns]
    if falta:
        raise ValueError(f"colunas em falta: {falta}")
    for c in FLUXOS:
        mau = set(df[c]) - set(ORDEM)
        if mau:
            raise ValueError(f"valores invalidos em {c}: {mau}")
    if set(df["estado_decisao"]) - ESTADOS_DECISAO:
        raise ValueError("estado_decisao invalido")
    if set(df["tarefa"]) - {"DM", "Stroop", "*"} or set(df["run"]) - {"1", "2", "*"}:
        raise ValueError("tarefa ou run invalidos")
    dup = df.duplicated(["tarefa", "sujeito", "run", "tipo"])
    if dup.any():
        raise ValueError(f"linhas duplicadas: {df.loc[dup, ['tarefa', 'sujeito', 'run', 'tipo']].values.tolist()}")
    return df


def carregar(caminho):
    return validar(pd.read_csv(caminho, dtype=str).fillna("")[COLUNAS])


def estado(df, tarefa, sujeito, run, fluxo):
    m = df[(df["sujeito"] == sujeito) & df["tarefa"].isin([tarefa, "*"]) & df["run"].isin([str(run), "*"])]
    return "incluir" if m.empty else max(m[fluxo], key=ORDEM.get)


def disponibilidade(df, tarefa, sujeitos, runs=(1, 2)):
    linhas = []
    for fluxo in FLUXOS:
        e = {(s, r): estado(df, tarefa, s, r, fluxo) for s in sujeitos for r in runs}
        n = pd.Series(e).value_counts()
        part = {s for (s, r), v in e.items() if v != "excluir"}
        linhas.append({"fluxo": fluxo, "runs_incluir": int(n.get("incluir", 0)), "runs_parcial": int(n.get("parcial", 0)),
                       "runs_excluir": int(n.get("excluir", 0)), "participantes_com_alguma_run": len(part)})
    return pd.DataFrame(linhas)