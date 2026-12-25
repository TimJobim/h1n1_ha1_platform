# =====================================================================
# 0. IMPORTAÇÕES E CONFIGURAÇÃO GLOBAL
# =====================================================================
import hashlib
import json
import os
import re
import zipfile
from collections import Counter

import joblib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
try:
    from Bio import SeqIO
except ImportError:
    SeqIO = None
from scipy.stats import spearmanr
from sklearn.metrics import (
    accuracy_score, auc, average_precision_score, f1_score,
    precision_score, recall_score, roc_curve
)
from sklearn.model_selection import GroupShuffleSplit
from sklearn.neural_network import BernoulliRBM, MLPRegressor
from sklearn.preprocessing import MinMaxScaler, OneHotEncoder

SEED = 42
np.random.seed(SEED)

ARQUIVO_FASTA = "database_alinhada.fasta"
ID_REFERENCIA = "UPY86064"
POSICOES_ALVO = [147, 154, 156, 158, 159, 177, 178, 179, 186, 188, 190, 191, 200, 233]
AA_CANONICOS = list("ACDEFGHIKLMNPQRSTVWY")

# Split temporal e calibração do threshold (sem vazamento por motivo duplicado)
ANO_CORTE_TESTE = 2015        # Treino <= 2014 (27.639 seqs) | Teste >= 2015 (3.125 seqs, 56 motivos únicos)
ANO_CORTE_VAL_INTERNA = 2012  # Validação temporal interna: fit <= 2011 | val 2012..2014 (motivos inéditos)
ESTRATEGIA_THRESHOLD = "youden"  # "youden" (validação sem vazamento) ou "percentil_5" (5º percentil de val_pos)
MIN_CONSENSUS_SEQS = 100      # Garante amostra estatística mínima para o consenso recente

# =====================================================================
# 1. EXTRAÇÃO AUDITÁVEL DOS MOTIVOS E METADADOS DO FASTA
# =====================================================================
def extrair_ano(descricao: str):
    """
    Prioriza o formato oficial do dataset (ex: '1988//', '1918//', '2000//'),
    evitando capturar anos contidos no nome da cepa (ex: A/duck/WI/1938/80 1980//).
    """
    match_barra = re.search(r"\b(19\d{2}|20\d{2})//", descricao)
    if match_barra:
        return int(match_barra.group(1))
    anos = re.findall(r"(?<!\d)(19[1-9]\d|20[0-2]\d)(?!\d)", descricao)
    return int(anos[-1]) if anos else np.nan


class _SimpleRecord:
    __slots__ = ("id", "description", "seq")

    def __init__(self, header: str, seq: str):
        self.description = header
        self.id = header.split()[0] if header else ""
        self.seq = seq


def iter_fasta(arquivo_fasta: str):
    if SeqIO is not None:
        yield from SeqIO.parse(arquivo_fasta, "fasta")
        return
    header = None
    chunks = []
    with open(arquivo_fasta, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield _SimpleRecord(header, "".join(chunks))
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)
    if header is not None:
        yield _SimpleRecord(header, "".join(chunks))


def mapear_colunas(arquivo_fasta, id_ref, posicoes_alvo):
    seq_ref = None
    desc_ref = ""
    for record in iter_fasta(arquivo_fasta):
        if id_ref in record.id or id_ref in record.description:
            seq_ref = str(record.seq).upper()
            desc_ref = record.description
            break
    if seq_ref is None:
        first = next(iter_fasta(arquivo_fasta))
        seq_ref = str(first.seq).upper()
        desc_ref = first.description
        print(f"AVISO: '{id_ref}' não encontrada. Usando: {first.description}")

    mapeamento = []
    contador_aa = 0
    pos_set = set(posicoes_alvo)
    for idx, char in enumerate(seq_ref):
        if char != "-":
            contador_aa += 1
            if contador_aa in pos_set:
                mapeamento.append({
                    "Posicao_Alvo": contador_aa,
                    "Coluna_Alinhamento_0based": idx,
                    "AA_Referencia": char
                })

    df_map = pd.DataFrame(mapeamento).sort_values("Posicao_Alvo")
    df_map.to_csv("auditoria_mapeamento_posicoes.csv", index=False)
    print("Mapeamento auditável salvo em 'auditoria_mapeamento_posicoes.csv':")
    print(df_map.to_string(index=False))
    return df_map["Coluna_Alinhamento_0based"].tolist(), seq_ref.replace("-", ""), desc_ref


def carregar_dados(arquivo_fasta, colunas):
    aa_validos = set("ACDEFGHIKLMNPQRSTVWY")
    registros = []
    for rec in iter_fasta(arquivo_fasta):
        seq = str(rec.seq).upper()
        try:
            motivo = [seq[i] for i in colunas]
            if all(aa in aa_validos for aa in motivo):
                ano = extrair_ano(rec.description)
                registros.append({
                    "ID": rec.id,
                    "Descricao": rec.description,
                    "Ano": ano,
                    "Motivo": "".join(motivo),
                    "Motivo_Lista": motivo
                })
        except IndexError:
            continue
    return pd.DataFrame(registros)


if __name__ == "__main__":
    colunas, ref_seq_unaligned, ref_desc = mapear_colunas(ARQUIVO_FASTA, ID_REFERENCIA, POSICOES_ALVO)
    df_all = carregar_dados(ARQUIVO_FASTA, colunas)
    print(f"\nTotal de sequências válidas carregadas: {len(df_all)}")

    # 2. VALIDAÇÃO TEMPORAL (SEM VAZAMENTO POR MOTIVOS DUPLICADOS)
    df_com_ano = df_all.dropna(subset=["Ano"]).copy()
    df_treino_t = df_com_ano[df_com_ano["Ano"] < ANO_CORTE_TESTE].copy()
    df_teste_t = df_com_ano[df_com_ano["Ano"] >= ANO_CORTE_TESTE].copy()

    print(
        f"Split temporal (< {ANO_CORTE_TESTE} vs >= {ANO_CORTE_TESTE}): "
        f"treino={len(df_treino_t)} seqs ({df_treino_t['Motivo'].nunique()} motivos únicos) | "
        f"teste={len(df_teste_t)} seqs ({df_teste_t['Motivo'].nunique()} motivos únicos)"
    )
    if df_teste_t["Motivo"].nunique() < 20:
        print(
            f"AVISO: conjunto de teste (>= {ANO_CORTE_TESTE}) tem poucos motivos únicos "
            f"({df_teste_t['Motivo'].nunique()}). Considere reduzir ANO_CORTE_TESTE (ex.: 2016)."
        )
    if len(df_treino_t) == 0 or len(df_teste_t) == 0:
        raise ValueError("Conjunto de treino ou teste temporal vazio. Ajuste ANO_CORTE_TESTE.")

    def gerar_mutantes_3pos(arr, seed=SEED):
        rng = np.random.default_rng(seed)
        falsos = arr.copy()
        for i in range(len(falsos)):
            pos = rng.choice(falsos.shape[1], size=3, replace=False)
            for p in pos:
                falsos[i, p] = rng.choice([aa for aa in AA_CANONICOS if aa != falsos[i, p]])
        return falsos

    def gerar_quimeras_embaralhadas(arr, seed=SEED):
        """
        Gera negativos quiméricos embaralhando independentemente cada coluna.
        Preserva 100% da frequência marginal por sítio (desafia o PSSM)
        e destrói apenas os acoplamentos/epistasia entre posições.
        """
        rng = np.random.default_rng(seed)
        quim = arr.copy()
        for j in range(quim.shape[1]):
            quim[:, j] = rng.permutation(quim[:, j])
        # Garante que nenhuma quimera seja idêntica a um motivo real do conjunto
        reais = {"".join(r) for r in arr}
        keep = ["".join(r) not in reais for r in quim]
        return quim[np.array(keep)] if any(keep) else quim

    # Validação interna: prioriza corte temporal interno sem motivos repetidos do treino_fit
    df_fit_cand = df_treino_t[df_treino_t["Ano"] < ANO_CORTE_VAL_INTERNA].copy()
    motivos_fit = set(df_fit_cand["Motivo"])
    df_val_cand = df_treino_t[
        (df_treino_t["Ano"] >= ANO_CORTE_VAL_INTERNA) &
        (~df_treino_t["Motivo"].isin(motivos_fit))
    ].copy()

    if len(df_fit_cand) >= 20 and df_val_cand["Motivo"].nunique() >= 10:
        df_fit = df_fit_cand
        df_val = df_val_cand
        print(
            f"Validação interna temporal (fit < {ANO_CORTE_VAL_INTERNA} vs "
            f"val {ANO_CORTE_VAL_INTERNA}-{ANO_CORTE_TESTE - 1}, motivos inéditos): "
            f"fit={len(df_fit)} seqs | val={len(df_val)} seqs ({df_val['Motivo'].nunique()} motivos únicos)"
        )
    else:
        gss = GroupShuffleSplit(n_splits=1, test_size=0.20, random_state=SEED)
        idx_fit, idx_val = next(gss.split(df_treino_t, groups=df_treino_t["Motivo"]))
        df_fit = df_treino_t.iloc[idx_fit].copy()
        df_val = df_treino_t.iloc[idx_val].copy()
        print(
            f"Validação interna por GroupShuffleSplit (sem motivos duplicados entre fit e val): "
            f"fit={len(df_fit)} seqs | val={len(df_val)} seqs ({df_val['Motivo'].nunique()} motivos únicos)"
        )

    # Avalia por motivo único na validação e no teste para evitar inflação por cepas repetidas
    train_fit = np.array(df_fit["Motivo_Lista"].tolist())
    val_mot = np.array(df_val.drop_duplicates("Motivo")["Motivo_Lista"].tolist())
    test_mot = np.array(df_teste_t.drop_duplicates("Motivo")["Motivo_Lista"].tolist())

    val_neg = gerar_mutantes_3pos(val_mot, SEED + 1)
    test_neg = gerar_mutantes_3pos(test_mot, SEED + 2)

    # Categorias explícitas (20 aa canônicos por posição) evitam zerar aminoácidos inéditos pós-2018
    encoder = OneHotEncoder(
        categories=[AA_CANONICOS] * len(POSICOES_ALVO),
        sparse_output=False,
        handle_unknown="ignore",
    )
    X_train = encoder.fit_transform(train_fit)
    X_val_pos, X_val_neg = encoder.transform(val_mot), encoder.transform(val_neg)
    X_test_pos, X_test_neg = encoder.transform(test_mot), encoder.transform(test_neg)

    # 3. TREINAMENTO
    def treinar_pssm(arr, pseudo=1e-2):
        pssm = []
        for j in range(arr.shape[1]):
            cnt = Counter(arr[:, j])
            tot = len(arr) + pseudo * len(AA_CANONICOS)
            pssm.append({aa: (cnt.get(aa, 0) + pseudo) / tot for aa in AA_CANONICOS})
        return pssm

    def score_pssm(arr, pssm):
        return np.array([sum(np.log(pssm[j].get(aa, 1e-6)) for j, aa in enumerate(seq)) for seq in arr])

    def score_ae(modelo, X):
        return -np.mean((X - modelo.predict(X)) ** 2, axis=1)

    def avaliar(nome, vp, vn, tp, tn):
        y_v = np.array([1] * len(vp) + [0] * len(vn))
        s_v = np.concatenate([vp, vn])
        fpr_v, tpr_v, thr_v = roc_curve(y_v, s_v)
        thr_youden = float(thr_v[np.argmax(tpr_v - fpr_v)])
        thr_p05 = float(np.percentile(vp, 5))
        best_thr = thr_p05 if ESTRATEGIA_THRESHOLD == "percentil_5" else thr_youden

        y_t = np.array([1] * len(tp) + [0] * len(tn))
        s_t = np.concatenate([tp, tn])
        y_p = (s_t >= best_thr).astype(int)
        fpr, tpr, _ = roc_curve(y_t, s_t)
        taxa_pred_pos = float(np.mean(y_p))

        print(
            f"[{nome}] thr({ESTRATEGIA_THRESHOLD})={best_thr:.4f} (youden={thr_youden:.4f}, p05={thr_p05:.4f}) | "
            f"med_val_pos={np.median(vp):.4f} med_test_pos={np.median(tp):.4f} med_test_neg={np.median(tn):.4f} | "
            f"pred_pos={taxa_pred_pos:.2%}"
        )
        return {
            "Modelo": nome,
            "Acuracia": round(accuracy_score(y_t, y_p), 4),
            "Precisao": round(precision_score(y_t, y_p, zero_division=0), 4),
            "Sensibilidade": round(recall_score(y_t, y_p, zero_division=0), 4),
            "F1_Score": round(f1_score(y_t, y_p, zero_division=0), 4),
            "AUC_ROC": round(auc(fpr, tpr), 4),
            "PR_AUC": round(average_precision_score(y_t, s_t), 4),
            "Threshold_Val": round(best_thr, 4),
            "N_Teste_Pos": int(len(tp)),
            "Taxa_Pred_Pos": round(taxa_pred_pos, 4),
        }, fpr, tpr

    pssm = treinar_pssm(train_fit)
    rbm = BernoulliRBM(n_components=30, learning_rate=0.01, n_iter=30, random_state=SEED)
    rbm.fit(X_train)
    ae = MLPRegressor(
        hidden_layer_sizes=(64, 30, 64),
        activation="relu",
        max_iter=300,
        random_state=SEED,
        early_stopping=True
    )
    ae.fit(X_train, X_train)

    modelos_eval = [
        ("PSSM", score_pssm(val_mot, pssm), score_pssm(val_neg, pssm),
         score_pssm(test_mot, pssm), score_pssm(test_neg, pssm), "gray"),
        ("BernoulliRBM", rbm.score_samples(X_val_pos), rbm.score_samples(X_val_neg),
         rbm.score_samples(X_test_pos), rbm.score_samples(X_test_neg), "crimson"),
        ("Autoencoder", score_ae(ae, X_val_pos), score_ae(ae, X_val_neg),
         score_ae(ae, X_test_pos), score_ae(ae, X_test_neg), "navy"),
    ]

    tabela_metricas = []
    plt.figure(figsize=(8, 6), dpi=300)
    for nome, vp, vn, tp, tn, cor in modelos_eval:
        m, fpr, tpr = avaliar(nome, vp, vn, tp, tn)
        tabela_metricas.append(m)
        plt.plot(fpr, tpr, color=cor, lw=2, label=f"{nome} (AUC = {m['AUC_ROC']:.4f})")
    plt.plot([0, 1], [0, 1], "k--", lw=1)
    plt.xlabel("Taxa de Falsos Positivos")
    plt.ylabel("Taxa de Verdadeiros Positivos")
    plt.title(f"Validação Temporal (Treino <={ANO_CORTE_TESTE - 1} vs. Teste >={ANO_CORTE_TESTE})")
    plt.legend(loc="lower right")
    plt.tight_layout()
    plt.savefig("curva_roc_temporal.png", dpi=300, bbox_inches="tight")

    df_metricas = pd.DataFrame(tabela_metricas)

    # 3b. BENCHMARK DE EPISTASIA (QUIMERAS QUE PRESERVAM FREQUÊNCIA POR POSIÇÃO)
    # Usa todos os motivos únicos do teste para avaliar acoplamentos entre sítios
    test_quim = gerar_quimeras_embaralhadas(test_mot, SEED + 10)
    X_test_quim = encoder.transform(test_quim)
    val_quim = gerar_quimeras_embaralhadas(val_mot, SEED + 11)
    X_val_quim = encoder.transform(val_quim)

    def avaliar_auc_ap(nome, tp, tn):
        y_t = np.array([1] * len(tp) + [0] * len(tn))
        s_t = np.concatenate([tp, tn])
        fpr, tpr, _ = roc_curve(y_t, s_t)
        return {
            "Modelo": nome,
            "AUC_ROC": round(float(auc(fpr, tpr)), 4),
            "PR_AUC": round(float(average_precision_score(y_t, s_t)), 4),
            "N_Pos": int(len(tp)),
            "N_Neg_Quimera": int(len(tn)),
        }

    benchmark_quimera = [
        avaliar_auc_ap("PSSM", score_pssm(test_mot, pssm), score_pssm(test_quim, pssm)),
        avaliar_auc_ap("BernoulliRBM", rbm.score_samples(X_test_pos), rbm.score_samples(X_test_quim)),
        avaliar_auc_ap("Autoencoder", score_ae(ae, X_test_pos), score_ae(ae, X_test_quim)),
    ]
    print("\nBenchmark de epistasia (negativos quiméricos):")
    print(pd.DataFrame(benchmark_quimera).to_string(index=False))

    # 4. ÍNDICE DE PRIORIZAÇÃO ANTIGÊNICA (ICV / IPA)
    df_unicos = df_all.groupby("Motivo").agg(
        Frequencia=("ID", "count"),
        Exemplo_ID=("ID", "first"),
        Ano_Mais_Recente=("Ano", "max")
    ).reset_index()

    motivos_unicos_arr = np.array([list(m) for m in df_unicos["Motivo"]])
    X_unicos = encoder.transform(motivos_unicos_arr)
    s_rbm_raw = rbm.score_samples(X_unicos)

    # Consenso recente estatisticamente robusto: recua ano a ano até reunir >= MIN_CONSENSUS_SEQS
    df_com_ano_int = df_all.dropna(subset=["Ano"]).copy()
    anos_desc = sorted(df_com_ano_int["Ano"].astype(int).unique(), reverse=True)
    ano_ini_cons = anos_desc[0]
    ano_fim_cons = anos_desc[0]
    df_rec = pd.DataFrame()
    for ano in anos_desc:
        ano_ini_cons = ano
        df_rec = df_com_ano_int[df_com_ano_int["Ano"] >= ano].copy()
        if len(df_rec) >= MIN_CONSENSUS_SEQS:
            break
    consenso_janela = f"{ano_ini_cons}-{ano_fim_cons}"
    consenso_n_seqs = int(len(df_rec))
    print(f"\nConsenso recente: janela {consenso_janela} (n={consenso_n_seqs} seqs, {df_rec['Motivo'].nunique()} motivos únicos)")

    arr_rec = np.array(df_rec["Motivo_Lista"].tolist())
    consenso_recente = [Counter(arr_rec[:, j]).most_common(1)[0][0] for j in range(arr_rec.shape[1])]
    s_escape_raw = np.array([
        sum(a != b for a, b in zip(m, consenso_recente)) / len(consenso_recente)
        for m in df_unicos["Motivo"]
    ])

    df_1918 = df_all[
        (df_all["Ano"] == 1918) |
        df_all["Descricao"].str.contains(
            r"Brevig Mission|South Carolina/1/1918|New_York/1/18",
            case=False,
            na=False
        )
    ].copy()
    if len(df_1918) == 0:
        raise ValueError("Nenhuma sequência de 1918 encontrada para montar perfil_1918.")
    arr_1918 = np.array(df_1918["Motivo_Lista"].tolist())
    perfil_1918 = [Counter(arr_1918[:, j]).most_common(1)[0][0] for j in range(arr_1918.shape[1])]
    assert "".join(consenso_recente) != "".join(perfil_1918)

    s_vir_raw = np.array([
        sum(a == b for a, b in zip(m, perfil_1918)) / len(perfil_1918)
        for m in df_unicos["Motivo"]
    ])

    # Normalização robusta: evita saturação em 1.0 causada por outliers extremos do RBM
    rbm_p05, rbm_p95 = float(np.percentile(s_rbm_raw, 5)), float(np.percentile(s_rbm_raw, 95))
    if rbm_p95 <= rbm_p05:
        rbm_p05, rbm_p95 = float(np.min(s_rbm_raw)), float(np.max(s_rbm_raw))

    scaler = MinMaxScaler()
    # Ajusta nos limites [p05, 0.0, 0.0] e [p95, 1.0, 1.0] para preservar frações exatas [0, 1]
    scaler.fit(np.array([
        [rbm_p05, 0.0, 0.0],
        [rbm_p95, 1.0, 1.0],
    ]))
    S_raw_all = np.column_stack([s_rbm_raw, s_escape_raw, s_vir_raw])
    S_norm = np.clip(scaler.transform(S_raw_all), 0.0, 1.0)
    print(f"Normalização robusta RBM: p05={rbm_p05:.4f}, p95={rbm_p95:.4f} (faixa real min={s_rbm_raw.min():.2f}, max={s_rbm_raw.max():.4f})")
    print(f"Distribuição S_RBM_norm após ajuste: q25={np.percentile(S_norm[:,0],25):.3f}, med={np.median(S_norm[:,0]):.3f}, q75={np.percentile(S_norm[:,0],75):.3f}")

    df_unicos["S_RBM_norm"] = S_norm[:, 0].round(4)
    df_unicos["S_Escape_norm"] = S_norm[:, 1].round(4)
    df_unicos["S_Vir1918_norm"] = S_norm[:, 2].round(4)

    W_RBM, W_ESC, W_VIR = 0.20, 0.45, 0.35
    icv_base = 100 * (W_RBM * S_norm[:, 0] + W_ESC * S_norm[:, 1] + W_VIR * S_norm[:, 2])
    df_unicos["ICV_Virulencia_0_100"] = icv_base.round(2)

    limiar_mod_p50 = round(float(np.percentile(icv_base, 50)), 2)
    limiar_alto_p90 = round(float(np.percentile(icv_base, 90)), 2)
    print(f"Limiares empíricos ICV (336+ motivos únicos): Baixo < {limiar_mod_p50} | Moderado < {limiar_alto_p90} | Alto >= {limiar_alto_p90}")

    df_top_vir = df_unicos.sort_values("ICV_Virulencia_0_100", ascending=False).head(10).reset_index(drop=True)
    df_top_vir.index += 1

    # 4b. ANÁLISE DE SENSIBILIDADE DOS PESOS (Spearman ρ e sobreposição do Top 10)
    top10_base = set(df_top_vir["Motivo"])
    esquemas = [
        ("Padrão (0.20 / 0.45 / 0.35)", (0.20, 0.45, 0.35)),
        ("Equilibrado (0.33 / 0.34 / 0.33)", (0.33, 0.34, 0.33)),
        ("Foco RBM (0.40 / 0.35 / 0.25)", (0.40, 0.35, 0.25)),
        ("Foco Escape (0.20 / 0.60 / 0.20)", (0.20, 0.60, 0.20)),
        ("Foco Divergência+1918 (0.10 / 0.50 / 0.40)", (0.10, 0.50, 0.40)),
    ]
    analise_sensibilidade = []
    for label, (wr, we, wv) in esquemas:
        scores = 100 * (wr * S_norm[:, 0] + we * S_norm[:, 1] + wv * S_norm[:, 2])
        rho, _ = spearmanr(icv_base, scores)
        top10_alt = set(df_unicos.assign(_s=scores).sort_values("_s", ascending=False).head(10)["Motivo"])
        analise_sensibilidade.append({
            "Esquema": label,
            "Spearman_rho": round(float(rho), 4),
            "Top10_Overlap": int(len(top10_base & top10_alt)),
        })
    print("\nAnálise de sensibilidade dos pesos:")
    print(pd.DataFrame(analise_sensibilidade).to_string(index=False))

    os.makedirs("models", exist_ok=True)
    joblib.dump(encoder, "models/encoder.joblib")
    joblib.dump(rbm, "models/rbm.joblib")
    joblib.dump(ae, "models/ae.joblib")
    joblib.dump(scaler, "models/scaler.joblib")

    config = {
        "posicoes_alvo": POSICOES_ALVO,
        "referencia_id": ID_REFERENCIA,
        "referencia_desc": ref_desc,
        "referencia_seq": ref_seq_unaligned,
        "consenso_recente": "".join(consenso_recente),
        "consenso_janela": consenso_janela,
        "consenso_n_seqs": consenso_n_seqs,
        "perfil_1918": "".join(perfil_1918),
        "pesos": {"w_rbm": W_RBM, "w_esc": W_ESC, "w_vir": W_VIR},
        "limiares_risco": {"moderado_p50": limiar_mod_p50, "alto_p90": limiar_alto_p90},
        "normalizacao": {"metodo": "percentil_5_95_rbm_escala_0_1", "rbm_p05": round(rbm_p05, 4), "rbm_p95": round(rbm_p95, 4)},
        "benchmark_temporal": df_metricas.to_dict(orient="records"),
        "benchmark_quimera": benchmark_quimera,
        "analise_sensibilidade": analise_sensibilidade,
        "top10_referencia": df_top_vir[[
            "Motivo", "Exemplo_ID", "Ano_Mais_Recente", "Frequencia",
            "S_RBM_norm", "S_Escape_norm", "S_Vir1918_norm", "ICV_Virulencia_0_100"
        ]].to_dict(orient="records")
    }
    with open("models/config.json", "w", encoding="utf-8") as f:
        json.dump(config, f, indent=2, ensure_ascii=False)

    checksums = {}
    for fname in sorted(os.listdir("models")):
        if fname.endswith((".joblib", ".json")) and fname != "checksums.sha256.json":
            h = hashlib.sha256()
            with open(os.path.join("models", fname), "rb") as f:
                for chunk in iter(lambda: f.read(65536), b""):
                    h.update(chunk)
            checksums[fname] = h.hexdigest()
    with open("models/checksums.sha256.json", "w", encoding="utf-8") as f:
        json.dump(checksums, f, indent=2)

    with zipfile.ZipFile("models.zip", "w", zipfile.ZIP_DEFLATED) as zf:
        for arq in sorted(os.listdir("models")):
            zf.write(os.path.join("models", arq), arcname=arq)

    print("\nMétricas finais (validação temporal):")
    print(df_metricas.to_string(index=False))
    print("\nArtefatos + checksums SHA-256 exportados em models.zip!")
