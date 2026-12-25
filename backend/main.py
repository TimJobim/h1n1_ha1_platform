import hashlib
import json
import os
import re
import time
from collections import defaultdict, deque
from typing import List

import joblib
import numpy as np
from fastapi import FastAPI, HTTPException, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

DISABLE_DOCS = os.getenv("DISABLE_DOCS", "0") == "1"
app = FastAPI(
    title="Identificador e Classificador de Variantes de Hemaglutinina H1N1",
    version="5.0.0",
    docs_url=None if DISABLE_DOCS else "/docs",
    redoc_url=None if DISABLE_DOCS else "/redoc",
    openapi_url=None if DISABLE_DOCS else "/openapi.json",
)

_raw_origins = os.getenv("ALLOWED_ORIGINS", "http://localhost:3000,http://127.0.0.1:5500,http://localhost:5500,http://localhost:8000,http://127.0.0.1:8000,null")
ALLOWED_ORIGINS = [o.strip() for o in _raw_origins.split(",") if o.strip()]

app.add_middleware(
    CORSMiddleware,
    allow_origins=ALLOWED_ORIGINS if "*" not in ALLOWED_ORIGINS else ["*"],
    allow_methods=["GET", "POST"],
    allow_headers=["Content-Type"],
    max_age=600,
)

RATE_LIMIT_MAX_REQ = int(os.getenv("RATE_LIMIT_MAX_REQ", "30"))
RATE_LIMIT_WINDOW_SEC = int(os.getenv("RATE_LIMIT_WINDOW_SEC", "60"))
MAX_BODY_BYTES = int(os.getenv("MAX_BODY_BYTES", "524288"))  # 512 KB

_ip_buckets = defaultdict(deque)


@app.middleware("http")
async def security_middleware(request: Request, call_next):
    content_length = request.headers.get("content-length")
    if content_length:
        try:
            if int(content_length) > MAX_BODY_BYTES:
                return JSONResponse(status_code=413, content={"detail": "Payload excede o limite (512 KB)."})
        except ValueError:
            return JSONResponse(status_code=400, content={"detail": "Cabeçalho Content-Length inválido."})

    if request.url.path != "/api/health":
        client_ip = request.headers.get("x-forwarded-for", request.client.host if request.client else "unknown").split(",")[0].strip()
        now = time.time()
        bucket = _ip_buckets[client_ip]
        while bucket and now - bucket[0] > RATE_LIMIT_WINDOW_SEC:
            bucket.popleft()
        if len(bucket) >= RATE_LIMIT_MAX_REQ:
            return JSONResponse(
                status_code=429,
                content={"detail": "Limite de requisições atingido. Aguarde alguns segundos."},
                headers={"Retry-After": str(RATE_LIMIT_WINDOW_SEC)},
            )
        bucket.append(now)

    response = await call_next(request)
    response.headers["X-Content-Type-Options"] = "nosniff"
    response.headers["X-Frame-Options"] = "DENY"
    response.headers["Referrer-Policy"] = "strict-origin-when-cross-origin"
    response.headers["Permissions-Policy"] = "geolocation=(), microphone=(), camera=()"
    response.headers["Cache-Control"] = "no-store"
    return response


MODELS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "models")


def verificar_sha256(pasta: str):
    checksum_file = os.path.join(pasta, "checksums.sha256.json")
    if not os.path.exists(checksum_file):
        raise RuntimeError("checksums.sha256.json ausente.")
    with open(checksum_file, "r", encoding="utf-8") as f:
        esperados = json.load(f)
    for fname, hash_esperado in esperados.items():
        fpath = os.path.join(pasta, fname)
        if not os.path.exists(fpath):
            raise RuntimeError(f"Artefato ausente: {fname}")
        h = hashlib.sha256()
        with open(fpath, "rb") as f:
            for chunk in iter(lambda: f.read(65536), b""):
                h.update(chunk)
        if h.hexdigest() != hash_esperado:
            raise RuntimeError(f"Falha de integridade SHA-256 em {fname}")


verificar_sha256(MODELS_DIR)

encoder = joblib.load(os.path.join(MODELS_DIR, "encoder.joblib"))
rbm = joblib.load(os.path.join(MODELS_DIR, "rbm.joblib"))
ae = joblib.load(os.path.join(MODELS_DIR, "ae.joblib"))
scaler = joblib.load(os.path.join(MODELS_DIR, "scaler.joblib"))

with open(os.path.join(MODELS_DIR, "config.json"), "r", encoding="utf-8") as f:
    CONFIG = json.load(f)

POSICOES = CONFIG["posicoes_alvo"]
CONSENSO = CONFIG["consenso_recente"]
PERFIL_1918 = CONFIG["perfil_1918"]
PESOS = CONFIG["pesos"]
LIMIARES = CONFIG.get("limiares_risco", {"moderado_p50": 45.0, "alto_p90": 70.0})
REF_SEQ = CONFIG.get("referencia_seq", "")
AA_VALIDOS = set("ACDEFGHIKLMNPQRSTVWY")
MAX_LOTE = 500


class EntradaItem(BaseModel):
    id: str = Field(default="seq", max_length=80)
    sequencia: str = Field(..., min_length=1, max_length=2000)


class BatchRequest(BaseModel):
    itens: List[EntradaItem] = Field(..., min_length=1, max_length=MAX_LOTE)


def sanitizar_id(texto: str) -> str:
    limpo = re.sub(r"[^A-Za-z0-9._\-]", "_", texto.strip())[:64]
    if limpo and limpo[0] in ("=", "+", "-", "@"):
        limpo = "_" + limpo
    return limpo or "seq"


def alinhar_e_extrair_posicoes(query: str, ref: str, posicoes: List[int]) -> str:
    """
    Alinhamento global com banda (Needleman-Wunsch) entre a sequência enviada e o
    prefixo da referência para lidar com inserções/deleções (indels) sem deslocar
    a numeração dos sítios antigênicos.
    """
    ref_len = min(len(ref), max(posicoes) + 35)
    qry_len = min(len(query), ref_len + 35)
    r = ref[:ref_len]
    q = query[:qry_len]

    m, n = len(r), len(q)
    band = 35
    match_s, mismatch_s, gap_s = 2, -1, -3
    NEG_INF = -10**9

    dp = [[NEG_INF] * (n + 1) for _ in range(m + 1)]
    bt = [[0] * (n + 1) for _ in range(m + 1)]  # 1=diag, 2=up (gap in q), 3=left (gap in r)
    dp[0][0] = 0
    for i in range(1, min(m, band) + 1):
        dp[i][0] = dp[i - 1][0] + gap_s
        bt[i][0] = 2
    for j in range(1, min(n, band) + 1):
        dp[0][j] = dp[0][j - 1] + gap_s
        bt[0][j] = 3

    for i in range(1, m + 1):
        j_start = max(1, i - band)
        j_end = min(n, i + band)
        ri = r[i - 1]
        row_dp = dp[i]
        prev_dp = dp[i - 1]
        row_bt = bt[i]
        for j in range(j_start, j_end + 1):
            sc_diag = prev_dp[j - 1] + (match_s if ri == q[j - 1] else mismatch_s)
            sc_up = prev_dp[j] + gap_s
            sc_left = row_dp[j - 1] + gap_s
            if sc_diag >= sc_up and sc_diag >= sc_left:
                row_dp[j] = sc_diag
                row_bt[j] = 1
            elif sc_up >= sc_left:
                row_dp[j] = sc_up
                row_bt[j] = 2
            else:
                row_dp[j] = sc_left
                row_bt[j] = 3

    # Traceback a partir do melhor ponto no fim do prefixo da referência
    best_j = max(range(max(0, m - band), min(n, m + band) + 1), key=lambda jj: dp[m][jj])
    i, j = m, best_j
    mapa_pos = {}
    while i > 0 or j > 0:
        move = bt[i][j]
        if move == 1:
            mapa_pos[i] = q[j - 1]
            i -= 1
            j -= 1
        elif move == 2:
            mapa_pos[i] = "-"
            i -= 1
        elif move == 3:
            j -= 1
        else:
            break

    motivo = "".join(mapa_pos.get(p, "-") for p in posicoes)
    if "-" in motivo:
        raise ValueError(
            "Após alinhar à referência, há deleção/gap em uma ou mais posições-alvo. "
            "Verifique se a sequência é uma HA H1N1 completa ou envie o motivo de 14 aa."
        )
    return motivo


def extrair_motivo(seq_bruta: str):
    limpa = re.sub(r"\s+", "", seq_bruta.upper())
    if len(limpa) == len(POSICOES) and "-" not in limpa:
        return limpa, "motivo"

    sem_gap = limpa.replace("-", "")
    if len(sem_gap) < max(POSICOES):
        raise ValueError(
            f"Comprimento insuficiente ({len(sem_gap)} aa sem gaps). "
            f"Informe um motivo de {len(POSICOES)} aa ou uma sequência com pelo menos {max(POSICOES)} aa."
        )

    # Trava 1: evita fragmentos truncados deslocados
    if not sem_gap.startswith("MK") and len(sem_gap) < 320:
        raise ValueError(
            "A sequência não inicia com o peptídeo sinal esperado (MK...) e é menor que 320 aa. "
            "Alinhe previamente ou envie o motivo de 14 aa já extraído."
        )

    # Trava 2: respeita alinhamento com gaps '-' se já estiver alinhada
    if "-" in limpa and len(limpa) >= max(POSICOES):
        motivo = "".join(limpa[p - 1] for p in POSICOES)
        if "-" in motivo:
            raise ValueError(
                "A sequência alinhada contém gap ('-') em uma ou mais posições-alvo. "
                "Envie um motivo completo de 14 aa ou uma sequência sem gaps nas posições-alvo."
            )
        return motivo, "sequencia_completa_alinhada"

    # Trava 3: se houver referência salva, alinha contra ela para absorver indels
    if REF_SEQ:
        motivo = alinhar_e_extrair_posicoes(sem_gap, REF_SEQ, POSICOES)
        return motivo, "sequencia_completa_alinhada_ref"

    motivo = "".join(sem_gap[p - 1] for p in POSICOES)
    return motivo, "sequencia_completa"


def avaliar_um(id_cepa: str, seq_bruta: str) -> dict:
    cid = sanitizar_id(id_cepa)
    m, origem = extrair_motivo(seq_bruta)

    invalidos = sorted(set(c for c in m if c not in AA_VALIDOS))
    if invalidos:
        raise ValueError(f"Resíduos inválidos nas posições-alvo: {', '.join(invalidos)}.")

    X = encoder.transform(np.array([list(m)]))
    s_rbm_raw = float(rbm.score_samples(X)[0])
    recon = ae.predict(X)
    s_ae_mse = float(np.mean((X - recon) ** 2))

    s_esc_raw = sum(a != b for a, b in zip(m, CONSENSO)) / len(CONSENSO)
    s_vir_raw = sum(a == b for a, b in zip(m, PERFIL_1918)) / len(PERFIL_1918)

    S_norm = scaler.transform(np.array([[s_rbm_raw, s_esc_raw, s_vir_raw]]))[0]
    s_rbm_n, s_esc_n, s_vir_n = [float(np.clip(v, 0.0, 1.0)) for v in S_norm]

    icv = 100.0 * (
        PESOS["w_rbm"] * s_rbm_n +
        PESOS["w_esc"] * s_esc_n +
        PESOS["w_vir"] * s_vir_n
    )

    mutacoes = [f"{c}{pos}{a}" for pos, c, a in zip(POSICOES, CONSENSO, m) if c != a]
    risco = (
        "Alto" if icv >= LIMIARES["alto_p90"]
        else ("Moderado" if icv >= LIMIARES["moderado_p50"] else "Baixo")
    )

    return {
        "id": cid,
        "origem": origem,
        "motivo": m,
        "icv": round(icv, 2),
        "classificacao": risco,
        "s_rbm_norm": round(s_rbm_n, 4),
        "s_escape_norm": round(s_esc_n, 4),
        "s_vir1918_norm": round(s_vir_n, 4),
        "ae_mse": round(s_ae_mse, 5),
        "mutacoes": mutacoes,
    }


@app.get("/api/health")
def health():
    return {"status": "online", "sha256": "ok"}


@app.get("/api/info")
def get_info():
    return {
        "posicoes_alvo": POSICOES,
        "referencia_id": CONFIG.get("referencia_id", ""),
        "consenso_recente": CONSENSO,
        "consenso_janela": CONFIG.get("consenso_janela", ""),
        "consenso_n_seqs": CONFIG.get("consenso_n_seqs", 0),
        "perfil_1918": PERFIL_1918,
        "pesos": PESOS,
        "limiares_risco": LIMIARES,
        "normalizacao": CONFIG.get("normalizacao", {}),
        "benchmark_temporal": CONFIG["benchmark_temporal"],
        "benchmark_quimera": CONFIG.get("benchmark_quimera", []),
        "analise_sensibilidade": CONFIG.get("analise_sensibilidade", []),
        "top10_referencia": CONFIG.get("top10_referencia", []),
        "alerta_colinearidade": (CONSENSO == PERFIL_1918),
    }


@app.post("/api/predict/batch")
def predict_batch(req: BatchRequest):
    resultados, erros = [], []
    for item in req.itens:
        try:
            resultados.append(avaliar_um(item.id, item.sequencia))
        except ValueError as e:
            erros.append({"id": sanitizar_id(item.id), "erro": str(e)})
        except Exception:
            erros.append({"id": sanitizar_id(item.id), "erro": "Erro interno ao processar entrada."})

    if not resultados and erros:
        raise HTTPException(status_code=400, detail=erros)

    return {"total_processado": len(resultados), "resultados": resultados, "erros": erros}


FRONTEND_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "frontend")
if os.path.isdir(FRONTEND_DIR):
    app.mount("/", StaticFiles(directory=FRONTEND_DIR, html=True), name="frontend")
