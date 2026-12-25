import os
import json
import joblib
import zipfile
import hashlib

os.makedirs("models", exist_ok=True)

joblib.dump(encoder, "models/encoder.joblib")
joblib.dump(rbm, "models/rbm.joblib")
joblib.dump(ae, "models/ae.joblib")
joblib.dump(scaler, "models/scaler.joblib")

config = {
    "posicoes_alvo": POSICOES_ALVO,
    "referencia_id": ID_REFERENCIA,
    "consenso_recente": "".join(consenso_recente),
    "perfil_1918": "".join(perfil_1918),
    "pesos": {"w_rbm": W_RBM, "w_esc": W_ESC, "w_vir": W_VIR},
    "benchmark_temporal": df_metricas.to_dict(orient="records"),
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
    for arq in os.listdir("models"):
        zf.write(os.path.join("models", arq), arcname=arq)

print("Artefatos + checksums SHA-256 exportados em models.zip!")
