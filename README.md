# Identificador e Classificador de Variantes de Hemaglutinina H1N1 (v5)

Sistema completo para priorização *in silico* de mutações na subunidade HA1 (14 sítios antigênicos) do vírus Influenza A (H1N1).

## Novidades da versão `v5` (foco em rigor científico e banca avaliadora)
- **Botão "Rodar Controles":** testa lado a lado um controle positivo (`CONTROLE_POSITIVO_ESCAPE`), um controle negativo/consenso (`CONTROLE_NEGATIVO_CONSENSO`) e uma entrada inválida (`CONTROLE_INVALIDO_TESTE`), demonstrando que o sistema rejeita ruído automaticamente.
- **Gráfico de Benchmark Visual:** na aba **Benchmark**, gráfico comparando `Acurácia`, `F1-Score` e `AUC-ROC` entre `PSSM`, `BernoulliRBM` e `Autoencoder`.
- **Detector de Colinearidade:** o backend sinaliza automaticamente (`alerta_colinearidade`) caso `consenso_recente` e `perfil_1918` estejam idênticos no `config.json`.
- **Reprodutibilidade travada:** versões exatas fixadas (`==`) em `backend/requirements.txt` e verificação SHA-256 dos modelos na inicialização.
- **Aba "Sobre & Citação" atualizada:** detalha transparência metodológica, justificativa do `BernoulliRBM` e limites *in silico*.

## Como executar
```bash
cd backend
pip install -r requirements.txt
uvicorn main:app --host 0.0.0.0 --port 8000
```
Depois abra `frontend/index.html` no navegador.
