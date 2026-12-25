const API_URL =
  (window.location.protocol === "http:" || window.location.protocol === "https:") &&
  window.location.port === "8000"
    ? window.location.origin
    : "http://localhost:8000";

let todosResultados = [];
let infoConfig = null;
let icvChart = null;
let compChart = null;
let benchmarkChart = null;

function escapeHtml(str) {
  return String(str)
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

function safeCsvCell(val) {
  const s = String(val).replace(/"/g, '""');
  const safe = /^[=+\-@]/.test(s) ? "'" + s : s;
  return `"${safe}"`;
}

function openTab(name) {
  document.querySelectorAll(".tab-panel").forEach(p => p.classList.add("hidden"));
  document.getElementById(`tab-${name}`).classList.remove("hidden");

  document.querySelectorAll(".tab-btn").forEach(b => {
    const active = b.dataset.tab === name;
    b.className = active
      ? "tab-btn px-3 py-1.5 rounded bg-slate-900 text-white font-medium"
      : "tab-btn px-3 py-1.5 rounded text-slate-600 hover:bg-slate-100";
  });

  if (name === "benchmark" && benchmarkChart) {
    benchmarkChart.resize();
  } else if (name === "analise") {
    if (icvChart) icvChart.resize();
    if (compChart) compChart.resize();
  }
}

function carregarExemploFasta() {
  document.getElementById("seqInput").value =
`>HA1_Consenso_Baixo
MKTIIALSHILCLVFAQKLHGNDNNMATLCLGHHAVPNGTIVKTITNDQVEVTNATELVQ
SSSKGEICNSPHQILDGENCTLIDALLGDPQCDGFQNNKWDLFVERSKAHSNCYPYDVPD
YASLRSLIASSGTLEFTNESFNWTGVDQDGTSSACPRAGNNSFFSRLNWLTHLNSKYPKL
EVTMPNNKQKEKLYIWGVHHPATDKDQIYLYAQAEGKIIVSTKRSQQAVIPNIGSRPRIR
DIPSRISIYWTIVRPGDILLINSTGNLIAPRGYFKIRSGKSSIMRSDAPIGKCNSACITP
NGSIPNDKPFQNVNRITYGACPRYVKQNTLKLATGMRNVPEKQT
>HA1_Perfil_1918_Moderado
MKTIIALSHILCLVFAQKLHGNDNNMATLCLGHHAVPNGTIVKTITNDQVEVTNATELVQ
SSSKGEICNSPHQILDGENCTLIDALLGDPQCDGFQNNKWDLFVERSKAHSNCYPYDVPD
YASLRSLIASSGTLEFTNESFNWTGVEQDGTSSACSRAGNNSFFSRLNWLTHLNSKYPKL
EVTMPNNKQKEKLYIWGVHHPATDKDQIYLYAQAEGKIIVSTKRSQQAVIPNIGSRPRIR
DIPSRISIYWTIVRPGDILLINSTGNLIAPRGYFKIRSGKSSIMRSDAPIGKCNSACITP
NGSIPNDKPFQNVNRITYGACPRYVKQNTLKLATGMRNVPEKQT
>HA1_AKC43959_Alto
MKTIIALSHILCLVFAQKLHGNDNNMATLCLGHHAVPNGTIVKTITNDQVEVTNATELVQ
SSSKGEICNSPHQILDGENCTLIDALLGDPQCDGFQNNKWDLFVERSKAHSNCYPYDVPD
YASLRSLIASSGTLEFTNESFNWTGVEQDGTSSSCSRSGNNSFFSRLNWLTHLNSKYPRL
EVTMPNNKQKEKLYIWGVHHPATDKDQIYLYAQAEGKIIVSTKRSQQAVIPNVGSRPRIR
DIPSRISIYWTIVRPGDILLINSTGNLIAPRGYFKIRSGKSSIMRSDAPIGKCNSACITP
NGSIPNDKPFQNVNRITYGACPRYVKQNTLKLATGMRNVPEKQT`;
  document.getElementById("errorBanner").textContent = "";
  atualizarContador();
}

function carregarExemploMotivo() {
  document.getElementById("seqInput").value =
`QCT08134_2019,TSIGSYPANEFDHI
QRI43229_2021,ASRGSYPENDFDHI
UPY86064_2022,TSKRSYPANEFDHI
CAC86618_2007,SSSKGYPNNREEHI`;
  document.getElementById("errorBanner").textContent = "";
  atualizarContador();
}

function carregarControles() {
  const posMotivo = infoConfig?.top10_referencia?.[0]?.Motivo || infoConfig?.perfil_1918 || "ESSSGYPRNKKEHV";
  const negMotivo = infoConfig?.consenso_recente || "DAPAGYPKNKKEHI";
  document.getElementById("seqInput").value =
`CONTROLE_POSITIVO_TOPO,${posMotivo}
CONTROLE_NEGATIVO_CONSENSO,${negMotivo}
CONTROLE_INVALIDO_TESTE,1234567890ABCD`;
  document.getElementById("errorBanner").textContent = "";
  atualizarContador();
  executarAnalise();
}

// Aceita tanto FASTA (>ID + sequência em 1 ou várias linhas) quanto linhas ID,MOTIVO
function parseEntradas() {
  const raw = document.getElementById("seqInput").value.trim();
  if (!raw) return [];

  if (raw.includes(">")) {
    const blocos = raw.split(/^>/m).filter(Boolean);
    return blocos.map((bloco, i) => {
      const linhas = bloco.split(/\r?\n/).map(l => l.trim()).filter(Boolean);
      const id = (linhas[0] || `Seq_${i + 1}`).split(/\s+/)[0];
      const sequencia = linhas.slice(1).join("");
      return { id, sequencia };
    }).filter(x => x.sequencia.length > 0);
  }

  return raw.split(/\r?\n/).map(l => l.trim()).filter(Boolean).map((line, i) => {
    if (line.includes(",")) {
      const [id, seq] = line.split(",");
      return { id: (id || `Seq_${i + 1}`).trim(), sequencia: (seq || "").trim() };
    }
    return { id: `Seq_${i + 1}`, sequencia: line };
  });
}

function atualizarContador() {
  const itens = parseEntradas();
  document.getElementById("liveCounter").textContent = `${itens.length} entrada(s)`;
}

function limparEntrada() {
  document.getElementById("seqInput").value = "";
  document.getElementById("errorBanner").textContent = "";
  atualizarContador();
}

async function carregarInfo() {
  try {
    const res = await fetch(`${API_URL}/api/info`);
    if (!res.ok) return;
    const data = await res.json();
    infoConfig = data;

    if (data.alerta_colinearidade) {
      document.getElementById("colinearWarning").classList.remove("hidden");
    }

    if (data.posicoes_alvo) {
      document.getElementById("posList").textContent = data.posicoes_alvo.join(", ");
    }
    if (data.referencia_id) {
      const rEl = document.getElementById("refIdLabel");
      if (rEl) rEl.textContent = data.referencia_id;
    }
    if (data.consenso_janela && data.consenso_n_seqs) {
      const cEl = document.getElementById("consensoMeta");
      if (cEl) cEl.textContent = `janela ${data.consenso_janela}, n=${data.consenso_n_seqs} seqs`;
    }
    if (data.limiares_risco) {
      const lEl = document.getElementById("limiaresMeta");
      if (lEl) {
        const mod = Number(data.limiares_risco.moderado_p50).toFixed(2);
        const alto = Number(data.limiares_risco.alto_p90).toFixed(2);
        lEl.textContent = `Baixo < ${mod} · Moderado < ${alto} · Alto ≥ ${alto}`;
      }
    }
    if (data.pesos) {
      const fEl = document.getElementById("icvFormula");
      if (fEl) {
        const { w_rbm, w_esc, w_vir } = data.pesos;
        fEl.textContent = `ICV = 100 × (${Number(w_rbm).toFixed(2)} × S_RBM + ${Number(w_esc).toFixed(2)} × S_Escape + ${Number(w_vir).toFixed(2)} × S_Vir1918)`;
      }
    }
    if (data.benchmark_temporal) {
      document.getElementById("benchmarkBody").innerHTML = data.benchmark_temporal.map(r => `
        <tr>
          <td class="px-3 py-2 font-sans">${escapeHtml(r.Modelo)}</td>
          <td class="px-3 py-2">${Number(r.Acuracia).toFixed(4)}</td>
          <td class="px-3 py-2">${Number(r.Precisao).toFixed(4)}</td>
          <td class="px-3 py-2">${Number(r.Sensibilidade).toFixed(4)}</td>
          <td class="px-3 py-2">${Number(r.F1_Score).toFixed(4)}</td>
          <td class="px-3 py-2 font-semibold">${Number(r.AUC_ROC).toFixed(4)}</td>
        </tr>
      `).join("");

      if (benchmarkChart) benchmarkChart.destroy();
      const labels = data.benchmark_temporal.map(r => r.Modelo);
      benchmarkChart = new Chart(document.getElementById("benchmarkChart"), {
        type: "bar",
        data: {
          labels,
          datasets: [
            { label: "Acurácia", data: data.benchmark_temporal.map(r => r.Acuracia), backgroundColor: "#0f172a" },
            { label: "F1-Score", data: data.benchmark_temporal.map(r => r.F1_Score), backgroundColor: "#475569" },
            { label: "AUC-ROC", data: data.benchmark_temporal.map(r => r.AUC_ROC), backgroundColor: "#94a3b8" }
          ]
        },
        options: {
          scales: { y: { min: 0, max: 1 } }
        }
      });
    }
    if (data.benchmark_quimera && document.getElementById("quimeraBody")) {
      document.getElementById("quimeraBody").innerHTML = data.benchmark_quimera.map(r => `
        <tr>
          <td class="px-3 py-2 font-sans">${escapeHtml(r.Modelo)}</td>
          <td class="px-3 py-2 font-semibold">${Number(r.AUC_ROC).toFixed(4)}</td>
          <td class="px-3 py-2">${Number(r.PR_AUC).toFixed(4)}</td>
        </tr>
      `).join("");
    }
    if (data.analise_sensibilidade && document.getElementById("sensBody")) {
      document.getElementById("sensBody").innerHTML = data.analise_sensibilidade.map(r => `
        <tr>
          <td class="px-3 py-2 font-sans">${escapeHtml(r.Esquema)}</td>
          <td class="px-3 py-2 font-semibold">${Number(r.Spearman_rho).toFixed(4)}</td>
          <td class="px-3 py-2">${r.Top10_Overlap}/10</td>
        </tr>
      `).join("");
    }
    if (data.top10_referencia) {
      document.getElementById("top10Body").innerHTML = data.top10_referencia.map(r => `
        <tr>
          <td class="px-3 py-2">${escapeHtml(r.Exemplo_ID)}</td>
          <td class="px-3 py-2">${escapeHtml(r.Motivo)}</td>
          <td class="px-3 py-2">${r.Ano_Mais_Recente ? Math.round(r.Ano_Mais_Recente) : "—"}</td>
          <td class="px-3 py-2">${r.Frequencia}</td>
          <td class="px-3 py-2 font-semibold">${Number(r.ICV_Virulencia_0_100).toFixed(2)}</td>
        </tr>
      `).join("");
    }
  } catch (_) {
    document.getElementById("errorBanner").textContent =
      "Servidor da API offline em http://localhost:8000. Inicie o backend para executar análises.";
  }
}

async function executarAnalise() {
  const errEl = document.getElementById("errorBanner");
  errEl.textContent = "";
  const itens = parseEntradas();

  if (!itens.length) {
    errEl.textContent = "Informe ao menos uma sequência FASTA ou motivo.";
    return;
  }

  try {
    const res = await fetch(`${API_URL}/api/predict/batch`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ itens })
    });
    if (res.status === 429) {
      errEl.textContent = "Muitas requisições. Aguarde alguns segundos.";
      return;
    }
    const data = await res.json();
    if (!res.ok) {
      const first = Array.isArray(data.detail) ? data.detail[0] : null;
      const msg = first?.erro || first?.msg || (typeof data.detail === "string" ? data.detail : null);
      errEl.textContent = msg || "Erro ao processar.";
      return;
    }
    if (data.erros && data.erros.length > 0) {
      errEl.textContent = `${data.erros.length} entrada(s) rejeitada(s): ${data.erros[0].id} (${data.erros[0].erro})`;
    }
    todosResultados = data.resultados || [];
    aplicarFiltros();
  } catch (_) {
    errEl.textContent = "Não foi possível conectar ao servidor de análise.";
  }
}

function aplicarFiltros() {
  const q = document.getElementById("searchInput").value.trim().toLowerCase();
  const risco = document.getElementById("riskFilter").value;
  const filtrados = todosResultados.filter(r =>
    (!q || r.id.toLowerCase().includes(q) || r.motivo.toLowerCase().includes(q)) &&
    (risco === "Todos" || r.classificacao === risco)
  );
  renderResultados(filtrados);
}

function formatOrigem(origem) {
  if (origem === "sequencia_completa_alinhada_ref") return "HA1 alinhada à ref.";
  if (origem === "sequencia_completa") return "HA1 completa";
  if (origem === "sequencia_completa_alinhada") return "HA1 alinhada";
  return "Motivo 14aa";
}

function renderResultados(rows) {
  const tbody = document.getElementById("resultsTableBody");
  if (!rows.length) {
    tbody.innerHTML = `<tr><td colspan="9" class="px-3 py-6 text-center text-slate-400 font-sans">Nenhum resultado.</td></tr>`;
    return;
  }

  tbody.innerHTML = rows.map(r => `
    <tr class="hover:bg-slate-50">
      <td class="px-3 py-2 font-medium text-slate-900">${escapeHtml(r.id)}</td>
      <td class="px-3 py-2 font-sans text-slate-500">${formatOrigem(r.origem)}</td>
      <td class="px-3 py-2">${escapeHtml(r.motivo)}</td>
      <td class="px-3 py-2 font-semibold">${Number(r.icv).toFixed(2)}</td>
      <td class="px-3 py-2 font-sans">${escapeHtml(r.classificacao)}</td>
      <td class="px-3 py-2">${Number(r.s_rbm_norm).toFixed(3)}</td>
      <td class="px-3 py-2">${Number(r.s_escape_norm).toFixed(3)}</td>
      <td class="px-3 py-2">${Number(r.s_vir1918_norm).toFixed(3)}</td>
      <td class="px-3 py-2 text-slate-600" title="Posições 1-based da subunidade HA1">${escapeHtml((r.mutacoes || []).join(", ") || "—")}</td>
    </tr>
  `).join("");

  const labels = rows.map(r => r.id);
  if (icvChart) icvChart.destroy();
  icvChart = new Chart(document.getElementById("icvChart"), {
    type: "bar",
    data: { labels, datasets: [{ label: "ICV", data: rows.map(r => r.icv), backgroundColor: "#0f172a" }] },
    options: { scales: { y: { min: 0, max: 100 } }, plugins: { legend: { display: false } } }
  });

  if (compChart) compChart.destroy();
  compChart = new Chart(document.getElementById("compChart"), {
    type: "bar",
    data: {
      labels,
      datasets: [
        { label: "S_RBM", data: rows.map(r => r.s_rbm_norm), backgroundColor: "#0f172a" },
        { label: "S_Escape", data: rows.map(r => r.s_escape_norm), backgroundColor: "#64748b" },
        { label: "S_Vir1918", data: rows.map(r => r.s_vir1918_norm), backgroundColor: "#cbd5e1" }
      ]
    },
    options: { scales: { y: { min: 0, max: 1 } } }
  });
}

function exportarCSV() {
  if (!todosResultados.length) return;
  const header = "ID,Origem,Motivo,ICV,Classe,S_RBM,S_Escape,S_Vir1918,Mutacoes\n";
  const body = todosResultados.map(r => [
    safeCsvCell(r.id),
    safeCsvCell(r.origem),
    safeCsvCell(r.motivo),
    Number(r.icv).toFixed(2),
    safeCsvCell(r.classificacao),
    Number(r.s_rbm_norm).toFixed(4),
    Number(r.s_escape_norm).toFixed(4),
    Number(r.s_vir1918_norm).toFixed(4),
    safeCsvCell((r.mutacoes || []).join(";"))
  ].join(",")).join("\n");
  const blob = new Blob([header + body], { type: "text/csv;charset=utf-8;" });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = "resultados_h1n1_ha1.csv";
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

document.getElementById("fileInput").addEventListener("change", (e) => {
  const file = e.target.files[0];
  if (!file) return;
  const reader = new FileReader();
  reader.onload = () => {
    document.getElementById("seqInput").value = reader.result;
    atualizarContador();
  };
  reader.readAsText(file);
});

document.getElementById("seqInput").addEventListener("input", atualizarContador);
document.getElementById("searchInput").addEventListener("input", aplicarFiltros);
document.getElementById("riskFilter").addEventListener("change", aplicarFiltros);

atualizarContador();
carregarInfo();
