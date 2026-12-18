/* TBI-HippoAtlas v2.1.1 Interactive Portal Engine — Unified Okabe-Ito Style, Multi-Library Bijection & XSS-Safe State */
(function () {
  "use strict";

  const DATA_VER = "2.1.1";

  const PALETTE_CT = {
    "Excitatory": "#0072B2",
    "Inhibitory": "#56B4E9",
    "Astrocytes": "#D55E00",
    "Oligodendrocytes": "#009E73",
    "OPCs": "#E69F00",
    "Microglia": "#CC79A7",
    "Vascular/Mural": "#7F7F7F",
    "All_Nuclei": "#111827"
  };

  // Trisynaptic order: DG, CA3, CA2, CA1, Unassigned, Non-Excitatory
  const PALETTE_SUB = [
    "#009E73", // DG
    "#0072B2", // CA3
    "#CC79A7", // CA2
    "#D55E00", // CA1
    "#CBD5E1", // Unassigned
    "#E5E7EB"  // Non-Excitatory
  ];

  const PALETTE_LIB = [
    "#4E79A7", // Sham
    "#F28E2B", // CCI_Scr
    "#A05195"  // CCI_TGFbetaR1_KO
  ];

  const PALETTE_SR = [
    "#0072B2", "#009E73", "#CC79A7", "#D55E00", "#E69F00",
    "#56B4E9", "#7F7F7F", "#4E79A7", "#94A3B8", "#64748B"
  ];

  const PLOTLY_CFG = {
    responsive: true,
    displaylogo: false,
    toImageButtonOptions: { format: "svg", filename: "TBI_HippoAtlas_vector", scale: 2 }
  };

  const STATE = {
    cells: null,
    fp: null,
    fpLoading: false,
    genes: null,
    geneIndex: new Map(),
    zeroIndex: new Map(),
    trans: null,
    qc: null,
    lastQueriedRows: [],
    lastEnrichRows: [],
    lastMatched: [],
    logFact: null
  };

  function fmtInt(n) {
    return Number(n).toLocaleString("en-US");
  }

  function setupTabs() {
    const btns = document.querySelectorAll(".tab-btn");
    const panels = document.querySelectorAll(".tab-panel");
    btns.forEach((btn) => {
      btn.addEventListener("click", () => {
        btns.forEach((b) => b.classList.remove("active"));
        panels.forEach((p) => p.classList.remove("active"));
        btn.classList.add("active");
        const target = document.getElementById(btn.dataset.tab);
        if (target) target.classList.add("active");
        window.setTimeout(() => {
          ["plot-atlas", "plot-dotplot", "plot-subfield", "plot-cross-species", "plot-hipposeq", "plot-enrich", "plot-biomarkers", "plot-umi-curve"].forEach((id) => {
            const el = document.getElementById(id);
            if (el && el.offsetParent !== null && el.data) {
              Plotly.Plots.resize(el);
            }
          });
        }, 50);
      });
    });
  }

  function buildGeneLookup(genesData) {
    Object.entries(genesData.detected_genes).forEach(([mSym, arr]) => {
      STATE.geneIndex.set(mSym.toLowerCase(), mSym);
      const hSym = arr[0];
      if (hSym && !STATE.geneIndex.has(hSym.toLowerCase())) {
        STATE.geneIndex.set(hSym.toLowerCase(), mSym);
      }
    });
    genesData.undetected_genes.forEach((row) => {
      const [mSym, hSym, cat] = row;
      STATE.zeroIndex.set(mSym.toLowerCase(), { sym: mSym, human: hSym, cat: cat });
      if (hSym && !STATE.zeroIndex.has(hSym.toLowerCase())) {
        STATE.zeroIndex.set(hSym.toLowerCase(), { sym: mSym, human: hSym, cat: cat });
      }
    });
  }

  async function ensureFpLoaded() {
    if (STATE.fp || STATE.fpLoading) return;
    STATE.fpLoading = true;
    try {
      const res = await fetch(`data/featureplot_44genes.json?v=${DATA_VER}`);
      STATE.fp = await res.json();
    } finally {
      STATE.fpLoading = false;
    }
  }

  function renderAtlas() {
    if (!STATE.cells) return;
    const c = STATE.cells;
    const proj = document.getElementById("sel-proj").value;
    const colorMode = document.getElementById("sel-color").value;
    const fpWrap = document.getElementById("fp-gene-wrap");
    if (fpWrap) fpWrap.style.display = colorMode === "fp" ? "block" : "none";
    if (colorMode === "fp" && !STATE.fp) {
      document.getElementById("atlas-summary-box").textContent = "Loading single-nucleus expression bundle...";
      ensureFpLoaded().then(renderAtlas);
      return;
    }
    const singletOnly = document.getElementById("chk-singlet-only").checked;
    const unpertEl = document.getElementById("chk-unperturbed-only");
    const unpertOnly = unpertEl ? unpertEl.checked : false;

    const xs = proj === "umap" ? c.umap_x : c.tsne_x;
    const ys = proj === "umap" ? c.umap_y : c.tsne_y;
    const xTitle = proj === "umap" ? "UMAP 1" : "t-SNE 1";
    const yTitle = proj === "umap" ? "UMAP 2" : "t-SNE 2";

    const keepIdx = [];
    for (let i = 0; i < c.n_nuclei; i++) {
      if (singletOnly && c.dbl[i] === 1) continue;
      if (unpertOnly && c.lib[i] === 2) continue;
      keepIdx.push(i);
    }

    const traces = [];
    if (colorMode === "ct" || colorMode === "sub" || colorMode === "sr" || colorMode === "lib" || colorMode === "dbl") {
      let labels = [];
      let colArr = [];
      let paletteFn = null;
      let drawOrder = null;

      if (colorMode === "ct") {
        labels = c.cell_classes;
        colArr = c.ct;
        paletteFn = (i, nm) => PALETTE_CT[nm] || "#7F7F7F";
      } else if (colorMode === "sub") {
        labels = c.subfields;
        colArr = c.sub;
        paletteFn = (i) => PALETTE_SUB[i % PALETTE_SUB.length];
        drawOrder = [5, 4, 0, 1, 2, 3];
      } else if (colorMode === "sr") {
        labels = c.singler_categories;
        colArr = c.sr;
        paletteFn = (i) => PALETTE_SR[i % PALETTE_SR.length];
      } else if (colorMode === "lib") {
        labels = ["Sham", "CCI_Scr", "CCI_TGFbetaR1_KO"];
        colArr = c.lib;
        paletteFn = (i) => PALETTE_LIB[i % PALETTE_LIB.length];
      } else {
        labels = ["Singlet (scDblFinder)", "Flagged Multiplet (scDblFinder)"];
        colArr = c.dbl;
        paletteFn = (i) => (i === 0 ? "#CBD5E1" : "#BB3E03");
      }

      const indicesToDraw = drawOrder || labels.map((_, idx) => idx);
      indicesToDraw.forEach((grpIdx) => {
        const lbl = labels[grpIdx];
        const gx = [];
        const gy = [];
        for (let k = 0; k < keepIdx.length; k++) {
          const idx = keepIdx[k];
          if (colArr[idx] === grpIdx) {
            gx.push(xs[idx]);
            gy.push(ys[idx]);
          }
        }
        if (gx.length === 0) return;
        const isMuted = (colorMode === "sub" && grpIdx >= 4) || (colorMode === "dbl" && grpIdx === 0);
        traces.push({
          type: "scattergl",
          mode: "markers",
          name: `${lbl} (${fmtInt(gx.length)})`,
          x: gx,
          y: gy,
          marker: {
            size: isMuted ? 2.4 : 3.5,
            opacity: isMuted ? 0.35 : 0.85,
            color: paletteFn(grpIdx, lbl)
          },
          hovertemplate: `<b>${lbl}</b><br>${xTitle}: %{x:.2f}<br>${yTitle}: %{y:.2f}<extra></extra>`
        });
      });
    } else if (colorMode === "fp" && STATE.fp) {
      const fpGene = document.getElementById("sel-fp-gene").value;
      const entry = STATE.fp.genes[fpGene] || [[], []];
      const exprMap = new Map();
      for (let m = 0; m < entry[0].length; m++) {
        exprMap.set(entry[0][m], entry[1][m]);
      }
      const zeroX = [], zeroY = [], posPairs = [];
      for (let k = 0; k < keepIdx.length; k++) {
        const idx = keepIdx[k];
        const v = exprMap.get(idx) || 0;
        if (v > 0) posPairs.push([xs[idx], ys[idx], v]);
        else { zeroX.push(xs[idx]); zeroY.push(ys[idx]); }
      }
      posPairs.sort((a, b) => a[2] - b[2]);
      traces.push({
        type: "scattergl", mode: "markers", name: `0 UMI (${fmtInt(zeroX.length)})`,
        x: zeroX, y: zeroY, showlegend: false,
        marker: { size: 2.3, opacity: 0.34, color: "#cbd5e1" },
        hoverinfo: "skip"
      });
      traces.push({
        type: "scattergl", mode: "markers", name: `${fpGene} (${fmtInt(posPairs.length)}+)`,
        x: posPairs.map((p) => p[0]), y: posPairs.map((p) => p[1]),
        marker: {
          size: 3.6, opacity: 0.9,
          color: posPairs.map((p) => p[2]),
          colorscale: [[0, "#fed7aa"], [0.45, "#ea580c"], [1, "#7f1d1d"]],
          showscale: true,
          colorbar: { title: "log1p(CP10K)", thickness: 14, len: 0.75 }
        },
        hovertemplate: `<b>${fpGene}</b>: %{marker.color:.2f} log1p(CP10K)<br>${xTitle}: %{x:.2f}<br>${yTitle}: %{y:.2f}<extra></extra>`
      });
    } else {
      const gx = new Array(keepIdx.length);
      const gy = new Array(keepIdx.length);
      const gz = new Array(keepIdx.length);
      for (let k = 0; k < keepIdx.length; k++) {
        const idx = keepIdx[k];
        gx[k] = xs[idx];
        gy[k] = ys[idx];
        gz[k] = colorMode === "dec" ? c.dec[idx] : Math.round(Math.log10(Math.max(1, c.umi[idx])) * 100) / 100;
      }
      const cbarTitle = colorMode === "dec" ? "decontX (%)" : "log10(UMIs)";
      traces.push({
        type: "scattergl",
        mode: "markers",
        name: cbarTitle,
        x: gx,
        y: gy,
        marker: {
          size: 3.3,
          opacity: 0.82,
          color: gz,
          colorscale: "Viridis",
          showscale: true,
          colorbar: { title: cbarTitle, thickness: 14, len: 0.75 }
        },
        hovertemplate: `${cbarTitle}: %{marker.color}<br>${xTitle}: %{x:.2f}<br>${yTitle}: %{y:.2f}<extra></extra>`
      });
    }

    const layout = {
      margin: { l: 52, r: 18, t: 16, b: 46 },
      paper_bgcolor: "#ffffff",
      plot_bgcolor: "#ffffff",
      xaxis: { title: xTitle, zeroline: false, gridcolor: "#f1f5f9", mirror: true, linecolor: "#334155", linewidth: 1 },
      yaxis: { title: yTitle, zeroline: false, gridcolor: "#f1f5f9", mirror: true, linecolor: "#334155", linewidth: 1 },
      legend: { orientation: "v", x: 1.01, y: 1, font: { size: 11.5 }, bgcolor: "rgba(255,255,255,0)" }
    };

    Plotly.react("plot-atlas", traces, layout, PLOTLY_CFG);
    const filtersDesc = [];
    if (singletOnly) filtersDesc.push("scDblFinder singlets");
    if (unpertOnly) filtersDesc.push("non-Tgfbr1-targeted Sham + CCI_Scr");
    if (colorMode === "fp") filtersDesc.push(`FeaturePlot: ${document.getElementById("sel-fp-gene").value}`);
    const sumEl = document.getElementById("atlas-summary-box");
    sumEl.textContent = "";
    const strongEl = document.createElement("strong");
    strongEl.textContent = `Displaying ${fmtInt(keepIdx.length)} / 35,047 nuclei`;
    sumEl.appendChild(strongEl);
    sumEl.appendChild(document.createTextNode(
      ` in ${proj.toUpperCase()} space ` +
      (filtersDesc.length ? `(${filtersDesc.join("; ")}).` : "(complete post-QC release).")
    ));
  }

  function ensureLogFact(maxN) {
    if (STATE.logFact && STATE.logFact.length > maxN) return;
    const lf = new Float64Array(maxN + 2);
    for (let i = 2; i <= maxN + 1; i++) lf[i] = lf[i - 1] + Math.log(i);
    STATE.logFact = lf;
  }

  function logChoose(n, k) {
    if (k < 0 || k > n) return -Infinity;
    const lf = STATE.logFact;
    return lf[n] - lf[k] - lf[n - k];
  }

  function hypergeomUpperP(k, M, n, N) {
    if (k <= 0) return 1.0;
    const maxK = Math.min(M, n);
    const denom = logChoose(N, n);
    let p = 0.0;
    for (let j = k; j <= maxK; j++) {
      p += Math.exp(logChoose(M, j) + logChoose(N - M, n - j) - denom);
    }
    return Math.min(1.0, Math.max(1e-300, p));
  }

  function renderCrossSpeciesPlot() {
    const sel = document.getElementById("sel-cs-gene");
    if (!sel || !sel.value || !STATE.genes) return;
    const mSym = sel.value;
    const rec = STATE.genes.detected_genes[mSym];
    if (!rec) return;
    const [hSym, , mTau, , ctMean, , , hInfo] = rec;
    const labels = ["Exc", "Inh", "Astro", "Oligo", "OPC", "Micro", "Vasc/Mural"];
    const mMax = Math.max(1e-6, ...ctMean);
    const mNorm = ctMean.map((v) => Math.round((v / mMax) * 1000) / 10);
    const traces = [{
      type: "bar", orientation: "h", name: `Mouse (τ=${mTau !== null ? mTau.toFixed(2) : "NA"})`,
      y: labels, x: mNorm, marker: { color: "#0072B2" },
      hovertemplate: `Mouse ${mSym} in %{y}: %{x:.1f}% of peak<extra></extra>`
    }];
    if (hInfo && Array.isArray(hInfo[1])) {
      const [hTau, hVec] = hInfo;
      const hMax = Math.max(1e-6, ...hVec);
      const hNorm = hVec.map((v) => Math.round((v / hMax) * 1000) / 10);
      traces.push({
        type: "bar", orientation: "h", name: `Human ${hSym} (τ=${hTau !== null ? hTau.toFixed(2) : "NA"})`,
        y: labels, x: hNorm, customdata: hVec, marker: { color: "#D55E00" },
        hovertemplate: `Human ${hSym} in %{y}: %{x:.1f}% of peak (%{customdata} nCPM)<extra></extra>`
      });
    }
    Plotly.react("plot-cross-species", traces, {
      barmode: "group",
      margin: { l: 68, r: 10, t: 28, b: 38 },
      paper_bgcolor: "#ffffff", plot_bgcolor: "#ffffff",
      xaxis: { title: "Normalized Peak (%)", range: [0, 108], gridcolor: "#f1f5f9" },
      yaxis: { autorange: "reversed" },
      legend: { orientation: "h", y: 1.16, x: 0, font: { size: 9.8 } }
    }, PLOTLY_CFG);
  }

  function renderEnrichmentPlot(allMatched) {
    if (!STATE.trans || !STATE.trans.enrichment_marker_sets) return;
    const N = Number(STATE.trans.enrichment_universe_n || 27371);
    ensureLogFact(N + 5);
    const qSet = new Set(allMatched);
    const n = qSet.size;
    const rawRes = Object.entries(STATE.trans.enrichment_marker_sets).map(([setName, members]) => {
      const overlap = members.filter((g) => qSet.has(g));
      const M = members.length;
      const k = overlap.length;
      const p = n > 0 ? hypergeomUpperP(k, M, n, N) : 1.0;
      const fold = n > 0 && M > 0 ? (k / n) / (M / N) : 0.0;
      return { set: setName, overlap_k: k, set_M: M, query_n: n, fold: fold, p_val: p, genes: overlap.join(";") };
    });
    rawRes.sort((a, b) => a.p_val - b.p_val);
    const mTests = rawRes.length;
    let runningMin = 1.0;
    for (let i = mTests - 1; i >= 0; i--) {
      const bh = Math.min(1.0, (rawRes[i].p_val * mTests) / (i + 1));
      runningMin = Math.min(runningMin, bh);
      rawRes[i].fdr_q = runningMin;
      rawRes[i].neg_log10_q = Math.min(50, -Math.log10(Math.max(1e-50, runningMin)));
    }
    STATE.lastEnrichRows = rawRes;
    const SHORT_SET_LBL = {
      "Lineage: Excitatory": "Excitatory",
      "Lineage: Inhibitory": "Inhibitory",
      "Lineage: Astrocytes": "Astrocytes",
      "Lineage: Oligodendrocytes": "Oligodendro.",
      "Lineage: OPCs": "OPCs",
      "Lineage: Microglia": "Microglia",
      "Lineage: Vascular/Mural": "Vasc./Mural",
      "Subfield: DG": "Sub: DG",
      "Subfield: CA3": "Sub: CA3",
      "Subfield: CA2": "Sub: CA2",
      "Subfield: CA1": "Sub: CA1"
    };
    const top8 = rawRes.slice(0, 8).reverse();
    Plotly.react("plot-enrich", [{
      type: "bar", orientation: "h",
      y: top8.map((r) => SHORT_SET_LBL[r.set] || r.set),
      x: top8.map((r) => Math.round(r.neg_log10_q * 100) / 100),
      marker: { color: top8.map((r) => (r.fdr_q < 0.05 ? "#009E73" : "#94a3b8")) },
      hovertemplate: "<b>%{y}</b><br>-log10(FDR q): %{x:.2f}<extra></extra>"
    }], {
      margin: { l: 82, r: 12, t: 14, b: 38 },
      paper_bgcolor: "#ffffff", plot_bgcolor: "#ffffff",
      xaxis: { title: "-log10(BH-FDR q)", gridcolor: "#f1f5f9" },
      shapes: [{ type: "line", x0: 1.301, x1: 1.301, y0: -0.5, y1: top8.length - 0.5, line: { color: "#BB3E03", width: 1.3, dash: "dot" } }]
    }, PLOTLY_CFG);
  }

  function clearGenePlotsAndDisableExport() {
    STATE.lastQueriedRows = [];
    STATE.lastEnrichRows = [];
    const btnG = document.getElementById("btn-dl-gene");
    const btnE = document.getElementById("btn-dl-enrich");
    if (btnG) btnG.disabled = true;
    if (btnE) btnE.disabled = true;
    const csSel = document.getElementById("sel-cs-gene");
    if (csSel) csSel.innerHTML = "";
    ["plot-dotplot", "plot-subfield", "plot-cross-species", "plot-enrich"].forEach((pid) => {
      const el = document.getElementById(pid);
      if (el) {
        Plotly.react(el, [], {
          paper_bgcolor: "#ffffff",
          plot_bgcolor: "#ffffff",
          xaxis: { visible: false },
          yaxis: { visible: false },
          annotations: [{
            text: "No matched detected genes to display",
            xref: "paper", yref: "paper", x: 0.5, y: 0.5,
            showarrow: false, font: { size: 12, color: "#64748b" }
          }]
        }, PLOTLY_CFG);
      }
    });
  }

  function renderGeneMatchStatusSafe(allMatchedCount, plottedCount, zeroFound, notFound) {
    const box = document.getElementById("gene-match-status");
    box.textContent = "";
    const st = document.createElement("strong");
    st.textContent = String(allMatchedCount);
    box.appendChild(st);
    box.appendChild(document.createTextNode(` detected (${plottedCount} plotted)`));

    if (zeroFound.length) {
      box.appendChild(document.createTextNode(" · 0-UMI in mm10-2020-A: "));
      const c1 = document.createElement("code");
      c1.textContent = zeroFound.join(", ");
      box.appendChild(c1);
    }
    if (notFound.length) {
      box.appendChild(document.createTextNode(" · Unmatched: "));
      const c2 = document.createElement("code");
      c2.textContent = notFound.join(", ");
      box.appendChild(c2);
    }
  }

  function renderGeneModule() {
    if (!STATE.genes) return;
    const rawTokens = document.getElementById("inp-genes").value
      .split(/[\s,;]+/)
      .map((s) => s.trim())
      .filter(Boolean)
      .slice(0, 50);

    const allMatched = [];
    const zeroFound = [];
    const notFound = [];
    const seen = new Set();

    rawTokens.forEach((tok) => {
      const key = tok.toLowerCase();
      if (STATE.geneIndex.has(key)) {
        const mSym = STATE.geneIndex.get(key);
        if (!seen.has(mSym)) {
          seen.add(mSym);
          allMatched.push(mSym);
        }
      } else if (STATE.zeroIndex.has(key)) {
        zeroFound.push(STATE.zeroIndex.get(key).sym);
      } else {
        notFound.push(tok);
      }
    });

    const matched = allMatched.slice(0, 14);
    STATE.lastMatched = matched;
    renderGeneMatchStatusSafe(allMatched.length, matched.length, zeroFound, notFound);

    if (matched.length === 0) {
      clearGenePlotsAndDisableExport();
      return;
    }

    const btnG = document.getElementById("btn-dl-gene");
    const btnE = document.getElementById("btn-dl-enrich");
    if (btnG) btnG.disabled = false;
    if (btnE) btnE.disabled = false;

    const csSel = document.getElementById("sel-cs-gene");
    if (csSel) {
      const prev = csSel.value;
      csSel.textContent = "";
      matched.forEach((g) => {
        const opt = document.createElement("option");
        opt.value = g;
        opt.textContent = g;
        csSel.appendChild(opt);
      });
      csSel.value = matched.includes(prev) ? prev : (matched.includes("Gfap") ? "Gfap" : matched[0]);
    }
    renderCrossSpeciesPlot();
    renderEnrichmentPlot(allMatched);

    const cts = STATE.genes.cell_classes;
    const dx = [];
    const dy = [];
    const dSize = [];
    const dColor = [];
    const dHover = [];
    const csvRows = [];

    matched.forEach((mSym) => {
      const rec = STATE.genes.detected_genes[mSym];
      const [hSym, ortCat, tau, ctPct, ctMean, sbPct] = rec;
      cts.forEach((ctName, idx) => {
        const pct = ctPct[idx];
        const mn = ctMean[idx];
        dx.push(mSym);
        dy.push(ctName);
        dSize.push(Math.max(4.5, Math.sqrt(pct) * 2.9));
        dColor.push(Math.round(Math.log1p(mn) * 1000) / 1000);
        dHover.push(
          `<b>${mSym}</b> (Human: ${hSym || "—"}, τ=${tau !== null ? tau.toFixed(3) : "NA"})<br>` +
          `Class: ${ctName}<br>Detected: ${pct.toFixed(2)}%<br>Mean counts: ${mn.toFixed(3)}`
        );
      });
      csvRows.push({
        mouse_gene: mSym,
        human_ortholog: hSym || "",
        ortholog_category: ortCat,
        cell_class_tau: tau !== null ? tau : "",
        ...Object.fromEntries(cts.map((c, i) => [`${c}_pct`, ctPct[i]])),
        ...Object.fromEntries(STATE.genes.subfields.map((s, i) => [`${s}_pct`, sbPct[i]]))
      });
    });
    STATE.lastQueriedRows = csvRows;

    Plotly.react("plot-dotplot", [{
      type: "scatter",
      mode: "markers",
      x: dx,
      y: dy,
      text: dHover,
      hovertemplate: "%{text}<extra></extra>",
      marker: {
        size: dSize,
        color: dColor,
        colorscale: [[0, "#f1f5f9"], [0.35, "#fdba74"], [1, "#BB3E03"]],
        showscale: true,
        line: { width: 0.6, color: "#334155" },
        colorbar: { title: "log1p(UMI)", thickness: 12, len: 0.84 }
      }
    }], {
      margin: { l: 118, r: 16, t: 12, b: 68 },
      paper_bgcolor: "#ffffff",
      plot_bgcolor: "#ffffff",
      xaxis: { tickangle: -35, gridcolor: "#f1f5f9", mirror: true, linecolor: "#334155", linewidth: 1 },
      yaxis: { autorange: "reversed", gridcolor: "#f1f5f9", mirror: true, linecolor: "#334155", linewidth: 1 }
    }, PLOTLY_CFG);

    const sbs = STATE.genes.subfields;
    const zMat = sbs.map((_, sIdx) =>
      matched.map((mSym) => STATE.genes.detected_genes[mSym][5][sIdx])
    );

    Plotly.react("plot-subfield", [{
      type: "heatmap",
      x: matched,
      y: sbs,
      z: zMat,
      colorscale: "YlGnBu",
      reversescale: true,
      colorbar: { title: "% Det", thickness: 9, len: 0.85 },
      hovertemplate: "<b>%{x}</b> in <b>%{y}</b><br>Detected: %{z:.2f}%<extra></extra>"
    }], {
      margin: { l: 44, r: 10, t: 12, b: 60 },
      paper_bgcolor: "#ffffff",
      xaxis: { tickangle: -38, tickfont: { size: 10 } },
      yaxis: { autorange: "reversed" }
    }, PLOTLY_CFG);
  }

  function renderHipposeqHeatmap() {
    if (!STATE.trans) return;
    const order = ["DG", "CA3", "CA2", "CA1"];
    const prim = STATE.trans.hipposeq_concordance.filter(
      (d) => !d.Validation_Mode || d.Validation_Mode === "Primary_Subfield_Informative_1148"
    );
    const z = order.map((rSub) =>
      order.map((cSub) => {
        const hit = prim.find(
          (d) => d.TBI_HippoAtlas_Subfield === rSub && d.Hipposeq_GSE74985_Subfield === cSub
        );
        return hit ? Number(hit.Spearman_rho) : 0;
      })
    );
    const textMat = z.map((row) => row.map((v) => v.toFixed(2)));

    Plotly.react("plot-hipposeq", [{
      type: "heatmap",
      x: order.map((s) => `Hipposeq ${s}`),
      y: order.map((s) => `Atlas ${s}`),
      z: z,
      text: textMat,
      texttemplate: "%{text}",
      zmin: -0.6,
      zmax: 0.8,
      colorscale: "RdBu",
      reversescale: true,
      colorbar: { title: "ρ", thickness: 10, len: 0.85 },
      hovertemplate: "%{y} vs %{x}<br>Spearman ρ = %{z:.3f}<extra></extra>"
    }], {
      margin: { l: 72, r: 12, t: 12, b: 56 },
      paper_bgcolor: "#ffffff",
      yaxis: { autorange: "reversed" }
    }, { responsive: true, displaylogo: false });
  }

  function renderTranslationalModule() {
    if (!STATE.trans) return;
    const bio = STATE.trans.biomarkers_12;
    const cts = ["Excitatory", "Inhibitory", "Astrocytes", "Oligodendrocytes", "OPCs", "Microglia", "Vascular/Mural"];

    const POS_MAP = {
      "MAPT": "top right",
      "CHI3L1": "top right",
      "S100B": "bottom left",
      "ENO2": "bottom right",
      "UCHL1": "top left",
      "NEFL": "top right",
      "NEFH": "top center",
      "FABP7": "bottom left",
      "ALDOC": "top left",
      "PDGFRB": "bottom right",
      "GFAP": "bottom right",
      "TREM2": "top left"
    };

    const bx = [];
    const by = [];
    const bCol = [];
    const bSym = [];
    const bPos = [];
    const bHover = [];
    const tbodyBio = document.querySelector("#tbl-biomarkers tbody");
    tbodyBio.innerHTML = "";

    bio.forEach((r) => {
      const maxPct = Math.max(...cts.map((c) => Number(r[`${c}_pct`] || 0)));
      const tau = Number(r.Cell_Class_Specificity_tau);
      const hTau = r.Human_Brain_tau !== null && r.Human_Brain_tau !== "" ? Number(r.Human_Brain_tau).toFixed(3) : "—";
      const isTierA = String(r.Evidence_Tier).includes("Tier_A");
      bx.push(tau);
      by.push(maxPct);
      bCol.push(PALETTE_CT[r.Dominant_Cell_Class] || "#334155");
      bSym.push(isTierA ? "circle" : "diamond");
      bPos.push(POS_MAP[r.Human_Ortholog] || "top center");
      bHover.push(
        `<b>${r.Mouse_Gene} / ${r.Human_Ortholog}</b><br>` +
        `Mouse dominant: ${r.Dominant_Cell_Class} (τ = ${tau.toFixed(3)})<br>` +
        `Human brain: ${r.Human_Dominant_Class || "—"} (τ = ${hTau})<br>` +
        `Peak mouse detection: ${maxPct.toFixed(1)}%`
      );

      const pmids = String(r.Verified_PMIDs || "")
        .split(/[;,\s]+/)
        .filter(Boolean)
        .map((p) => {
          const clean = p.replace(/[^0-9]/g, "");
          return clean ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${clean}/" target="_blank" rel="noopener">${clean}</a>` : p;
        })
        .join(", ");

      const rawSub = String(r.Dominant_Excitatory_Subfield || "");
      const peakExcSub = (r.Dominant_Cell_Class === "Excitatory" && !rawSub.startsWith("Not applicable"))
        ? rawSub
        : "N/A (non-Exc.)";
      const tr = document.createElement("tr");
      tr.innerHTML =
        `<td><strong><em>${r.Mouse_Gene}</em></strong> / ${r.Human_Ortholog}</td>` +
        `<td><span class="tag ${isTierA ? "tag-tierA" : "tag-tierB"}">${isTierA ? "Tier A" : "Tier B"}</span></td>` +
        `<td>${r.Dominant_Cell_Class} (<strong>${tau.toFixed(3)}</strong>; Human τ=${hTau})</td>` +
        `<td>${peakExcSub}</td>` +
        `<td>${Number(r.Astrocytes_pct).toFixed(1)} / ${Number(r.OPCs_pct).toFixed(1)} / ${Number(r.Oligodendrocytes_pct).toFixed(1)} / ${Number(r.Excitatory_pct).toFixed(1)}%</td>` +
        `<td>${pmids}</td>`;
      tbodyBio.appendChild(tr);
    });

    Plotly.react("plot-biomarkers", [{
      type: "scatter",
      mode: "markers+text",
      x: bx,
      y: by,
      text: bio.map((r) => r.Human_Ortholog),
      textposition: bPos,
      textfont: { size: 10.2, color: "#0f172a" },
      customdata: bHover,
      hovertemplate: "%{customdata}<extra></extra>",
      marker: {
        size: 11,
        color: bCol,
        symbol: bSym,
        line: { width: 1, color: "#0f172a" }
      }
    }], {
      margin: { l: 52, r: 24, t: 16, b: 44 },
      paper_bgcolor: "#ffffff",
      plot_bgcolor: "#ffffff",
      xaxis: { title: "Mouse Cell-Class Specificity (Yanai τ)", range: [0.56, 1.04], gridcolor: "#f1f5f9", mirror: true, linecolor: "#334155", linewidth: 1 },
      yaxis: { title: "Peak Lineage Detection (%)", range: [-2, 98], gridcolor: "#f1f5f9", mirror: true, linecolor: "#334155", linewidth: 1 },
      showlegend: false
    }, { responsive: true, displaylogo: false });

    filterOpenTargetsTable();
  }

  function filterOpenTargetsTable() {
    if (!STATE.trans) return;
    const ctSel = document.getElementById("flt-ot-ct").value;
    const stSel = document.getElementById("flt-ot-stage").value;
    const q = document.getElementById("flt-ot-q").value.trim().toLowerCase();

    const tbody = document.querySelector("#tbl-ot tbody");
    tbody.innerHTML = "";

    STATE.trans.druggable_targets_220.forEach((r) => {
      if (ctSel !== "ALL" && r.dominant_cell_class !== ctSel) return;
      const phase = Number(r.max_clinical_phase || 0);
      const statusStr = String(r.clinical_status || "");
      const isCns = r.cns_neuro_indication_flag === true || r.cns_neuro_indication_flag === "True";

      if (stSel === "CNS" && !isCns) return;
      if (stSel === "Approved" && phase !== 4) return;
      if (stSel === "Clinical" && !(phase === 2 || phase === 3)) return;
      if (stSel === "Tractable" && !statusStr.includes("Preclinical_Tractable")) return;
      if (stSel === "Untapped" && !statusStr.includes("Untapped")) return;

      if (q) {
        const hay = `${r.mouse_gene} ${r.human_symbol} ${r.representative_drugs} ${r.cns_indication_examples || ""} ${r.dominant_cell_class}`.toLowerCase();
        if (!hay.includes(q)) return;
      }

      let badgeCls = "tag-sm";
      if (phase === 4) badgeCls = "tag-p4";
      else if (phase >= 2) badgeCls = "tag-p23";

      const sm = r.sm_tractable === true || r.sm_tractable === "True" ? "SM✓" : "SM–";
      const ab = r.ab_tractable === true || r.ab_tractable === "True" ? "AB✓" : "AB–";
      const ensUrl = r.human_ensembl_id ? `https://platform.opentargets.org/target/${r.human_ensembl_id}` : "#";
      const cnsPill = isCns ? ` <span class="tag tag-tierA">CNS Ph${r.max_cns_clinical_phase}</span>` : "";
      const tauDisp = Number(r.cell_class_tau_exact ?? r.cell_class_tau_pub3dec).toFixed(3);

      const tr = document.createElement("tr");
      tr.innerHTML =
        `<td style="white-space:nowrap;"><strong><em>${r.mouse_gene}</em></strong> &rarr; <a href="${ensUrl}" target="_blank" rel="noopener">${r.human_symbol}</a></td>` +
        `<td>${r.dominant_cell_class} (${tauDisp})</td>` +
        `<td><span class="tag ${badgeCls}">${statusStr}</span>${cnsPill}</td>` +
        `<td style="white-space:nowrap;"><code>${sm}/${ab}</code></td>` +
        `<td>${r.cns_indication_examples || r.representative_drugs || "—"}</td>`;
      tbody.appendChild(tr);
    });
  }

  function renderQcModule() {
    if (!STATE.qc) return;
    const lib = document.getElementById("sel-qc-lib").value;
    const thr = Number(document.getElementById("sel-qc-thr").value);
    const rows = STATE.qc.umi_curve_224.filter((d) => d.Library === lib);

    const groups = ["All_Nuclei", "Excitatory", "Inhibitory", "Astrocytes", "Oligodendrocytes", "OPCs", "Microglia", "Vascular/Mural"];
    const traces = groups.map((grp) => {
      const sub = rows.filter((r) => r.CellClass === grp).sort((a, b) => a.Threshold_UMI - b.Threshold_UMI);
      const isAll = grp === "All_Nuclei";
      return {
        type: "scatter",
        mode: "lines+markers",
        name: isAll ? "All Nuclei" : grp,
        x: sub.map((r) => Number(r.Threshold_UMI)),
        y: sub.map((r) => Number(r.Retained_Pct_of_Class)),
        line: {
          color: PALETTE_CT[grp] || "#334155",
          width: isAll ? 3.0 : 2.1,
          dash: isAll ? "dash" : "solid"
        },
        marker: { size: isAll ? 6.5 : 5.5 },
        hovertemplate: `<b>${grp}</b> (${lib})<br>Threshold: %{x} UMIs<br>Retained: %{y:.2f}%<extra></extra>`
      };
    });

    Plotly.react("plot-umi-curve", traces, {
      margin: { l: 52, r: 16, t: 28, b: 44 },
      paper_bgcolor: "#ffffff",
      plot_bgcolor: "#ffffff",
      xaxis: { title: "Minimum UMI Cutoff per Nucleus", gridcolor: "#f1f5f9", mirror: true, linecolor: "#334155", linewidth: 1 },
      yaxis: { title: "Retained Nuclei (% of ≥500 Baseline)", range: [0, 105], gridcolor: "#f1f5f9", mirror: true, linecolor: "#334155", linewidth: 1 },
      shapes: [{
        type: "line",
        x0: thr,
        x1: thr,
        y0: 0,
        y1: 103,
        line: { color: "#BB3E03", width: 1.6, dash: "dot" }
      }],
      legend: { orientation: "h", y: 1.15, x: 0, font: { size: 10.8 } }
    }, { responsive: true, displaylogo: false });

    const allRow = rows.find((r) => r.CellClass === "All_Nuclei" && Number(r.Threshold_UMI) === thr);
    const oliRow = rows.find((r) => r.CellClass === "Oligodendrocytes" && Number(r.Threshold_UMI) === thr);
    const micRow = rows.find((r) => r.CellClass === "Microglia" && Number(r.Threshold_UMI) === thr);
    const excRow = rows.find((r) => r.CellClass === "Excitatory" && Number(r.Threshold_UMI) === thr);
    if (allRow && oliRow && micRow) {
      const decExcl = allRow.Median_decontX_Excluded_Pct !== null && !Number.isNaN(Number(allRow.Median_decontX_Excluded_Pct))
        ? `${Number(allRow.Median_decontX_Excluded_Pct).toFixed(2)}%`
        : "N/A (baseline)";
      const excDecExcl = excRow && excRow.Median_decontX_Excluded_Pct !== null && !Number.isNaN(Number(excRow.Median_decontX_Excluded_Pct))
        ? ` (Exc excluded: ${Number(excRow.Median_decontX_Excluded_Pct).toFixed(2)}% vs. retained ${Number(excRow.Median_decontX_Retained_Pct).toFixed(2)}%)`
        : "";
      document.getElementById("qc-readout-box").innerHTML =
        `<strong>${lib} @ ${allRow.Rule} UMIs:</strong> Overall retained <strong>${fmtInt(allRow.Retained_Nuclei)} / ${fmtInt(allRow.Baseline_Nuclei)} (${Number(allRow.Retained_Pct_of_Class).toFixed(2)}%)</strong> · ` +
        `Oligodendrocytes <strong>${Number(oliRow.Retained_Pct_of_Class).toFixed(2)}%</strong> · ` +
        `Microglia <strong>${Number(micRow.Retained_Pct_of_Class).toFixed(2)}%</strong> · ` +
        `Pooled median decontX retained <strong>${Number(allRow.Median_decontX_Retained_Pct).toFixed(2)}%</strong> vs. excluded <strong>${decExcl}</strong>${excDecExcl}.`;
    }
  }

  function renderKmerTable() {
    if (!STATE.qc) return;
    const tbody = document.querySelector("#tbl-kmer tbody");
    tbody.innerHTML = "";
    STATE.qc.kmer_scan_20.forEach((r) => {
      const hits = Number(r.Total_Hits_in_516564586_R2_Reads || 0);
      const isCtrl = String(r.Probe_ID).startsWith("MT_CTRL");
      const tr = document.createElement("tr");
      tr.innerHTML =
        `<td><code>${r.Probe_ID}</code></td>` +
        `<td>${r.Cassette_or_ChrM_Pos_nt}</td>` +
        `<td>${r.Dist_Upstream_of_AATAAA_nt !== null && r.Dist_Upstream_of_AATAAA_nt !== "" ? r.Dist_Upstream_of_AATAAA_nt + " nt" : "mtRNA +Ctrl"}</td>` +
        `<td><code>${r.Probe_23mer_Sequence}</code></td>` +
        `<td>${r.Region_Description}</td>` +
        `<td><span class="tag ${isCtrl ? "tag-tierA" : "tag-sm"}">${fmtInt(hits)}</span></td>`;
      tbody.appendChild(tr);
    });
  }

  function downloadRowsAsCsv(rows, fname) {
    if (!rows || !rows.length) return;
    const cols = Object.keys(rows[0]);
    const lines = [
      cols.join(","),
      ...rows.map((r) => cols.map((c) => `"${String(r[c] ?? "").replace(/"/g, '""')}"`).join(","))
    ];
    const blob = new Blob([lines.join("\n")], { type: "text/csv;charset=utf-8;" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = fname;
    a.click();
    URL.revokeObjectURL(url);
  }

  function exportQueriedCsv() {
    downloadRowsAsCsv(STATE.lastQueriedRows, "TBI_HippoAtlas_gene_query.csv");
  }

  function exportEnrichCsv() {
    downloadRowsAsCsv(STATE.lastEnrichRows, "TBI_HippoAtlas_signature_enrichment.csv");
  }

  function applyUrlParams() {
    const p = new URLSearchParams(window.location.search);
    if (p.get("proj")) document.getElementById("sel-proj").value = p.get("proj");
    if (p.get("color")) document.getElementById("sel-color").value = p.get("color");
    if (p.get("fp") && document.getElementById("sel-fp-gene")) document.getElementById("sel-fp-gene").value = p.get("fp");
    if (p.get("singlet") !== null) document.getElementById("chk-singlet-only").checked = p.get("singlet") === "1";
    if (p.get("nontarg") !== null && document.getElementById("chk-unperturbed-only")) {
      document.getElementById("chk-unperturbed-only").checked = p.get("nontarg") === "1";
    }
    if (p.has("genes")) document.getElementById("inp-genes").value = p.get("genes");
    if (p.get("ot_ct") && document.getElementById("flt-ot-ct")) document.getElementById("flt-ot-ct").value = p.get("ot_ct");
    if (p.get("ot_st") && document.getElementById("flt-ot-stage")) document.getElementById("flt-ot-stage").value = p.get("ot_st");
    if (p.has("ot_q") && document.getElementById("flt-ot-q")) document.getElementById("flt-ot-q").value = p.get("ot_q");
    if (p.get("qc_lib") && document.getElementById("sel-qc-lib")) document.getElementById("sel-qc-lib").value = p.get("qc_lib");
    if (p.get("qc_thr") && document.getElementById("sel-qc-thr")) document.getElementById("sel-qc-thr").value = p.get("qc_thr");
    if (p.get("tab")) {
      const btn = document.querySelector(`.tab-btn[data-tab="${p.get("tab")}"]`);
      if (btn) btn.click();
    }
  }

  function copyShareUrl() {
    const activeTab = document.querySelector(".tab-btn.active")?.dataset.tab || "tab-atlas";
    const p = new URLSearchParams({
      tab: activeTab,
      proj: document.getElementById("sel-proj").value,
      color: document.getElementById("sel-color").value,
      fp: document.getElementById("sel-fp-gene")?.value || "Mapt",
      singlet: document.getElementById("chk-singlet-only").checked ? "1" : "0",
      nontarg: document.getElementById("chk-unperturbed-only")?.checked ? "1" : "0",
      genes: document.getElementById("inp-genes").value,
      ot_ct: document.getElementById("flt-ot-ct")?.value || "ALL",
      ot_st: document.getElementById("flt-ot-stage")?.value || "ALL",
      ot_q: document.getElementById("flt-ot-q")?.value || "",
      qc_lib: document.getElementById("sel-qc-lib")?.value || "CCI_TGFbetaR1_KO",
      qc_thr: document.getElementById("sel-qc-thr")?.value || "1000"
    });
    const share = `${window.location.origin}${window.location.pathname}?${p.toString()}`;
    if (navigator.clipboard) navigator.clipboard.writeText(share);
    const btn = document.getElementById("btn-share-url");
    if (btn) {
      const orig = btn.textContent;
      btn.textContent = "Copied URL!";
      setTimeout(() => { btn.textContent = orig; }, 1600);
    }
  }

  function copyBibtex() {
    const bib = `@misc{Sheng2026TBIHippoAtlas,\n  author = {Sheng, Jiangtao and Zhu, Lihong and Liu, Xueer and Lin, Runmin and Li, Kangsheng and Chen, Weiqiang},\n  title = {TBI-HippoAtlas: a single-nucleus transcriptomic and translational biomarker database of the chronic post-traumatic mouse hippocampus (v2.1)},\n  year = {2026},\n  howpublished = {Interactive WebGL database and NCBI GEO / Zenodo archive},\n  url = {https://sjt503.github.io/TBI-HippoAtlas/},\n  note = {NCBI GEO: GSE333879 (PRJNA1473151); Zenodo concept archive: https://zenodo.org/records/20508985}\n}`;
    if (navigator.clipboard) navigator.clipboard.writeText(bib);
    const toast = document.getElementById("bibtex-toast");
    if (toast) {
      toast.textContent = "BibTeX copied to clipboard.";
      setTimeout(() => { toast.textContent = ""; }, 2000);
    }
  }

  async function init() {
    setupTabs();
    try {
      const [cellsRes, genesRes, transRes, qcRes] = await Promise.all([
        fetch(`data/cells_35047.json?v=${DATA_VER}`),
        fetch(`data/genes_32285.json?v=${DATA_VER}`),
        fetch(`data/translational_bundle.json?v=${DATA_VER}`),
        fetch(`data/qc_bundle.json?v=${DATA_VER}`)
      ]);
      STATE.cells = await cellsRes.json();
      STATE.genes = await genesRes.json();
      STATE.trans = await transRes.json();
      STATE.qc = await qcRes.json();

      buildGeneLookup(STATE.genes);
      applyUrlParams();
      renderAtlas();
      renderGeneModule();
      renderHipposeqHeatmap();
      renderTranslationalModule();
      renderQcModule();
      renderKmerTable();

      document.getElementById("sel-proj").addEventListener("change", renderAtlas);
      document.getElementById("sel-color").addEventListener("change", renderAtlas);
      const fpSel = document.getElementById("sel-fp-gene");
      if (fpSel) fpSel.addEventListener("change", renderAtlas);
      document.getElementById("chk-singlet-only").addEventListener("change", renderAtlas);
      const unpChk = document.getElementById("chk-unperturbed-only");
      if (unpChk) unpChk.addEventListener("change", renderAtlas);

      document.getElementById("btn-run-gene").addEventListener("click", renderGeneModule);
      document.getElementById("btn-dl-gene").addEventListener("click", exportQueriedCsv);
      const btnDlEnr = document.getElementById("btn-dl-enrich");
      if (btnDlEnr) btnDlEnr.addEventListener("click", exportEnrichCsv);
      const csSel = document.getElementById("sel-cs-gene");
      if (csSel) csSel.addEventListener("change", renderCrossSpeciesPlot);

      const bHip = document.getElementById("btn-subview-hippo");
      const bEnr = document.getElementById("btn-subview-enrich");
      if (bHip && bEnr) {
        bHip.addEventListener("click", () => {
          bHip.classList.add("active"); bEnr.classList.remove("active");
          document.getElementById("lbl-third-card").textContent = "Hipposeq (n = 1,148)";
          document.getElementById("plot-hipposeq").style.display = "block";
          document.getElementById("plot-enrich").style.display = "none";
          Plotly.Plots.resize(document.getElementById("plot-hipposeq"));
        });
        bEnr.addEventListener("click", () => {
          bEnr.classList.add("active"); bHip.classList.remove("active");
          document.getElementById("lbl-third-card").textContent = "Set Enrichment";
          document.getElementById("plot-hipposeq").style.display = "none";
          document.getElementById("plot-enrich").style.display = "block";
          Plotly.Plots.resize(document.getElementById("plot-enrich"));
        });
      }

      const bShare = document.getElementById("btn-share-url");
      if (bShare) bShare.addEventListener("click", copyShareUrl);
      const bBib = document.getElementById("btn-copy-bibtex");
      if (bBib) bBib.addEventListener("click", copyBibtex);
      document.querySelectorAll(".chip-btn[data-preset]").forEach((btn) => {
        btn.addEventListener("click", () => {
          document.getElementById("inp-genes").value = btn.dataset.preset;
          renderGeneModule();
        });
      });

      document.getElementById("flt-ot-ct").addEventListener("change", filterOpenTargetsTable);
      document.getElementById("flt-ot-stage").addEventListener("change", filterOpenTargetsTable);
      document.getElementById("flt-ot-q").addEventListener("input", filterOpenTargetsTable);
      document.getElementById("sel-qc-lib").addEventListener("change", renderQcModule);
      document.getElementById("sel-qc-thr").addEventListener("change", renderQcModule);
    } catch (err) {
      const box = document.getElementById("atlas-summary-box");
      if (box) box.textContent = `Failed to load JSON data bundles (${err.message}). Serve via HTTP (e.g. python -m http.server).`;
    }
  }

  document.addEventListener("DOMContentLoaded", init);
})();
