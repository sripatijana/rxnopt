/* Static GitHub Pages UI Controller for RxnOpt Studio */

const STORAGE_KEY = "rxnopt_studio_campaigns_v1";

const uiState = {
  draftSpec: null,
  campaigns: {},
  activeSlug: null,
  selectedWellIndex: 0,
};

function slugify(s) {
  return String(s || "campaign")
    .trim()
    .toLowerCase()
    .replace(/[^a-z0-9_-]+/g, "_")
    .replace(/^_+|_+$/g, "") || "campaign";
}

function loadSavedCampaigns() {
  try {
    const raw = localStorage.getItem(STORAGE_KEY);
    uiState.campaigns = raw ? JSON.parse(raw) : {};
  } catch (_) {
    uiState.campaigns = {};
  }
}

function persistCampaigns() {
  try {
    localStorage.setItem(STORAGE_KEY, JSON.stringify(uiState.campaigns));
  } catch (e) {
    console.warn("Failed to save campaigns to localStorage:", e);
  }
}

function showLoading(msg) {
  document.getElementById("loading-text").textContent = msg || "Working...";
  document.getElementById("loading-overlay").classList.remove("hidden");
}

function hideLoading() {
  document.getElementById("loading-overlay").classList.add("hidden");
}

function showAlert(msg) {
  const el = document.getElementById("alert-banner");
  if (!msg) {
    el.classList.add("hidden");
    return;
  }
  el.textContent = msg;
  el.classList.remove("hidden");
}

function switchTab(tabName) {
  showAlert("");
  document.querySelectorAll(".step-tab").forEach((b) => {
    b.classList.toggle("active", b.dataset.tab === tabName);
  });
  ["setup", "plate", "analytics"].forEach((t) => {
    document.getElementById(`tab-${t}`).classList.toggle("hidden", t !== tabName);
  });
}

// --- Step 1 Builder ---
function loadTemplateIntoDraft(key) {
  const tpl = RxnOptEngine.STARTER_TEMPLATES[key];
  if (!tpl) return;
  uiState.draftSpec = JSON.parse(JSON.stringify(tpl));
  renderSetupBuilder();
}

function renderSetupBuilder() {
  const spec = uiState.draftSpec;
  if (!spec) return;

  document.getElementById("camp-name").value = spec.name || "my_reaction_campaign";
  document.getElementById("plate-format").value = String(spec.plate_format || 24);
  document.getElementById("batch-size").value = spec.batch_size || 12;

  const pWrap = document.getElementById("parameters-container");
  pWrap.innerHTML = "";

  spec.parameters.forEach((param, pIdx) => {
    const card = document.createElement("div");
    card.className = `param-card ${param.kind === "numerical" ? "numerical" : ""}`;

    if (param.kind === "chemical") {
      const presetOptions = Object.keys(RxnOptEngine.REAGENT_PRESETS)
        .map((k) => `<option value="${k}">+ Load preset: ${k.replace(/_/g, " ")}</option>`)
        .join("");

      card.innerHTML = `
        <div class="param-top-bar">
          <div class="param-top-fields">
            <div style="flex:1">
              <label>Chemical Parameter Name (e.g. ligand, catalyst, base, solvent)</label>
              <input type="text" class="input param-name-input" value="${param.name}" />
            </div>
            <div>
              <label>Quick-Add Common Lab Reagents</label>
              <select class="input preset-loader">
                <option value="">Select a reagent library...</option>
                ${presetOptions}
              </select>
            </div>
            <button class="btn btn-secondary btn-add-reagent">+ Add Molecule</button>
          </div>
          <button class="btn-danger-sm btn-del-param">Remove</button>
        </div>
        <div class="reagent-grid"></div>
      `;

      card.querySelector(".param-name-input").addEventListener("input", (e) => (param.name = e.target.value));
      card.querySelector(".btn-del-param").addEventListener("click", () => {
        spec.parameters.splice(pIdx, 1);
        renderSetupBuilder();
      });
      card.querySelector(".btn-add-reagent").addEventListener("click", () => {
        param.items.push({ name: `Reagent_${param.items.length + 1}`, smiles: "c1ccccc1" });
        renderSetupBuilder();
      });
      card.querySelector(".preset-loader").addEventListener("change", (e) => {
        const lib = RxnOptEngine.REAGENT_PRESETS[e.target.value];
        if (lib) {
          param.items = Object.entries(lib).map(([n, smi]) => ({ name: n, smiles: smi }));
          renderSetupBuilder();
        }
      });

      const rGrid = card.querySelector(".reagent-grid");
      param.items.forEach((item, rIdx) => {
        const rCard = document.createElement("div");
        rCard.className = "reagent-card";
        rCard.innerHTML = `
          <div class="reagent-card-top">
            <input type="text" class="input r-name" placeholder="Short name (e.g. Et3N)" value="${item.name}" />
            <button class="btn-danger-sm r-del" title="Delete">&times;</button>
          </div>
          <input type="text" class="input r-smiles" placeholder="Paste SMILES string..." value="${item.smiles}" />
          <div class="mol-preview"></div>
        `;
        const preview = rCard.querySelector(".mol-preview");
        const updateMol = (smi) => {
          const res = RxnOptEngine.renderMoleculeSVG(smi);
          if (res.valid) {
            preview.classList.remove("invalid");
            preview.innerHTML = res.svg;
          } else {
            preview.classList.add("invalid");
            preview.textContent = "Invalid SMILES";
          }
        };
        updateMol(item.smiles);

        rCard.querySelector(".r-name").addEventListener("input", (e) => (item.name = e.target.value));
        rCard.querySelector(".r-smiles").addEventListener("input", (e) => {
          item.smiles = e.target.value;
          updateMol(item.smiles);
        });
        rCard.querySelector(".r-del").addEventListener("click", () => {
          param.items.splice(rIdx, 1);
          renderSetupBuilder();
        });
        rGrid.appendChild(rCard);
      });
    } else {
      const valsStr = Array.isArray(param.values) ? param.values.join(", ") : param.values;
      card.innerHTML = `
        <div class="param-top-bar" style="margin-bottom:0">
          <div class="param-top-fields">
            <div style="flex:1">
              <label>Numerical Parameter Name (e.g. temperature_c, catalyst_mol_pct, equiv)</label>
              <input type="text" class="input num-name" value="${param.name}" />
            </div>
            <div style="flex:1.5">
              <label>Values to Test (comma-separated numbers)</label>
              <input type="text" class="input num-vals" value="${valsStr}" placeholder="e.g. 60, 80, 100, 120" />
            </div>
            <div style="width:110px">
              <label>Unit</label>
              <input type="text" class="input num-unit" value="${param.unit || ""}" placeholder="°C, M, eq" />
            </div>
          </div>
          <button class="btn-danger-sm btn-del-param">Remove</button>
        </div>
      `;
      card.querySelector(".num-name").addEventListener("input", (e) => (param.name = e.target.value));
      card.querySelector(".num-vals").addEventListener("input", (e) => (param.values = e.target.value));
      card.querySelector(".num-unit").addEventListener("input", (e) => (param.unit = e.target.value));
      card.querySelector(".btn-del-param").addEventListener("click", () => {
        spec.parameters.splice(pIdx, 1);
        renderSetupBuilder();
      });
    }
    pWrap.appendChild(card);
  });

  const oWrap = document.getElementById("objectives-container");
  oWrap.innerHTML = "";
  spec.objectives.forEach((obj, oIdx) => {
    const row = document.createElement("div");
    row.className = "obj-row";
    row.innerHTML = `
      <div>
        <label>Target Column Name</label>
        <input type="text" class="input o-name" value="${obj.name}" />
      </div>
      <div>
        <label>Goal</label>
        <select class="input o-dir">
          <option value="maximize" ${obj.direction === "maximize" ? "selected" : ""}>Maximize (e.g. Yield, ee)</option>
          <option value="minimize" ${obj.direction === "minimize" ? "selected" : ""}>Minimize (e.g. Impurity)</option>
        </select>
      </div>
      <div>
        <label>Min Bound</label>
        <input type="number" class="input o-low" value="${obj.low ?? 0}" />
      </div>
      <div>
        <label>Max Bound</label>
        <input type="number" class="input o-high" value="${obj.high ?? 100}" />
      </div>
      <div>
        <label>Stopping Goal (Optional)</label>
        <input type="number" class="input o-thresh" value="${obj.target_threshold ?? ""}" placeholder="e.g. 90" />
      </div>
      <div>
        ${spec.objectives.length > 1 ? '<button class="btn-danger-sm o-del">&times;</button>' : ""}
      </div>
    `;
    row.querySelector(".o-name").addEventListener("input", (e) => (obj.name = e.target.value));
    row.querySelector(".o-dir").addEventListener("change", (e) => (obj.direction = e.target.value));
    row.querySelector(".o-low").addEventListener("input", (e) => (obj.low = parseFloat(e.target.value)));
    row.querySelector(".o-high").addEventListener("input", (e) => (obj.high = parseFloat(e.target.value)));
    row.querySelector(".o-thresh").addEventListener("input", (e) => {
      obj.target_threshold = e.target.value === "" ? null : parseFloat(e.target.value);
    });
    const delBtn = row.querySelector(".o-del");
    if (delBtn) {
      delBtn.addEventListener("click", () => {
        spec.objectives.splice(oIdx, 1);
        renderSetupBuilder();
      });
    }
    oWrap.appendChild(row);
  });
}

// --- Campaign Lifecycle ---
function recomputeCampaignView(campRecord) {
  const space = RxnOptEngine.buildReactionSpace(campRecord.spec);
  const analytics = RxnOptEngine.computeCampaignAnalytics(space, campRecord.spec, campRecord.history);
  return { space, analytics };
}

function renderSidebar() {
  const listEl = document.getElementById("campaign-list");
  listEl.innerHTML = "";
  const slugs = Object.keys(uiState.campaigns);
  if (!slugs.length) {
    listEl.innerHTML = `<div class="muted-small" style="padding:6px">No saved campaigns yet.</div>`;
    return;
  }
  slugs.forEach((slug) => {
    const c = uiState.campaigns[slug];
    const div = document.createElement("div");
    div.className = `campaign-item ${uiState.activeSlug === slug ? "active" : ""}`;
    div.innerHTML = `
      <div style="display:flex;justify-content:space-between;align-items:center">
        <div class="campaign-item-title">${c.spec.name}</div>
        <span class="del-camp" title="Delete campaign" style="font-size:12px;opacity:0.65">&times;</span>
      </div>
      <div class="campaign-item-meta">
        Round ${c.currentRound + 1} &bull; ${c.history.length} rxns
      </div>
    `;
    div.addEventListener("click", (e) => {
      if (e.target.classList.contains("del-camp")) {
        e.stopPropagation();
        delete uiState.campaigns[slug];
        if (uiState.activeSlug === slug) uiState.activeSlug = null;
        persistCampaigns();
        renderSidebar();
        renderActiveCampaign();
        return;
      }
      uiState.activeSlug = slug;
      uiState.selectedWellIndex = 0;
      renderSidebar();
      renderActiveCampaign();
      switchTab("plate");
    });
    listEl.appendChild(div);
  });
}

function renderActiveCampaign() {
  const slug = uiState.activeSlug;
  const camp = slug ? uiState.campaigns[slug] : null;

  document.getElementById("no-campaign-placeholder").classList.toggle("hidden", !!camp);
  document.getElementById("plate-workspace").classList.toggle("hidden", !camp);
  document.getElementById("active-campaign-badge").classList.toggle("hidden", !camp);
  if (!camp) {
    document.getElementById("analytics-empty").classList.remove("hidden");
    document.getElementById("analytics-workspace").classList.add("hidden");
    return;
  }

  const { space, analytics } = recomputeCampaignView(camp);
  const nextRound = camp.currentRound + 1;
  const pFormat = camp.spec.plate_format || 24;
  const dims = RxnOptEngine.PLATE_DIMS[pFormat] || RxnOptEngine.PLATE_DIMS[24];

  const badge = document.getElementById("active-campaign-badge");
  badge.textContent = `${camp.spec.name} (${space.poolRows.length} possible reactions)`;

  document.getElementById("convergence-banner").classList.toggle("hidden", !analytics.isConverged);
  document.getElementById("plate-round-pill").textContent = `Round ${nextRound}`;
  const isBO = camp.history.length >= 4;
  document.getElementById("plate-title").textContent = isBO
    ? `Round ${nextRound} Bayesian-Predicted HTE Plate`
    : `Round ${nextRound} Space-Filling Discovery Plate`;
  document.getElementById("plate-subtitle").textContent = isBO
    ? `Proposed by Mixed Tanimoto + Matérn-5/2 GP trained on ${camp.history.length} completed reactions.`
    : `Initial Kennard–Stone MaxMin diverse chemical space screen (${camp.pendingPlate.length} wells on a ${pFormat}-well plate).`;

  renderWellGrid(camp, dims);
  renderWellInspector(camp, uiState.selectedWellIndex);
  renderPendingTable(camp);
  renderAnalytics(camp, space, analytics);
}

function renderWellGrid(camp, dims) {
  const wrap = document.getElementById("well-grid-container");
  const grid = document.createElement("div");
  grid.className = "well-grid";
  grid.style.gridTemplateColumns = `repeat(${dims.cols}, minmax(44px, 1fr))`;

  const byWell = new Map();
  camp.pendingPlate.forEach((row, idx) => byWell.set(row.well_id, { row, idx }));

  const firstObj = camp.spec.objectives[0].name;
  const predKey = `pred_${firstObj}_mean`;

  for (let r = 0; r < dims.rows; r++) {
    const rLet = String.fromCharCode(65 + r);
    for (let c = 1; c <= dims.cols; c++) {
      const wId = `${rLet}${String(c).padStart(2, "0")}`;
      const cell = document.createElement("div");
      const hit = byWell.get(wId);
      if (hit) {
        cell.className = `well-cell active-well ${hit.idx === uiState.selectedWellIndex ? "selected-well" : ""}`;
        const pv = hit.row[predKey];
        cell.innerHTML = `<div>${wId}</div>${pv != null ? `<div class="well-pred">~${Number(pv).toFixed(0)}%</div>` : ""}`;
        cell.addEventListener("click", () => {
          uiState.selectedWellIndex = hit.idx;
          renderWellGrid(camp, dims);
          renderWellInspector(camp, hit.idx);
        });
      } else {
        cell.className = "well-cell";
        cell.textContent = wId;
      }
      grid.appendChild(cell);
    }
  }
  wrap.innerHTML = "";
  wrap.appendChild(grid);
}

function renderWellInspector(camp, idx) {
  const box = document.getElementById("well-inspector");
  const well = camp.pendingPlate[idx];
  if (!well) return;

  const paramLines = camp.spec.parameters
    .map((p) => `<li><strong>${p.name}:</strong> ${well[p.name]} ${p.unit || ""}</li>`)
    .join("");
  const predLines = camp.spec.objectives
    .map((o) => {
      const m = well[`pred_${o.name}_mean`];
      const s = well[`pred_${o.name}_std`];
      return m != null ? `<li><strong>Predicted ${o.name}:</strong> ${Number(m).toFixed(1)} &plusmn; ${Number(s).toFixed(1)}</li>` : "";
    })
    .filter(Boolean)
    .join("");

  box.innerHTML = `
    <div style="font-weight:700;font-size:15px;color:#1d4ed8">Well ${well.well_id} (${well.design_method || "HTE"})</div>
    <ul style="margin:8px 0;padding-left:18px;font-size:13px;line-height:1.6">
      ${paramLines}
      ${predLines}
    </ul>
    <div class="inspector-mols"></div>
  `;

  const molWrap = box.querySelector(".inspector-mols");
  camp.spec.parameters.forEach((p) => {
    if (p.kind === "chemical") {
      const rName = well[p.name];
      const found = (p.items || []).find((it) => it.name === rName);
      if (found) {
        const res = RxnOptEngine.renderMoleculeSVG(found.smiles, 150, 95);
        const card = document.createElement("div");
        card.className = "inspector-mol-card";
        card.innerHTML = `<div style="font-size:11px;font-weight:700">${p.name}: ${rName}</div><div>${res.svg}</div>`;
        molWrap.appendChild(card);
      }
    }
  });
}

function renderPendingTable(camp) {
  const tbl = document.getElementById("pending-plate-table");
  const params = camp.spec.parameters.map((p) => p.name);
  const objs = camp.spec.objectives.map((o) => o.name);
  const hasPreds = camp.pendingPlate.length > 0 && `pred_${objs[0]}_mean` in camp.pendingPlate[0];

  let thead = `<thead><tr><th>Well</th>`;
  params.forEach((p) => (thead += `<th>${p}</th>`));
  if (hasPreds) objs.forEach((o) => (thead += `<th>GP Pred ${o}</th>`));
  objs.forEach((o) => (thead += `<th>Measured ${o} *</th>`));
  thead += `</tr></thead><tbody>`;

  camp.pendingPlate.forEach((row, rIdx) => {
    thead += `<tr><td><strong>${row.well_id}</strong></td>`;
    params.forEach((p) => (thead += `<td>${row[p]}</td>`));
    if (hasPreds) {
      objs.forEach((o) => {
        const m = row[`pred_${o}_mean`], s = row[`pred_${o}_std`];
        thead += `<td class="muted">${m != null ? `${Number(m).toFixed(1)} ± ${Number(s).toFixed(1)}` : "—"}</td>`;
      });
    }
    objs.forEach((o) => {
      const v = row[o] != null ? row[o] : "";
      thead += `<td><input type="number" step="0.1" class="yield-input" data-row="${rIdx}" data-obj="${o}" value="${v}" placeholder="Enter..." /></td>`;
    });
    thead += `</tr>`;
  });
  thead += `</tbody>`;
  tbl.innerHTML = thead;
}

function renderAnalytics(camp, space, analytics) {
  const hasHist = camp.history.length > 0;
  document.getElementById("analytics-empty").classList.toggle("hidden", hasHist);
  document.getElementById("analytics-workspace").classList.toggle("hidden", !hasHist);
  if (!hasHist) return;

  const firstObj = camp.spec.objectives[0].name;
  const latest = analytics.roundSummary[analytics.roundSummary.length - 1];
  const bestVal = latest[`cumulative_best_${firstObj}`];

  document.getElementById("kpi-grid").innerHTML = `
    <div class="kpi-card"><div class="kpi-label">Completed Rounds</div><div class="kpi-val">${camp.currentRound}</div></div>
    <div class="kpi-card"><div class="kpi-label">Reactions Tested</div><div class="kpi-val">${camp.history.length} <span class="muted-small">/ ${space.poolRows.length}</span></div></div>
    <div class="kpi-card"><div class="kpi-label">Best ${firstObj}</div><div class="kpi-val" style="color:#16a34a">${Number(bestVal).toFixed(1)}</div></div>
    <div class="kpi-card"><div class="kpi-label">Campaign Status</div><div class="kpi-val" style="font-size:18px;margin-top:11px">${analytics.isConverged ? "✅ Target Met" : "🔄 Exploring"}</div></div>
  `;

  const pts = analytics.roundSummary.map((r) => ({ r: r.round, y: Number(r[`cumulative_best_${firstObj}`]) }));
  const maxY = Math.max(100, ...pts.map((p) => p.y));
  const w = 440, h = 160, pad = 32;
  const poly = pts
    .map((p, i) => {
      const x = pts.length === 1 ? w / 2 : pad + (i / (pts.length - 1)) * (w - 2 * pad);
      const y = h - pad - (p.y / maxY) * (h - 2 * pad);
      return `${x},${y}`;
    })
    .join(" ");
  const circles = pts
    .map((p, i) => {
      const x = pts.length === 1 ? w / 2 : pad + (i / (pts.length - 1)) * (w - 2 * pad);
      const y = h - pad - (p.y / maxY) * (h - 2 * pad);
      return `<circle cx="${x}" cy="${y}" r="5" fill="#2563eb" /><text x="${x}" y="${y - 9}" text-anchor="middle" font-size="11" font-weight="600" fill="#0f172a">R${p.r}: ${p.y.toFixed(1)}</text>`;
    })
    .join("");
  document.getElementById("progress-chart").innerHTML = `
    <svg viewBox="0 0 ${w} ${h}" style="width:100%;height:160px;background:#f8fafc;border-radius:8px;border:1px solid #e2e8f0">
      <polyline fill="none" stroke="#2563eb" stroke-width="3" points="${poly}" />
      ${circles}
    </svg>
  `;

  const impBox = document.getElementById("importance-bars");
  if (analytics.importance.length) {
    impBox.innerHTML = analytics.importance
      .map(
        (row) => `
      <div class="importance-row">
        <div style="display:flex;justify-content:space-between;font-size:13px;font-weight:600">
          <span>${row.parameter}</span><span>${(row.importance * 100).toFixed(1)}%</span>
        </div>
        <div class="importance-bar-track"><div class="importance-bar-fill" style="width:${Math.max(3, row.importance * 100)}%"></div></div>
      </div>`
      )
      .join("");
  } else {
    impBox.innerHTML = `<p class="muted">At least 4 measured reactions are needed to compute parameter sensitivity.</p>`;
  }

  renderGenericTable("round-summary-table", analytics.roundSummary);
  renderGenericTable("best-experiments-table", analytics.bestExperiments);
  renderGenericTable("history-table", camp.history);
}

function renderGenericTable(id, recs) {
  const el = document.getElementById(id);
  if (!recs || !recs.length) {
    el.innerHTML = "";
    return;
  }
  const cols = Object.keys(recs[0]);
  el.innerHTML =
    `<thead><tr>${cols.map((c) => `<th>${c}</th>`).join("")}</tr></thead>` +
    `<tbody>${recs.map((r) => `<tr>${cols.map((c) => `<td>${r[c] ?? "—"}</td>`).join("")}</tr>`).join("")}</tbody>`;
}

// --- Excel Download & Upload via SheetJS ---
function downloadCurrentPlateExcel() {
  const camp = uiState.campaigns[uiState.activeSlug];
  if (!camp || typeof XLSX === "undefined") return;

  const wb = XLSX.utils.book_new();
  const wsList = XLSX.utils.json_to_sheet(camp.pendingPlate);
  XLSX.utils.book_append_sheet(wb, wsList, "well_list");

  // 2D visual map sheet
  const pFormat = camp.spec.plate_format || 24;
  const dims = RxnOptEngine.PLATE_DIMS[pFormat] || RxnOptEngine.PLATE_DIMS[24];
  const pNames = camp.spec.parameters.map((p) => p.name);
  const byWell = new Map(camp.pendingPlate.map((r) => [r.well_id, r]));
  const gridAoA = [["Row \\ Col", ...Array.from({ length: dims.cols }, (_, i) => String(i + 1).padStart(2, "0"))]];
  for (let r = 0; r < dims.rows; r++) {
    const rLet = String.fromCharCode(65 + r);
    const rowArr = [rLet];
    for (let c = 1; c <= dims.cols; c++) {
      const hit = byWell.get(`${rLet}${String(c).padStart(2, "0")}`);
      rowArr.push(hit ? pNames.map((p) => hit[p]).join(" | ") : "");
    }
    gridAoA.push(rowArr);
  }
  XLSX.utils.book_append_sheet(wb, XLSX.utils.aoa_to_sheet(gridAoA), "visual_plate_map");

  // Reagent count summary sheet
  const counts = [];
  pNames.forEach((p) => {
    const tally = {};
    camp.pendingPlate.forEach((r) => (tally[r[p]] = (tally[r[p]] || 0) + 1));
    Object.entries(tally).forEach(([val, cnt]) => counts.push({ parameter: p, value_or_reagent: val, well_count: cnt }));
  });
  XLSX.utils.book_append_sheet(wb, XLSX.utils.json_to_sheet(counts), "reagent_summary");

  XLSX.writeFile(wb, `${uiState.activeSlug}_round_${camp.currentRound + 1}_plate.xlsx`);
}

function ingestCompletedRowsAndAdvance(rawRows) {
  const camp = uiState.campaigns[uiState.activeSlug];
  if (!camp) return;
  const objCols = camp.spec.objectives.map((o) => o.name);
  const paramCols = camp.spec.parameters.map((p) => p.name);

  const valid = rawRows.filter((r) =>
    objCols.every((c) => r[c] !== null && r[c] !== "" && r[c] !== undefined && Number.isFinite(Number(r[c])))
  );
  if (!valid.length) {
    throw new Error(`Please enter numeric values for [${objCols.join(", ")}] in at least one well.`);
  }

  const nextR = camp.currentRound + 1;
  valid.forEach((r) => {
    const clean = { round: nextR, well_id: r.well_id || "" };
    paramCols.forEach((p) => {
      const pSpec = camp.spec.parameters.find((x) => x.name === p);
      clean[p] = pSpec?.kind === "numerical" ? Number(r[p]) : String(r[p]);
    });
    objCols.forEach((c) => (clean[c] = Number(r[c])));
    clean.design_method = r.design_method || "hte";
    camp.history.push(clean);
  });
  camp.currentRound = nextR;

  const space = RxnOptEngine.buildReactionSpace(camp.spec);
  const nextRaw = RxnOptEngine.proposeNextBatch(
    space,
    camp.spec.objectives,
    camp.history,
    camp.spec.batch_size || 12
  );
  camp.pendingPlate = RxnOptEngine.formatPlateWells(
    nextRaw,
    camp.spec.objectives,
    camp.currentRound + 1,
    camp.spec.plate_format || 24
  );

  persistCampaigns();
  uiState.selectedWellIndex = 0;
  renderSidebar();
  renderActiveCampaign();
}

// --- Boot ---
async function boot() {
  loadSavedCampaigns();

  const tplSelect = document.getElementById("template-select");
  tplSelect.innerHTML = Object.entries(RxnOptEngine.STARTER_TEMPLATES)
    .map(([k, v]) => `<option value="${k}">${v.label}</option>`)
    .join("");
  tplSelect.value = "cn_cross_coupling";
  tplSelect.addEventListener("change", (e) => loadTemplateIntoDraft(e.target.value));

  document.querySelectorAll(".step-tab").forEach((btn) => {
    btn.addEventListener("click", () => switchTab(btn.dataset.tab));
  });

  document.getElementById("btn-new-campaign").addEventListener("click", () => switchTab("setup"));

  document.getElementById("btn-add-chem-param").addEventListener("click", () => {
    uiState.draftSpec.parameters.push({
      name: `reagent_${uiState.draftSpec.parameters.length + 1}`,
      kind: "chemical",
      items: [
        { name: "THF", smiles: "C1CCOC1" },
        { name: "Toluene", smiles: "Cc1ccccc1" },
      ],
    });
    renderSetupBuilder();
  });

  document.getElementById("btn-add-num-param").addEventListener("click", () => {
    uiState.draftSpec.parameters.push({
      name: `condition_${uiState.draftSpec.parameters.length + 1}`,
      kind: "numerical",
      unit: "",
      values: [1.0, 2.0, 3.0],
    });
    renderSetupBuilder();
  });

  document.getElementById("btn-add-objective").addEventListener("click", () => {
    uiState.draftSpec.objectives.push({
      name: "selectivity_pct",
      direction: "maximize",
      low: 0,
      high: 100,
      target_threshold: 95,
    });
    renderSetupBuilder();
  });

  document.getElementById("btn-build-campaign").addEventListener("click", () => {
    showAlert("");
    showLoading("Encoding SMILES with RDKit & designing Round 1 diverse HTE plate...");
    setTimeout(() => {
      try {
        uiState.draftSpec.name = document.getElementById("camp-name").value.trim() || "my_campaign";
        uiState.draftSpec.plate_format = parseInt(document.getElementById("plate-format").value, 10);
        uiState.draftSpec.batch_size = parseInt(document.getElementById("batch-size").value, 10);

        const slug = slugify(uiState.draftSpec.name);
        const specCopy = JSON.parse(JSON.stringify(uiState.draftSpec));
        const space = RxnOptEngine.buildReactionSpace(specCopy);
        const r1Raw = RxnOptEngine.proposeNextBatch(space, specCopy.objectives, [], specCopy.batch_size);
        const r1Plate = RxnOptEngine.formatPlateWells(r1Raw, specCopy.objectives, 1, specCopy.plate_format);

        uiState.campaigns[slug] = {
          spec: specCopy,
          currentRound: 0,
          history: [],
          pendingPlate: r1Plate,
        };
        uiState.activeSlug = slug;
        uiState.selectedWellIndex = 0;
        persistCampaigns();
        renderSidebar();
        renderActiveCampaign();
        switchTab("plate");
      } catch (err) {
        showAlert(err.message);
      } finally {
        hideLoading();
      }
    }, 30);
  });

  document.getElementById("btn-download-xlsx").addEventListener("click", downloadCurrentPlateExcel);

  document.getElementById("btn-demo-fill").addEventListener("click", () => {
    const camp = uiState.campaigns[uiState.activeSlug];
    if (!camp) return;
    document.querySelectorAll(".yield-input").forEach((inp) => {
      const rIdx = parseInt(inp.dataset.row, 10);
      const row = camp.pendingPlate[rIdx];
      const baseBoost = camp.currentRound * 9;
      const hash = JSON.stringify(row).split("").reduce((a, c) => a + c.charCodeAt(0), 0);
      const sim = Math.min(98.5, Math.max(18.0, 44 + baseBoost + (hash % 44) + Math.random() * 5));
      inp.value = sim.toFixed(1);
    });
  });

  document.getElementById("btn-submit-yields").addEventListener("click", () => {
    const camp = uiState.campaigns[uiState.activeSlug];
    if (!camp) return;
    showAlert("");
    showLoading("Training Mixed Tanimoto + Matérn GP & proposing next HTE plate...");
    setTimeout(() => {
      try {
        const rows = JSON.parse(JSON.stringify(camp.pendingPlate));
        document.querySelectorAll(".yield-input").forEach((inp) => {
          const rIdx = parseInt(inp.dataset.row, 10);
          const obj = inp.dataset.obj;
          rows[rIdx][obj] = inp.value === "" ? null : parseFloat(inp.value);
        });
        ingestCompletedRowsAndAdvance(rows);
      } catch (err) {
        showAlert(err.message);
      } finally {
        hideLoading();
      }
    }, 40);
  });

  document.getElementById("file-upload-plate").addEventListener("change", (e) => {
    const file = e.target.files[0];
    if (!file || !uiState.activeSlug) return;
    showAlert("");
    showLoading("Reading Excel/CSV file & training Gaussian Process...");
    const reader = new FileReader();
    reader.onload = (evt) => {
      try {
        const data = new Uint8Array(evt.target.result);
        const wb = XLSX.read(data, { type: "array" });
        const sheetName = wb.SheetNames.includes("well_list") ? "well_list" : wb.SheetNames[0];
        const rows = XLSX.utils.sheet_to_json(wb.Sheets[sheetName]);
        ingestCompletedRowsAndAdvance(rows);
      } catch (err) {
        showAlert(err.message);
      } finally {
        e.target.value = "";
        hideLoading();
      }
    };
    reader.readAsArrayBuffer(file);
  });

  // Load initial UI immediately, then upgrade to RDKit WASM as soon as ready
  loadTemplateIntoDraft("cn_cross_coupling");
  renderSidebar();

  const statusBadge = document.getElementById("rdkit-status");
  const rdkit = await RxnOptEngine.initRDKitEngine();
  if (rdkit) {
    statusBadge.textContent = "✓ RDKit WASM Ready";
    statusBadge.style.background = "#dcfce7";
    statusBadge.style.color = "#166534";
    renderSetupBuilder();
    if (uiState.activeSlug) renderActiveCampaign();
  } else {
    statusBadge.textContent = "SMILES Fallback Mode";
  }
}

window.addEventListener("DOMContentLoaded", boot);
