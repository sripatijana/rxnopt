/* RxnOpt Chemist Studio Frontend Logic */

const state = {
  presets: {},
  templates: {},
  draftSpec: null,
  activeCampaign: null,
  selectedWellIndex: 0,
  svgCache: new Map(),
};

// --- Helpers ---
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

async function fetchMolSvg(smiles) {
  const clean = (smiles || "").trim();
  if (!clean) return { valid: false, svg: "" };
  if (state.svgCache.has(clean)) return state.svgCache.get(clean);
  const res = await fetch(`/api/mol_svg?smiles=${encodeURIComponent(clean)}`);
  const data = await res.json();
  state.svgCache.set(clean, data);
  return data;
}

// --- Step 1: Reaction Space Builder ---
function loadTemplateIntoDraft(key) {
  const tpl = state.templates[key];
  if (!tpl) return;
  state.draftSpec = JSON.parse(JSON.stringify(tpl));
  renderSetupBuilder();
}

function renderSetupBuilder() {
  const spec = state.draftSpec;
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
      const presetOptions = Object.keys(state.presets)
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
          <button class="btn-danger-sm btn-del-param" title="Remove parameter">Remove</button>
        </div>
        <div class="reagent-grid"></div>
      `;

      card.querySelector(".param-name-input").addEventListener("input", (e) => {
        param.name = e.target.value;
      });
      card.querySelector(".btn-del-param").addEventListener("click", () => {
        spec.parameters.splice(pIdx, 1);
        renderSetupBuilder();
      });
      card.querySelector(".btn-add-reagent").addEventListener("click", () => {
        param.items.push({ name: `Reagent_${param.items.length + 1}`, smiles: "c1ccccc1" });
        renderSetupBuilder();
      });
      card.querySelector(".preset-loader").addEventListener("change", (e) => {
        const lib = state.presets[e.target.value];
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
          <div class="mol-preview">Loading 2D structure...</div>
        `;
        const preview = rCard.querySelector(".mol-preview");
        const updateMol = async (smi) => {
          const res = await fetchMolSvg(smi);
          if (res.valid) {
            preview.classList.remove("invalid");
            preview.innerHTML = res.svg;
          } else {
            preview.classList.add("invalid");
            preview.textContent = "Invalid SMILES";
          }
        };
        updateMol(item.smiles);

        rCard.querySelector(".r-name").addEventListener("input", (e) => {
          item.name = e.target.value;
        });
        let debounceTimer = null;
        rCard.querySelector(".r-smiles").addEventListener("input", (e) => {
          item.smiles = e.target.value;
          clearTimeout(debounceTimer);
          debounceTimer = setTimeout(() => updateMol(item.smiles), 250);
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
      card.querySelector(".num-name").addEventListener("input", (e) => {
        param.name = e.target.value;
      });
      card.querySelector(".num-vals").addEventListener("input", (e) => {
        param.values = e.target.value;
      });
      card.querySelector(".num-unit").addEventListener("input", (e) => {
        param.unit = e.target.value;
      });
      card.querySelector(".btn-del-param").addEventListener("click", () => {
        spec.parameters.splice(pIdx, 1);
        renderSetupBuilder();
      });
    }

    pWrap.appendChild(card);
  });

  // Render objectives
  const oWrap = document.getElementById("objectives-container");
  oWrap.innerHTML = "";
  spec.objectives.forEach((obj, oIdx) => {
    const row = document.createElement("div");
    row.className = "obj-row";
    row.innerHTML = `
      <div>
        <label>Target Column Name</label>
        <input type="text" class="input o-name" value="${obj.name}" placeholder="yield_pct" />
      </div>
      <div>
        <label>Goal</label>
        <select class="input o-dir">
          <option value="maximize" ${obj.direction === "maximize" ? "selected" : ""}>Maximize (e.g. Yield, ee)</option>
          <option value="minimize" ${obj.direction === "minimize" ? "selected" : ""}>Minimize (e.g. Impurity, Cost)</option>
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

// --- Sidebar Campaign List ---
async function refreshSidebarList() {
  const res = await fetch("/api/campaigns");
  const data = await res.json();
  const listEl = document.getElementById("campaign-list");
  listEl.innerHTML = "";

  if (!data.campaigns.length) {
    listEl.innerHTML = `<div class="muted-small" style="padding:6px">No saved campaigns yet.</div>`;
    return;
  }

  data.campaigns.forEach((c) => {
    const div = document.createElement("div");
    const isActive = state.activeCampaign && state.activeCampaign.slug === c.slug;
    div.className = `campaign-item ${isActive ? "active" : ""}`;
    div.innerHTML = `
      <div class="campaign-item-title">${c.name}</div>
      <div class="campaign-item-meta">
        Round ${c.current_round + 1} &bull; ${c.num_observations} rxns measured
        ${c.is_converged ? " &bull; ✅ Converged" : ""}
      </div>
    `;
    div.addEventListener("click", () => openCampaign(c.slug));
    listEl.appendChild(div);
  });
}

async function openCampaign(slug) {
  showLoading("Loading campaign...");
  try {
    const res = await fetch(`/api/campaigns/${slug}`);
    const data = await res.json();
    if (!res.ok) throw new Error(data.error || "Failed to load campaign");
    state.activeCampaign = data;
    state.selectedWellIndex = 0;
    renderActiveCampaign();
    await refreshSidebarList();
    switchTab("plate");
  } catch (err) {
    showAlert(err.message);
  } finally {
    hideLoading();
  }
}

// --- Step 2 & 3 Rendering ---
function renderActiveCampaign() {
  const camp = state.activeCampaign;
  if (!camp) return;

  const badge = document.getElementById("active-campaign-badge");
  badge.textContent = `${camp.spec.name} (${camp.space_summary.feasible_pool_size} possible reactions)`;
  badge.classList.remove("hidden");

  document.getElementById("no-campaign-placeholder").classList.add("hidden");
  document.getElementById("plate-workspace").classList.remove("hidden");
  document.getElementById("convergence-banner").classList.toggle("hidden", !camp.is_converged);

  document.getElementById("plate-round-pill").textContent = `Round ${camp.next_round}`;
  const isBO = camp.num_observations >= 4;
  document.getElementById("plate-title").textContent = isBO
    ? `Round ${camp.next_round} Bayesian-Predicted HTE Plate`
    : `Round ${camp.next_round} Space-Filling Discovery Plate`;
  document.getElementById("plate-subtitle").textContent = isBO
    ? `Proposed by BoTorch Mixed Tanimoto + Matérn GP trained on ${camp.num_observations} completed experiments.`
    : `Initial diverse chemical space exploration (${camp.pending_plate.length} wells on a ${camp.plate_dimensions.format}-well plate).`;

  document.getElementById("btn-download-xlsx").href = camp.download_url;

  renderWellGrid(camp);
  renderWellInspector(camp, state.selectedWellIndex);
  renderPendingTable(camp);
  renderAnalytics(camp);
}

function renderWellGrid(camp) {
  const wrap = document.getElementById("well-grid-container");
  const { rows, cols } = camp.plate_dimensions;
  const grid = document.createElement("div");
  grid.className = "well-grid";
  grid.style.gridTemplateColumns = `repeat(${cols}, minmax(44px, 1fr))`;

  const byWell = new Map();
  camp.pending_plate.forEach((row, idx) => byWell.set(row.well_id, { row, idx }));

  const firstObj = camp.spec.objectives[0].name;
  const predKey = `pred_${firstObj}_mean`;

  for (let r = 0; r < rows; r++) {
    const rLet = String.fromCharCode(65 + r);
    for (let c = 1; c <= cols; c++) {
      const wId = `${rLet}${String(c).padStart(2, "0")}`;
      const cell = document.createElement("div");
      const hit = byWell.get(wId);
      if (hit) {
        cell.className = `well-cell active-well ${hit.idx === state.selectedWellIndex ? "selected-well" : ""}`;
        const predVal = hit.row[predKey];
        cell.innerHTML = `
          <div>${wId}</div>
          ${predVal !== undefined && predVal !== null ? `<div class="well-pred">~${Number(predVal).toFixed(0)}%</div>` : ""}
        `;
        cell.addEventListener("click", () => {
          state.selectedWellIndex = hit.idx;
          renderWellGrid(camp);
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

async function renderWellInspector(camp, idx) {
  const box = document.getElementById("well-inspector");
  const well = camp.pending_plate[idx];
  if (!well) return;

  const paramLines = camp.spec.parameters
    .map((p) => `<li><strong>${p.name}:</strong> ${well[p.name]} ${p.unit || ""}</li>`)
    .join("");

  const predLines = camp.spec.objectives
    .map((o) => {
      const m = well[`pred_${o.name}_mean`];
      const s = well[`pred_${o.name}_std`];
      return m !== undefined && m !== null
        ? `<li><strong>Predicted ${o.name}:</strong> ${Number(m).toFixed(1)} &plusmn; ${Number(s).toFixed(1)}</li>`
        : "";
    })
    .filter(Boolean)
    .join("");

  box.innerHTML = `
    <div style="font-weight:700;font-size:15px;color:#1d4ed8">Well ${well.well_id} (${well.design_method || "HTE"})</div>
    <ul style="margin:8px 0;padding-left:18px;font-size:13px;line-height:1.6">
      ${paramLines}
      ${predLines}
    </ul>
    <div class="inspector-mols" id="inspector-mols"></div>
  `;

  const molContainer = box.querySelector("#inspector-mols");
  for (const p of camp.spec.parameters) {
    if (p.kind === "chemical") {
      const reagentName = well[p.name];
      const smi = camp.smiles_index?.[p.name]?.[reagentName];
      if (smi) {
        const svgData = await fetchMolSvg(smi);
        const mCard = document.createElement("div");
        mCard.className = "inspector-mol-card";
        mCard.innerHTML = `
          <div style="font-size:11px;font-weight:700">${p.name}: ${reagentName}</div>
          <div>${svgData.valid ? svgData.svg : ""}</div>
        `;
        molContainer.appendChild(mCard);
      }
    }
  }
}

function renderPendingTable(camp) {
  const tbl = document.getElementById("pending-plate-table");
  const params = camp.spec.parameters.map((p) => p.name);
  const objs = camp.spec.objectives.map((o) => o.name);
  const hasPreds = camp.pending_plate.length > 0 && `pred_${objs[0]}_mean` in camp.pending_plate[0];

  let thead = `<thead><tr><th>Well</th>`;
  params.forEach((p) => (thead += `<th>${p}</th>`));
  if (hasPreds) {
    objs.forEach((o) => (thead += `<th>GP Pred ${o}</th>`));
  }
  objs.forEach((o) => (thead += `<th>Measured ${o} *</th>`));
  thead += `</tr></thead>`;

  let tbody = `<tbody>`;
  camp.pending_plate.forEach((row, rIdx) => {
    tbody += `<tr><td><strong>${row.well_id}</strong></td>`;
    params.forEach((p) => (tbody += `<td>${row[p]}</td>`));
    if (hasPreds) {
      objs.forEach((o) => {
        const m = row[`pred_${o}_mean`];
        const s = row[`pred_${o}_std`];
        tbody += `<td class="muted">${m != null ? `${Number(m).toFixed(1)} ± ${Number(s).toFixed(1)}` : "—"}</td>`;
      });
    }
    objs.forEach((o) => {
      const val = row[o] != null ? row[o] : "";
      tbody += `<td><input type="number" step="0.1" class="yield-input" data-row="${rIdx}" data-obj="${o}" value="${val}" placeholder="Enter..." /></td>`;
    });
    tbody += `</tr>`;
  });
  tbody += `</tbody>`;
  tbl.innerHTML = thead + tbody;
}

function renderAnalytics(camp) {
  const hasHistory = camp.num_observations > 0;
  document.getElementById("analytics-empty").classList.toggle("hidden", hasHistory);
  document.getElementById("analytics-workspace").classList.toggle("hidden", !hasHistory);
  if (!hasHistory) return;

  const firstObj = camp.spec.objectives[0].name;
  const latestRound = camp.round_summary[camp.round_summary.length - 1];
  const bestVal = latestRound[`cumulative_best_${firstObj}`];

  document.getElementById("kpi-grid").innerHTML = `
    <div class="kpi-card">
      <div class="kpi-label">Completed Rounds</div>
      <div class="kpi-val">${camp.current_round}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Reactions Tested</div>
      <div class="kpi-val">${camp.num_observations} <span class="muted-small">/ ${camp.space_summary.feasible_pool_size}</span></div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Best ${firstObj}</div>
      <div class="kpi-val" style="color:#16a34a">${Number(bestVal).toFixed(1)}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Campaign Status</div>
      <div class="kpi-val" style="font-size:18px;margin-top:11px">${camp.is_converged ? "✅ Target Met" : "🔄 Exploring"}</div>
    </div>
  `;

  // Simple SVG Optimization Trajectory Chart
  const chartBox = document.getElementById("progress-chart");
  const pts = camp.round_summary.map((r) => ({
    r: r.round,
    y: Number(r[`cumulative_best_${firstObj}`]),
  }));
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
  chartBox.innerHTML = `
    <svg viewBox="0 0 ${w} ${h}" style="width:100%;height:160px;background:#f8fafc;border-radius:8px;border:1px solid #e2e8f0">
      <polyline fill="none" stroke="#2563eb" stroke-width="3" points="${poly}" />
      ${circles}
    </svg>
  `;

  // Parameter Importance Bars
  const impBox = document.getElementById("importance-bars");
  if (camp.parameter_importance && camp.parameter_importance.length) {
    impBox.innerHTML = camp.parameter_importance
      .map(
        (row) => `
      <div class="importance-row">
        <div style="display:flex;justify-content:space-between;font-size:13px;font-weight:600">
          <span>${row.parameter}</span>
          <span>${(row.importance * 100).toFixed(1)}%</span>
        </div>
        <div class="importance-bar-track">
          <div class="importance-bar-fill" style="width:${Math.max(3, row.importance * 100)}%"></div>
        </div>
      </div>`
      )
      .join("");
  } else {
    impBox.innerHTML = `<p class="muted">At least 4 measured reactions are needed to compute parameter importance.</p>`;
  }

  renderGenericTable("round-summary-table", camp.round_summary);
  renderGenericTable("best-experiments-table", camp.best_experiments);
  renderGenericTable("history-table", camp.history);
}

function renderGenericTable(tableId, records) {
  const el = document.getElementById(tableId);
  if (!records || !records.length) {
    el.innerHTML = "";
    return;
  }
  const cols = Object.keys(records[0]);
  const head = `<thead><tr>${cols.map((c) => `<th>${c}</th>`).join("")}</tr></thead>`;
  const body = `<tbody>${records
    .map((r) => `<tr>${cols.map((c) => `<td>${r[c] ?? "—"}</td>`).join("")}</tr>`)
    .join("")}</tbody>`;
  el.innerHTML = head + body;
}

// --- Event Bindings ---
async function initApp() {
  const res = await fetch("/api/presets");
  const data = await res.json();
  state.presets = data.reagent_presets;
  state.templates = data.starter_templates;

  const tplSelect = document.getElementById("template-select");
  tplSelect.innerHTML = Object.entries(state.templates)
    .map(([k, v]) => `<option value="${k}">${v.label}</option>`)
    .join("");
  tplSelect.value = "cn_cross_coupling";
  tplSelect.addEventListener("change", (e) => loadTemplateIntoDraft(e.target.value));
  loadTemplateIntoDraft("cn_cross_coupling");

  document.querySelectorAll(".step-tab").forEach((btn) => {
    btn.addEventListener("click", () => switchTab(btn.dataset.tab));
  });

  document.getElementById("btn-new-campaign").addEventListener("click", () => {
    switchTab("setup");
  });

  document.getElementById("btn-add-chem-param").addEventListener("click", () => {
    state.draftSpec.parameters.push({
      name: `reagent_${state.draftSpec.parameters.length + 1}`,
      kind: "chemical",
      role: "reagent",
      items: [
        { name: "THF", smiles: "C1CCOC1" },
        { name: "Toluene", smiles: "Cc1ccccc1" },
      ],
    });
    renderSetupBuilder();
  });

  document.getElementById("btn-add-num-param").addEventListener("click", () => {
    state.draftSpec.parameters.push({
      name: `condition_${state.draftSpec.parameters.length + 1}`,
      kind: "numerical",
      unit: "",
      values: [1.0, 2.0, 3.0],
    });
    renderSetupBuilder();
  });

  document.getElementById("btn-add-objective").addEventListener("click", () => {
    state.draftSpec.objectives.push({
      name: "selectivity_pct",
      direction: "maximize",
      low: 0,
      high: 100,
      target_threshold: 95,
    });
    renderSetupBuilder();
  });

  document.getElementById("btn-build-campaign").addEventListener("click", async () => {
    state.draftSpec.name = document.getElementById("camp-name").value.trim() || "my_campaign";
    state.draftSpec.plate_format = parseInt(document.getElementById("plate-format").value, 10);
    state.draftSpec.batch_size = parseInt(document.getElementById("batch-size").value, 10);

    showLoading("Encoding SMILES with RDKit & designing Round 1 diverse HTE plate...");
    try {
      const r = await fetch("/api/campaigns", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(state.draftSpec),
      });
      const out = await r.json();
      if (!r.ok) throw new Error(out.error || "Failed to create campaign");
      state.activeCampaign = out;
      state.selectedWellIndex = 0;
      renderActiveCampaign();
      await refreshSidebarList();
      switchTab("plate");
    } catch (err) {
      showAlert(err.message);
    } finally {
      hideLoading();
    }
  });

  document.getElementById("btn-demo-fill").addEventListener("click", () => {
    if (!state.activeCampaign) return;
    document.querySelectorAll(".yield-input").forEach((inp) => {
      const rIdx = parseInt(inp.dataset.row, 10);
      const row = state.activeCampaign.pending_plate[rIdx];
      // Deterministic realistic demo yield biased toward bulky ligands / later rounds
      const baseBoost = state.activeCampaign.current_round * 9;
      const hash = JSON.stringify(row).split("").reduce((a, c) => a + c.charCodeAt(0), 0);
      const sim = Math.min(98.5, Math.max(18.0, 42 + baseBoost + (hash % 45) + Math.random() * 6));
      inp.value = sim.toFixed(1);
    });
  });

  document.getElementById("btn-submit-yields").addEventListener("click", async () => {
    if (!state.activeCampaign) return;
    const rows = JSON.parse(JSON.stringify(state.activeCampaign.pending_plate));
    document.querySelectorAll(".yield-input").forEach((inp) => {
      const rIdx = parseInt(inp.dataset.row, 10);
      const obj = inp.dataset.obj;
      rows[rIdx][obj] = inp.value === "" ? null : parseFloat(inp.value);
    });

    showLoading("Training BoTorch Gaussian Process & computing next HTE plate...");
    try {
      const r = await fetch(`/api/campaigns/${state.activeCampaign.slug}/observe_table`, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ rows }),
      });
      const out = await r.json();
      if (!r.ok) throw new Error(out.error || "Failed to submit yields");
      state.activeCampaign = out;
      state.selectedWellIndex = 0;
      renderActiveCampaign();
      await refreshSidebarList();
    } catch (err) {
      showAlert(err.message);
    } finally {
      hideLoading();
    }
  });

  document.getElementById("file-upload-plate").addEventListener("change", async (e) => {
    const file = e.target.files[0];
    if (!file || !state.activeCampaign) return;
    const fd = new FormData();
    fd.append("file", file);

    showLoading("Importing Excel plate & training BoTorch Gaussian Process...");
    try {
      const r = await fetch(`/api/campaigns/${state.activeCampaign.slug}/upload_plate`, {
        method: "POST",
        body: fd,
      });
      const out = await r.json();
      if (!r.ok) throw new Error(out.error || "Failed to import plate");
      state.activeCampaign = out;
      state.selectedWellIndex = 0;
      renderActiveCampaign();
      await refreshSidebarList();
    } catch (err) {
      showAlert(err.message);
    } finally {
      e.target.value = "";
      hideLoading();
    }
  });

  await refreshSidebarList();
}

window.addEventListener("DOMContentLoaded", initApp);
