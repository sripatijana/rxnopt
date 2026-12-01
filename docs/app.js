/* Static GitHub Pages UI Controller for RxnOpt Studio */

const STORAGE_KEY = "rxnopt_studio_campaigns_v2";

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

function escapeAttr(val) {
  return String(val ?? "")
    .replace(/&/g, "&amp;")
    .replace(/"/g, "&quot;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;");
}

function loadSavedCampaigns() {
  try {
    const raw = localStorage.getItem(STORAGE_KEY) || localStorage.getItem("rxnopt_studio_campaigns_v1");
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

function updateLiveSolventVolBanner() {
  const spec = uiState.draftSpec;
  if (!spec) return;
  const subMmol = parseFloat(document.getElementById("sub-mmol").value) || 0.10;
  const concM = parseFloat(document.getElementById("def-conc-m").value) || 0.10;
  spec.substrate_mmol = subMmol;
  spec.default_concentration_m = concM;
  spec.default_time_h = parseFloat(document.getElementById("def-time-h").value) || 18.0;
  spec.default_temperature_c = parseFloat(document.getElementById("def-temp-c").value) || 60.0;

  const volUl = concM > 0 ? (subMmol / concM) * 1000.0 : 0;
  const hint = document.getElementById("live-solvent-vol-hint");
  if (hint) {
    hint.textContent = `Solvent Vol: ${volUl.toFixed(1)} µL (${(volUl / 1000.0).toFixed(3)} mL)/well`;
  }
}

function formatMassPreview(mw, loadingRaw, loadingUnit, subMmol) {
  const vals = RxnOptEngine.parseNumericList(loadingRaw);
  const firstLoad = vals.length ? vals[0] : 1.0;
  const eq = loadingUnit === "mol%" ? firstLoad / 100.0 : firstLoad;
  const mmol = subMmol * eq;
  if (mw !== null && Number.isFinite(mw)) {
    const mg = mmol * mw;
    return `MW ${mw.toFixed(1)} • ${mmol.toFixed(3)} mmol (${mg.toFixed(2)} mg)`;
  }
  return `${mmol.toFixed(3)} mmol @ ${firstLoad} ${loadingUnit}`;
}

// --- Step 1 Builder ---
function loadTemplateIntoDraft(key) {
  const tpl = RxnOptEngine.STARTER_TEMPLATES[key];
  if (!tpl) return;
  uiState.draftSpec = JSON.parse(JSON.stringify(tpl));
  renderSetupBuilder();
}

function renderSubstratesBuilder(spec) {
  const sWrap = document.getElementById("substrates-container");
  sWrap.innerHTML = "";
  if (!Array.isArray(spec.substrates)) spec.substrates = [];
  const subMmol = Number(spec.substrate_mmol) || 0.10;

  if (!spec.substrates.length) {
    sWrap.innerHTML = `<div class="muted-small">No fixed substrates listed yet. Click "+ Add Substrate / Reactant" to record starting materials and equivalents.</div>`;
    return;
  }

  spec.substrates.forEach((sub, sIdx) => {
    const row = document.createElement("div");
    row.className = "substrate-row";
    const roleOptions = RxnOptEngine.SUBSTRATE_ROLES.map(
      (r) => `<option value="${r.value}" ${sub.role === r.value ? "selected" : ""}>${r.label}</option>`
    ).join("");

    row.innerHTML = `
      <div>
        <label>Substrate / Component Name</label>
        <input type="text" class="input s-name" value="${escapeAttr(sub.name)}" placeholder="e.g. Benzaldehyde 1a" />
      </div>
      <div>
        <label>Role</label>
        <select class="input s-role">${roleOptions}</select>
      </div>
      <div>
        <label>SMILES <span class="s-mw-badge muted-small"></span></label>
        <input type="text" class="input s-smiles" value="${escapeAttr(sub.smiles)}" placeholder="Paste SMILES..." />
      </div>
      <div>
        <label>Loading (or comma-sep)</label>
        <input type="text" class="input s-loading" value="${escapeAttr(sub.loading ?? "1.0")}" placeholder="1.0 or 1.0, 1.5" />
      </div>
      <div>
        <label>Unit</label>
        <select class="input s-unit">
          <option value="equiv" ${sub.loading_unit !== "mol%" ? "selected" : ""}>equiv</option>
          <option value="mol%" ${sub.loading_unit === "mol%" ? "selected" : ""}>mol%</option>
        </select>
      </div>
      <div>
        <label>Stock M (opt.)</label>
        <input type="number" step="0.01" class="input s-stock" value="${escapeAttr(sub.stock_molarity_m ?? "")}" placeholder="Neat/Solid" />
      </div>
      <div class="sub-mol-mini"></div>
      <div>
        <button class="btn-danger-sm s-del" title="Remove">&times;</button>
      </div>
    `;

    const mini = row.querySelector(".sub-mol-mini");
    const badge = row.querySelector(".s-mw-badge");
    const refreshSubMol = () => {
      const res = RxnOptEngine.renderMoleculeSVG(sub.smiles, 125, 68);
      if (res.valid) {
        mini.classList.remove("invalid");
        mini.innerHTML = res.svg;
        badge.textContent = `(${formatMassPreview(res.mw, sub.loading, sub.loading_unit || "equiv", Number(spec.substrate_mmol) || subMmol)})`;
      } else {
        mini.classList.add("invalid");
        mini.textContent = "Invalid SMILES";
        badge.textContent = "";
      }
    };
    refreshSubMol();

    row.querySelector(".s-name").addEventListener("input", (e) => (sub.name = e.target.value));
    row.querySelector(".s-role").addEventListener("change", (e) => {
      sub.role = e.target.value;
      const rMeta = RxnOptEngine.SUBSTRATE_ROLES.find((x) => x.value === sub.role);
      if (rMeta) {
        sub.loading_unit = rMeta.defaultUnit;
        sub.loading = rMeta.defaultLoading;
        renderSetupBuilder();
      }
    });
    row.querySelector(".s-smiles").addEventListener("input", (e) => {
      sub.smiles = e.target.value;
      refreshSubMol();
    });
    row.querySelector(".s-loading").addEventListener("input", (e) => {
      sub.loading = e.target.value;
      refreshSubMol();
    });
    row.querySelector(".s-unit").addEventListener("change", (e) => {
      sub.loading_unit = e.target.value;
      refreshSubMol();
    });
    row.querySelector(".s-stock").addEventListener("input", (e) => (sub.stock_molarity_m = e.target.value));
    row.querySelector(".s-del").addEventListener("click", () => {
      spec.substrates.splice(sIdx, 1);
      renderSetupBuilder();
    });

    sWrap.appendChild(row);
  });
}

function renderSetupBuilder() {
  const spec = uiState.draftSpec;
  if (!spec) return;

  document.getElementById("camp-name").value = spec.name || "my_reaction_campaign";
  document.getElementById("plate-format").value = String(spec.plate_format || 24);
  document.getElementById("batch-size").value = spec.batch_size || 12;
  document.getElementById("sub-mmol").value = spec.substrate_mmol ?? 0.10;
  document.getElementById("def-conc-m").value = spec.default_concentration_m ?? 0.10;
  document.getElementById("def-time-h").value = spec.default_time_h ?? 18.0;
  document.getElementById("def-temp-c").value = spec.default_temperature_c ?? 60.0;
  updateLiveSolventVolBanner();

  renderSubstratesBuilder(spec);

  const pWrap = document.getElementById("parameters-container");
  pWrap.innerHTML = "";
  const subMmol = Number(spec.substrate_mmol) || 0.10;

  spec.parameters.forEach((param, pIdx) => {
    const card = document.createElement("div");
    card.className = `param-card ${param.kind === "numerical" ? "numerical" : ""}`;

    if (param.kind === "chemical") {
      if (!param.role) {
        param.role = String(param.name).toLowerCase().includes("solv")
          ? "solvent"
          : String(param.name).toLowerCase().includes("base")
          ? "base"
          : "catalyst";
      }
      if (param.loading === undefined) {
        param.loading = param.role === "solvent" ? "" : param.role === "base" ? "1.5" : "5.0";
      }
      if (!param.loading_unit) {
        param.loading_unit = param.role === "solvent" ? "vol" : param.role === "base" || param.role === "reactant" || param.role === "additive" ? "equiv" : "mol%";
      }

      const roleOpts = RxnOptEngine.CHEMICAL_ROLES.map(
        (r) => `<option value="${r.value}" ${param.role === r.value ? "selected" : ""}>${r.label}</option>`
      ).join("");

      const presetOptions = Object.keys(RxnOptEngine.REAGENT_PRESETS)
        .map((k) => `<option value="${k}">+ Load preset: ${k.replace(/_/g, " ")}</option>`)
        .join("");

      const isSolvent = param.role === "solvent";
      const multiLoadVals = RxnOptEngine.parseNumericList(param.loading);
      const multiHint =
        !isSolvent && multiLoadVals.length > 1
          ? `<span class="calc-pill-blue">BO Variable: screens [${multiLoadVals.join(", ")}] ${param.loading_unit}</span>`
          : "";

      card.innerHTML = `
        <div class="param-top-bar">
          <div class="param-top-fields">
            <div style="min-width:170px;flex:1">
              <label>Parameter Name</label>
              <input type="text" class="input param-name-input" value="${escapeAttr(param.name)}" />
            </div>
            <div style="min-width:190px">
              <label>Component Role</label>
              <select class="input param-role-select">${roleOpts}</select>
            </div>
            <div style="min-width:200px">
              <label>Quick-Add Common Reagents</label>
              <select class="input preset-loader">
                <option value="">Select a reagent library...</option>
                ${presetOptions}
              </select>
            </div>
            <button class="btn btn-secondary btn-add-reagent">+ Add Molecule</button>
          </div>
          <button class="btn-danger-sm btn-del-param">Remove</button>
        </div>
        ${
          isSolvent
            ? `<div class="stoich-subbar"><span class="calc-pill">Solvent volume (µL &amp; mL) is automatically computed per well from Scale (${subMmol} mmol) &divide; Concentration (M).</span></div>`
            : `<div class="stoich-subbar">
                <div style="min-width:230px;flex:1">
                  <label>Stoichiometry / Loading <span class="muted-small">(single e.g. 5.0, or comma-sep e.g. 2.5, 5.0, 10.0 to optimize)</span></label>
                  <input type="text" class="input param-loading-input" value="${escapeAttr(param.loading)}" placeholder="e.g. 5.0 or 2.5, 5.0, 10.0" />
                </div>
                <div style="width:115px">
                  <label>Unit</label>
                  <select class="input param-unit-select">
                    <option value="mol%" ${param.loading_unit === "mol%" ? "selected" : ""}>mol%</option>
                    <option value="equiv" ${param.loading_unit === "equiv" ? "selected" : ""}>equiv</option>
                  </select>
                </div>
                <div style="width:165px">
                  <label>Stock Solution (M, opt.)</label>
                  <input type="number" step="0.01" class="input param-stock-input" value="${escapeAttr(param.stock_molarity_m ?? "")}" placeholder="Solid / Neat" />
                </div>
                <div>${multiHint}</div>
              </div>`
        }
        <div class="reagent-grid"></div>
      `;

      card.querySelector(".param-name-input").addEventListener("input", (e) => (param.name = e.target.value));
      card.querySelector(".param-role-select").addEventListener("change", (e) => {
        param.role = e.target.value;
        const rDef = RxnOptEngine.CHEMICAL_ROLES.find((r) => r.value === param.role);
        if (rDef) {
          param.loading_unit = rDef.defaultUnit;
          param.loading = rDef.defaultLoading;
        }
        renderSetupBuilder();
      });
      if (!isSolvent) {
        card.querySelector(".param-loading-input").addEventListener("change", (e) => {
          param.loading = e.target.value;
          renderSetupBuilder();
        });
        card.querySelector(".param-unit-select").addEventListener("change", (e) => {
          param.loading_unit = e.target.value;
          renderSetupBuilder();
        });
        card.querySelector(".param-stock-input").addEventListener("input", (e) => {
          param.stock_molarity_m = e.target.value;
        });
      }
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
            <input type="text" class="input r-name" placeholder="Short name (e.g. Et3N)" value="${escapeAttr(item.name)}" />
            <button class="btn-danger-sm r-del" title="Delete">&times;</button>
          </div>
          <input type="text" class="input r-smiles" placeholder="Paste SMILES string..." value="${escapeAttr(item.smiles)}" />
          <div class="mol-preview"></div>
          <div class="mol-meta-line"></div>
        `;
        const preview = rCard.querySelector(".mol-preview");
        const metaLine = rCard.querySelector(".mol-meta-line");
        const updateMol = (smi) => {
          const res = RxnOptEngine.renderMoleculeSVG(smi);
          if (res.valid) {
            preview.classList.remove("invalid");
            preview.innerHTML = res.svg;
            if (isSolvent) {
              metaLine.textContent = res.mw ? `MW ${res.mw.toFixed(2)} g/mol` : "Solvent";
            } else {
              metaLine.textContent = formatMassPreview(res.mw, param.loading, param.loading_unit, subMmol);
            }
          } else {
            preview.classList.add("invalid");
            preview.textContent = "Invalid SMILES";
            metaLine.textContent = "";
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
      const presetList = Object.entries(RxnOptEngine.NUMERICAL_CONDITION_PRESETS)
        .map(([k, v]) => `<option value="${k}" ${param.name === v.name ? "selected" : ""}>${v.label}</option>`)
        .join("");

      const nmLow = String(param.name || "").toLowerCase();
      const isConcParam =
        nmLow === "concentration_m" ||
        nmLow.startsWith("concentration") ||
        (String(param.unit || "").trim() === "M" && nmLow.includes("conc"));
      let concVolPreviewHtml = "";
      if (isConcParam) {
        const cVals = RxnOptEngine.parseNumericList(param.values);
        if (cVals.length) {
          const mapStr = cVals
            .map((c) => `${c} M → ${((subMmol / c) * 1000.0).toFixed(0)} µL (${(subMmol / c).toFixed(2)} mL)`)
            .join("  |  ");
          concVolPreviewHtml = `<div class="mt-8"><span class="calc-pill">Auto Solvent Volumes @ ${subMmol} mmol scale: ${mapStr}</span></div>`;
        }
      }

      card.innerHTML = `
        <div class="param-top-bar" style="margin-bottom:0">
          <div class="param-top-fields">
            <div style="min-width:205px">
              <label>Condition Type Preset</label>
              <select class="input num-preset-inline">
                <option value="">Custom Numerical Parameter</option>
                ${presetList}
              </select>
            </div>
            <div style="flex:1;min-width:165px">
              <label>Parameter Column Name</label>
              <input type="text" class="input num-name" value="${escapeAttr(param.name)}" />
            </div>
            <div style="flex:1.4;min-width:200px">
              <label>Values to Screen (comma-separated)</label>
              <input type="text" class="input num-vals" value="${escapeAttr(valsStr)}" placeholder="e.g. 0.05, 0.10, 0.20" />
            </div>
            <div style="width:105px">
              <label>Unit</label>
              <input type="text" class="input num-unit" value="${escapeAttr(param.unit || "")}" placeholder="°C, h, M, mol%" />
            </div>
          </div>
          <button class="btn-danger-sm btn-del-param">Remove</button>
        </div>
        ${concVolPreviewHtml}
      `;
      card.querySelector(".num-preset-inline").addEventListener("change", (e) => {
        const chosen = RxnOptEngine.NUMERICAL_CONDITION_PRESETS[e.target.value];
        if (chosen) {
          param.name = chosen.name;
          param.unit = chosen.unit;
          param.values = chosen.values.slice();
          renderSetupBuilder();
        }
      });
      card.querySelector(".num-name").addEventListener("input", (e) => (param.name = e.target.value));
      card.querySelector(".num-vals").addEventListener("change", (e) => {
        param.values = e.target.value;
        renderSetupBuilder();
      });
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
        <input type="text" class="input o-name" value="${escapeAttr(obj.name)}" />
      </div>
      <div>
        <label>Goal</label>
        <select class="input o-dir">
          <option value="maximize" ${obj.direction === "maximize" ? "selected" : ""}>Maximize (e.g. Yield, % ee)</option>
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
        <div class="campaign-item-title">${escapeAttr(c.spec.name)}</div>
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

  // Ensure older saved plates also carry computed solvent_volume_uL
  camp.pendingPlate = camp.pendingPlate.map((r) => RxnOptEngine.enrichWellWithStoichiometryAndVolumes(r, camp.spec));

  const { space, analytics } = recomputeCampaignView(camp);
  const nextRound = camp.currentRound + 1;
  const pFormat = camp.spec.plate_format || 24;
  const dims = RxnOptEngine.PLATE_DIMS[pFormat] || RxnOptEngine.PLATE_DIMS[24];

  const badge = document.getElementById("active-campaign-badge");
  badge.textContent = `${camp.spec.name} (${space.totalCombos.toLocaleString()} combinations • ${camp.spec.substrate_mmol || 0.1} mmol scale)`;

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
  renderPendingTable(camp, space);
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
        const volTxt = hit.row.solvent_volume_uL != null ? `${Number(hit.row.solvent_volume_uL).toFixed(0)}µL` : "";
        cell.innerHTML = `<div>${wId}</div><div class="well-pred">${
          pv != null ? `~${Number(pv).toFixed(0)}%` : volTxt
        }</div>`;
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

  const recipe = RxnOptEngine.computeWellRecipe(well, camp.spec);
  const condBadges = [];
  if (well.temperature_c !== undefined) condBadges.push(`Temp: ${well.temperature_c} °C`);
  if (well.time_h !== undefined) condBadges.push(`Time: ${well.time_h} h`);
  if (well.concentration_m !== undefined) condBadges.push(`Conc: ${well.concentration_m} M`);
  if (well.solvent_volume_uL !== undefined) {
    condBadges.push(`Solvent Vol: ${well.solvent_volume_uL} µL (${well.solvent_volume_mL} mL)`);
  }

  const predLines = camp.spec.objectives
    .map((o) => {
      const m = well[`pred_${o.name}_mean`];
      const s = well[`pred_${o.name}_std`];
      return m != null ? `<span class="calc-pill-blue">GP Pred ${o.name}: ${Number(m).toFixed(1)} &plusmn; ${Number(s).toFixed(1)}</span>` : "";
    })
    .filter(Boolean)
    .join(" ");

  const recipeRowsHtml = recipe
    .map((it) => {
      const amt =
        it.volume_uL !== null
          ? `<strong>${it.volume_uL} µL</strong>`
          : it.mass_mg !== null
          ? `<strong>${it.mass_mg} mg</strong> (${it.mmol} mmol)`
          : it.mmol !== null
          ? `${it.mmol} mmol`
          : "—";
      return `<tr>
        <td>${escapeAttr(it.parameter)}</td>
        <td><strong>${escapeAttr(it.reagent)}</strong></td>
        <td>${escapeAttr(it.loading)}</td>
        <td>${amt}</td>
      </tr>`;
    })
    .join("");

  box.innerHTML = `
    <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px">
      <div style="font-weight:700;font-size:15px;color:#1d4ed8">Well ${well.well_id} (${well.substrate_mmol || camp.spec.substrate_mmol || 0.1} mmol scale)</div>
      <div>${predLines}</div>
    </div>
    <div style="margin:8px 0;display:flex;gap:6px;flex-wrap:wrap">
      ${condBadges.map((b) => `<span class="calc-pill">${b}</span>`).join("")}
    </div>
    <table class="recipe-mini-table">
      <thead><tr><th>Role / Param</th><th>Component</th><th>Loading</th><th>Per-Well Amount</th></tr></thead>
      <tbody>${recipeRowsHtml}</tbody>
    </table>
    <div class="inspector-mols"></div>
  `;

  const molWrap = box.querySelector(".inspector-mols");
  recipe.forEach((it) => {
    if (it.smiles) {
      const res = RxnOptEngine.renderMoleculeSVG(it.smiles, 140, 82);
      if (res.valid) {
        const card = document.createElement("div");
        card.className = "inspector-mol-card";
        card.innerHTML = `<div style="font-size:10.5px;font-weight:700">${escapeAttr(it.reagent)} (${escapeAttr(it.loading)})</div><div>${res.svg}</div>`;
        molWrap.appendChild(card);
      }
    }
  });
}

function getColumnLabel(paramName, spec) {
  const p = (spec.parameters || []).find((x) => x.name === paramName);
  if (p) {
    if (p.kind === "chemical" && p.role !== "solvent") {
      const vals = RxnOptEngine.parseNumericList(p.loading);
      if (vals.length === 1) return `${p.name} (${vals[0]} ${p.loading_unit || "equiv"})`;
      return p.name;
    }
    if (p.kind === "numerical" && p.unit) return `${p.name} (${p.unit})`;
  }
  return paramName;
}

function renderPendingTable(camp, space) {
  const tbl = document.getElementById("pending-plate-table");
  const effParams = (space.effectiveParameters || camp.spec.parameters).map((p) => p.name);
  const extraComputedCols = [];
  if (!effParams.some((n) => n.toLowerCase().startsWith("time"))) extraComputedCols.push("time_h");
  if (!effParams.some((n) => n.toLowerCase().startsWith("conc"))) extraComputedCols.push("concentration_m");
  extraComputedCols.push("solvent_volume_uL");
  if (camp.pendingPlate.length && "makeup_solvent_uL" in camp.pendingPlate[0]) {
    extraComputedCols.push("makeup_solvent_uL");
  }

  const objs = camp.spec.objectives.map((o) => o.name);
  const hasPreds = camp.pendingPlate.length > 0 && `pred_${objs[0]}_mean` in camp.pendingPlate[0];

  let thead = `<thead><tr><th>Well</th>`;
  effParams.forEach((p) => (thead += `<th>${escapeAttr(getColumnLabel(p, camp.spec))}</th>`));
  extraComputedCols.forEach((c) => {
    const nice =
      c === "solvent_volume_uL"
        ? "Solvent Vol (µL)"
        : c === "makeup_solvent_uL"
        ? "Makeup Solv (µL)"
        : c === "time_h"
        ? "time_h (h)"
        : c === "concentration_m"
        ? "conc (M)"
        : c;
    thead += `<th>${nice}</th>`;
  });
  if (hasPreds) objs.forEach((o) => (thead += `<th>GP Pred ${escapeAttr(o)}</th>`));
  objs.forEach((o) => (thead += `<th>Measured ${escapeAttr(o)} *</th>`));
  thead += `</tr></thead><tbody>`;

  camp.pendingPlate.forEach((row, rIdx) => {
    thead += `<tr><td><strong>${row.well_id}</strong></td>`;
    effParams.forEach((p) => (thead += `<td>${row[p] ?? "—"}</td>`));
    extraComputedCols.forEach((c) => (thead += `<td><strong>${row[c] ?? "—"}</strong></td>`));
    if (hasPreds) {
      objs.forEach((o) => {
        const m = row[`pred_${o}_mean`], s = row[`pred_${o}_std`];
        thead += `<td class="muted">${m != null ? `${Number(m).toFixed(1)} ± ${Number(s).toFixed(1)}` : "—"}</td>`;
      });
    }
    objs.forEach((o) => {
      const v = row[o] != null ? row[o] : "";
      thead += `<td><input type="number" step="0.1" class="yield-input" data-row="${rIdx}" data-obj="${escapeAttr(o)}" value="${v}" placeholder="Enter..." /></td>`;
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
    <div class="kpi-card"><div class="kpi-label">Reactions Tested</div><div class="kpi-val">${camp.history.length} <span class="muted-small">/ ${space.totalCombos.toLocaleString()}</span></div></div>
    <div class="kpi-card"><div class="kpi-label">Best ${escapeAttr(firstObj)}</div><div class="kpi-val" style="color:#16a34a">${Number(bestVal).toFixed(1)}</div></div>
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
          <span>${escapeAttr(row.parameter)}</span><span>${(row.importance * 100).toFixed(1)}%</span>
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
    `<thead><tr>${cols.map((c) => `<th>${escapeAttr(c)}</th>`).join("")}</tr></thead>` +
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
  const effParams = RxnOptEngine.getEffectiveParameters(camp.spec).map((p) => p.name);
  const byWell = new Map(camp.pendingPlate.map((r) => [r.well_id, r]));
  const gridAoA = [["Row \\ Col", ...Array.from({ length: dims.cols }, (_, i) => String(i + 1).padStart(2, "0"))]];
  for (let r = 0; r < dims.rows; r++) {
    const rLet = String.fromCharCode(65 + r);
    const rowArr = [rLet];
    for (let c = 1; c <= dims.cols; c++) {
      const hit = byWell.get(`${rLet}${String(c).padStart(2, "0")}`);
      rowArr.push(
        hit
          ? effParams.map((p) => hit[p]).join(" | ") + ` | ${hit.solvent_volume_uL} µL`
          : ""
      );
    }
    gridAoA.push(rowArr);
  }
  XLSX.utils.book_append_sheet(wb, XLSX.utils.aoa_to_sheet(gridAoA), "visual_plate_map");

  // Bench weighing & liquid dispensing recipe per well
  const weighingRows = [];
  camp.pendingPlate.forEach((well) => {
    const recipe = RxnOptEngine.computeWellRecipe(well, camp.spec);
    recipe.forEach((item) => {
      weighingRows.push({
        well_id: well.well_id,
        category: item.category,
        parameter: item.parameter,
        reagent: item.reagent,
        loading: item.loading,
        mmol: item.mmol,
        mw_g_mol: item.mw,
        mass_mg: item.mass_mg,
        volume_uL: item.volume_uL,
      });
    });
  });
  if (weighingRows.length) {
    XLSX.utils.book_append_sheet(wb, XLSX.utils.json_to_sheet(weighingRows), "bench_weighing_sheet");
  }

  // Reagent count & total plate consumption summary
  const summaryMap = new Map();
  weighingRows.forEach((w) => {
    const key = `${w.parameter}||${w.reagent}`;
    if (!summaryMap.has(key)) {
      summaryMap.set(key, {
        parameter: w.parameter,
        reagent: w.reagent,
        well_count: 0,
        total_mmol: 0,
        total_mass_mg: 0,
        total_volume_uL: 0,
      });
    }
    const acc = summaryMap.get(key);
    acc.well_count += 1;
    if (w.mmol != null) acc.total_mmol = Number((acc.total_mmol + w.mmol).toFixed(4));
    if (w.mass_mg != null) acc.total_mass_mg = Number((acc.total_mass_mg + w.mass_mg).toFixed(2));
    if (w.volume_uL != null) acc.total_volume_uL = Number((acc.total_volume_uL + w.volume_uL).toFixed(1));
  });
  XLSX.utils.book_append_sheet(wb, XLSX.utils.json_to_sheet(Array.from(summaryMap.values())), "reagent_summary");

  XLSX.writeFile(wb, `${uiState.activeSlug}_round_${camp.currentRound + 1}_plate.xlsx`);
}

function ingestCompletedRowsAndAdvance(rawRows) {
  const camp = uiState.campaigns[uiState.activeSlug];
  if (!camp) return;
  const objCols = camp.spec.objectives.map((o) => o.name);
  const effParams = RxnOptEngine.getEffectiveParameters(camp.spec);

  const valid = rawRows.filter((r) =>
    objCols.every((c) => r[c] !== null && r[c] !== "" && r[c] !== undefined && Number.isFinite(Number(r[c])))
  );
  if (!valid.length) {
    throw new Error(`Please enter numeric values for [${objCols.join(", ")}] in at least one well.`);
  }

  const nextR = camp.currentRound + 1;
  valid.forEach((r) => {
    const enriched = RxnOptEngine.enrichWellWithStoichiometryAndVolumes(r, camp.spec);
    const clean = { round: nextR, well_id: r.well_id || "" };
    effParams.forEach((pSpec) => {
      const p = pSpec.name;
      clean[p] = pSpec.kind === "numerical" ? Number(enriched[p]) : String(enriched[p]);
    });
    clean.solvent_volume_uL = enriched.solvent_volume_uL;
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
    camp.spec.plate_format || 24,
    camp.spec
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

  ["sub-mmol", "def-conc-m", "def-time-h", "def-temp-c"].forEach((id) => {
    document.getElementById(id).addEventListener("change", () => {
      updateLiveSolventVolBanner();
      renderSetupBuilder();
    });
    document.getElementById(id).addEventListener("input", updateLiveSolventVolBanner);
  });

  document.querySelectorAll(".step-tab").forEach((btn) => {
    btn.addEventListener("click", () => switchTab(btn.dataset.tab));
  });

  document.getElementById("btn-new-campaign").addEventListener("click", () => switchTab("setup"));

  document.getElementById("btn-add-substrate").addEventListener("click", () => {
    if (!Array.isArray(uiState.draftSpec.substrates)) uiState.draftSpec.substrates = [];
    const idx = uiState.draftSpec.substrates.length + 1;
    uiState.draftSpec.substrates.push({
      name: `Substrate_${idx}`,
      role: idx === 1 ? "limiting_substrate" : "reactant_partner",
      smiles: "O=Cc1ccccc1",
      loading: idx === 1 ? "1.0" : "1.5",
      loading_unit: "equiv",
      stock_molarity_m: "",
    });
    renderSetupBuilder();
  });

  document.getElementById("btn-add-chem-param").addEventListener("click", () => {
    uiState.draftSpec.parameters.push({
      name: `additive_${uiState.draftSpec.parameters.length + 1}`,
      kind: "chemical",
      role: "additive",
      loading: "1.0",
      loading_unit: "equiv",
      stock_molarity_m: "",
      items: [
        { name: "CsF", smiles: "[F-].[Cs+]" },
        { name: "LiCl", smiles: "[Cl-].[Li+]" },
      ],
    });
    renderSetupBuilder();
  });

  document.getElementById("btn-add-num-param").addEventListener("click", () => {
    const presetKey = document.getElementById("num-preset-select").value;
    const preset = RxnOptEngine.NUMERICAL_CONDITION_PRESETS[presetKey];
    if (preset) {
      const existingNames = new Set(uiState.draftSpec.parameters.map((p) => p.name));
      const finalName = existingNames.has(preset.name)
        ? `${preset.name}_${uiState.draftSpec.parameters.length + 1}`
        : preset.name;
      uiState.draftSpec.parameters.push({
        name: finalName,
        kind: "numerical",
        unit: preset.unit,
        values: preset.values.slice(),
      });
    } else {
      uiState.draftSpec.parameters.push({
        name: `condition_${uiState.draftSpec.parameters.length + 1}`,
        kind: "numerical",
        unit: "equiv",
        values: [1.0, 1.5, 2.0],
      });
    }
    renderSetupBuilder();
  });

  document.getElementById("btn-add-objective").addEventListener("click", () => {
    uiState.draftSpec.objectives.push({
      name: "ee_pct",
      direction: "maximize",
      low: 0,
      high: 100,
      target_threshold: 94,
    });
    renderSetupBuilder();
  });

  document.getElementById("btn-build-campaign").addEventListener("click", () => {
    showAlert("");
    showLoading("Encoding SMILES, calculating stoichiometry/solvent volumes & designing Round 1 HTE plate...");
    setTimeout(() => {
      try {
        updateLiveSolventVolBanner();
        uiState.draftSpec.name = document.getElementById("camp-name").value.trim() || "my_campaign";
        uiState.draftSpec.plate_format = parseInt(document.getElementById("plate-format").value, 10);
        uiState.draftSpec.batch_size = parseInt(document.getElementById("batch-size").value, 10);

        const slug = slugify(uiState.draftSpec.name);
        const specCopy = JSON.parse(JSON.stringify(uiState.draftSpec));
        const space = RxnOptEngine.buildReactionSpace(specCopy);
        const r1Raw = RxnOptEngine.proposeNextBatch(space, specCopy.objectives, [], specCopy.batch_size);
        const r1Plate = RxnOptEngine.formatPlateWells(
          r1Raw,
          specCopy.objectives,
          1,
          specCopy.plate_format,
          specCopy
        );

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
