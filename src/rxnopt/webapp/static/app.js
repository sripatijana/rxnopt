/* RxnOpt Chemist Studio Frontend Logic (Python/BoTorch Backend) */

const state = {
  presets: {},
  templates: {},
  chemicalRoles: [],
  substrateRoles: [],
  numPresets: {},
  draftSpec: null,
  activeCampaign: null,
  selectedWellIndex: 0,
  svgCache: new Map(),
};

function escapeAttr(val) {
  return String(val ?? "")
    .replace(/&/g, "&amp;")
    .replace(/"/g, "&quot;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;");
}

function parseNumericList(raw) {
  if (Array.isArray(raw)) {
    return raw.map((x) => parseFloat(String(x).trim())).filter((v) => Number.isFinite(v) && v > 0);
  }
  if (raw === null || raw === undefined || String(raw).trim() === "") return [];
  return String(raw)
    .split(",")
    .map((x) => parseFloat(x.trim()))
    .filter((v) => Number.isFinite(v) && v > 0);
}

function formatMassPreview(mw, loadingRaw, loadingUnit, subMmol) {
  const vals = parseNumericList(loadingRaw);
  const firstLoad = vals.length ? vals[0] : 1.0;
  const eq = loadingUnit === "mol%" ? firstLoad / 100.0 : firstLoad;
  const mmol = subMmol * eq;
  if (mw !== null && mw !== undefined && Number.isFinite(mw)) {
    const mg = mmol * mw;
    return `MW ${mw.toFixed(1)} • ${mmol.toFixed(3)} mmol (${mg.toFixed(2)} mg)`;
  }
  return `${mmol.toFixed(3)} mmol @ ${firstLoad} ${loadingUnit}`;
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

async function fetchMolSvg(smiles) {
  const clean = (smiles || "").trim();
  if (!clean) return { valid: false, svg: "", mw: null };
  if (state.svgCache.has(clean)) return state.svgCache.get(clean);
  const res = await fetch(`/api/mol_svg?smiles=${encodeURIComponent(clean)}`);
  const data = await res.json();
  state.svgCache.set(clean, data);
  return data;
}

function updateLiveSolventVolBanner() {
  const spec = state.draftSpec;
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

// --- Step 1: Reaction Space & Stoichiometry Builder ---
function loadTemplateIntoDraft(key) {
  const tpl = state.templates[key];
  if (!tpl) return;
  state.draftSpec = JSON.parse(JSON.stringify(tpl));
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
    const roleOptions = state.substrateRoles
      .map((r) => `<option value="${r.value}" ${sub.role === r.value ? "selected" : ""}>${r.label}</option>`)
      .join("");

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
      <div class="sub-mol-mini">Loading...</div>
      <div>
        <button class="btn-danger-sm s-del" title="Remove">&times;</button>
      </div>
    `;

    const mini = row.querySelector(".sub-mol-mini");
    const badge = row.querySelector(".s-mw-badge");
    const refreshSubMol = async () => {
      const res = await fetchMolSvg(sub.smiles);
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
      const rMeta = state.substrateRoles.find((x) => x.value === sub.role);
      if (rMeta) {
        sub.loading_unit = rMeta.defaultUnit;
        sub.loading = rMeta.defaultLoading;
        renderSetupBuilder();
      }
    });
    let deb = null;
    row.querySelector(".s-smiles").addEventListener("input", (e) => {
      sub.smiles = e.target.value;
      clearTimeout(deb);
      deb = setTimeout(refreshSubMol, 220);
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
  const spec = state.draftSpec;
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
        param.loading_unit =
          param.role === "solvent"
            ? "vol"
            : param.role === "base" || param.role === "reactant" || param.role === "additive"
            ? "equiv"
            : "mol%";
      }

      const roleOpts = state.chemicalRoles
        .map((r) => `<option value="${r.value}" ${param.role === r.value ? "selected" : ""}>${r.label}</option>`)
        .join("");

      const presetOptions = Object.keys(state.presets)
        .map((k) => `<option value="${k}">+ Load preset: ${k.replace(/_/g, " ")}</option>`)
        .join("");

      const isSolvent = param.role === "solvent";
      const multiLoadVals = parseNumericList(param.loading);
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
          <button class="btn-danger-sm btn-del-param" title="Remove parameter">Remove</button>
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

      card.querySelector(".param-name-input").addEventListener("input", (e) => {
        param.name = e.target.value;
      });
      card.querySelector(".param-role-select").addEventListener("change", (e) => {
        param.role = e.target.value;
        const rDef = state.chemicalRoles.find((r) => r.value === param.role);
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
            <input type="text" class="input r-name" placeholder="Short name (e.g. Et3N)" value="${escapeAttr(item.name)}" />
            <button class="btn-danger-sm r-del" title="Delete">&times;</button>
          </div>
          <input type="text" class="input r-smiles" placeholder="Paste SMILES string..." value="${escapeAttr(item.smiles)}" />
          <div class="mol-preview">Loading 2D structure...</div>
          <div class="mol-meta-line"></div>
        `;
        const preview = rCard.querySelector(".mol-preview");
        const metaLine = rCard.querySelector(".mol-meta-line");
        const updateMol = async (smi) => {
          const res = await fetchMolSvg(smi);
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
      const presetList = Object.entries(state.numPresets)
        .map(([k, v]) => `<option value="${k}" ${param.name === v.name ? "selected" : ""}>${v.label}</option>`)
        .join("");

      const nmLow = String(param.name || "").toLowerCase();
      const isConcParam =
        nmLow === "concentration_m" ||
        nmLow.startsWith("concentration") ||
        (String(param.unit || "").trim() === "M" && nmLow.includes("conc"));
      let concVolPreviewHtml = "";
      if (isConcParam) {
        const cVals = parseNumericList(param.values);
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
        const chosen = state.numPresets[e.target.value];
        if (chosen) {
          param.name = chosen.name;
          param.unit = chosen.unit;
          param.values = chosen.values.slice();
          renderSetupBuilder();
        }
      });
      card.querySelector(".num-name").addEventListener("input", (e) => {
        param.name = e.target.value;
      });
      card.querySelector(".num-vals").addEventListener("change", (e) => {
        param.values = e.target.value;
        renderSetupBuilder();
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

  const oWrap = document.getElementById("objectives-container");
  oWrap.innerHTML = "";
  spec.objectives.forEach((obj, oIdx) => {
    const row = document.createElement("div");
    row.className = "obj-row";
    row.innerHTML = `
      <div>
        <label>Target Column Name</label>
        <input type="text" class="input o-name" value="${escapeAttr(obj.name)}" placeholder="yield_pct" />
      </div>
      <div>
        <label>Goal</label>
        <select class="input o-dir">
          <option value="maximize" ${obj.direction === "maximize" ? "selected" : ""}>Maximize (e.g. Yield, % ee)</option>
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
      <div class="campaign-item-title">${escapeAttr(c.name)}</div>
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
  badge.textContent = `${camp.spec.name} (${camp.space_summary.feasible_pool_size} reactions • ${camp.spec.substrate_mmol || 0.1} mmol scale)`;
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
        const volTxt = hit.row.solvent_volume_uL != null ? `${Number(hit.row.solvent_volume_uL).toFixed(0)}µL` : "";
        cell.innerHTML = `
          <div>${wId}</div>
          <div class="well-pred">${predVal !== undefined && predVal !== null ? `~${Number(predVal).toFixed(0)}%` : volTxt}</div>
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

  const recipe = (camp.well_recipes && camp.well_recipes[idx]) || [];
  const condBadges = [];
  if (well.temperature_c !== undefined && well.temperature_c !== null) condBadges.push(`Temp: ${well.temperature_c} °C`);
  if (well.time_h !== undefined && well.time_h !== null) condBadges.push(`Time: ${well.time_h} h`);
  if (well.concentration_m !== undefined && well.concentration_m !== null) condBadges.push(`Conc: ${well.concentration_m} M`);
  if (well.solvent_volume_uL !== undefined && well.solvent_volume_uL !== null) {
    condBadges.push(`Solvent Vol: ${well.solvent_volume_uL} µL (${well.solvent_volume_mL} mL)`);
  }

  const predLines = camp.spec.objectives
    .map((o) => {
      const m = well[`pred_${o.name}_mean`];
      const s = well[`pred_${o.name}_std`];
      return m !== undefined && m !== null
        ? `<span class="calc-pill-blue">GP Pred ${escapeAttr(o.name)}: ${Number(m).toFixed(1)} &plusmn; ${Number(s).toFixed(1)}</span>`
        : "";
    })
    .filter(Boolean)
    .join(" ");

  const recipeRowsHtml = recipe
    .map((it) => {
      const amt =
        it.volume_uL !== null && it.volume_uL !== undefined
          ? `<strong>${it.volume_uL} µL</strong>`
          : it.mass_mg !== null && it.mass_mg !== undefined
          ? `<strong>${it.mass_mg} mg</strong> (${it.mmol} mmol)`
          : it.mmol !== null && it.mmol !== undefined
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
    <div class="inspector-mols" id="inspector-mols"></div>
  `;

  const molContainer = box.querySelector("#inspector-mols");
  for (const it of recipe) {
    if (it.smiles) {
      const svgData = await fetchMolSvg(it.smiles);
      if (svgData.valid) {
        const mCard = document.createElement("div");
        mCard.className = "inspector-mol-card";
        mCard.innerHTML = `
          <div style="font-size:10.5px;font-weight:700">${escapeAttr(it.reagent)} (${escapeAttr(it.loading)})</div>
          <div>${svgData.svg}</div>
        `;
        molContainer.appendChild(mCard);
      }
    }
  }
}

function getColumnLabel(paramName, spec) {
  const p = (spec.parameters || []).find((x) => x.name === paramName);
  if (p) {
    if (p.kind === "chemical" && p.role !== "solvent") {
      const vals = parseNumericList(p.loading);
      if (vals.length === 1) return `${p.name} (${vals[0]} ${p.loading_unit || "equiv"})`;
      return p.name;
    }
    if (p.kind === "numerical" && p.unit) return `${p.name} (${p.unit})`;
  }
  return paramName;
}

function renderPendingTable(camp) {
  const tbl = document.getElementById("pending-plate-table");
  const effParams = (camp.effective_parameters || camp.spec.parameters).map((p) => p.name);
  const extraCols = [];
  if (!effParams.some((n) => n.toLowerCase().startsWith("time"))) extraCols.push("time_h");
  if (!effParams.some((n) => n.toLowerCase().startsWith("conc"))) extraCols.push("concentration_m");
  extraCols.push("solvent_volume_uL");
  if (camp.pending_plate.length && camp.pending_plate[0].makeup_solvent_uL != null) {
    extraCols.push("makeup_solvent_uL");
  }

  const objs = camp.spec.objectives.map((o) => o.name);
  const hasPreds = camp.pending_plate.length > 0 && `pred_${objs[0]}_mean` in camp.pending_plate[0];

  let thead = `<thead><tr><th>Well</th>`;
  effParams.forEach((p) => (thead += `<th>${escapeAttr(getColumnLabel(p, camp.spec))}</th>`));
  extraCols.forEach((c) => {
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
  thead += `</tr></thead>`;

  let tbody = `<tbody>`;
  camp.pending_plate.forEach((row, rIdx) => {
    tbody += `<tr><td><strong>${row.well_id}</strong></td>`;
    effParams.forEach((p) => (tbody += `<td>${row[p] ?? "—"}</td>`));
    extraCols.forEach((c) => (tbody += `<td><strong>${row[c] ?? "—"}</strong></td>`));
    if (hasPreds) {
      objs.forEach((o) => {
        const m = row[`pred_${o}_mean`];
        const s = row[`pred_${o}_std`];
        tbody += `<td class="muted">${m != null ? `${Number(m).toFixed(1)} ± ${Number(s).toFixed(1)}` : "—"}</td>`;
      });
    }
    objs.forEach((o) => {
      const val = row[o] != null ? row[o] : "";
      tbody += `<td><input type="number" step="0.1" class="yield-input" data-row="${rIdx}" data-obj="${escapeAttr(o)}" value="${val}" placeholder="Enter..." /></td>`;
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
      <div class="kpi-label">Best ${escapeAttr(firstObj)}</div>
      <div class="kpi-val" style="color:#16a34a">${Number(bestVal).toFixed(1)}</div>
    </div>
    <div class="kpi-card">
      <div class="kpi-label">Campaign Status</div>
      <div class="kpi-val" style="font-size:18px;margin-top:11px">${camp.is_converged ? "✅ Target Met" : "🔄 Exploring"}</div>
    </div>
  `;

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

  const impBox = document.getElementById("importance-bars");
  if (camp.parameter_importance && camp.parameter_importance.length) {
    impBox.innerHTML = camp.parameter_importance
      .map(
        (row) => `
      <div class="importance-row">
        <div style="display:flex;justify-content:space-between;font-size:13px;font-weight:600">
          <span>${escapeAttr(row.parameter)}</span>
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
  const head = `<thead><tr>${cols.map((c) => `<th>${escapeAttr(c)}</th>`).join("")}</tr></thead>`;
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
  state.chemicalRoles = data.chemical_roles || [];
  state.substrateRoles = data.substrate_roles || [];
  state.numPresets = data.numerical_condition_presets || {};

  const tplSelect = document.getElementById("template-select");
  tplSelect.innerHTML = Object.entries(state.templates)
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

  loadTemplateIntoDraft("cn_cross_coupling");

  document.querySelectorAll(".step-tab").forEach((btn) => {
    btn.addEventListener("click", () => switchTab(btn.dataset.tab));
  });

  document.getElementById("btn-new-campaign").addEventListener("click", () => {
    switchTab("setup");
  });

  document.getElementById("btn-add-substrate").addEventListener("click", () => {
    if (!Array.isArray(state.draftSpec.substrates)) state.draftSpec.substrates = [];
    const idx = state.draftSpec.substrates.length + 1;
    state.draftSpec.substrates.push({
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
    state.draftSpec.parameters.push({
      name: `additive_${state.draftSpec.parameters.length + 1}`,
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
    const preset = state.numPresets[presetKey];
    if (preset) {
      const existingNames = new Set(state.draftSpec.parameters.map((p) => p.name));
      const finalName = existingNames.has(preset.name)
        ? `${preset.name}_${state.draftSpec.parameters.length + 1}`
        : preset.name;
      state.draftSpec.parameters.push({
        name: finalName,
        kind: "numerical",
        unit: preset.unit,
        values: preset.values.slice(),
      });
    } else {
      state.draftSpec.parameters.push({
        name: `condition_${state.draftSpec.parameters.length + 1}`,
        kind: "numerical",
        unit: "equiv",
        values: [1.0, 1.5, 2.0],
      });
    }
    renderSetupBuilder();
  });

  document.getElementById("btn-add-objective").addEventListener("click", () => {
    state.draftSpec.objectives.push({
      name: "ee_pct",
      direction: "maximize",
      low: 0,
      high: 100,
      target_threshold: 94,
    });
    renderSetupBuilder();
  });

  document.getElementById("btn-build-campaign").addEventListener("click", async () => {
    updateLiveSolventVolBanner();
    state.draftSpec.name = document.getElementById("camp-name").value.trim() || "my_campaign";
    state.draftSpec.plate_format = parseInt(document.getElementById("plate-format").value, 10);
    state.draftSpec.batch_size = parseInt(document.getElementById("batch-size").value, 10);

    showLoading("Encoding SMILES, calculating stoichiometry/solvent volumes & designing Round 1 HTE plate...");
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
