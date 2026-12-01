/* Static GitHub Pages UI Controller for RxnOpt Studio */

const STORAGE_KEY = "rxnopt_studio_campaigns_v2";

const uiState = {
  draftSpec: null,
  campaigns: {},
  activeSlug: null,
  selectedWellIndex: 0,
  showPeakCalc: false,
  showStockPlan: true,
  peakEntries: {}, // `${rIdx}` -> { prodArea, isArea, majPeak, minPeak, summary }
  jsmeInstance: null,
  sketcherCallback: null,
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

function applyTheme(theme) {
  const isDark = theme === "dark";
  document.body.setAttribute("data-theme", isDark ? "dark" : "light");
  const ic = document.getElementById("theme-icon");
  const lb = document.getElementById("theme-label");
  if (ic) ic.innerHTML = isDark ? "&#9728;&#65039;" : "&#127769;";
  if (lb) lb.textContent = isDark ? "Daylight" : "Dark Lab";
  try {
    localStorage.setItem("rxnopt_studio_theme", isDark ? "dark" : "light");
  } catch (_) {}
}

function initTheme() {
  let saved = "light";
  try {
    saved = localStorage.getItem("rxnopt_studio_theme") || "light";
  } catch (_) {}
  applyTheme(saved);
  const btn = document.getElementById("btn-theme-toggle");
  if (btn) {
    btn.addEventListener("click", () => {
      const next = document.body.getAttribute("data-theme") === "dark" ? "light" : "dark";
      applyTheme(next);
      if (uiState.activeSlug) renderActiveCampaign();
    });
  }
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

// --- 2D Molecular Sketcher Modal (JSME) & Name/CAS Lookup ---
function ensureJsmeInitialized() {
  if (uiState.jsmeInstance) return uiState.jsmeInstance;
  if (typeof window.JSApplet !== "undefined" && window.JSApplet.JSME) {
    uiState.jsmeInstance = new window.JSApplet.JSME("jsme-container", "100%", "385px", {
      options: "query,hydrogens,stereo,autoez",
    });
    uiState.jsmeInstance.setCallBack("AfterStructureModified", () => {
      try {
        const rawSmi = uiState.jsmeInstance.smiles();
        if (rawSmi) {
          document.getElementById("sketcher-smiles-input").value = RxnOptEngine.canonicalizeSmiles(rawSmi);
        }
      } catch (_) {}
    });
    return uiState.jsmeInstance;
  }
  return null;
}

function loadSmilesIntoSketcherWidget(smiles) {
  const clean = String(smiles || "").trim();
  document.getElementById("sketcher-smiles-input").value = clean;
  const jsme = ensureJsmeInitialized();
  if (!jsme) {
    const box = document.getElementById("jsme-container");
    box.innerHTML = `<div style="padding:24px;color:#475569;font-size:13px">2D Interactive Sketcher is loading from CDN (or offline). You can still use the <strong>Name / CAS Lookup</strong> bar above or edit SMILES below!</div>`;
    return;
  }
  if (!clean) {
    jsme.reset();
    return;
  }
  const molblock = RxnOptEngine.smilesToMolblock(clean);
  if (molblock) {
    jsme.readMolFile(molblock);
  } else {
    jsme.readGenericMolecularInput(clean);
  }
}

function openSketcherModal(titleText, initialName, initialSmiles, onApply) {
  uiState.sketcherCallback = onApply;
  document.getElementById("sketcher-title").textContent = `Draw or Lookup: ${titleText || "Molecule"}`;
  document.getElementById("sketcher-name-query").value = initialName || "";
  document.getElementById("sketcher-modal").classList.remove("hidden");
  setTimeout(() => loadSmilesIntoSketcherWidget(initialSmiles), 40);
}

function closeSketcherModal() {
  document.getElementById("sketcher-modal").classList.add("hidden");
  uiState.sketcherCallback = null;
}

async function handleInlineNameLookup(queryText, onResolved, btnEl) {
  const origTxt = btnEl ? btnEl.textContent : "";
  try {
    if (btnEl) btnEl.textContent = "...";
    const res = await RxnOptEngine.resolveNameOrCasToSmiles(queryText);
    onResolved(res.smiles, res.source);
  } catch (err) {
    showAlert(err.message);
  } finally {
    if (btnEl) btnEl.textContent = origTxt;
  }
}

// --- Live Scale & Space Feasibility Banner ---
function updateLiveSolventVolBanner() {
  const spec = uiState.draftSpec;
  if (!spec) return;
  const subMmol = parseFloat(document.getElementById("sub-mmol").value) || 0.10;
  const concM = parseFloat(document.getElementById("def-conc-m").value) || 0.10;
  spec.substrate_mmol = subMmol;
  spec.default_concentration_m = concM;
  spec.default_time_h = parseFloat(document.getElementById("def-time-h").value) || 18.0;
  spec.default_temperature_c = parseFloat(document.getElementById("def-temp-c").value) || 60.0;
  spec.boiling_guard_mode = document.getElementById("bp-guard-mode").value || "warn_only";

  const volUl = concM > 0 ? (subMmol / concM) * 1000.0 : 0;
  const hint = document.getElementById("live-solvent-vol-hint");
  if (hint) {
    hint.textContent = `Solvent Vol: ${volUl.toFixed(1)} µL (${(volUl / 1000.0).toFixed(3)} mL)/well`;
  }
  updateSpaceFeasibilityBadge();
}

function updateSpaceFeasibilityBadge() {
  const badge = document.getElementById("space-feasibility-badge");
  const spec = uiState.draftSpec;
  if (!badge || !spec) return;
  try {
    const eff = RxnOptEngine.getEffectiveParameters(spec);
    let rawTotal = 1;
    eff.forEach((p) => {
      if (p.kind === "chemical") rawTotal *= Math.max(1, (p.items || []).length);
      else rawTotal *= Math.max(1, RxnOptEngine.parseNumericList(p.values).length);
    });
    if (rawTotal <= 12000) {
      const sp = RxnOptEngine.buildReactionSpace(spec);
      badge.textContent =
        sp.prunedCount > 0
          ? `${sp.totalCombos.toLocaleString()} feasible (${sp.prunedCount.toLocaleString()} unsafe/incompatible excluded)`
          : `${sp.totalCombos.toLocaleString()} total combinations (all feasible)`;
    } else {
      badge.textContent = `${rawTotal.toLocaleString()} combinatorial candidates`;
    }
  } catch (_) {
    badge.textContent = "Check SMILES / rules";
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
  if (!uiState.draftSpec.boiling_guard_mode) uiState.draftSpec.boiling_guard_mode = "warn_only";
  if (!Array.isArray(uiState.draftSpec.constraints)) uiState.draftSpec.constraints = [];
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
        <input type="text" class="input s-name" value="${escapeAttr(sub.name)}" placeholder="e.g. Benzaldehyde or CAS" />
        <div class="mini-action-bar">
          <button type="button" class="btn-mini s-btn-lookup" title="Lookup SMILES from Name or CAS via PubChem/OPSIN">&#128269; Name&rarr;SMILES</button>
          <button type="button" class="btn-mini s-btn-draw" title="Draw or edit 2D chemical structure">&#9999;&#65039; Draw</button>
        </div>
      </div>
      <div>
        <label>Role</label>
        <select class="input s-role">${roleOptions}</select>
      </div>
      <div>
        <label>SMILES <span class="s-mw-badge muted-small"></span></label>
        <input type="text" class="input s-smiles" value="${escapeAttr(sub.smiles)}" placeholder="Paste SMILES or click Draw..." />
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
        <input type="number" step="0.01" class="input s-stock" value="${escapeAttr(sub.stock_molarity_m ?? "")}" placeholder="Auto/Solid" />
      </div>
      <div class="sub-mol-mini"></div>
      <div>
        <button class="btn-danger-sm s-del" title="Remove">&times;</button>
      </div>
    `;

    const mini = row.querySelector(".sub-mol-mini");
    const badge = row.querySelector(".s-mw-badge");
    const smiInp = row.querySelector(".s-smiles");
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
    row.querySelector(".s-btn-lookup").addEventListener("click", (e) => {
      const q = sub.name.replace(/\(.*?\)/g, "").trim() || sub.smiles;
      handleInlineNameLookup(
        q,
        (smi) => {
          sub.smiles = smi;
          smiInp.value = smi;
          refreshSubMol();
        },
        e.currentTarget
      );
    });
    row.querySelector(".s-btn-draw").addEventListener("click", () => {
      openSketcherModal(sub.name, sub.name.replace(/\(.*?\)/g, "").trim(), sub.smiles, (newSmi) => {
        sub.smiles = newSmi;
        smiInp.value = newSmi;
        refreshSubMol();
      });
    });
    row.querySelector(".s-role").addEventListener("change", (e) => {
      sub.role = e.target.value;
      const rMeta = RxnOptEngine.SUBSTRATE_ROLES.find((x) => x.value === sub.role);
      if (rMeta) {
        sub.loading_unit = rMeta.defaultUnit;
        sub.loading = rMeta.defaultLoading;
        renderSetupBuilder();
      }
    });
    smiInp.addEventListener("input", (e) => {
      sub.smiles = e.target.value;
      refreshSubMol();
    });
    row.querySelector(".s-loading").addEventListener("change", (e) => {
      sub.loading = e.target.value;
      renderSetupBuilder();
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

function renderConstraintsBuilder(spec) {
  const cWrap = document.getElementById("constraints-container");
  cWrap.innerHTML = "";
  if (!Array.isArray(spec.constraints)) spec.constraints = [];
  const effParams = RxnOptEngine.getEffectiveParameters(spec);

  if (!spec.constraints.length) {
    cWrap.innerHTML = `<div class="muted-small">No custom exclusion rules defined. Click "+ Add Incompatibility Rule" to forbid specific reagent/condition pairs (e.g. KOtBu + DMF at &ge; 80 &deg;C).</div>`;
    return;
  }

  const getChoicesForParam = (pName) => {
    const p = effParams.find((x) => x.name === pName);
    if (!p) return [];
    if (p.kind === "chemical") return (p.items || []).map((it) => it.name);
    return RxnOptEngine.parseNumericList(p.values).map(String);
  };

  spec.constraints.forEach((rule, rIdx) => {
    if (!Array.isArray(rule.clauses) || rule.clauses.length < 2) {
      const p0 = effParams[0]?.name || "";
      const p1 = effParams[1]?.name || p0;
      rule.clauses = [
        { param: p0, op: "=", value: getChoicesForParam(p0)[0] || "" },
        { param: p1, op: "=", value: getChoicesForParam(p1)[0] || "" },
      ];
    }
    const c1 = rule.clauses[0];
    const c2 = rule.clauses[1];

    const paramOpts = (sel) =>
      effParams.map((p) => `<option value="${escapeAttr(p.name)}" ${p.name === sel ? "selected" : ""}>${escapeAttr(p.name)}</option>`).join("");
    const opOpts = (sel) =>
      ["=", "!=", ">=", "<=", ">", "<"]
        .map((op) => `<option value="${op}" ${op === sel ? "selected" : ""}>${op}</option>`)
        .join("");

    const row = document.createElement("div");
    row.className = "constraint-row";
    row.innerHTML = `
      <div style="font-weight:700;font-size:12px;color:#9a3412;padding-bottom:8px">Exclude IF:</div>
      <div style="min-width:140px">
        <label>Parameter 1</label>
        <select class="input c1-param">${paramOpts(c1.param)}</select>
      </div>
      <div style="width:74px">
        <label>Op</label>
        <select class="input c1-op">${opOpts(c1.op || "=")}</select>
      </div>
      <div style="width:130px">
        <label>Value 1</label>
        <input type="text" class="input c1-val" value="${escapeAttr(c1.value)}" list="dl-c1-${rIdx}" />
        <datalist id="dl-c1-${rIdx}">${getChoicesForParam(c1.param).map((v) => `<option value="${escapeAttr(v)}"></option>`).join("")}</datalist>
      </div>
      <div style="font-weight:700;font-size:12px;color:#9a3412;padding-bottom:8px">AND</div>
      <div style="min-width:140px">
        <label>Parameter 2</label>
        <select class="input c2-param">${paramOpts(c2.param)}</select>
      </div>
      <div style="width:74px">
        <label>Op</label>
        <select class="input c2-op">${opOpts(c2.op || "=")}</select>
      </div>
      <div style="width:130px">
        <label>Value 2</label>
        <input type="text" class="input c2-val" value="${escapeAttr(c2.value)}" list="dl-c2-${rIdx}" />
        <datalist id="dl-c2-${rIdx}">${getChoicesForParam(c2.param).map((v) => `<option value="${escapeAttr(v)}"></option>`).join("")}</datalist>
      </div>
      <div style="flex:1;min-width:160px">
        <label>Reason / Safety Note</label>
        <input type="text" class="input c-reason" value="${escapeAttr(rule.reason || "")}" placeholder="e.g. Exothermic decomposition" />
      </div>
      <button type="button" class="btn-danger-sm c-del">&times;</button>
    `;

    row.querySelector(".c1-param").addEventListener("change", (e) => {
      c1.param = e.target.value;
      c1.value = getChoicesForParam(c1.param)[0] || "";
      renderSetupBuilder();
    });
    row.querySelector(".c1-op").addEventListener("change", (e) => {
      c1.op = e.target.value;
      updateSpaceFeasibilityBadge();
    });
    row.querySelector(".c1-val").addEventListener("input", (e) => {
      c1.value = e.target.value;
      updateSpaceFeasibilityBadge();
    });
    row.querySelector(".c2-param").addEventListener("change", (e) => {
      c2.param = e.target.value;
      c2.value = getChoicesForParam(c2.param)[0] || "";
      renderSetupBuilder();
    });
    row.querySelector(".c2-op").addEventListener("change", (e) => {
      c2.op = e.target.value;
      updateSpaceFeasibilityBadge();
    });
    row.querySelector(".c2-val").addEventListener("input", (e) => {
      c2.value = e.target.value;
      updateSpaceFeasibilityBadge();
    });
    row.querySelector(".c-reason").addEventListener("input", (e) => (rule.reason = e.target.value));
    row.querySelector(".c-del").addEventListener("click", () => {
      spec.constraints.splice(rIdx, 1);
      renderSetupBuilder();
    });

    cWrap.appendChild(row);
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
  document.getElementById("bp-guard-mode").value = spec.boiling_guard_mode || "warn_only";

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
            ? `<div class="stoich-subbar"><span class="calc-pill">Solvent volume (µL &amp; mL) is automatically computed per well from Scale (${subMmol} mmol) &divide; Concentration (M). Boiling points checked automatically.</span></div>`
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
                  <input type="number" step="0.01" class="input param-stock-input" value="${escapeAttr(param.stock_molarity_m ?? "")}" placeholder="Auto Master-Mix" />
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
            <input type="text" class="input r-name" placeholder="Name or CAS (e.g. DABCO)" value="${escapeAttr(item.name)}" />
            <button type="button" class="btn-danger-sm r-del" title="Delete">&times;</button>
          </div>
          <div class="mini-action-bar" style="justify-content:space-between">
            <button type="button" class="btn-mini r-btn-lookup" title="Lookup SMILES from Name/CAS">&#128269; Lookup</button>
            <button type="button" class="btn-mini r-btn-draw" title="Draw or modify 2D structure">&#9999;&#65039; Draw 2D</button>
          </div>
          <input type="text" class="input r-smiles" placeholder="Paste SMILES string..." value="${escapeAttr(item.smiles)}" />
          <div class="mol-preview"></div>
          <div class="mol-meta-line"></div>
        `;
        const preview = rCard.querySelector(".mol-preview");
        const metaLine = rCard.querySelector(".mol-meta-line");
        const smiInp = rCard.querySelector(".r-smiles");
        const updateMol = (smi) => {
          const res = RxnOptEngine.renderMoleculeSVG(smi);
          if (res.valid) {
            preview.classList.remove("invalid");
            preview.innerHTML = res.svg;
            if (isSolvent) {
              const bp = RxnOptEngine.getSolventBoilingPointC(item.name);
              metaLine.textContent = `${res.mw ? `MW ${res.mw.toFixed(1)}` : "Solvent"}${bp !== null ? ` • bp ${bp} °C` : ""}`;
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
          if (isSolvent) updateMol(item.smiles);
        });
        rCard.querySelector(".r-btn-lookup").addEventListener("click", (e) => {
          handleInlineNameLookup(
            item.name || item.smiles,
            (smi) => {
              item.smiles = smi;
              smiInp.value = smi;
              updateMol(smi);
            },
            e.currentTarget
          );
        });
        rCard.querySelector(".r-btn-draw").addEventListener("click", () => {
          openSketcherModal(item.name, item.name, item.smiles, (newSmi) => {
            item.smiles = newSmi;
            smiInp.value = newSmi;
            updateMol(newSmi);
          });
        });
        smiInp.addEventListener("input", (e) => {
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

  renderConstraintsBuilder(spec);
  updateLiveSolventVolBanner();

  const oWrap = document.getElementById("objectives-container");
  oWrap.innerHTML = "";
  spec.objectives.forEach((obj, oIdx) => {
    const row = document.createElement("div");
    row.className = "obj-row";
    row.innerHTML = `
      <div>
        <label>Target Column Name</label>
        <input type="text" class="input o-name" value="${escapeAttr(obj.name)}" list="obj-presets-dl" />
        <datalist id="obj-presets-dl">
          <option value="yield_pct"></option>
          <option value="ee_pct"></option>
          <option value="ddg_kcal_mol"></option>
          <option value="selectivity_pct"></option>
        </datalist>
      </div>
      <div>
        <label>Goal</label>
        <select class="input o-dir">
          <option value="maximize" ${obj.direction === "maximize" ? "selected" : ""}>Maximize (Yield, % ee, &Delta;&Delta;G&Dagger;)</option>
          <option value="minimize" ${obj.direction === "minimize" ? "selected" : ""}>Minimize (e.g. Impurity)</option>
        </select>
      </div>
      <div>
        <label>Min Bound</label>
        <input type="number" step="0.1" class="input o-low" value="${obj.low ?? 0}" />
      </div>
      <div>
        <label>Max Bound</label>
        <input type="number" step="0.1" class="input o-high" value="${obj.high ?? 100}" />
      </div>
      <div>
        <label>Stopping Goal (Optional)</label>
        <input type="number" step="0.1" class="input o-thresh" value="${obj.target_threshold ?? ""}" placeholder="e.g. 90" />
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
      uiState.peakEntries = {};
      renderSidebar();
      renderActiveCampaign();
      switchTab("plate");
    });
    listEl.appendChild(div);
  });
}

function renderStockPlanner(camp) {
  const bodyEl = document.getElementById("stock-planner-body");
  bodyEl.classList.toggle("hidden", !uiState.showStockPlan);
  if (!uiState.showStockPlan) return;

  const overagePct = parseFloat(document.getElementById("stock-overage-pct").value) || 15;
  const targetDispenseUl = parseFloat(document.getElementById("stock-dispense-ul").value) || 50;
  const plan = RxnOptEngine.computeStockMasterMixPlan(camp.pendingPlate, camp.spec, {
    overagePct,
    targetDispenseUl,
  });

  const vTbl = document.getElementById("stock-vials-table");
  vTbl.innerHTML =
    `<thead><tr>
      <th>Stock ID</th><th>Parameter</th><th>Component</th><th>Wells Used</th>
      <th>Dispense / Well</th><th>Stock Conc. (M)</th><th>Prepare Vol (+${overagePct}%)</th><th>Weigh Mass (mg)</th>
    </tr></thead><tbody>` +
    plan.stockSolutions
      .map(
        (s) => `<tr>
        <td><strong>${s.stock_id}</strong></td>
        <td>${escapeAttr(s.parameter)}</td>
        <td><strong>${escapeAttr(s.reagent)}</strong></td>
        <td style="max-width:210px;white-space:normal">${escapeAttr(s.wells_list)} (${s.well_count})</td>
        <td><strong>${escapeAttr(s.dispense_per_well_uL)}</strong></td>
        <td>${s.stock_molarity_m} M</td>
        <td><strong>${s.prepare_volume_mL} mL</strong> (${s.prepare_volume_uL} µL)</td>
        <td>${s.weigh_mass_mg !== null ? `<strong>${s.weigh_mass_mg} mg</strong>` : "—"}</td>
      </tr>`
      )
      .join("") +
    `</tbody>`;

  const pTbl = document.getElementById("stock-pipetting-table");
  pTbl.innerHTML =
    `<thead><tr>
      <th>Well</th><th>Solvent</th><th>Stock Aliquots to Pipette</th><th>Neat Makeup Solvent</th><th>Final Well Vol</th>
    </tr></thead><tbody>` +
    plan.wellPipetting
      .map(
        (w) => `<tr>
        <td><strong>${w.well_id}</strong></td>
        <td>${escapeAttr(w.solvent)}</td>
        <td style="white-space:normal">${escapeAttr(w.stock_aliquots)}</td>
        <td><strong>${w.neat_makeup_solvent_uL} µL</strong></td>
        <td>${w.final_well_volume_uL} µL</td>
      </tr>`
      )
      .join("") +
    `</tbody>`;
}

function printStockChecklist() {
  const camp = uiState.campaigns[uiState.activeSlug];
  if (!camp) return;
  const overagePct = parseFloat(document.getElementById("stock-overage-pct").value) || 15;
  const targetDispenseUl = parseFloat(document.getElementById("stock-dispense-ul").value) || 50;
  const plan = RxnOptEngine.computeStockMasterMixPlan(camp.pendingPlate, camp.spec, { overagePct, targetDispenseUl });

  const win = window.open("", "_blank");
  if (!win) return;
  win.document.write(`<!DOCTYPE html><html><head><title>${escapeAttr(camp.spec.name)} — Round ${camp.currentRound + 1} Bench Checklist</title>
    <style>body{font-family:sans-serif;padding:20px;color:#0f172a}table{width:100%;border-collapse:collapse;margin-bottom:20px;font-size:12px}th,td{border:1px solid #cbd5e1;padding:6px 8px;text-align:left}th{background:#f1f5f9}</style>
  </head><body>
    <h2>RxnOpt HTE Glovebox / Bench Checklist — ${escapeAttr(camp.spec.name)} (Round ${camp.currentRound + 1})</h2>
    <p>Scale: <strong>${camp.spec.substrate_mmol || 0.1} mmol</strong> • Overage: <strong>+${overagePct}%</strong></p>
    <h3>1. Stock Solutions to Prepare</h3>
    <table><thead><tr><th> Done </th><th>ID</th><th>Component</th><th>Weigh Mass (mg)</th><th>Total Solvent Vol (mL)</th><th>Conc (M)</th><th>Dispense/Well</th><th>Target Wells</th></tr></thead><tbody>
      ${plan.stockSolutions.map((s) => `<tr><td>&#9744;</td><td><strong>${s.stock_id}</strong></td><td>${escapeAttr(s.reagent)}</td><td><strong>${s.weigh_mass_mg ?? "—"} mg</strong></td><td><strong>${s.prepare_volume_mL} mL</strong></td><td>${s.stock_molarity_m} M</td><td>${escapeAttr(s.dispense_per_well_uL)}</td><td>${escapeAttr(s.wells_list)}</td></tr>`).join("")}
    </tbody></table>
    <h3>2. Well-by-Well Dispensing Map</h3>
    <table><thead><tr><th> Done </th><th>Well</th><th>Solvent</th><th>Neat Makeup Solvent (µL)</th><th>Stock Aliquots</th><th>Total Vol</th></tr></thead><tbody>
      ${plan.wellPipetting.map((w) => `<tr><td>&#9744;</td><td><strong>${w.well_id}</strong></td><td>${escapeAttr(w.solvent)}</td><td><strong>${w.neat_makeup_solvent_uL} µL</strong></td><td>${escapeAttr(w.stock_aliquots)}</td><td>${w.final_well_volume_uL} µL</td></tr>`).join("")}
    </tbody></table>
    <script>window.print();<\/script>
  </body></html>`);
  win.document.close();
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

  camp.pendingPlate = camp.pendingPlate.map((r) => RxnOptEngine.enrichWellWithStoichiometryAndVolumes(r, camp.spec));

  // Auto-populate IS equiv if an internal_standard substrate is present
  const isSub = (camp.spec.substrates || []).find((s) => s.role === "internal_standard");
  if (isSub && RxnOptEngine.parseNumericList(isSub.loading).length) {
    document.getElementById("calc-is-equiv").value = RxnOptEngine.parseNumericList(isSub.loading)[0];
  }

  const { space, analytics } = recomputeCampaignView(camp);
  const nextRound = camp.currentRound + 1;
  const pFormat = camp.spec.plate_format || 24;
  const dims = RxnOptEngine.PLATE_DIMS[pFormat] || RxnOptEngine.PLATE_DIMS[24];

  const badge = document.getElementById("active-campaign-badge");
  badge.textContent = `${camp.spec.name} (${space.totalCombos.toLocaleString()} feasible • ${camp.spec.substrate_mmol || 0.1} mmol)`;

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
  renderStockPlanner(camp);
  renderPendingTable(camp, space);
  renderAnalytics(camp, space, analytics);
}

function renderWellGrid(camp, dims) {
  const wrap = document.getElementById("well-grid-container");
  const chassis = document.createElement("div");
  chassis.className = "hte-rack-chassis";

  const colHdr = document.createElement("div");
  colHdr.className = "hte-col-headers";
  colHdr.style.gridTemplateColumns = `repeat(${dims.cols}, minmax(44px, 1fr))`;
  for (let c = 1; c <= dims.cols; c++) {
    const cl = document.createElement("div");
    cl.className = "hte-col-lbl";
    cl.textContent = String(c).padStart(2, "0");
    colHdr.appendChild(cl);
  }
  chassis.appendChild(colHdr);

  const byWell = new Map();
  camp.pendingPlate.forEach((row, idx) => byWell.set(row.well_id, { row, idx }));

  const firstObj = camp.spec.objectives[0].name;
  const predKey = `pred_${firstObj}_mean`;
  const predValues = camp.pendingPlate.map((r) => r[predKey]).filter((v) => v != null && Number.isFinite(Number(v)));
  const highThreshold =
    predValues.length >= 3
      ? Math.min(...predValues) + 0.65 * (Math.max(...predValues) - Math.min(...predValues))
      : Infinity;

  for (let r = 0; r < dims.rows; r++) {
    const rLet = String.fromCharCode(65 + r);
    const rowLine = document.createElement("div");
    rowLine.className = "hte-row-line";

    const rLbl = document.createElement("div");
    rLbl.className = "hte-row-lbl";
    rLbl.textContent = rLet;
    rowLine.appendChild(rLbl);

    const grid = document.createElement("div");
    grid.className = "well-grid";
    grid.style.gridTemplateColumns = `repeat(${dims.cols}, minmax(44px, 1fr))`;

    for (let c = 1; c <= dims.cols; c++) {
      const wId = `${rLet}${String(c).padStart(2, "0")}`;
      const cell = document.createElement("div");
      const hit = byWell.get(wId);
      if (hit) {
        const pv = hit.row[predKey];
        const isHigh = pv != null && Number(pv) >= highThreshold;
        cell.className = `well-cell active-well ${isHigh ? "well-tier-high" : ""} ${
          hit.idx === uiState.selectedWellIndex ? "selected-well" : ""
        }`;
        const volTxt = hit.row.solvent_volume_uL != null ? `${Number(hit.row.solvent_volume_uL).toFixed(0)}µL` : "";
        const warnIcon = hit.row.bp_warning ? "⚠" : "";
        cell.title = `${wId}: ${camp.spec.parameters.map((p) => `${p.name}=${hit.row[p.name]}`).join(", ")}`;
        cell.innerHTML = `<div>${wId}${warnIcon}</div><div class="well-pred">${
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
    rowLine.appendChild(grid);
    chassis.appendChild(rowLine);
  }

  const legend = document.createElement("div");
  legend.className = "plate-legend";
  legend.innerHTML = `
    <span>&#9679; <strong style="color:#3b82f6">Sapphire:</strong> Active HTE Well &nbsp;&bull;&nbsp; &#9679; <strong style="color:#10b981">Emerald:</strong> Top GP-Predicted Tier &nbsp;&bull;&nbsp; <strong style="color:#eab308">&#9711; Gold Ring:</strong> Selected</span>
    <span>${camp.pendingPlate.length} / ${dims.rows * dims.cols} wells occupied</span>
  `;

  wrap.innerHTML = "";
  wrap.appendChild(chassis);
  wrap.appendChild(legend);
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
      return m != null ? `<span class="calc-pill-blue">GP Pred ${escapeAttr(o.name)}: ${Number(m).toFixed(1)} &plusmn; ${Number(s).toFixed(1)}</span>` : "";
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
      ${well.bp_warning ? `<span class="calc-pill-warn">⚠️ ${escapeAttr(well.bp_warning)}</span>` : ""}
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
  document.getElementById("peak-calc-toolbar").classList.toggle("hidden", !uiState.showPeakCalc);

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
  if (uiState.showPeakCalc) {
    thead += `<th>LC-MS Prod / IS Area</th><th>Chiral Peak 1 / Peak 2 (or er)</th>`;
  }
  if (hasPreds) objs.forEach((o) => (thead += `<th>GP Pred ${escapeAttr(o)}</th>`));
  objs.forEach((o) => (thead += `<th>Measured ${escapeAttr(o)} *</th>`));
  thead += `</tr></thead><tbody>`;

  camp.pendingPlate.forEach((row, rIdx) => {
    const pk = uiState.peakEntries[rIdx] || {};
    thead += `<tr><td><strong>${row.well_id}</strong>${row.bp_warning ? ' <span title="' + escapeAttr(row.bp_warning) + '">⚠️</span>' : ""}</td>`;
    effParams.forEach((p) => (thead += `<td>${row[p] ?? "—"}</td>`));
    extraComputedCols.forEach((c) => (thead += `<td><strong>${row[c] ?? "—"}</strong></td>`));

    if (uiState.showPeakCalc) {
      thead += `<td>
        <input type="number" step="any" class="peak-mini-input pk-prod" data-row="${rIdx}" value="${escapeAttr(pk.prodArea ?? "")}" placeholder="Prod" />
        <input type="number" step="any" class="peak-mini-input pk-is" data-row="${rIdx}" value="${escapeAttr(pk.isArea ?? "")}" placeholder="IS" />
      </td>
      <td>
        <input type="text" class="peak-mini-input pk-maj" data-row="${rIdx}" value="${escapeAttr(pk.majPeak ?? "")}" placeholder="Maj or 96:4" />
        <input type="number" step="any" class="peak-mini-input pk-min" data-row="${rIdx}" value="${escapeAttr(pk.minPeak ?? "")}" placeholder="Min" />
        <div class="muted-small pk-chiral-readout" data-row="${rIdx}">${escapeAttr(pk.summary || "")}</div>
      </td>`;
    }

    if (hasPreds) {
      objs.forEach((o) => {
        const m = row[`pred_${o}_mean`], s = row[`pred_${o}_std`];
        thead += `<td class="muted">${m != null ? `${Number(m).toFixed(1)} ± ${Number(s).toFixed(1)}` : "—"}</td>`;
      });
    }
    objs.forEach((o) => {
      const v = row[o] != null ? row[o] : "";
      thead += `<td><input type="number" step="0.01" class="yield-input" data-row="${rIdx}" data-obj="${escapeAttr(o)}" value="${v}" placeholder="Enter..." /></td>`;
    });
    thead += `</tr>`;
  });
  thead += `</tbody>`;
  tbl.innerHTML = thead;

  if (uiState.showPeakCalc) {
    bindPeakConverterInputs(camp);
  }
}

function bindPeakConverterInputs(camp) {
  const recalcRow = (rIdx) => {
    const pk = (uiState.peakEntries[rIdx] = uiState.peakEntries[rIdx] || {});
    const isEq = parseFloat(document.getElementById("calc-is-equiv").value) || 0.25;
    const rf = parseFloat(document.getElementById("calc-rf").value) || 1.0;

    // 1. LC-MS Yield
    const yld = RxnOptEngine.computeYieldFromAreas(pk.prodArea, pk.isArea, isEq, rf);
    if (yld !== null) {
      const yObj = camp.spec.objectives.find((o) => o.name.toLowerCase().includes("yield")) || camp.spec.objectives[0];
      if (yObj) {
        camp.pendingPlate[rIdx][yObj.name] = yld;
        const yInp = document.querySelector(`.yield-input[data-row="${rIdx}"][data-obj="${yObj.name}"]`);
        if (yInp) yInp.value = yld;
      }
    }

    // 2. Chiral HPLC er / % ee / Eyring ΔΔG‡
    const tempC = camp.pendingPlate[rIdx].temperature_c ?? camp.spec.default_temperature_c ?? 25.0;
    const ch = RxnOptEngine.computeChiralMetrics(pk.majPeak, pk.minPeak, tempC);
    const readout = document.querySelector(`.pk-chiral-readout[data-row="${rIdx}"]`);
    if (ch) {
      pk.summary = `${ch.er_str} er • ${ch.ee_pct}% ee • ΔΔG‡=${ch.ddg_kcal_mol} kcal/mol`;
      if (readout) readout.textContent = pk.summary;
      camp.spec.objectives.forEach((o) => {
        const nm = o.name.toLowerCase();
        if (nm.includes("ddg")) {
          camp.pendingPlate[rIdx][o.name] = ch.ddg_kcal_mol;
          const inp = document.querySelector(`.yield-input[data-row="${rIdx}"][data-obj="${o.name}"]`);
          if (inp) inp.value = ch.ddg_kcal_mol;
        } else if (nm === "ee" || nm.includes("ee_") || nm.includes("selectivity") || nm.includes("enantio")) {
          camp.pendingPlate[rIdx][o.name] = ch.ee_pct;
          const inp = document.querySelector(`.yield-input[data-row="${rIdx}"][data-obj="${o.name}"]`);
          if (inp) inp.value = ch.ee_pct;
        }
      });
    } else if (readout) {
      readout.textContent = "";
    }
  };

  document.querySelectorAll(".pk-prod").forEach((el) => {
    el.addEventListener("input", (e) => {
      const r = parseInt(e.target.dataset.row, 10);
      uiState.peakEntries[r] = uiState.peakEntries[r] || {};
      uiState.peakEntries[r].prodArea = e.target.value;
      recalcRow(r);
    });
  });
  document.querySelectorAll(".pk-is").forEach((el) => {
    el.addEventListener("input", (e) => {
      const r = parseInt(e.target.dataset.row, 10);
      uiState.peakEntries[r] = uiState.peakEntries[r] || {};
      uiState.peakEntries[r].isArea = e.target.value;
      recalcRow(r);
    });
  });
  document.querySelectorAll(".pk-maj").forEach((el) => {
    el.addEventListener("input", (e) => {
      const r = parseInt(e.target.dataset.row, 10);
      uiState.peakEntries[r] = uiState.peakEntries[r] || {};
      uiState.peakEntries[r].majPeak = e.target.value;
      recalcRow(r);
    });
  });
  document.querySelectorAll(".pk-min").forEach((el) => {
    el.addEventListener("input", (e) => {
      const r = parseInt(e.target.dataset.row, 10);
      uiState.peakEntries[r] = uiState.peakEntries[r] || {};
      uiState.peakEntries[r].minPeak = e.target.value;
      recalcRow(r);
    });
  });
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

  const isDark = document.body.getAttribute("data-theme") === "dark";
  const txtCol = isDark ? "#e2e8f0" : "#0f172a";
  const gridCol = isDark ? "rgba(148,163,184,0.16)" : "#e2e8f0";
  const chartBg = isDark ? "#172033" : "#f8fafc";

  const pts = analytics.roundSummary.map((r) => ({ r: r.round, y: Number(r[`cumulative_best_${firstObj}`]) }));
  const maxY = Math.max(100, ...pts.map((p) => p.y));
  const w = 460, h = 175, pad = 34;
  const coords = pts.map((p, i) => ({
    r: p.r,
    val: p.y,
    x: pts.length === 1 ? w / 2 : pad + (i / (pts.length - 1)) * (w - 2 * pad),
    y: h - pad - (p.y / maxY) * (h - 2 * pad),
  }));
  const poly = coords.map((c) => `${c.x},${c.y}`).join(" ");
  const areaPath =
    coords.length > 1
      ? `M ${coords[0].x},${h - pad} L ` +
        coords.map((c) => `${c.x},${c.y}`).join(" L ") +
        ` L ${coords[coords.length - 1].x},${h - pad} Z`
      : "";
  const thresh = camp.spec.objectives[0].target_threshold;
  const threshLine =
    thresh != null && Number.isFinite(Number(thresh))
      ? `<line x1="${pad}" y1="${h - pad - (Number(thresh) / maxY) * (h - 2 * pad)}" x2="${w - pad}" y2="${
          h - pad - (Number(thresh) / maxY) * (h - 2 * pad)
        }" stroke="#10b981" stroke-dasharray="5,4" stroke-width="1.5" />`
      : "";
  const circles = coords
    .map(
      (c) =>
        `<circle cx="${c.x}" cy="${c.y}" r="5.5" fill="#4f46e5" stroke="#ffffff" stroke-width="2" />` +
        `<text x="${c.x}" y="${c.y - 10}" text-anchor="middle" font-size="11" font-family="JetBrains Mono, monospace" font-weight="700" fill="${txtCol}">R${c.r}: ${c.val.toFixed(1)}</text>`
    )
    .join("");
  document.getElementById("progress-chart").innerHTML = `
    <svg viewBox="0 0 ${w} ${h}" style="width:100%;height:175px;background:${chartBg};border-radius:11px;border:1px solid ${gridCol}">
      <defs>
        <linearGradient id="trajGrad" x1="0" y1="0" x2="0" y2="1">
          <stop offset="0%" stop-color="#4f46e5" stop-opacity="0.32" />
          <stop offset="100%" stop-color="#4f46e5" stop-opacity="0.0" />
        </linearGradient>
      </defs>
      <line x1="${pad}" y1="${h - pad}" x2="${w - pad}" y2="${h - pad}" stroke="${gridCol}" stroke-width="1" />
      <line x1="${pad}" y1="${h / 2}" x2="${w - pad}" y2="${h / 2}" stroke="${gridCol}" stroke-dasharray="3,3" stroke-width="1" />
      ${threshLine}
      ${areaPath ? `<path d="${areaPath}" fill="url(#trajGrad)" />` : ""}
      <polyline fill="none" stroke="#4f46e5" stroke-width="3" stroke-linecap="round" stroke-linejoin="round" points="${poly}" />
      ${circles}
    </svg>
  `;

  // 2D Multi-Objective Pareto Frontier Plot when >= 2 objectives exist
  const paretoCard = document.getElementById("pareto-card");
  if (paretoCard) {
    if (camp.spec.objectives.length >= 2 && camp.history.length >= 2) {
      paretoCard.classList.remove("hidden");
      const o1 = camp.spec.objectives[0].name;
      const o2 = camp.spec.objectives[1].name;
      const pw = 560, ph = 210, pxPad = 48, pyPad = 32;
      const xs = camp.history.map((r) => Number(r[o1]) || 0);
      const ys = camp.history.map((r) => Number(r[o2]) || 0);
      const minX = Math.min(0, ...xs), maxX = Math.max(100, ...xs);
      const minY = Math.min(0, ...ys), maxY2 = Math.max(100, ...ys);
      const mapX = (v) => pxPad + ((v - minX) / Math.max(maxX - minX, 1e-6)) * (pw - 2 * pxPad);
      const mapY = (v) => ph - pyPad - ((v - minY) / Math.max(maxY2 - minY, 1e-6)) * (ph - 2 * pyPad);

      const paretoSet = new Set(
        (analytics.paretoFront || []).map((r) => `${r.round}_${r.well_id}_${r[o1]}_${r[o2]}`)
      );
      const pSorted = (analytics.paretoFront || [])
        .slice()
        .sort((a, b) => Number(a[o1]) - Number(b[o1]));
      const pLine = pSorted.map((r) => `${mapX(Number(r[o1]))},${mapY(Number(r[o2]))}`).join(" ");

      const dots = camp.history
        .map((r) => {
          const isP = paretoSet.has(`${r.round}_${r.well_id}_${r[o1]}_${r[o2]}`);
          const cx = mapX(Number(r[o1])), cy = mapY(Number(r[o2]));
          return `<circle cx="${cx}" cy="${cy}" r="${isP ? 6.5 : 4.5}" fill="${
            isP ? "#10b981" : "#6366f1"
          }" fill-opacity="${isP ? 0.95 : 0.55}" stroke="#ffffff" stroke-width="1.5"><title>R${r.round} ${
            r.well_id
          }: ${o1}=${r[o1]}, ${o2}=${r[o2]}</title></circle>`;
        })
        .join("");

      document.getElementById("pareto-chart").innerHTML = `
        <svg viewBox="0 0 ${pw} ${ph}" style="width:100%;height:210px;background:${chartBg};border-radius:11px;border:1px solid ${gridCol}">
          <line x1="${pxPad}" y1="${ph - pyPad}" x2="${pw - pxPad}" y2="${ph - pyPad}" stroke="${gridCol}" />
          <line x1="${pxPad}" y1="${pyPad}" x2="${pxPad}" y2="${ph - pyPad}" stroke="${gridCol}" />
          ${pSorted.length > 1 ? `<polyline fill="none" stroke="#10b981" stroke-width="2.2" stroke-dasharray="5,3" points="${pLine}" />` : ""}
          ${dots}
          <text x="${pw / 2}" y="${ph - 8}" text-anchor="middle" font-size="11" font-weight="600" fill="${txtCol}">${escapeAttr(o1)} &rarr;</text>
          <text x="14" y="${ph / 2}" transform="rotate(-90 14,${ph / 2})" text-anchor="middle" font-size="11" font-weight="600" fill="${txtCol}">${escapeAttr(o2)} &rarr;</text>
        </svg>
      `;
    } else {
      paretoCard.classList.add("hidden");
    }
  }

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
      rowArr.push(hit ? effParams.map((p) => hit[p]).join(" | ") + ` | ${hit.solvent_volume_uL} µL` : "");
    }
    gridAoA.push(rowArr);
  }
  XLSX.utils.book_append_sheet(wb, XLSX.utils.aoa_to_sheet(gridAoA), "visual_plate_map");

  // Stock Master-Mix & Pipetting Plan Sheets
  const overagePct = parseFloat(document.getElementById("stock-overage-pct").value) || 15;
  const targetDispenseUl = parseFloat(document.getElementById("stock-dispense-ul").value) || 50;
  const stockPlan = RxnOptEngine.computeStockMasterMixPlan(camp.pendingPlate, camp.spec, { overagePct, targetDispenseUl });
  if (stockPlan.stockSolutions.length) {
    XLSX.utils.book_append_sheet(wb, XLSX.utils.json_to_sheet(stockPlan.stockSolutions), "stock_master_mixes");
    XLSX.utils.book_append_sheet(wb, XLSX.utils.json_to_sheet(stockPlan.wellPipetting), "pipetting_checklist");
  }

  // Direct neat weighing sheet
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
  uiState.peakEntries = {};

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
  initTheme();
  loadSavedCampaigns();

  const tplSelect = document.getElementById("template-select");
  tplSelect.innerHTML = Object.entries(RxnOptEngine.STARTER_TEMPLATES)
    .map(([k, v]) => `<option value="${k}">${v.label}</option>`)
    .join("");
  tplSelect.value = "cn_cross_coupling";
  tplSelect.addEventListener("change", (e) => loadTemplateIntoDraft(e.target.value));

  ["sub-mmol", "def-conc-m", "def-time-h", "def-temp-c", "bp-guard-mode"].forEach((id) => {
    document.getElementById(id).addEventListener("change", () => {
      updateLiveSolventVolBanner();
      renderSetupBuilder();
    });
    document.getElementById(id).addEventListener("input", updateLiveSolventVolBanner);
  });

  // Sketcher Modal controls
  document.getElementById("btn-close-sketcher").addEventListener("click", closeSketcherModal);
  document.getElementById("btn-sketcher-lookup").addEventListener("click", (e) => {
    const q = document.getElementById("sketcher-name-query").value;
    handleInlineNameLookup(
      q,
      (smi) => {
        loadSmilesIntoSketcherWidget(smi);
      },
      e.currentTarget
    );
  });
  document.getElementById("btn-load-smiles-into-sketcher").addEventListener("click", () => {
    loadSmilesIntoSketcherWidget(document.getElementById("sketcher-smiles-input").value);
  });
  document.getElementById("btn-apply-sketcher").addEventListener("click", () => {
    let smi = document.getElementById("sketcher-smiles-input").value.trim();
    if (uiState.jsmeInstance) {
      try {
        const drawn = uiState.jsmeInstance.smiles();
        if (drawn) smi = RxnOptEngine.canonicalizeSmiles(drawn);
      } catch (_) {}
    }
    if (smi && uiState.sketcherCallback) {
      uiState.sketcherCallback(smi);
    }
    closeSketcherModal();
  });

  // Stock Master-Mix Planner controls
  document.getElementById("btn-toggle-stock-plan").addEventListener("click", () => {
    uiState.showStockPlan = !uiState.showStockPlan;
    const camp = uiState.campaigns[uiState.activeSlug];
    if (camp) renderStockPlanner(camp);
  });
  document.getElementById("btn-print-stock-plan").addEventListener("click", printStockChecklist);
  ["stock-overage-pct", "stock-dispense-ul"].forEach((id) => {
    document.getElementById(id).addEventListener("input", () => {
      const camp = uiState.campaigns[uiState.activeSlug];
      if (camp) renderStockPlanner(camp);
    });
  });

  // Peak Converter controls
  document.getElementById("btn-toggle-peak-calc").addEventListener("click", () => {
    uiState.showPeakCalc = !uiState.showPeakCalc;
    const camp = uiState.campaigns[uiState.activeSlug];
    if (camp) {
      const { space } = recomputeCampaignView(camp);
      renderPendingTable(camp, space);
    }
  });
  ["calc-is-equiv", "calc-rf"].forEach((id) => {
    document.getElementById(id).addEventListener("input", () => {
      const camp = uiState.campaigns[uiState.activeSlug];
      if (camp && uiState.showPeakCalc) {
        const { space } = recomputeCampaignView(camp);
        renderPendingTable(camp, space);
      }
    });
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

  document.getElementById("btn-add-constraint").addEventListener("click", () => {
    if (!Array.isArray(uiState.draftSpec.constraints)) uiState.draftSpec.constraints = [];
    const eff = RxnOptEngine.getEffectiveParameters(uiState.draftSpec);
    const p0 = eff[0]?.name || "";
    const p1 = eff[1]?.name || p0;
    uiState.draftSpec.constraints.push({
      clauses: [
        { param: p0, op: "=", value: "" },
        { param: p1, op: "=", value: "" },
      ],
      reason: "Incompatible combination",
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
    showLoading("Encoding SMILES, applying safety rules & designing Round 1 HTE plate...");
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
        uiState.peakEntries = {};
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
      const objName = inp.dataset.obj.toLowerCase();
      const row = camp.pendingPlate[rIdx];
      const baseBoost = camp.currentRound * 9;
      const hash = JSON.stringify(row).split("").reduce((a, c) => a + c.charCodeAt(0), 0);
      if (objName.includes("ddg")) {
        inp.value = Math.min(3.1, 0.5 + (hash % 18) * 0.12 + camp.currentRound * 0.25).toFixed(2);
      } else {
        const sim = Math.min(98.5, Math.max(18.0, 44 + baseBoost + (hash % 44) + Math.random() * 5));
        inp.value = sim.toFixed(1);
      }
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
    statusBadge.innerHTML = `<span class="status-dot"></span> RDKit WASM Ready`;
    renderSetupBuilder();
    if (uiState.activeSlug) renderActiveCampaign();
  } else {
    statusBadge.textContent = "SMILES Fallback Mode";
  }
}

window.addEventListener("DOMContentLoaded", boot);
