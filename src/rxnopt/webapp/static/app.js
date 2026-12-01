/* RxnOpt Chemist Studio Frontend Logic (Python/BoTorch Backend + Full Bench Suite) */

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
  showPeakCalc: false,
  showStockPlan: true,
  peakEntries: {},
  jsmeInstance: null,
  sketcherCallback: null,
};

function escapeAttr(val) {
  return String(val ?? "")
    .replace(/&/g, "&amp;")
    .replace(/"/g, "&quot;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;");
}

function parseNumericList(raw) {
  return RxnOptEngine.parseNumericList(raw);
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
      if (state.activeCampaign) renderActiveCampaign();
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

async function fetchMolSvg(smiles) {
  const clean = (smiles || "").trim();
  if (!clean) return { valid: false, svg: "", mw: null, molblock: "", canonical_smiles: "" };
  if (state.svgCache.has(clean)) return state.svgCache.get(clean);
  const res = await fetch(`/api/mol_svg?smiles=${encodeURIComponent(clean)}`);
  const data = await res.json();
  state.svgCache.set(clean, data);
  return data;
}

// --- 2D Molecular Sketcher Modal (JSME) & Name/CAS Lookup ---
function ensureJsmeInitialized() {
  if (state.jsmeInstance) return state.jsmeInstance;
  if (typeof window.JSApplet !== "undefined" && window.JSApplet.JSME) {
    state.jsmeInstance = new window.JSApplet.JSME("jsme-container", "100%", "385px", {
      options: "query,hydrogens,stereo,autoez",
    });
    state.jsmeInstance.setCallBack("AfterStructureModified", () => {
      try {
        const rawSmi = state.jsmeInstance.smiles();
        if (rawSmi) document.getElementById("sketcher-smiles-input").value = rawSmi;
      } catch (_) {}
    });
    return state.jsmeInstance;
  }
  return null;
}

async function loadSmilesIntoSketcherWidget(smiles) {
  const clean = String(smiles || "").trim();
  document.getElementById("sketcher-smiles-input").value = clean;
  const jsme = ensureJsmeInitialized();
  if (!jsme) {
    document.getElementById("jsme-container").innerHTML = `<div style="padding:24px;color:#475569;font-size:13px">2D Interactive Sketcher is loading from CDN (or offline). You can still use the <strong>Name / CAS Lookup</strong> bar above or edit SMILES below!</div>`;
    return;
  }
  if (!clean) {
    jsme.reset();
    return;
  }
  const info = await fetchMolSvg(clean);
  if (info.valid && info.molblock) {
    jsme.readMolFile(info.molblock);
  } else {
    jsme.readGenericMolecularInput(clean);
  }
}

function openSketcherModal(titleText, initialName, initialSmiles, onApply) {
  state.sketcherCallback = onApply;
  document.getElementById("sketcher-title").textContent = `Draw or Lookup: ${titleText || "Molecule"}`;
  document.getElementById("sketcher-name-query").value = initialName || "";
  document.getElementById("sketcher-modal").classList.remove("hidden");
  setTimeout(() => loadSmilesIntoSketcherWidget(initialSmiles), 40);
}

function closeSketcherModal() {
  document.getElementById("sketcher-modal").classList.add("hidden");
  state.sketcherCallback = null;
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

function updateLiveSolventVolBanner() {
  const spec = state.draftSpec;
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
  const spec = state.draftSpec;
  if (!badge || !spec) return;
  try {
    const sp = RxnOptEngine.buildReactionSpace(spec);
    badge.textContent =
      sp.prunedCount > 0
        ? `${sp.totalCombos.toLocaleString()} feasible (${sp.prunedCount.toLocaleString()} unsafe/incompatible excluded)`
        : `${sp.totalCombos.toLocaleString()} total combinations (all feasible)`;
  } catch (_) {
    badge.textContent = "Check SMILES / rules";
  }
}

// --- Step 1: Reaction Space, Stoichiometry & Constraints Builder ---
function loadTemplateIntoDraft(key) {
  const tpl = state.templates[key];
  if (!tpl) return;
  state.draftSpec = JSON.parse(JSON.stringify(tpl));
  if (!state.draftSpec.boiling_guard_mode) state.draftSpec.boiling_guard_mode = "warn_only";
  if (!Array.isArray(state.draftSpec.constraints)) state.draftSpec.constraints = [];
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
        <input type="text" class="input s-name" value="${escapeAttr(sub.name)}" placeholder="e.g. Benzaldehyde or CAS" />
        <div class="mini-action-bar">
          <button type="button" class="btn-mini s-btn-lookup">&#128269; Name&rarr;SMILES</button>
          <button type="button" class="btn-mini s-btn-draw">&#9999;&#65039; Draw</button>
        </div>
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
        <input type="number" step="0.01" class="input s-stock" value="${escapeAttr(sub.stock_molarity_m ?? "")}" placeholder="Auto/Solid" />
      </div>
      <div class="sub-mol-mini">Loading...</div>
      <div>
        <button class="btn-danger-sm s-del" title="Remove">&times;</button>
      </div>
    `;

    const mini = row.querySelector(".sub-mol-mini");
    const badge = row.querySelector(".s-mw-badge");
    const smiInp = row.querySelector(".s-smiles");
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
      const rMeta = state.substrateRoles.find((x) => x.value === sub.role);
      if (rMeta) {
        sub.loading_unit = rMeta.defaultUnit;
        sub.loading = rMeta.defaultLoading;
        renderSetupBuilder();
      }
    });
    let deb = null;
    smiInp.addEventListener("input", (e) => {
      sub.smiles = e.target.value;
      clearTimeout(deb);
      deb = setTimeout(refreshSubMol, 220);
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
    cWrap.innerHTML = `<div class="muted-small">No custom exclusion rules defined. Click "+ Add Incompatibility Rule" to forbid specific reagent/condition pairs.</div>`;
    return;
  }

  const getChoicesForParam = (pName) => {
    const p = effParams.find((x) => x.name === pName);
    if (!p) return [];
    if (p.kind === "chemical") return (p.items || []).map((it) => it.name);
    return parseNumericList(p.values).map(String);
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
        .map((op) => `<option value="${op}" ${op === sel ? "selected" : ""}>${op}</option>`).join("");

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
  const spec = state.draftSpec;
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
            <input type="text" class="input r-name" placeholder="Name or CAS (e.g. DABCO)" value="${escapeAttr(item.name)}" />
            <button type="button" class="btn-danger-sm r-del" title="Delete">&times;</button>
          </div>
          <div class="mini-action-bar" style="justify-content:space-between">
            <button type="button" class="btn-mini r-btn-lookup">&#128269; Lookup</button>
            <button type="button" class="btn-mini r-btn-draw">&#9999;&#65039; Draw 2D</button>
          </div>
          <input type="text" class="input r-smiles" placeholder="Paste SMILES string..." value="${escapeAttr(item.smiles)}" />
          <div class="mol-preview">Loading 2D structure...</div>
          <div class="mol-meta-line"></div>
        `;
        const preview = rCard.querySelector(".mol-preview");
        const metaLine = rCard.querySelector(".mol-meta-line");
        const smiInp = rCard.querySelector(".r-smiles");
        const updateMol = async (smi) => {
          const res = await fetchMolSvg(smi);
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
        let debounceTimer = null;
        smiInp.addEventListener("input", (e) => {
          item.smiles = e.target.value;
          clearTimeout(debounceTimer);
          debounceTimer = setTimeout(() => updateMol(item.smiles), 220);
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
          <option value="minimize" ${obj.direction === "minimize" ? "selected" : ""}>Minimize (e.g. Impurity, Cost)</option>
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
    state.peakEntries = {};
    renderActiveCampaign();
    await refreshSidebarList();
    switchTab("plate");
  } catch (err) {
    showAlert(err.message);
  } finally {
    hideLoading();
  }
}

function renderStockPlanner(camp) {
  const bodyEl = document.getElementById("stock-planner-body");
  bodyEl.classList.toggle("hidden", !state.showStockPlan);
  if (!state.showStockPlan) return;

  const overagePct = parseFloat(document.getElementById("stock-overage-pct").value) || 15;
  const targetDispenseUl = parseFloat(document.getElementById("stock-dispense-ul").value) || 50;

  // Use server-supplied recipes + live overage/aliquot scaling
  const plan = RxnOptEngine.computeStockMasterMixPlan(camp.pending_plate, camp.spec, {
    overagePct,
    targetDispenseUl,
  });

  document.getElementById("stock-vials-table").innerHTML =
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

  document.getElementById("stock-pipetting-table").innerHTML =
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
  const camp = state.activeCampaign;
  if (!camp) return;
  const overagePct = parseFloat(document.getElementById("stock-overage-pct").value) || 15;
  const targetDispenseUl = parseFloat(document.getElementById("stock-dispense-ul").value) || 50;
  const plan = RxnOptEngine.computeStockMasterMixPlan(camp.pending_plate, camp.spec, { overagePct, targetDispenseUl });

  const win = window.open("", "_blank");
  if (!win) return;
  win.document.write(`<!DOCTYPE html><html><head><title>${escapeAttr(camp.spec.name)} — Round ${camp.next_round} Bench Checklist</title>
    <style>body{font-family:sans-serif;padding:20px;color:#0f172a}table{width:100%;border-collapse:collapse;margin-bottom:20px;font-size:12px}th,td{border:1px solid #cbd5e1;padding:6px 8px;text-align:left}th{background:#f1f5f9}</style>
  </head><body>
    <h2>RxnOpt HTE Glovebox / Bench Checklist — ${escapeAttr(camp.spec.name)} (Round ${camp.next_round})</h2>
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

// --- Step 2 & 3 Rendering ---
function renderActiveCampaign() {
  const camp = state.activeCampaign;
  if (!camp) return;

  const badge = document.getElementById("active-campaign-badge");
  badge.textContent = `${camp.spec.name} (${camp.space_summary.feasible_pool_size} feasible • ${camp.spec.substrate_mmol || 0.1} mmol)`;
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
  renderStockPlanner(camp);
  renderPendingTable(camp);
  renderAnalytics(camp);
}

function renderWellGrid(camp) {
  const wrap = document.getElementById("well-grid-container");
  const { rows, cols } = camp.plate_dimensions;
  const chassis = document.createElement("div");
  chassis.className = "hte-rack-chassis";

  const colHdr = document.createElement("div");
  colHdr.className = "hte-col-headers";
  colHdr.style.gridTemplateColumns = `repeat(${cols}, minmax(44px, 1fr))`;
  for (let c = 1; c <= cols; c++) {
    const cl = document.createElement("div");
    cl.className = "hte-col-lbl";
    cl.textContent = String(c).padStart(2, "0");
    colHdr.appendChild(cl);
  }
  chassis.appendChild(colHdr);

  const byWell = new Map();
  camp.pending_plate.forEach((row, idx) => byWell.set(row.well_id, { row, idx }));

  const firstObj = camp.spec.objectives[0].name;
  const predKey = `pred_${firstObj}_mean`;
  const predValues = camp.pending_plate.map((r) => r[predKey]).filter((v) => v != null && Number.isFinite(Number(v)));
  const highThreshold =
    predValues.length >= 3
      ? Math.min(...predValues) + 0.65 * (Math.max(...predValues) - Math.min(...predValues))
      : Infinity;

  for (let r = 0; r < rows; r++) {
    const rLet = String.fromCharCode(65 + r);
    const rowLine = document.createElement("div");
    rowLine.className = "hte-row-line";

    const rLbl = document.createElement("div");
    rLbl.className = "hte-row-lbl";
    rLbl.textContent = rLet;
    rowLine.appendChild(rLbl);

    const grid = document.createElement("div");
    grid.className = "well-grid";
    grid.style.gridTemplateColumns = `repeat(${cols}, minmax(44px, 1fr))`;

    for (let c = 1; c <= cols; c++) {
      const wId = `${rLet}${String(c).padStart(2, "0")}`;
      const cell = document.createElement("div");
      const hit = byWell.get(wId);
      if (hit) {
        const predVal = hit.row[predKey];
        const isHigh = predVal != null && Number(predVal) >= highThreshold;
        cell.className = `well-cell active-well ${isHigh ? "well-tier-high" : ""} ${
          hit.idx === state.selectedWellIndex ? "selected-well" : ""
        }`;
        const volTxt = hit.row.solvent_volume_uL != null ? `${Number(hit.row.solvent_volume_uL).toFixed(0)}µL` : "";
        const warnIcon = hit.row.bp_warning ? "⚠" : "";
        cell.title = `${wId}: ${camp.spec.parameters.map((p) => `${p.name}=${hit.row[p.name]}`).join(", ")}`;
        cell.innerHTML = `
          <div>${wId}${warnIcon}</div>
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
    rowLine.appendChild(grid);
    chassis.appendChild(rowLine);
  }

  const legend = document.createElement("div");
  legend.className = "plate-legend";
  legend.innerHTML = `
    <span>&#9679; <strong style="color:#3b82f6">Sapphire:</strong> Active HTE Well &nbsp;&bull;&nbsp; &#9679; <strong style="color:#10b981">Emerald:</strong> Top GP-Predicted Tier &nbsp;&bull;&nbsp; <strong style="color:#eab308">&#9711; Gold Ring:</strong> Selected</span>
    <span>${camp.pending_plate.length} / ${rows * cols} wells occupied</span>
  `;

  wrap.innerHTML = "";
  wrap.appendChild(chassis);
  wrap.appendChild(legend);
}

async function renderWellInspector(camp, idx) {
  const box = document.getElementById("well-inspector");
  const well = camp.pending_plate[idx];
  if (!well) return;

  const recipe = (camp.well_recipes && camp.well_recipes[idx]) || [];
  const condBadges = [];
  if (well.temperature_c != null) condBadges.push(`Temp: ${well.temperature_c} °C`);
  if (well.time_h != null) condBadges.push(`Time: ${well.time_h} h`);
  if (well.concentration_m != null) condBadges.push(`Conc: ${well.concentration_m} M`);
  if (well.solvent_volume_uL != null) {
    condBadges.push(`Solvent Vol: ${well.solvent_volume_uL} µL (${well.solvent_volume_mL} mL)`);
  }

  const predLines = camp.spec.objectives
    .map((o) => {
      const m = well[`pred_${o.name}_mean`];
      const s = well[`pred_${o.name}_std`];
      return m != null
        ? `<span class="calc-pill-blue">GP Pred ${escapeAttr(o.name)}: ${Number(m).toFixed(1)} &plusmn; ${Number(s).toFixed(1)}</span>`
        : "";
    })
    .filter(Boolean)
    .join(" ");

  const recipeRowsHtml = recipe
    .map((it) => {
      const amt =
        it.volume_uL != null
          ? `<strong>${it.volume_uL} µL</strong>`
          : it.mass_mg != null
          ? `<strong>${it.mass_mg} mg</strong> (${it.mmol} mmol)`
          : it.mmol != null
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
  document.getElementById("peak-calc-toolbar").classList.toggle("hidden", !state.showPeakCalc);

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
  if (state.showPeakCalc) {
    thead += `<th>LC-MS Prod / IS Area</th><th>Chiral Peak 1 / Peak 2 (or er)</th>`;
  }
  if (hasPreds) objs.forEach((o) => (thead += `<th>GP Pred ${escapeAttr(o)}</th>`));
  objs.forEach((o) => (thead += `<th>Measured ${escapeAttr(o)} *</th>`));
  thead += `</tr></thead>`;

  let tbody = `<tbody>`;
  camp.pending_plate.forEach((row, rIdx) => {
    const pk = state.peakEntries[rIdx] || {};
    tbody += `<tr><td><strong>${row.well_id}</strong>${row.bp_warning ? ' <span title="' + escapeAttr(row.bp_warning) + '">⚠️</span>' : ""}</td>`;
    effParams.forEach((p) => (tbody += `<td>${row[p] ?? "—"}</td>`));
    extraCols.forEach((c) => (tbody += `<td><strong>${row[c] ?? "—"}</strong></td>`));

    if (state.showPeakCalc) {
      tbody += `<td>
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
        const m = row[`pred_${o}_mean`];
        const s = row[`pred_${o}_std`];
        tbody += `<td class="muted">${m != null ? `${Number(m).toFixed(1)} ± ${Number(s).toFixed(1)}` : "—"}</td>`;
      });
    }
    objs.forEach((o) => {
      const val = row[o] != null ? row[o] : "";
      tbody += `<td><input type="number" step="0.01" class="yield-input" data-row="${rIdx}" data-obj="${escapeAttr(o)}" value="${val}" placeholder="Enter..." /></td>`;
    });
    tbody += `</tr>`;
  });
  tbody += `</tbody>`;
  tbl.innerHTML = thead + tbody;

  if (state.showPeakCalc) {
    bindPeakConverterInputs(camp);
  }
}

function bindPeakConverterInputs(camp) {
  const recalcRow = (rIdx) => {
    const pk = (state.peakEntries[rIdx] = state.peakEntries[rIdx] || {});
    const isEq = parseFloat(document.getElementById("calc-is-equiv").value) || 0.25;
    const rf = parseFloat(document.getElementById("calc-rf").value) || 1.0;

    const yld = RxnOptEngine.computeYieldFromAreas(pk.prodArea, pk.isArea, isEq, rf);
    if (yld !== null) {
      const yObj = camp.spec.objectives.find((o) => o.name.toLowerCase().includes("yield")) || camp.spec.objectives[0];
      if (yObj) {
        camp.pending_plate[rIdx][yObj.name] = yld;
        const yInp = document.querySelector(`.yield-input[data-row="${rIdx}"][data-obj="${yObj.name}"]`);
        if (yInp) yInp.value = yld;
      }
    }

    const tempC = camp.pending_plate[rIdx].temperature_c ?? camp.spec.default_temperature_c ?? 25.0;
    const ch = RxnOptEngine.computeChiralMetrics(pk.majPeak, pk.minPeak, tempC);
    const readout = document.querySelector(`.pk-chiral-readout[data-row="${rIdx}"]`);
    if (ch) {
      pk.summary = `${ch.er_str} er • ${ch.ee_pct}% ee • ΔΔG‡=${ch.ddg_kcal_mol} kcal/mol`;
      if (readout) readout.textContent = pk.summary;
      camp.spec.objectives.forEach((o) => {
        const nm = o.name.toLowerCase();
        if (nm.includes("ddg")) {
          camp.pending_plate[rIdx][o.name] = ch.ddg_kcal_mol;
          const inp = document.querySelector(`.yield-input[data-row="${rIdx}"][data-obj="${o.name}"]`);
          if (inp) inp.value = ch.ddg_kcal_mol;
        } else if (nm === "ee" || nm.includes("ee_") || nm.includes("selectivity") || nm.includes("enantio")) {
          camp.pending_plate[rIdx][o.name] = ch.ee_pct;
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
      state.peakEntries[r] = state.peakEntries[r] || {};
      state.peakEntries[r].prodArea = e.target.value;
      recalcRow(r);
    });
  });
  document.querySelectorAll(".pk-is").forEach((el) => {
    el.addEventListener("input", (e) => {
      const r = parseInt(e.target.dataset.row, 10);
      state.peakEntries[r] = state.peakEntries[r] || {};
      state.peakEntries[r].isArea = e.target.value;
      recalcRow(r);
    });
  });
  document.querySelectorAll(".pk-maj").forEach((el) => {
    el.addEventListener("input", (e) => {
      const r = parseInt(e.target.dataset.row, 10);
      state.peakEntries[r] = state.peakEntries[r] || {};
      state.peakEntries[r].majPeak = e.target.value;
      recalcRow(r);
    });
  });
  document.querySelectorAll(".pk-min").forEach((el) => {
    el.addEventListener("input", (e) => {
      const r = parseInt(e.target.dataset.row, 10);
      state.peakEntries[r] = state.peakEntries[r] || {};
      state.peakEntries[r].minPeak = e.target.value;
      recalcRow(r);
    });
  });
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

  const isDark = document.body.getAttribute("data-theme") === "dark";
  const txtCol = isDark ? "#e2e8f0" : "#0f172a";
  const gridCol = isDark ? "rgba(148,163,184,0.16)" : "#e2e8f0";
  const chartBg = isDark ? "#172033" : "#f8fafc";

  const chartBox = document.getElementById("progress-chart");
  const pts = camp.round_summary.map((r) => ({
    r: r.round,
    y: Number(r[`cumulative_best_${firstObj}`]),
  }));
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
  const circles = coords
    .map(
      (c) =>
        `<circle cx="${c.x}" cy="${c.y}" r="5.5" fill="#4f46e5" stroke="#ffffff" stroke-width="2" />` +
        `<text x="${c.x}" y="${c.y - 10}" text-anchor="middle" font-size="11" font-family="JetBrains Mono, monospace" font-weight="700" fill="${txtCol}">R${c.r}: ${c.val.toFixed(1)}</text>`
    )
    .join("");
  chartBox.innerHTML = `
    <svg viewBox="0 0 ${w} ${h}" style="width:100%;height:175px;background:${chartBg};border-radius:11px;border:1px solid ${gridCol}">
      <defs>
        <linearGradient id="trajGrad" x1="0" y1="0" x2="0" y2="1">
          <stop offset="0%" stop-color="#4f46e5" stop-opacity="0.32" />
          <stop offset="100%" stop-color="#4f46e5" stop-opacity="0.0" />
        </linearGradient>
      </defs>
      <line x1="${pad}" y1="${h - pad}" x2="${w - pad}" y2="${h - pad}" stroke="${gridCol}" />
      <line x1="${pad}" y1="${h / 2}" x2="${w - pad}" y2="${h / 2}" stroke="${gridCol}" stroke-dasharray="3,3" />
      ${areaPath ? `<path d="${areaPath}" fill="url(#trajGrad)" />` : ""}
      <polyline fill="none" stroke="#4f46e5" stroke-width="3" stroke-linecap="round" stroke-linejoin="round" points="${poly}" />
      ${circles}
    </svg>
  `;

  const paretoCard = document.getElementById("pareto-card");
  if (paretoCard) {
    if (camp.spec.objectives.length >= 2 && camp.history && camp.history.length >= 2) {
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
        (camp.pareto_front || []).map((r) => `${r.round}_${r.well_id}_${r[o1]}_${r[o2]}`)
      );
      const pSorted = (camp.pareto_front || []).slice().sort((a, b) => Number(a[o1]) - Number(b[o1]));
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
  initTheme();
  const res = await fetch("/api/presets");
  const data = await res.json();
  state.presets = data.reagent_presets;
  state.templates = data.starter_templates;
  state.chemicalRoles = data.chemical_roles || [];
  state.substrateRoles = data.substrate_roles || [];
  state.numPresets = data.numerical_condition_presets || {};

  // Warm RDKit WASM quietly in background too so client-side MW in Stock Planner works immediately
  RxnOptEngine.initRDKitEngine().catch(() => {});

  const tplSelect = document.getElementById("template-select");
  tplSelect.innerHTML = Object.entries(state.templates)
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
    handleInlineNameLookup(q, (smi) => loadSmilesIntoSketcherWidget(smi), e.currentTarget);
  });
  document.getElementById("btn-load-smiles-into-sketcher").addEventListener("click", () => {
    loadSmilesIntoSketcherWidget(document.getElementById("sketcher-smiles-input").value);
  });
  document.getElementById("btn-apply-sketcher").addEventListener("click", async () => {
    let smi = document.getElementById("sketcher-smiles-input").value.trim();
    if (state.jsmeInstance) {
      try {
        const drawn = state.jsmeInstance.smiles();
        if (drawn) {
          const info = await fetchMolSvg(drawn);
          smi = info.canonical_smiles || drawn;
        }
      } catch (_) {}
    }
    if (smi && state.sketcherCallback) state.sketcherCallback(smi);
    closeSketcherModal();
  });

  // Stock Master-Mix Planner controls
  document.getElementById("btn-toggle-stock-plan").addEventListener("click", () => {
    state.showStockPlan = !state.showStockPlan;
    if (state.activeCampaign) renderStockPlanner(state.activeCampaign);
  });
  document.getElementById("btn-print-stock-plan").addEventListener("click", printStockChecklist);
  ["stock-overage-pct", "stock-dispense-ul"].forEach((id) => {
    document.getElementById(id).addEventListener("input", () => {
      if (state.activeCampaign) renderStockPlanner(state.activeCampaign);
    });
  });

  // Peak Converter controls
  document.getElementById("btn-toggle-peak-calc").addEventListener("click", () => {
    state.showPeakCalc = !state.showPeakCalc;
    if (state.activeCampaign) renderPendingTable(state.activeCampaign);
  });
  ["calc-is-equiv", "calc-rf"].forEach((id) => {
    document.getElementById(id).addEventListener("input", () => {
      if (state.activeCampaign && state.showPeakCalc) renderPendingTable(state.activeCampaign);
    });
  });

  loadTemplateIntoDraft("cn_cross_coupling");

  document.querySelectorAll(".step-tab").forEach((btn) => {
    btn.addEventListener("click", () => switchTab(btn.dataset.tab));
  });

  document.getElementById("btn-new-campaign").addEventListener("click", () => switchTab("setup"));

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

  document.getElementById("btn-add-constraint").addEventListener("click", () => {
    if (!Array.isArray(state.draftSpec.constraints)) state.draftSpec.constraints = [];
    const eff = RxnOptEngine.getEffectiveParameters(state.draftSpec);
    const p0 = eff[0]?.name || "";
    const p1 = eff[1]?.name || p0;
    state.draftSpec.constraints.push({
      clauses: [
        { param: p0, op: "=", value: "" },
        { param: p1, op: "=", value: "" },
      ],
      reason: "Incompatible combination",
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

    showLoading("Encoding SMILES, applying safety rules & designing Round 1 HTE plate...");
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
      state.peakEntries = {};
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
      const objName = inp.dataset.obj.toLowerCase();
      const row = state.activeCampaign.pending_plate[rIdx];
      const baseBoost = state.activeCampaign.current_round * 9;
      const hash = JSON.stringify(row).split("").reduce((a, c) => a + c.charCodeAt(0), 0);
      if (objName.includes("ddg")) {
        inp.value = Math.min(3.1, 0.5 + (hash % 18) * 0.12 + state.activeCampaign.current_round * 0.25).toFixed(2);
      } else {
        const sim = Math.min(98.5, Math.max(18.0, 42 + baseBoost + (hash % 45) + Math.random() * 6));
        inp.value = sim.toFixed(1);
      }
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
      state.peakEntries = {};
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
      state.peakEntries = {};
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
