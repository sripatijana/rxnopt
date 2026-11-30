/*
 * RxnOpt Browser-Native Cheminformatics & Bayesian Optimization Engine
 * - RDKit WebAssembly Morgan Fingerprints + Physicochemical Descriptors
 * - Kennard-Stone MaxMin Space-Filling Initialization
 * - Exact Cholesky Gaussian Process with Mixed Tanimoto + Matérn-5/2 Kernel
 * - Log-Marginal-Likelihood Hyperparameter Selection
 * - Parallel Batch Expected Improvement (Kriging Believer q-EI & ParEGO Multi-Objective BO)
 */

const PLATE_DIMS = {
  24: { rows: 4, cols: 6 },
  48: { rows: 6, cols: 8 },
  96: { rows: 8, cols: 12 },
  384: { rows: 16, cols: 24 },
};

const REAGENT_PRESETS = {
  common_solvents: {
    THF: "C1CCOC1",
    "1,4-Dioxane": "O1CCOCC1",
    Toluene: "Cc1ccccc1",
    MeCN: "CC#N",
    DMF: "CN(C)C=O",
    DMSO: "CS(=O)C",
    DCM: "ClCCl",
    "t-AmOH": "CCC(C)(C)O",
  },
  common_bases: {
    Et3N: "CCN(CC)CC",
    DIPEA: "CCN(C(C)C)C(C)C",
    DBU: "N1=C2CCCCN2CCC1",
    BTMG: "CN(C)C(=NC(C)(C)C)N(C)C",
    K2CO3: "C(=O)([O-])[O-].[K+].[K+]",
    Cs2CO3: "C(=O)([O-])[O-].[Cs+].[Cs+]",
    KOtBu: "CC(C)(C)[O-].[K+]",
    K3PO4: "[O-]P(=O)([O-])[O-].[K+].[K+].[K+]",
  },
  phosphine_ligands: {
    BrettPhos: "COc1ccc(OC)c(c2ccccc2P(C2CCCCC2)C2CCCCC2)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
    XPhos: "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
    SPhos: "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
    RuPhos: "CC(C)Oc1cccc(OC(C)C)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
    tBuXPhos: "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C(C)(C)C)C(C)(C)C)c(C(C)C)c1",
    CyJohnPhos: "c1ccc(-c2ccccc2P(C2CCCCC2)C2CCCCC2)cc1",
    PPh3: "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
    PCy3: "C1CCC(P(C2CCCCC2)C2CCCCC2)CC1",
  },
  organic_photocatalysts: {
    "4CzIPN": "N#Cc1c(-n2c3ccccc3c3ccccc32)c(C#N)c(-n2c3ccccc3c3ccccc32)c(-n2c3ccccc3c3ccccc32)c1-n1c2ccccc2c2ccccc21",
    Eosin_Y: "O=C1OC2(c3ccccc31)c1cc(Br)c(O)c(Br)c1Oc1c(Br)c(O)c(Br)cc12",
    Acridinium_Mes: "Cc1cc(C)c(-c2c3ccccc3[n+](C)c3ccccc23)c(C)c1",
    Benzophenone: "O=C(c1ccccc1)c1ccccc1",
  },
};

const STARTER_TEMPLATES = {
  cn_cross_coupling: {
    label: "C–N Cross-Coupling (Yield + Selectivity)",
    name: "buchwald_hartwig_hte",
    plate_format: 24,
    batch_size: 12,
    parameters: [
      {
        name: "ligand",
        kind: "chemical",
        items: [
          { name: "BrettPhos", smiles: REAGENT_PRESETS.phosphine_ligands.BrettPhos },
          { name: "XPhos", smiles: REAGENT_PRESETS.phosphine_ligands.XPhos },
          { name: "RuPhos", smiles: REAGENT_PRESETS.phosphine_ligands.RuPhos },
          { name: "SPhos", smiles: REAGENT_PRESETS.phosphine_ligands.SPhos },
          { name: "PPh3", smiles: REAGENT_PRESETS.phosphine_ligands.PPh3 },
        ],
      },
      {
        name: "base",
        kind: "chemical",
        items: [
          { name: "BTMG", smiles: REAGENT_PRESETS.common_bases.BTMG },
          { name: "DBU", smiles: REAGENT_PRESETS.common_bases.DBU },
          { name: "KOtBu", smiles: REAGENT_PRESETS.common_bases.KOtBu },
        ],
      },
      {
        name: "solvent",
        kind: "chemical",
        items: [
          { name: "1,4-Dioxane", smiles: "O1CCOCC1" },
          { name: "Toluene", smiles: "Cc1ccccc1" },
          { name: "t-AmOH", smiles: "CCC(C)(C)O" },
          { name: "DMF", smiles: "CN(C)C=O" },
        ],
      },
      {
        name: "temperature_c",
        kind: "numerical",
        unit: "°C",
        values: [60, 80, 100, 120],
      },
    ],
    objectives: [
      { name: "yield_pct", direction: "maximize", low: 0, high: 100, target_threshold: 90 },
      { name: "selectivity_pct", direction: "maximize", low: 0, high: 100, target_threshold: 95 },
    ],
  },
  photoredox_screen: {
    label: "Photoredox Catalysis HTE Screen",
    name: "photoredox_discovery",
    plate_format: 24,
    batch_size: 12,
    parameters: [
      {
        name: "photocatalyst",
        kind: "chemical",
        items: Object.entries(REAGENT_PRESETS.organic_photocatalysts).map(([name, smiles]) => ({
          name,
          smiles,
        })),
      },
      {
        name: "base",
        kind: "chemical",
        items: [
          { name: "DIPEA", smiles: "CCN(C(C)C)C(C)C" },
          { name: "DBU", smiles: "N1=C2CCCCN2CCC1" },
          { name: "Cs2CO3", smiles: "C(=O)([O-])[O-].[Cs+].[Cs+]" },
        ],
      },
      {
        name: "solvent",
        kind: "chemical",
        items: [
          { name: "MeCN", smiles: "CC#N" },
          { name: "DMSO", smiles: "CS(=O)C" },
          { name: "DMF", smiles: "CN(C)C=O" },
        ],
      },
      {
        name: "wavelength_nm",
        kind: "numerical",
        unit: "nm",
        values: [390, 427, 456],
      },
    ],
    objectives: [
      { name: "yield_pct", direction: "maximize", low: 0, high: 100, target_threshold: 85 },
    ],
  },
  blank_custom: {
    label: "Blank Custom Reaction",
    name: "my_reaction_campaign",
    plate_format: 24,
    batch_size: 12,
    parameters: [
      {
        name: "catalyst_or_ligand",
        kind: "chemical",
        items: [
          { name: "PPh3", smiles: "c1ccc(P(c2ccccc2)c2ccccc2)cc1" },
          { name: "PCy3", smiles: "C1CCC(P(C2CCCCC2)C2CCCCC2)CC1" },
        ],
      },
      {
        name: "solvent",
        kind: "chemical",
        items: [
          { name: "THF", smiles: "C1CCOC1" },
          { name: "Toluene", smiles: "Cc1ccccc1" },
          { name: "MeCN", smiles: "CC#N" },
        ],
      },
      {
        name: "temperature_c",
        kind: "numerical",
        unit: "°C",
        values: [40, 70, 100],
      },
    ],
    objectives: [
      { name: "yield_pct", direction: "maximize", low: 0, high: 100, target_threshold: 90 },
    ],
  },
};

// --- RDKit WASM Wrapper ---
let RDKitModule = null;

async function initRDKitEngine() {
  if (RDKitModule) return RDKitModule;
  if (typeof window.initRDKitModule === "function") {
    try {
      RDKitModule = await window.initRDKitModule();
      return RDKitModule;
    } catch (e) {
      console.warn("RDKit WASM failed to initialize, falling back to SMILES k-mer descriptors:", e);
    }
  }
  return null;
}

function renderMoleculeSVG(smiles, width = 180, height = 115) {
  const s = (smiles || "").trim();
  if (!s) return { valid: false, svg: "" };
  if (RDKitModule) {
    let mol = null;
    try {
      mol = RDKitModule.get_mol(s);
      if (mol && mol.is_valid()) {
        const svg = mol.get_svg(width, height);
        mol.delete();
        return { valid: true, svg };
      }
      if (mol) mol.delete();
      return { valid: false, svg: "" };
    } catch (_) {
      if (mol) mol.delete();
      return { valid: false, svg: "" };
    }
  }
  // Fallback badge if WASM still loading
  return {
    valid: s.length > 0,
    svg: `<div style="font-family:monospace;font-size:11px;padding:8px;color:#334155;word-break:break-all">${s}</div>`,
  };
}

const DESCRIPTOR_KEYS = [
  "amw",
  "crippenClogP",
  "tpsa",
  "NumHBD",
  "NumHBA",
  "NumRotatableBonds",
  "NumRings",
  "NumAromaticRings",
  "FractionCSP3",
  "NumHeavyAtoms",
  "NumHeteroatoms",
  "labuteASA",
  "hallKierAlpha",
];

function featurizeChemicalParameter(items) {
  const rawFps = [];
  const rawDescs = [];

  for (const it of items) {
    const smi = (it.smiles || "").trim();
    if (RDKitModule) {
      let mol = null;
      try {
        mol = RDKitModule.get_mol(smi);
        if (!mol || !mol.is_valid()) {
          throw new Error(`Invalid SMILES for "${it.name}": ${smi}`);
        }
        const fpBitStr = mol.get_morgan_fp(JSON.stringify({ radius: 2, nBits: 128 }));
        rawFps.push(Array.from(fpBitStr, (ch) => (ch === "1" ? 1.0 : 0.0)));
        const descObj = JSON.parse(mol.get_descriptors());
        rawDescs.push(DESCRIPTOR_KEYS.map((k) => (Number.isFinite(descObj[k]) ? Number(descObj[k]) : 0.0)));
        mol.delete();
      } catch (err) {
        if (mol) mol.delete();
        throw err;
      }
    } else {
      // Fallback hashed SMILES 3-mer fingerprint + composition features
      const bits = new Array(64).fill(0);
      for (let i = 0; i < smi.length; i++) {
        const sub = smi.slice(i, i + 3);
        let h = 2166136261;
        for (let c = 0; c < sub.length; c++) h = Math.imul(h ^ sub.charCodeAt(c), 16777619);
        bits[Math.abs(h) % 64] = 1.0;
      }
      rawFps.push(bits);
      rawDescs.push([
        smi.length,
        (smi.match(/c/g) || []).length,
        (smi.match(/[NO]/g) || []).length,
        (smi.match(/[PSFClBr]/g) || []).length,
      ]);
    }
  }

  // Drop zero-variance fingerprint columns
  const fpCols = rawFps[0].length;
  const keptFpIdx = [];
  for (let j = 0; j < fpCols; j++) {
    const v0 = rawFps[0][j];
    if (rawFps.some((r) => r[j] !== v0)) keptFpIdx.push(j);
  }
  if (keptFpIdx.length === 0) keptFpIdx.push(0);

  // Min-max normalize physicochemical descriptors to [0, 1]
  const dCols = rawDescs[0].length;
  const normDescs = rawDescs.map((r) => r.slice());
  for (let j = 0; j < dCols; j++) {
    let mn = Infinity, mx = -Infinity;
    for (let i = 0; i < rawDescs.length; i++) {
      mn = Math.min(mn, rawDescs[i][j]);
      mx = Math.max(mx, rawDescs[i][j]);
    }
    const span = mx - mn > 1e-12 ? mx - mn : 1.0;
    for (let i = 0; i < rawDescs.length; i++) {
      normDescs[i][j] = (rawDescs[i][j] - mn) / span;
    }
  }

  const lookup = {};
  items.forEach((it, idx) => {
    const fpVec = keptFpIdx.map((j) => rawFps[idx][j]);
    lookup[it.name] = { fp: fpVec, cont: normDescs[idx] };
  });

  return {
    choices: items.map((it) => it.name),
    fpDim: keptFpIdx.length,
    contDim: dCols,
    encode: (val) => lookup[val],
  };
}

function buildReactionSpace(spec) {
  const encoders = [];
  let totalFp = 0;
  let totalCont = 0;
  const paramSlices = {};

  for (const p of spec.parameters) {
    const pName = p.name.trim();
    if (p.kind === "chemical") {
      const validItems = (p.items || []).filter((it) => it.name?.trim() && it.smiles?.trim());
      if (!validItems.length) throw new Error(`Chemical parameter "${pName}" needs at least 1 SMILES.`);
      const enc = featurizeChemicalParameter(validItems);
      paramSlices[pName] = { fpStart: totalFp, fpLen: enc.fpDim, contStart: totalCont, contLen: enc.contDim };
      totalFp += enc.fpDim;
      totalCont += enc.contDim;
      encoders.push({ name: pName, kind: "chemical", choices: enc.choices, encode: enc.encode });
    } else {
      const vals = (Array.isArray(p.values) ? p.values : String(p.values).split(","))
        .map((v) => parseFloat(String(v).trim()))
        .filter((v) => Number.isFinite(v));
      if (!vals.length) throw new Error(`Numerical parameter "${pName}" needs valid numbers.`);
      const uniqueVals = Array.from(new Set(vals)).sort((a, b) => a - b);
      const mn = uniqueVals[0];
      const span = Math.max(uniqueVals[uniqueVals.length - 1] - mn, 1e-12);
      paramSlices[pName] = { fpStart: totalFp, fpLen: 0, contStart: totalCont, contLen: 1 };
      totalCont += 1;
      encoders.push({
        name: pName,
        kind: "numerical",
        choices: uniqueVals,
        encode: (val) => ({ fp: [], cont: [(Number(val) - mn) / span] }),
      });
    }
  }

  // Enumerate Cartesian product (capped at 10,000 for browser speed)
  let totalCombos = 1;
  encoders.forEach((e) => (totalCombos *= e.choices.length));

  const poolRows = [];
  if (totalCombos <= 10000) {
    const helper = (depth, current) => {
      if (depth === encoders.length) {
        poolRows.push({ ...current });
        return;
      }
      const enc = encoders[depth];
      for (const ch of enc.choices) {
        current[enc.name] = ch;
        helper(depth + 1, current);
      }
    };
    helper(0, {});
  } else {
    const seen = new Set();
    let guard = 0;
    while (poolRows.length < 10000 && guard < 30000) {
      guard++;
      const rec = {};
      encoders.forEach((e) => {
        rec[e.name] = e.choices[Math.floor(Math.random() * e.choices.length)];
      });
      const k = encoders.map((e) => rec[e.name]).join("|");
      if (!seen.has(k)) {
        seen.add(k);
        poolRows.push(rec);
      }
    }
  }

  const encodeRow = (row) => {
    const fp = [];
    const cont = [];
    for (const enc of encoders) {
      const part = enc.encode(row[enc.name]);
      for (let i = 0; i < part.fp.length; i++) fp.push(part.fp[i]);
      for (let i = 0; i < part.cont.length; i++) cont.push(part.cont[i]);
    }
    return { fp, cont, full: fp.concat(cont) };
  };

  const poolFeats = poolRows.map(encodeRow);
  const rowKey = (row) =>
    encoders.map((e) => (e.kind === "numerical" ? Number(row[e.name]).toFixed(4) : String(row[e.name]))).join("|");

  return {
    encoders,
    paramSlices,
    totalCombos,
    poolRows,
    poolFeats,
    totalFp,
    totalCont,
    numFeatures: totalFp + totalCont,
    encodeRow,
    rowKey,
  };
}

// --- Linear Algebra & Exact Gaussian Process ---
function choleskyDecompose(A) {
  const n = A.length;
  const L = Array.from({ length: n }, () => new Float64Array(n));
  for (let i = 0; i < n; i++) {
    for (let j = 0; j <= i; j++) {
      let sum = A[i][j];
      for (let k = 0; k < j; k++) sum -= L[i][k] * L[j][k];
      if (i === j) {
        if (sum <= 1e-12) return null;
        L[i][j] = Math.sqrt(sum);
      } else {
        L[i][j] = sum / L[j][j];
      }
    }
  }
  return L;
}

function solveLowerTriangular(L, b) {
  const n = L.length;
  const x = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    let s = b[i];
    for (let k = 0; k < i; k++) s -= L[i][k] * x[k];
    x[i] = s / L[i][i];
  }
  return x;
}

function solveCholesky(L, b) {
  const y = solveLowerTriangular(L, b);
  const n = L.length;
  const x = new Float64Array(n);
  for (let i = n - 1; i >= 0; i--) {
    let s = y[i];
    for (let k = i + 1; k < n; k++) s -= L[k][i] * x[k];
    x[i] = s / L[i][i];
  }
  return x;
}

function mixedChemicalKernel(f1, f2, lengthscale) {
  let kTan = 1.0;
  const hasFp = f1.fp.length > 0;
  if (hasFp) {
    let dot = 0.0, n1 = 0.0, n2 = 0.0;
    for (let i = 0; i < f1.fp.length; i++) {
      const a = f1.fp[i], b = f2.fp[i];
      dot += a * b;
      n1 += a * a;
      n2 += b * b;
    }
    const denom = n1 + n2 - dot;
    kTan = denom < 1e-9 ? 1.0 : dot / denom;
  }

  let kMat = 1.0;
  const hasCont = f1.cont.length > 0;
  if (hasCont) {
    let sq = 0.0;
    const invL2 = 1.0 / (lengthscale * lengthscale);
    for (let i = 0; i < f1.cont.length; i++) {
      const d = f1.cont[i] - f2.cont[i];
      sq += d * d * invL2;
    }
    const r = Math.sqrt(5.0 * sq);
    kMat = (1.0 + r + (5.0 * sq) / 3.0) * Math.exp(-r);
  }

  if (hasFp && hasCont) {
    return 0.45 * (kTan * kMat) + 0.30 * kTan + 0.25 * kMat;
  }
  return hasFp ? kTan : kMat;
}

function fitExactGP(trainFeats, rawTargets) {
  const n = trainFeats.length;
  let meanY = 0;
  for (let i = 0; i < n; i++) meanY += rawTargets[i];
  meanY /= n;

  let varY = 0;
  for (let i = 0; i < n; i++) varY += (rawTargets[i] - meanY) ** 2;
  const stdY = Math.sqrt(varY / Math.max(n - 1, 1)) || 1.0;
  const yNorm = rawTargets.map((v) => (v - meanY) / stdY);

  // Maximize Exact Log Marginal Likelihood across lengthscale & noise grid
  const lengthscales = [0.35, 0.7, 1.2, 2.0, 3.5];
  const noises = [0.005, 0.02, 0.08, 0.2];

  let bestMll = -Infinity;
  let bestState = null;

  for (const ls of lengthscales) {
    const baseK = Array.from({ length: n }, () => new Float64Array(n));
    for (let i = 0; i < n; i++) {
      for (let j = i; j < n; j++) {
        const kv = mixedChemicalKernel(trainFeats[i], trainFeats[j], ls);
        baseK[i][j] = kv;
        baseK[j][i] = kv;
      }
    }
    for (const noise of noises) {
      const K = baseK.map((r, idx) => {
        const copy = Float64Array.from(r);
        copy[idx] += noise;
        return copy;
      });
      const L = choleskyDecompose(K);
      if (!L) continue;
      const alpha = solveCholesky(L, yNorm);
      let quad = 0.0, logDet = 0.0;
      for (let i = 0; i < n; i++) {
        quad += yNorm[i] * alpha[i];
        logDet += Math.log(L[i][i]);
      }
      const mll = -0.5 * quad - logDet - 0.5 * n * Math.log(2 * Math.PI);
      if (mll > bestMll) {
        bestMll = mll;
        bestState = { L, alpha, ls, noise, meanY, stdY, trainFeats };
      }
    }
  }

  // Fallback with larger jitter if needed
  if (!bestState) {
    const ls = 1.0, noise = 0.25;
    const K = Array.from({ length: n }, (_, i) =>
      Float64Array.from({ length: n }, (__, j) =>
        mixedChemicalKernel(trainFeats[i], trainFeats[j], ls) + (i === j ? noise : 0)
      )
    );
    const L = choleskyDecompose(K);
    const alpha = solveCholesky(L, yNorm);
    bestState = { L, alpha, ls, noise, meanY, stdY, trainFeats };
  }

  return {
    predictSingle(feat) {
      const kStar = new Float64Array(n);
      for (let i = 0; i < n; i++) {
        kStar[i] = mixedChemicalKernel(bestState.trainFeats[i], feat, bestState.ls);
      }
      let muNorm = 0.0;
      for (let i = 0; i < n; i++) muNorm += kStar[i] * bestState.alpha[i];
      const v = solveLowerTriangular(bestState.L, kStar);
      let vSq = 0.0;
      for (let i = 0; i < n; i++) vSq += v[i] * v[i];
      const kSelf = mixedChemicalKernel(feat, feat, bestState.ls);
      const varNorm = Math.max(1e-6, kSelf - vSq);
      return {
        mean: bestState.meanY + muNorm * bestState.stdY,
        std: Math.sqrt(varNorm) * bestState.stdY,
      };
    },
  };
}

// Standard Normal PDF & CDF for Analytic Expected Improvement
function normPdf(z) {
  return Math.exp(-0.5 * z * z) / Math.sqrt(2 * Math.PI);
}

function normCdf(z) {
  const t = 1.0 / (1.0 + 0.2316419 * Math.abs(z));
  const d = 0.3989422804014327 * Math.exp(-0.5 * z * z);
  const p = d * t * (0.31938153 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + 1.330274429 * t))));
  return z > 0 ? 1.0 - p : p;
}

function expectedImprovement(mean, std, bestY) {
  if (std <= 1e-9) return Math.max(0, mean - bestY);
  const z = (mean - bestY - 0.01) / std;
  return (mean - bestY - 0.01) * normCdf(z) + std * normPdf(z);
}

// --- Cold-Start Kennard-Stone MaxMin Sampler ---
function sampleColdStartMaxMin(availIndices, poolFeats, batchSize) {
  const k = Math.min(batchSize, availIndices.length);
  if (k <= 0) return [];
  const d = poolFeats[0].full.length;
  const centroid = new Float64Array(d);
  for (const idx of availIndices) {
    const f = poolFeats[idx].full;
    for (let j = 0; j < d; j++) centroid[j] += f[j] / availIndices.length;
  }

  const distSq = (a, b) => {
    let s = 0;
    for (let j = 0; j < d; j++) s += (a[j] - b[j]) ** 2;
    return s;
  };

  let firstPos = 0, bestCenterDist = Infinity;
  availIndices.forEach((idx, pos) => {
    const ds = distSq(poolFeats[idx].full, centroid);
    if (ds < bestCenterDist) {
      bestCenterDist = ds;
      firstPos = pos;
    }
  });

  const chosenPos = [firstPos];
  const minDists = availIndices.map((idx) => distSq(poolFeats[idx].full, poolFeats[availIndices[firstPos]].full));
  minDists[firstPos] = -1;

  for (let step = 1; step < k; step++) {
    let nxt = 0, mx = -1;
    for (let p = 0; p < availIndices.length; p++) {
      if (minDists[p] > mx) {
        mx = minDists[p];
        nxt = p;
      }
    }
    chosenPos.push(nxt);
    const fNew = poolFeats[availIndices[nxt]].full;
    for (let p = 0; p < availIndices.length; p++) {
      if (minDists[p] >= 0) {
        minDists[p] = Math.min(minDists[p], distSq(poolFeats[availIndices[p]].full, fNew));
      }
    }
    minDists[nxt] = -1;
  }

  return chosenPos.map((p) => availIndices[p]);
}

// --- Parallel Batch BO via Kriging Believer + EI / ParEGO ---
function proposeNextBatch(space, objectives, history, batchSize) {
  const testedKeys = new Set(history.map((r) => space.rowKey(r)));
  const availIndices = [];
  space.poolRows.forEach((r, idx) => {
    if (!testedKeys.has(space.rowKey(r))) availIndices.push(idx);
  });
  if (availIndices.length === 0) {
    throw new Error("All candidate reactions in this ReactionSpace have already been tested!");
  }

  if (history.length < 4) {
    const sel = sampleColdStartMaxMin(availIndices, space.poolFeats, batchSize);
    return sel.map((idx) => ({
      ...space.poolRows[idx],
      design_method: "cold_start_maxmin",
    }));
  }

  // Fit base GPs on real observations for accurate posterior mean/std display
  const obsFeats = history.map((r) => space.encodeRow(r));
  const baseGps = objectives.map((obj) => {
    const sign = obj.direction === "minimize" ? -1.0 : 1.0;
    const yMax = history.map((r) => Number(r[obj.name]) * sign);
    return { obj, sign, gp: fitExactGP(obsFeats, yMax) };
  });

  // Sequential Kriging Believer batch selection for q parallel HTE wells
  const q = Math.min(batchSize, availIndices.length);
  const workingFeats = obsFeats.slice();
  const workingYByObj = objectives.map((obj) => {
    const sign = obj.direction === "minimize" ? -1.0 : 1.0;
    return history.map((r) => Number(r[obj.name]) * sign);
  });

  const remaining = new Set(availIndices);
  const selectedIndices = [];
  const selectedAcq = [];

  for (let step = 0; step < q; step++) {
    let scalarY;
    if (objectives.length === 1) {
      scalarY = workingYByObj[0].slice();
    } else {
      // ParEGO random augmented Chebyshev scalarization across batch steps to sweep Pareto front
      const rawW = objectives.map((_, m) => 0.15 + ((step * 0.6180339887 + m * 0.37) % 1.0));
      const wSum = rawW.reduce((a, b) => a + b, 0);
      const weights = rawW.map((w) => w / wSum);

      const norms = workingYByObj.map((arr) => {
        const mn = Math.min(...arr), mx = Math.max(...arr);
        const sp = Math.max(mx - mn, 1e-9);
        return arr.map((v) => (v - mn) / sp);
      });

      scalarY = workingFeats.map((_, i) => {
        let weightedSum = 0, maxTerm = -Infinity;
        for (let m = 0; m < objectives.length; m++) {
          const u = weights[m] * norms[m][i];
          weightedSum += u;
          if (u > maxTerm) maxTerm = u;
        }
        return maxTerm + 0.05 * weightedSum;
      });
    }

    const stepGp = fitExactGP(workingFeats, scalarY);
    const bestSoFar = Math.max(...scalarY);

    let bestIdx = -1, bestEi = -Infinity, bestHallucinated = 0;
    for (const cIdx of remaining) {
      const pred = stepGp.predictSingle(space.poolFeats[cIdx]);
      const ei = expectedImprovement(pred.mean, pred.std, bestSoFar);
      if (ei > bestEi) {
        bestEi = ei;
        bestIdx = cIdx;
        bestHallucinated = pred.mean;
      }
    }

    selectedIndices.push(bestIdx);
    selectedAcq.push(bestEi);
    remaining.delete(bestIdx);

    // Hallucinate posterior mean into working set so next well in plate explores elsewhere
    workingFeats.push(space.poolFeats[bestIdx]);
    if (objectives.length === 1) {
      workingYByObj[0].push(bestHallucinated);
    } else {
      baseGps.forEach((bg, m) => {
        const p = bg.gp.predictSingle(space.poolFeats[bestIdx]);
        workingYByObj[m].push(p.mean);
      });
    }
  }

  const methodTag = objectives.length > 1 ? "bo_pareto_qei" : "bo_kriging_qei";
  return selectedIndices.map((idx, sPos) => {
    const row = { ...space.poolRows[idx], design_method: methodTag, acquisition_score: Number(selectedAcq[sPos].toFixed(5)) };
    baseGps.forEach(({ obj, sign, gp }) => {
      const p = gp.predictSingle(space.poolFeats[idx]);
      row[`pred_${obj.name}_mean`] = Number((p.mean * sign).toFixed(2));
      row[`pred_${obj.name}_std`] = Number(p.std.toFixed(2));
    });
    return row;
  });
}

function formatPlateWells(rows, objectives, roundNum, plateFormat) {
  const { rows: nRows, cols: nCols } = PLATE_DIMS[plateFormat] || PLATE_DIMS[24];
  return rows.map((r, idx) => {
    const plateNum = Math.floor(idx / plateFormat) + 1;
    const local = idx % plateFormat;
    const rIdx = Math.floor(local / nCols);
    const cNum = (local % nCols) + 1;
    const rLet = String.fromCharCode(65 + rIdx);
    const wellId = `${rLet}${String(cNum).padStart(2, "0")}`;
    const out = {
      round: roundNum,
      plate_number: plateNum,
      well_id: wellId,
      row: rLet,
      column: cNum,
      ...r,
    };
    objectives.forEach((o) => {
      if (!(o.name in out)) out[o.name] = null;
    });
    return out;
  });
}

function computeCampaignAnalytics(space, spec, history) {
  if (!history.length) {
    return { roundSummary: [], bestExperiments: [], paretoFront: [], importance: [], isConverged: false };
  }
  const objectives = spec.objectives;
  const rounds = Array.from(new Set(history.map((r) => r.round || 1))).sort((a, b) => a - b);

  const roundSummary = rounds.map((rNum) => {
    const rRows = history.filter((x) => (x.round || 1) === rNum);
    const cumRows = history.filter((x) => (x.round || 1) <= rNum);
    const rec = {
      round: rNum,
      round_experiments: rRows.length,
      cumulative_experiments: cumRows.length,
    };
    objectives.forEach((o) => {
      const rVals = rRows.map((x) => Number(x[o.name]));
      const cVals = cumRows.map((x) => Number(x[o.name]));
      rec[`round_best_${o.name}`] = Number((o.direction === "minimize" ? Math.min(...rVals) : Math.max(...rVals)).toFixed(2));
      rec[`cumulative_best_${o.name}`] = Number((o.direction === "minimize" ? Math.min(...cVals) : Math.max(...cVals)).toFixed(2));
    });
    return rec;
  });

  // Check convergence
  const withThresh = objectives.filter((o) => o.target_threshold !== null && o.target_threshold !== "" && o.target_threshold !== undefined);
  const isConverged =
    withThresh.length > 0 &&
    history.some((row) =>
      withThresh.every((o) =>
        o.direction === "minimize"
          ? Number(row[o.name]) <= Number(o.target_threshold)
          : Number(row[o.name]) >= Number(o.target_threshold)
      )
    );

  // Best experiments ranking
  const scored = history.map((r) => ({ ...r }));
  if (objectives.length === 1) {
    const o = objectives[0];
    scored.sort((a, b) => (o.direction === "minimize" ? a[o.name] - b[o.name] : b[o.name] - a[o.name]));
  } else {
    objectives.forEach((o) => {
      const sign = o.direction === "minimize" ? -1 : 1;
      const vals = scored.map((r) => Number(r[o.name]) * sign);
      const mn = Math.min(...vals), mx = Math.max(...vals);
      const sp = Math.max(mx - mn, 1e-9);
      scored.forEach((r, i) => {
        r.composite_score = Number(((r.composite_score || 0) + (vals[i] - mn) / sp).toFixed(4));
      });
    });
    scored.sort((a, b) => b.composite_score - a.composite_score);
  }

  // Non-dominated Pareto front
  const paretoFront = history.filter((cand, i) => {
    return !history.some((other, j) => {
      if (i === j) return false;
      let allGe = true, strictGt = false;
      for (const o of objectives) {
        const s = o.direction === "minimize" ? -1 : 1;
        const va = Number(cand[o.name]) * s;
        const vb = Number(other[o.name]) * s;
        if (vb < va) allGe = false;
        if (vb > va) strictGt = true;
      }
      return allGe && strictGt;
    });
  });

  // GP Permutation Importance per reaction parameter
  let importance = [];
  if (history.length >= 4) {
    const firstObj = objectives[0];
    const sign = firstObj.direction === "minimize" ? -1 : 1;
    const obsFeats = history.map((r) => space.encodeRow(r));
    const y = history.map((r) => Number(r[firstObj.name]) * sign);
    const gp = fitExactGP(obsFeats, y);
    const basePreds = obsFeats.map((f) => gp.predictSingle(f).mean);

    const rawImp = spec.parameters.map((p) => {
      let diffSq = 0;
      for (let i = 0; i < history.length; i++) {
        // Permute parameter p across observed rows
        const permRow = { ...history[i], [p.name]: history[(i + 1) % history.length][p.name] };
        const pPred = gp.predictSingle(space.encodeRow(permRow)).mean;
        diffSq += (basePreds[i] - pPred) ** 2;
      }
      return { parameter: p.name, score: Math.sqrt(diffSq / history.length) + 1e-6 };
    });
    const tot = rawImp.reduce((a, b) => a + b.score, 0) || 1;
    importance = rawImp
      .map((x) => ({ parameter: x.parameter, importance: x.score / tot }))
      .sort((a, b) => b.importance - a.importance);
  }

  return {
    roundSummary,
    bestExperiments: scored.slice(0, 8),
    paretoFront,
    importance,
    isConverged,
  };
}

window.RxnOptEngine = {
  PLATE_DIMS,
  REAGENT_PRESETS,
  STARTER_TEMPLATES,
  initRDKitEngine,
  renderMoleculeSVG,
  buildReactionSpace,
  proposeNextBatch,
  formatPlateWells,
  computeCampaignAnalytics,
};
