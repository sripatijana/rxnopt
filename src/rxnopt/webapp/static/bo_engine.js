/*
 * RxnOpt Browser-Native Cheminformatics, Stoichiometry & Bayesian Optimization Engine
 * - RDKit WebAssembly Morgan Fingerprints + Physicochemical Descriptors + Exact Molecular Weights
 * - Full Reaction Stoichiometry (Substrates, Catalyst/Ligand mol%, Reagent equiv, Stock M, Solvent Volume µL/mL)
 * - Kennard-Stone MaxMin Space-Filling Initialization
 * - Exact Cholesky Gaussian Process with Mixed Tanimoto + Matérn-5/2 Kernel
 * - Parallel Batch Expected Improvement (Kriging Believer q-EI & ParEGO Multi-Objective BO)
 */

const PLATE_DIMS = {
  24: { rows: 4, cols: 6 },
  48: { rows: 6, cols: 8 },
  96: { rows: 8, cols: 12 },
  384: { rows: 16, cols: 24 },
};

const CHEMICAL_ROLES = [
  { value: "catalyst", label: "Catalyst", defaultUnit: "mol%", defaultLoading: "5.0" },
  { value: "ligand", label: "Ligand", defaultUnit: "mol%", defaultLoading: "10.0" },
  { value: "photocatalyst", label: "Photocatalyst", defaultUnit: "mol%", defaultLoading: "2.0" },
  { value: "base", label: "Base", defaultUnit: "equiv", defaultLoading: "1.5" },
  { value: "reactant", label: "Substrate / Coupling Partner", defaultUnit: "equiv", defaultLoading: "1.5" },
  { value: "additive", label: "Additive / Co-catalyst", defaultUnit: "equiv", defaultLoading: "0.5" },
  { value: "solvent", label: "Solvent (Volume from Conc.)", defaultUnit: "vol", defaultLoading: "" },
];

const SUBSTRATE_ROLES = [
  { value: "limiting_substrate", label: "Limiting Substrate (1.0 equiv)", defaultUnit: "equiv", defaultLoading: "1.0" },
  { value: "reactant_partner", label: "Reactant / Coupling Partner", defaultUnit: "equiv", defaultLoading: "1.5" },
  { value: "third_component", label: "3rd Component / Radical Trap", defaultUnit: "equiv", defaultLoading: "2.0" },
  { value: "metal_precursor", label: "Fixed Metal Precursor / Co-cat.", defaultUnit: "mol%", defaultLoading: "5.0" },
  { value: "additive_fixed", label: "Fixed Additive / Oxidant", defaultUnit: "equiv", defaultLoading: "1.0" },
  { value: "internal_standard", label: "Internal Standard", defaultUnit: "equiv", defaultLoading: "0.25" },
];

const NUMERICAL_CONDITION_PRESETS = {
  temperature_c: {
    label: "Temperature (°C)",
    name: "temperature_c",
    unit: "°C",
    values: [40, 60, 80, 100],
  },
  time_h: {
    label: "Reaction Time (h)",
    name: "time_h",
    unit: "h",
    values: [6, 12, 18, 24],
  },
  concentration_m: {
    label: "Concentration (M → Auto Solvent Vol)",
    name: "concentration_m",
    unit: "M",
    values: [0.05, 0.10, 0.20],
  },
  solvent_volume_ul: {
    label: "Direct Solvent Volume (µL)",
    name: "solvent_volume_ul",
    unit: "µL",
    values: [250, 500, 1000],
  },
  catalyst_mol_pct: {
    label: "Catalyst Loading (mol%)",
    name: "catalyst_mol_pct",
    unit: "mol%",
    values: [2.5, 5.0, 10.0],
  },
  ligand_mol_pct: {
    label: "Ligand Loading (mol%)",
    name: "ligand_mol_pct",
    unit: "mol%",
    values: [5.0, 10.0, 15.0],
  },
  base_equiv: {
    label: "Base Equivalents (equiv)",
    name: "base_equiv",
    unit: "equiv",
    values: [1.0, 1.5, 2.0, 3.0],
  },
  reagent_equiv: {
    label: "Partner / Reagent Equivalents (equiv)",
    name: "reagent_equiv",
    unit: "equiv",
    values: [1.0, 1.5, 2.0],
  },
  wavelength_nm: {
    label: "LED Wavelength (nm)",
    name: "wavelength_nm",
    unit: "nm",
    values: [390, 427, 456, 525],
  },
  light_intensity_pct: {
    label: "Light Intensity (%)",
    name: "light_intensity_pct",
    unit: "%",
    values: [25, 50, 100],
  },
  current_ma: {
    label: "Electrochemical Current (mA)",
    name: "current_ma",
    unit: "mA",
    values: [2.0, 5.0, 10.0],
  },
  stir_rpm: {
    label: "Stirring Rate (rpm)",
    name: "stir_rpm",
    unit: "rpm",
    values: [400, 700, 1000],
  },
};

const SOLVENT_BOILING_POINTS_C = {
  dcm: 40,
  dichloromethane: 40,
  ch2cl2: 40,
  mtbe: 55,
  tbme: 55,
  acetone: 56,
  chloroform: 61,
  chcl3: 61,
  meoh: 65,
  methanol: 65,
  thf: 66,
  tetrahydrofuran: 66,
  dipe: 68,
  hexane: 69,
  etoac: 77,
  "ethyl acetate": 77,
  etoh: 78,
  ethanol: 78,
  mecn: 82,
  acetonitrile: 82,
  dce: 84,
  "1,2-dichloroethane": 84,
  dme: 85,
  water: 100,
  h2o: 100,
  "1,4-dioxane": 101,
  dioxane: 101,
  "t-amoh": 102,
  phcf3: 102,
  trifluorotoluene: 102,
  cpme: 106,
  toluene: 111,
  "n-buoh": 118,
  "p-xylene": 138,
  xylene: 138,
  dmf: 153,
  dmac: 165,
  dmso: 189,
  nmp: 202,
};

const BUILT_IN_NAME_LOOKUP = {
  benzaldehyde: "O=Cc1ccccc1",
  "4-bromoanisole": "COc1ccc(Br)cc1",
  bromobenzene: "Brc1ccccc1",
  chlorobenzene: "Clc1ccccc1",
  iodobenzene: "Ic1ccccc1",
  styrene: "C=Cc1ccccc1",
  morpholine: "C1COCCN1",
  piperidine: "C1CCNCC1",
  aniline: "Nc1ccccc1",
  "ethyl bromodifluoroacetate": "CCOC(=O)C(F)(F)Br",
  dodecane: "CCCCCCCCCCCC",
  mesitylene: "Cc1cc(C)cc(C)c1",
  "1,3,5-trimethoxybenzene": "COc1cc(OC)cc(OC)c1",
  ferrocene: "[Fe].c1cccc1.c1cccc1",
  tempo: "CC1(C)CCCC(C)(C)N1[O]",
  thf: "C1CCOC1",
  mtbe: "COC(C)(C)C",
  cpme: "COC1CCCC1",
  dipe: "CC(C)OC(C)C",
  toluene: "Cc1ccccc1",
  "1,4-dioxane": "O1CCOCC1",
  dioxane: "O1CCOCC1",
  mecn: "CC#N",
  acetonitrile: "CC#N",
  dmf: "CN(C)C=O",
  dmso: "CS(=O)C",
  dcm: "ClCCl",
  dce: "ClCCCl",
  etoac: "CC(=O)OCC",
  methanol: "CO",
  ethanol: "CCO",
  "p-xylene": "Cc1ccc(C)cc1",
  phcf3: "FC(F)(F)c1ccccc1",
  cs2co3: "C(=O)([O-])[O-].[Cs+].[Cs+]",
  k2co3: "C(=O)([O-])[O-].[K+].[K+]",
  na2co3: "C(=O)([O-])[O-].[Na+].[Na+]",
  k3po4: "[O-]P(=O)([O-])[O-].[K+].[K+].[K+]",
  koac: "CC(=O)[O-].[K+]",
  csoac: "CC(=O)[O-].[Cs+]",
  naoac: "CC(=O)[O-].[Na+]",
  kotbu: "CC(C)(C)[O-].[K+]",
  naotbu: "CC(C)(C)[O-].[Na+]",
  et3n: "CCN(CC)CC",
  triethylamine: "CCN(CC)CC",
  dipea: "CCN(C(C)C)C(C)C",
  dbu: "N1=C2CCCCN2CCC1",
  dabco: "C1CN2CCN1CC2",
  btmg: "CN(C)C(=NC(C)(C)C)N(C)C",
  pyridine: "c1ccncc1",
  "2,6-lutidine": "Cc1cccc(C)n1",
  pph3: "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
  pcy3: "C1CCC(P(C2CCCCC2)C2CCCCC2)CC1",
  xphos: "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
  sphos: "COc1cccc(OC)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
  ruphos: "CC(C)Oc1cccc(OC(C)C)c1-c1ccccc1P(C1CCCCC1)C1CCCCC1",
  brettphos: "COc1ccc(OC)c(c2ccccc2P(C2CCCCC2)C2CCCCC2)c1-c1c(C(C)C)cc(C(C)C)cc1C(C)C",
  tbuxphos: "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C(C)(C)C)C(C)(C)C)c(C(C)C)c1",
  "4czipn": "N#Cc1c(-n2c3ccccc3c3ccccc32)c(C#N)c(-n2c3ccccc3c3ccccc32)c(-n2c3ccccc3c3ccccc32)c1-n1c2ccccc2c2ccccc21",
};

const REAGENT_PRESETS = {
  common_solvents: {
    THF: "C1CCOC1",
    MTBE: "COC(C)(C)C",
    CPME: "COC1CCCC1",
    "1,4-Dioxane": "O1CCOCC1",
    Toluene: "Cc1ccccc1",
    PhCF3: "FC(F)(F)c1ccccc1",
    MeCN: "CC#N",
    DMF: "CN(C)C=O",
    DMSO: "CS(=O)C",
    DCM: "ClCCl",
    "t-AmOH": "CCC(C)(C)O",
  },
  common_bases: {
    Cs2CO3: "C(=O)([O-])[O-].[Cs+].[Cs+]",
    K2CO3: "C(=O)([O-])[O-].[K+].[K+]",
    KOAc: "CC(=O)[O-].[K+]",
    CsOAc: "CC(=O)[O-].[Cs+]",
    K3PO4: "[O-]P(=O)([O-])[O-].[K+].[K+].[K+]",
    KOtBu: "CC(C)(C)[O-].[K+]",
    BTMG: "CN(C)C(=NC(C)(C)C)N(C)C",
    DBU: "N1=C2CCCCN2CCC1",
    DIPEA: "CCN(C(C)C)C(C)C",
    Et3N: "CCN(CC)CC",
    DABCO: "C1CN2CCN1CC2",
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
  chiral_box_and_nhc_catalysts: {
    "iPr-BiOx": "CC(C)[C@H]1COC(C2=N[C@@H](C(C)C)CO2)=N1",
    "tBu-BOX": "CC(C)(C)[C@H]1COC(C([C@@H]2COC(=N2)C(C)(C)C)(C)C)=N1",
    "Indane-Triazolium": "Fc1c(F)c(F)c(-n2c[n+]3c(n2)CO[C@H]2Cc4ccccc4[C@H]23)c(F)c1F",
    "Chiral-Thiazolium-C7": "C[C@H](c1ccccc1)c1cccc([C@H](C)c2ccccc2)c1-[n+]1csc2c1CCCCC2",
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
    label: "C–N Cross-Coupling (Stoichiometry + Conc. + Time + Temp)",
    name: "buchwald_hartwig_hte",
    plate_format: 24,
    batch_size: 12,
    substrate_mmol: 0.10,
    default_concentration_m: 0.10,
    default_time_h: 18.0,
    default_temperature_c: 80.0,
    substrates: [
      {
        name: "4-Bromoanisole (1a)",
        role: "limiting_substrate",
        smiles: "COc1ccc(Br)cc1",
        loading: "1.0",
        loading_unit: "equiv",
        stock_molarity_m: "",
      },
      {
        name: "Morpholine (2a)",
        role: "reactant_partner",
        smiles: "C1COCCN1",
        loading: "1.2",
        loading_unit: "equiv",
        stock_molarity_m: "",
      },
      {
        name: "Pd(OAc)2 Precursor",
        role: "metal_precursor",
        smiles: "CC(=O)O.CC(=O)O.[Pd]",
        loading: "2.5",
        loading_unit: "mol%",
        stock_molarity_m: "",
      },
    ],
    parameters: [
      {
        name: "ligand",
        kind: "chemical",
        role: "ligand",
        loading: "5.0",
        loading_unit: "mol%",
        stock_molarity_m: "",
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
        role: "base",
        loading: "1.5",
        loading_unit: "equiv",
        stock_molarity_m: "",
        items: [
          { name: "BTMG", smiles: REAGENT_PRESETS.common_bases.BTMG },
          { name: "DBU", smiles: REAGENT_PRESETS.common_bases.DBU },
          { name: "KOtBu", smiles: REAGENT_PRESETS.common_bases.KOtBu },
          { name: "Cs2CO3", smiles: REAGENT_PRESETS.common_bases.Cs2CO3 },
        ],
      },
      {
        name: "solvent",
        kind: "chemical",
        role: "solvent",
        loading: "",
        loading_unit: "vol",
        stock_molarity_m: "",
        items: [
          { name: "1,4-Dioxane", smiles: "O1CCOCC1" },
          { name: "Toluene", smiles: "Cc1ccccc1" },
          { name: "t-AmOH", smiles: "CCC(C)(C)O" },
          { name: "THF", smiles: "C1CCOC1" },
        ],
      },
      {
        name: "temperature_c",
        kind: "numerical",
        unit: "°C",
        values: [60, 80, 100],
      },
      {
        name: "time_h",
        kind: "numerical",
        unit: "h",
        values: [6, 16, 24],
      },
      {
        name: "concentration_m",
        kind: "numerical",
        unit: "M",
        values: [0.05, 0.10, 0.20],
      },
    ],
    objectives: [
      { name: "yield_pct", direction: "maximize", low: 0, high: 100, target_threshold: 90 },
      { name: "selectivity_pct", direction: "maximize", low: 0, high: 100, target_threshold: 95 },
    ],
    boiling_guard_mode: "exclude_sealed",
    constraints: [
      {
        clauses: [
          { param: "base", op: "=", value: "KOtBu" },
          { param: "temperature_c", op: ">=", value: "100" },
        ],
        reason: "Avoid strong alkoxide thermal decomposition at >= 100 °C",
      },
    ],
  },
  asymmetric_catalysis: {
    label: "Asymmetric Catalysis (Yield + % ee, Multi-Component)",
    name: "asymmetric_catalysis_opt",
    plate_format: 24,
    batch_size: 12,
    substrate_mmol: 0.10,
    default_concentration_m: 0.10,
    default_time_h: 18.0,
    default_temperature_c: 60.0,
    substrates: [
      {
        name: "Benzaldehyde (1a)",
        role: "limiting_substrate",
        smiles: "O=Cc1ccccc1",
        loading: "1.0",
        loading_unit: "equiv",
        stock_molarity_m: "",
      },
      {
        name: "Styrene (2a)",
        role: "reactant_partner",
        smiles: "C=Cc1ccccc1",
        loading: "1.5",
        loading_unit: "equiv",
        stock_molarity_m: "",
      },
      {
        name: "Ethyl bromodifluoroacetate (3a)",
        role: "third_component",
        smiles: "CCOC(=O)C(F)(F)Br",
        loading: "2.0",
        loading_unit: "equiv",
        stock_molarity_m: "",
      },
    ],
    parameters: [
      {
        name: "chiral_catalyst",
        kind: "chemical",
        role: "catalyst",
        loading: "5.0, 10.0",
        loading_unit: "mol%",
        stock_molarity_m: "",
        items: Object.entries(REAGENT_PRESETS.chiral_box_and_nhc_catalysts).map(([name, smiles]) => ({
          name,
          smiles,
        })),
      },
      {
        name: "base",
        kind: "chemical",
        role: "base",
        loading: "1.5",
        loading_unit: "equiv",
        stock_molarity_m: "",
        items: [
          { name: "Cs2CO3", smiles: REAGENT_PRESETS.common_bases.Cs2CO3 },
          { name: "K2CO3", smiles: REAGENT_PRESETS.common_bases.K2CO3 },
          { name: "KOAc", smiles: REAGENT_PRESETS.common_bases.KOAc },
          { name: "DBU", smiles: REAGENT_PRESETS.common_bases.DBU },
        ],
      },
      {
        name: "solvent",
        kind: "chemical",
        role: "solvent",
        loading: "",
        loading_unit: "vol",
        stock_molarity_m: "",
        items: [
          { name: "MTBE", smiles: "COC(C)(C)C" },
          { name: "CPME", smiles: "COC1CCCC1" },
          { name: "Toluene", smiles: "Cc1ccccc1" },
          { name: "THF", smiles: "C1CCOC1" },
        ],
      },
      {
        name: "temperature_c",
        kind: "numerical",
        unit: "°C",
        values: [40, 60, 70],
      },
      {
        name: "time_h",
        kind: "numerical",
        unit: "h",
        values: [18, 24, 30],
      },
      {
        name: "concentration_m",
        kind: "numerical",
        unit: "M",
        values: [0.05, 0.10, 0.20],
      },
    ],
    objectives: [
      { name: "yield_pct", direction: "maximize", low: 0, high: 100, target_threshold: 80 },
      { name: "ee_pct", direction: "maximize", low: 0, high: 100, target_threshold: 94 },
    ],
  },
  photoredox_screen: {
    label: "Photoredox Catalysis HTE Screen",
    name: "photoredox_discovery",
    plate_format: 24,
    batch_size: 12,
    substrate_mmol: 0.05,
    default_concentration_m: 0.10,
    default_time_h: 16.0,
    default_temperature_c: 25.0,
    substrates: [
      {
        name: "Limiting Substrate (1a)",
        role: "limiting_substrate",
        smiles: "O=C(O)C1CCN(C(=O)OC(C)(C)C)CC1",
        loading: "1.0",
        loading_unit: "equiv",
        stock_molarity_m: "",
      },
      {
        name: "Radical Acceptor (2a)",
        role: "reactant_partner",
        smiles: "C=CC(=O)OCC",
        loading: "1.5",
        loading_unit: "equiv",
        stock_molarity_m: "",
      },
    ],
    parameters: [
      {
        name: "photocatalyst",
        kind: "chemical",
        role: "photocatalyst",
        loading: "2.0",
        loading_unit: "mol%",
        stock_molarity_m: "",
        items: Object.entries(REAGENT_PRESETS.organic_photocatalysts).map(([name, smiles]) => ({
          name,
          smiles,
        })),
      },
      {
        name: "base",
        kind: "chemical",
        role: "base",
        loading: "1.5",
        loading_unit: "equiv",
        stock_molarity_m: "",
        items: [
          { name: "DIPEA", smiles: "CCN(C(C)C)C(C)C" },
          { name: "DBU", smiles: "N1=C2CCCCN2CCC1" },
          { name: "Cs2CO3", smiles: "C(=O)([O-])[O-].[Cs+].[Cs+]" },
        ],
      },
      {
        name: "solvent",
        kind: "chemical",
        role: "solvent",
        loading: "",
        loading_unit: "vol",
        stock_molarity_m: "",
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
      {
        name: "time_h",
        kind: "numerical",
        unit: "h",
        values: [6, 16, 24],
      },
      {
        name: "concentration_m",
        kind: "numerical",
        unit: "M",
        values: [0.05, 0.10, 0.20],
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
    substrate_mmol: 0.10,
    default_concentration_m: 0.10,
    default_time_h: 18.0,
    default_temperature_c: 60.0,
    substrates: [
      {
        name: "Substrate 1 (Limiting)",
        role: "limiting_substrate",
        smiles: "O=Cc1ccccc1",
        loading: "1.0",
        loading_unit: "equiv",
        stock_molarity_m: "",
      },
      {
        name: "Reactant 2",
        role: "reactant_partner",
        smiles: "C=Cc1ccccc1",
        loading: "1.5",
        loading_unit: "equiv",
        stock_molarity_m: "",
      },
    ],
    parameters: [
      {
        name: "catalyst",
        kind: "chemical",
        role: "catalyst",
        loading: "5.0",
        loading_unit: "mol%",
        stock_molarity_m: "",
        items: [
          { name: "PPh3", smiles: "c1ccc(P(c2ccccc2)c2ccccc2)cc1" },
          { name: "PCy3", smiles: "C1CCC(P(C2CCCCC2)C2CCCCC2)CC1" },
        ],
      },
      {
        name: "solvent",
        kind: "chemical",
        role: "solvent",
        loading: "",
        loading_unit: "vol",
        stock_molarity_m: "",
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
        values: [40, 60, 80],
      },
      {
        name: "time_h",
        kind: "numerical",
        unit: "h",
        values: [12, 24],
      },
      {
        name: "concentration_m",
        kind: "numerical",
        unit: "M",
        values: [0.05, 0.10, 0.20],
      },
    ],
    objectives: [
      { name: "yield_pct", direction: "maximize", low: 0, high: 100, target_threshold: 90 },
    ],
  },
};

// --- RDKit WASM Wrapper ---
let RDKitModule = null;
const mwCache = new Map();

async function initRDKitEngine() {
  if (RDKitModule) return RDKitModule;
  if (typeof window.initRDKitModule === "function") {
    try {
      RDKitModule = await window.initRDKitModule();
      mwCache.clear();
      return RDKitModule;
    } catch (e) {
      console.warn("RDKit WASM failed to initialize, falling back to SMILES k-mer descriptors:", e);
    }
  }
  return null;
}

function getMolecularWeight(smiles) {
  const s = (smiles || "").trim();
  if (!s) return null;
  if (mwCache.has(s)) return mwCache.get(s);
  if (RDKitModule) {
    let mol = null;
    try {
      mol = RDKitModule.get_mol(s);
      if (mol && mol.is_valid()) {
        const desc = JSON.parse(mol.get_descriptors());
        const mw = Number.isFinite(desc.amw) ? Number(desc.amw) : null;
        mol.delete();
        if (mw !== null) mwCache.set(s, mw);
        return mw;
      }
      if (mol) mol.delete();
    } catch (_) {
      if (mol) mol.delete();
    }
  }
  return null;
}

function renderMoleculeSVG(smiles, width = 180, height = 115) {
  const s = (smiles || "").trim();
  if (!s) return { valid: false, svg: "", mw: null };
  if (RDKitModule) {
    let mol = null;
    try {
      mol = RDKitModule.get_mol(s);
      if (mol && mol.is_valid()) {
        const svg = mol.get_svg(width, height);
        const desc = JSON.parse(mol.get_descriptors());
        const mw = Number.isFinite(desc.amw) ? Number(desc.amw) : null;
        if (mw !== null) mwCache.set(s, mw);
        mol.delete();
        return { valid: true, svg, mw };
      }
      if (mol) mol.delete();
      return { valid: false, svg: "", mw: null };
    } catch (_) {
      if (mol) mol.delete();
      return { valid: false, svg: "", mw: null };
    }
  }
  return {
    valid: s.length > 0,
    svg: `<div style="font-family:monospace;font-size:11px;padding:8px;color:#334155;word-break:break-all">${s}</div>`,
    mw: null,
  };
}

function smilesToMolblock(smiles) {
  const s = (smiles || "").trim();
  if (!s || !RDKitModule) return null;
  let mol = null;
  try {
    mol = RDKitModule.get_mol(s);
    if (mol && mol.is_valid()) {
      const mb = mol.get_molblock();
      mol.delete();
      return mb;
    }
    if (mol) mol.delete();
  } catch (_) {
    if (mol) mol.delete();
  }
  return null;
}

function canonicalizeSmiles(smiles) {
  const s = (smiles || "").trim();
  if (!s || !RDKitModule) return s;
  let mol = null;
  try {
    mol = RDKitModule.get_mol(s);
    if (mol && mol.is_valid()) {
      const can = mol.get_smiles();
      mol.delete();
      return can || s;
    }
    if (mol) mol.delete();
  } catch (_) {
    if (mol) mol.delete();
  }
  return s;
}

async function resolveNameOrCasToSmiles(query) {
  const q = String(query || "").trim();
  if (!q) throw new Error("Enter a chemical name, abbreviation, or CAS number.");
  const qLow = q.toLowerCase();
  if (BUILT_IN_NAME_LOOKUP[qLow]) {
    return { smiles: BUILT_IN_NAME_LOOKUP[qLow], source: "RxnOpt Built-in Library" };
  }
  // Check all presets too
  for (const grp of Object.values(REAGENT_PRESETS)) {
    for (const [k, smi] of Object.entries(grp)) {
      if (k.toLowerCase() === qLow) {
        return { smiles: smi, source: "RxnOpt Presets" };
      }
    }
  }

  // 1. PubChem PUG REST (CORS enabled, supports common names, trade names, and CAS RN)
  try {
    const url = `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/${encodeURIComponent(
      q
    )}/property/IsomericSMILES,CanonicalSMILES,SMILES/JSON`;
    const resp = await fetch(url);
    if (resp.ok) {
      const data = await resp.json();
      const props = data?.PropertyTable?.Properties?.[0];
      const smi = props?.IsomericSMILES || props?.CanonicalSMILES || props?.SMILES;
      if (smi) return { smiles: smi, source: "PubChem" };
    }
  } catch (_) {
    // Fall through to OPSIN
  }

  // 2. OPSIN Cambridge IUPAC Name-to-Structure service (CORS enabled)
  try {
    const opsinUrl = `https://opsin.ch.cam.ac.uk/opsin/${encodeURIComponent(q)}.json`;
    const resp2 = await fetch(opsinUrl);
    if (resp2.ok) {
      const data2 = await resp2.json();
      if (data2?.smiles) return { smiles: data2.smiles, source: "OPSIN IUPAC" };
    }
  } catch (_) {
    // Ignore network error
  }

  throw new Error(`Could not resolve "${q}" via built-in library, PubChem, or OPSIN. Try drawing or pasting SMILES.`);
}

function getSolventBoilingPointC(solventName) {
  const key = String(solventName || "").trim().toLowerCase();
  if (key in SOLVENT_BOILING_POINTS_C) return SOLVENT_BOILING_POINTS_C[key];
  return null;
}

function evaluateClause(rowVal, op, targetVal) {
  const numRow = Number(rowVal);
  const numTgt = Number(targetVal);
  const bothNum = Number.isFinite(numRow) && Number.isFinite(numTgt) && String(targetVal).trim() !== "";
  if (op === "=") return bothNum ? Math.abs(numRow - numTgt) < 1e-9 : String(rowVal) === String(targetVal);
  if (op === "!=") return bothNum ? Math.abs(numRow - numTgt) >= 1e-9 : String(rowVal) !== String(targetVal);
  if (op === ">=") return bothNum && numRow >= numTgt;
  if (op === "<=") return bothNum && numRow <= numTgt;
  if (op === ">") return bothNum && numRow > numTgt;
  if (op === "<") return bothNum && numRow < numTgt;
  return false;
}

function getRowSafetyCheck(row, spec, effParams) {
  // 1. Custom exclusion rules
  for (const rule of spec.constraints || []) {
    const clauses = (rule.clauses || []).filter((c) => c.param && c.value !== "" && c.value !== undefined);
    if (clauses.length > 0 && clauses.every((c) => row[c.param] !== undefined && evaluateClause(row[c.param], c.op || "=", c.value))) {
      return { excluded: true, reason: rule.reason || "Custom exclusion rule", bpWarning: null };
    }
  }

  // 2. Solvent boiling-point check
  const bpMode = spec.boiling_guard_mode || "warn_only";
  const solvParam = (effParams || spec.parameters || []).find((p) => p.kind === "chemical" && p.role === "solvent");
  const tempParam = (effParams || spec.parameters || []).find(
    (p) => p.kind === "numerical" && String(p.name || "").toLowerCase().startsWith("temp")
  );
  const tempC = tempParam ? Number(row[tempParam.name]) : Number(spec.default_temperature_c);
  if (solvParam && Number.isFinite(tempC)) {
    const sName = row[solvParam.name];
    const bp = getSolventBoilingPointC(sName);
    if (bp !== null) {
      if (bpMode === "exclude_reflux" && tempC > bp + 5) {
        return { excluded: true, reason: `${sName} (bp ${bp} °C) exceeded at ${tempC} °C`, bpWarning: null };
      }
      if (bpMode === "exclude_sealed" && tempC > bp + 45) {
        return { excluded: true, reason: `${sName} (bp ${bp} °C) exceeds sealed-vial limit (${bp + 45} °C)`, bpWarning: null };
      }
      if (tempC > bp + 3) {
        return {
          excluded: false,
          reason: null,
          bpWarning: `${sName} bp ${bp} °C < ${tempC} °C (use sealed cap)`,
        };
      }
    }
  }
  return { excluded: false, reason: null, bpWarning: null };
}

/**
 * Generates an HTE Stock-Solution & Master-Mix Preparation Plan (+ dead-volume overage).
 */
function computeStockMasterMixPlan(pendingPlate, spec, options = {}) {
  const overagePct = Number.isFinite(Number(options.overagePct)) ? Number(options.overagePct) : 15.0;
  const targetDispenseUl = Number.isFinite(Number(options.targetDispenseUl)) ? Number(options.targetDispenseUl) : 50.0;
  const overageFactor = 1.0 + Math.max(0, overagePct) / 100.0;

  if (!pendingPlate || !pendingPlate.length) {
    return { overagePct, targetDispenseUl, stockSolutions: [], wellPipetting: [] };
  }

  // Count how many non-solvent components sit in each well so stocks never exceed smallest solvent_volume_uL
  const minWellVolUl = Math.min(...pendingPlate.map((w) => Number(w.solvent_volume_uL) || 500));
  const nonSolvCount =
    (spec.substrates || []).length +
    (spec.parameters || []).filter((p) => p.kind === "chemical" && p.role !== "solvent").length;
  const safePerComponentUl = Math.max(
    10.0,
    Math.min(targetDispenseUl, Math.floor((minWellVolUl * 0.8) / Math.max(nonSolvCount, 1)))
  );

  // Collect per-well component usage across the plate
  const groups = new Map();
  const perWellRecipes = pendingPlate.map((well) => ({
    well,
    recipe: computeWellRecipe(well, spec),
  }));

  perWellRecipes.forEach(({ well, recipe }) => {
    recipe.forEach((it) => {
      if (it.category === "Solvent") return;
      const key = `${it.parameter}||${it.reagent}`;
      if (!groups.has(key)) {
        groups.set(key, {
          key,
          category: it.category,
          parameter: it.parameter,
          reagent: it.reagent,
          smiles: it.smiles,
          mw: it.mw,
          usages: [],
        });
      }
      groups.get(key).usages.push({
        well_id: well.well_id,
        mmol: it.mmol,
        explicit_vol_uL: it.volume_uL,
        loading: it.loading,
      });
    });
  });

  const stockSolutions = [];
  const dispenseLookup = new Map(); // `${well_id}||${key}` -> dispense_uL
  let vialCounter = 1;

  groups.forEach((grp) => {
    const minMmol = Math.min(...grp.usages.map((u) => u.mmol || 0));
    if (minMmol <= 0) return;
    // Choose stock molarity so the smallest loading uses `safePerComponentUl` µL (or user's explicit stock M)
    const firstExplicit = grp.usages[0].explicit_vol_uL;
    const baseUl = firstExplicit !== null && firstExplicit > 0 ? firstExplicit : safePerComponentUl;
    const stockM = minMmol / (baseUl / 1000.0);

    let sumDispenseUl = 0;
    const wellDispenses = grp.usages.map((u) => {
      const dUl = Number((((u.mmol || 0) / stockM) * 1000.0).toFixed(1));
      sumDispenseUl += dUl;
      dispenseLookup.set(`${u.well_id}||${grp.key}`, dUl);
      return { well_id: u.well_id, dispense_uL: dUl };
    });

    const prepVolUl = sumDispenseUl * overageFactor;
    const prepVolMl = prepVolUl / 1000.0;
    const totalMmolPrep = stockM * prepVolMl;
    const weighMg = grp.mw !== null ? Number((totalMmolPrep * grp.mw).toFixed(2)) : null;

    stockSolutions.push({
      stock_id: `S${String(vialCounter++).padStart(2, "0")}`,
      parameter: grp.parameter,
      reagent: grp.reagent,
      well_count: grp.usages.length,
      wells_list: wellDispenses.map((w) => w.well_id).join(", "),
      dispense_per_well_uL:
        new Set(wellDispenses.map((w) => w.dispense_uL)).size === 1
          ? `${wellDispenses[0].dispense_uL} µL`
          : wellDispenses.map((w) => `${w.well_id}:${w.dispense_uL}µL`).join(", "),
      stock_molarity_m: Number(stockM.toFixed(4)),
      prepare_volume_uL: Number(prepVolUl.toFixed(1)),
      prepare_volume_mL: Number(prepVolMl.toFixed(3)),
      weigh_mass_mg: weighMg,
      mw_g_mol: grp.mw,
    });
  });

  const stockIdByKey = new Map();
  let idxCounter = 1;
  groups.forEach((grp) => {
    const minMmol = Math.min(...grp.usages.map((u) => u.mmol || 0));
    if (minMmol > 0) {
      stockIdByKey.set(grp.key, `S${String(idxCounter++).padStart(2, "0")}`);
    }
  });

  const wellPipetting = perWellRecipes.map(({ well, recipe }) => {
    let stockSumUl = 0;
    const aliquots = [];
    let solvItem = null;
    recipe.forEach((it) => {
      if (it.category === "Solvent") {
        solvItem = it;
        return;
      }
      const key = `${it.parameter}||${it.reagent}`;
      const dUl = dispenseLookup.get(`${well.well_id}||${key}`) || 0;
      const sId = stockIdByKey.get(key) || "";
      stockSumUl += dUl;
      aliquots.push(`${sId} ${it.reagent}: ${dUl} µL`);
    });
    const targetTotUl = Number(well.solvent_volume_uL) || 500;
    const makeupUl = Number(Math.max(0, targetTotUl - stockSumUl).toFixed(1));
    return {
      well_id: well.well_id,
      solvent: solvItem ? solvItem.reagent : "Neat/Buffer",
      stock_aliquots: aliquots.join(" + "),
      total_stock_uL: Number(stockSumUl.toFixed(1)),
      neat_makeup_solvent_uL: makeupUl,
      final_well_volume_uL: targetTotUl,
    };
  });

  return { overagePct, targetDispenseUl: safePerComponentUl, stockSolutions, wellPipetting };
}

/**
 * Analytical LC-MS / GC Internal-Standard Yield & Chiral HPLC Peak-Area / Eyring ΔΔG‡ Calculator.
 */
function computeYieldFromAreas(prodArea, isArea, isEquiv = 1.0, responseFactor = 1.0) {
  const pa = parseFloat(prodArea);
  const ia = parseFloat(isArea);
  const eq = parseFloat(isEquiv) || 1.0;
  const rf = parseFloat(responseFactor) || 1.0;
  if (!Number.isFinite(pa) || !Number.isFinite(ia) || ia <= 0 || pa < 0) return null;
  const yld = (pa / ia) * eq * rf * 100.0;
  return Number(Math.min(100.0, Math.max(0.0, yld)).toFixed(2));
}

function computeChiralMetrics(majorInput, minorInput, temperatureC = 25.0) {
  let maj = null;
  let min = null;
  if (typeof majorInput === "string" && majorInput.includes(":") && (minorInput === undefined || minorInput === "")) {
    const parts = majorInput.split(":");
    maj = parseFloat(parts[0]);
    min = parseFloat(parts[1]);
  } else {
    maj = parseFloat(majorInput);
    min = parseFloat(minorInput);
  }
  if (!Number.isFinite(maj) || !Number.isFinite(min) || maj < 0 || min < 0 || maj + min <= 0) {
    return null;
  }
  const tot = maj + min;
  const pMaj = (maj / tot) * 100.0;
  const pMin = (min / tot) * 100.0;
  const hi = Math.max(pMaj, pMin);
  const lo = Math.min(pMaj, pMin);
  const ee = hi - lo;
  // Clamp extreme 100:0 to 99.95:0.05 for finite Eyring ΔΔG‡
  const ratio = Math.min(hi, 99.95) / Math.max(lo, 0.05);
  const tempK = (Number.isFinite(Number(temperatureC)) ? Number(temperatureC) : 25.0) + 273.15;
  const R_KCAL = 0.001987204258;
  const ddg = R_KCAL * tempK * Math.log(ratio);
  return {
    er_str: `${pMaj.toFixed(1)}:${pMin.toFixed(1)}`,
    ee_pct: Number(ee.toFixed(2)),
    signed_ee_pct: Number((pMaj - pMin).toFixed(2)),
    ddg_kcal_mol: Number(ddg.toFixed(3)),
  };
}

// --- Stoichiometry, Loading & Concentration -> Solvent Volume Helpers ---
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

function slugLoadingColName(baseName, unit) {
  const clean = String(baseName || "reagent")
    .trim()
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, "_")
    .replace(/^_+|_+$/g, "") || "reagent";
  const suffix = unit === "mol%" ? "mol_pct" : "equiv";
  return clean.endsWith(`_${suffix}`) ? clean : `${clean}_${suffix}`;
}

/**
 * Returns the full list of optimization parameters, automatically expanding any
 * chemical parameter or substrate whose `loading` has >=2 comma-separated numbers
 * (e.g. "5.0, 10.0" mol% or "1.0, 1.5, 2.0" equiv) into an explicit numerical variable.
 */
function getEffectiveParameters(spec) {
  const baseParams = (spec.parameters || []).map((p) => ({ ...p }));
  const existingNames = new Set(baseParams.map((p) => String(p.name || "").trim()));
  const autoLoadingParams = [];

  for (const sub of spec.substrates || []) {
    const vals = parseNumericList(sub.loading);
    if (vals.length > 1) {
      const unit = sub.loading_unit === "mol%" ? "mol%" : "equiv";
      const colName = slugLoadingColName(sub.name, unit);
      if (!existingNames.has(colName)) {
        existingNames.add(colName);
        autoLoadingParams.push({
          name: colName,
          kind: "numerical",
          unit,
          values: vals,
          _autoFromSubstrate: sub.name,
        });
      }
    }
  }

  for (const p of baseParams) {
    if (p.kind === "chemical" && p.role !== "solvent") {
      const vals = parseNumericList(p.loading);
      if (vals.length > 1) {
        const unit = p.loading_unit === "mol%" ? "mol%" : "equiv";
        const colName = slugLoadingColName(p.name, unit);
        if (!existingNames.has(colName)) {
          existingNames.add(colName);
          autoLoadingParams.push({
            name: colName,
            kind: "numerical",
            unit,
            values: vals,
            _autoFromParam: p.name,
          });
        }
      }
    }
  }

  return baseParams.concat(autoLoadingParams);
}

function findConcentrationKey(row, effectiveParams) {
  for (const p of effectiveParams) {
    if (p.kind !== "numerical") continue;
    const nm = String(p.name || "").toLowerCase();
    const un = String(p.unit || "").trim();
    if (
      nm === "concentration_m" ||
      nm === "conc_m" ||
      nm.startsWith("concentration") ||
      (un === "M" && nm.includes("conc"))
    ) {
      if (row[p.name] !== undefined && row[p.name] !== null) return p.name;
    }
  }
  return null;
}

function findDirectSolventVolKey(row, effectiveParams) {
  for (const p of effectiveParams) {
    if (p.kind !== "numerical") continue;
    const nm = String(p.name || "").toLowerCase();
    const un = String(p.unit || "").trim().toLowerCase();
    if (
      nm === "solvent_volume_ul" ||
      nm === "solvent_ul" ||
      nm === "volume_ul" ||
      nm === "solvent_volume_ml" ||
      ((un === "µl" || un === "ul" || un === "ml") && (nm.includes("solv") || nm.includes("vol")))
    ) {
      if (row[p.name] !== undefined && row[p.name] !== null) return { key: p.name, unit: un };
    }
  }
  return null;
}

function enrichWellWithStoichiometryAndVolumes(rawRow, spec) {
  const row = { ...rawRow };
  const effParams = getEffectiveParameters(spec);
  const subMmol = Number(spec.substrate_mmol) > 0 ? Number(spec.substrate_mmol) : 0.10;
  row.substrate_mmol = Number(subMmol.toFixed(4));

  // Temperature (°C) & Reaction Time (h) baseline fallbacks if not already screened
  const hasTemp = effParams.some((p) => p.kind === "numerical" && String(p.name).toLowerCase().startsWith("temp"));
  if (!hasTemp && Number.isFinite(Number(spec.default_temperature_c))) {
    row.temperature_c = Number(spec.default_temperature_c);
  }
  const hasTime = effParams.some(
    (p) => p.kind === "numerical" && (String(p.name).toLowerCase().startsWith("time") || String(p.unit) === "h")
  );
  if (!hasTime && Number.isFinite(Number(spec.default_time_h))) {
    row.time_h = Number(spec.default_time_h);
  }

  // Concentration (M) <-> Solvent Volume (µL & mL)
  const directVol = findDirectSolventVolKey(row, effParams);
  const concKey = findConcentrationKey(row, effParams);

  let solventVolUl = null;
  let concM = null;

  if (directVol) {
    const rawV = Number(row[directVol.key]);
    solventVolUl = directVol.unit === "ml" ? rawV * 1000.0 : rawV;
    concM = solventVolUl > 0 ? subMmol / (solventVolUl / 1000.0) : null;
    if (concKey === null && concM !== null) {
      row.concentration_m = Number(concM.toFixed(4));
    }
  } else {
    concM = concKey ? Number(row[concKey]) : Number(spec.default_concentration_m) || 0.10;
    if (!concKey) {
      row.concentration_m = Number(concM.toFixed(4));
    }
    solventVolUl = concM > 0 ? (subMmol / concM) * 1000.0 : 0.0;
  }

  row.solvent_volume_uL = Number(solventVolUl.toFixed(1));
  row.solvent_volume_mL = Number((solventVolUl / 1000.0).toFixed(3));

  const safety = getRowSafetyCheck(row, spec, effParams);
  if (safety.bpWarning) {
    row.bp_warning = safety.bpWarning;
  }

  // Optional stock-solution liquid dispense volumes (µL) & makeup solvent (µL)
  let totalStockUl = 0.0;
  let anyStock = false;

  for (const sub of spec.substrates || []) {
    const stockM = parseFloat(sub.stock_molarity_m);
    if (Number.isFinite(stockM) && stockM > 0) {
      const unit = sub.loading_unit === "mol%" ? "mol%" : "equiv";
      const colName = slugLoadingColName(sub.name, unit);
      const loadVals = parseNumericList(sub.loading);
      const loadVal = row[colName] !== undefined ? Number(row[colName]) : loadVals[0] || 1.0;
      const eq = unit === "mol%" ? loadVal / 100.0 : loadVal;
      const volUl = ((subMmol * eq) / stockM) * 1000.0;
      const dispCol = `dispense_${String(sub.name).replace(/[^a-zA-Z0-9]+/g, "_")}_uL`;
      row[dispCol] = Number(volUl.toFixed(1));
      totalStockUl += volUl;
      anyStock = true;
    }
  }

  for (const p of spec.parameters || []) {
    if (p.kind === "chemical" && p.role !== "solvent") {
      const stockM = parseFloat(p.stock_molarity_m);
      if (Number.isFinite(stockM) && stockM > 0) {
        const unit = p.loading_unit === "mol%" ? "mol%" : "equiv";
        const colName = slugLoadingColName(p.name, unit);
        const loadVals = parseNumericList(p.loading);
        const loadVal = row[colName] !== undefined ? Number(row[colName]) : loadVals[0] || 1.0;
        const eq = unit === "mol%" ? loadVal / 100.0 : loadVal;
        const volUl = ((subMmol * eq) / stockM) * 1000.0;
        row[`dispense_${p.name}_uL`] = Number(volUl.toFixed(1));
        totalStockUl += volUl;
        anyStock = true;
      }
    }
  }

  if (anyStock) {
    row.makeup_solvent_uL = Number(Math.max(0.0, solventVolUl - totalStockUl).toFixed(1));
  }

  return row;
}

/**
 * Builds a complete per-component weighing/dispensing recipe for a single well.
 */
function computeWellRecipe(wellRow, spec) {
  const subMmol = Number(wellRow.substrate_mmol || spec.substrate_mmol || 0.10);
  const items = [];

  for (const sub of spec.substrates || []) {
    if (!sub.name?.trim() && !sub.smiles?.trim()) continue;
    const unit = sub.loading_unit === "mol%" ? "mol%" : "equiv";
    const colName = slugLoadingColName(sub.name, unit);
    const loadVals = parseNumericList(sub.loading);
    const loadVal = wellRow[colName] !== undefined ? Number(wellRow[colName]) : loadVals[0] || 1.0;
    const eq = unit === "mol%" ? loadVal / 100.0 : loadVal;
    const mmol = subMmol * eq;
    const mw = getMolecularWeight(sub.smiles);
    const mg = mw !== null ? mmol * mw : null;
    const stockM = parseFloat(sub.stock_molarity_m);
    const dispUl = Number.isFinite(stockM) && stockM > 0 ? (mmol / stockM) * 1000.0 : null;
    items.push({
      category: "Fixed Substrate / Reactant",
      parameter: sub.role || "substrate",
      reagent: sub.name || "Substrate",
      smiles: sub.smiles || "",
      loading: `${loadVal} ${unit}`,
      mmol: Number(mmol.toFixed(4)),
      mw: mw !== null ? Number(mw.toFixed(2)) : null,
      mass_mg: mg !== null ? Number(mg.toFixed(2)) : null,
      volume_uL: dispUl !== null ? Number(dispUl.toFixed(1)) : null,
    });
  }

  for (const p of spec.parameters || []) {
    if (p.kind !== "chemical") continue;
    const chosenName = wellRow[p.name];
    const found = (p.items || []).find((it) => it.name === chosenName);
    const smi = found ? found.smiles : "";
    if (p.role === "solvent") {
      const volToUse =
        wellRow.makeup_solvent_uL !== undefined ? wellRow.makeup_solvent_uL : wellRow.solvent_volume_uL;
      items.push({
        category: "Solvent",
        parameter: p.name,
        reagent: chosenName,
        smiles: smi,
        loading: `${wellRow.concentration_m ?? spec.default_concentration_m ?? 0.1} M`,
        mmol: null,
        mw: getMolecularWeight(smi) ? Number(getMolecularWeight(smi).toFixed(2)) : null,
        mass_mg: null,
        volume_uL: volToUse != null ? Number(Number(volToUse).toFixed(1)) : null,
      });
    } else {
      const unit = p.loading_unit === "mol%" ? "mol%" : "equiv";
      const colName = slugLoadingColName(p.name, unit);
      const loadVals = parseNumericList(p.loading);
      const loadVal = wellRow[colName] !== undefined ? Number(wellRow[colName]) : loadVals[0] || 1.0;
      const eq = unit === "mol%" ? loadVal / 100.0 : loadVal;
      const mmol = subMmol * eq;
      const mw = getMolecularWeight(smi);
      const mg = mw !== null ? mmol * mw : null;
      const stockM = parseFloat(p.stock_molarity_m);
      const dispUl = Number.isFinite(stockM) && stockM > 0 ? (mmol / stockM) * 1000.0 : null;
      items.push({
        category: `Screened (${p.role || "reagent"})`,
        parameter: p.name,
        reagent: chosenName,
        smiles: smi,
        loading: `${loadVal} ${unit}`,
        mmol: Number(mmol.toFixed(4)),
        mw: mw !== null ? Number(mw.toFixed(2)) : null,
        mass_mg: mg !== null ? Number(mg.toFixed(2)) : null,
        volume_uL: dispUl !== null ? Number(dispUl.toFixed(1)) : null,
      });
    }
  }

  return items;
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
        if (Number.isFinite(descObj.amw)) mwCache.set(smi, Number(descObj.amw));
        rawDescs.push(DESCRIPTOR_KEYS.map((k) => (Number.isFinite(descObj[k]) ? Number(descObj[k]) : 0.0)));
        mol.delete();
      } catch (err) {
        if (mol) mol.delete();
        throw err;
      }
    } else {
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

  const fpCols = rawFps[0].length;
  const keptFpIdx = [];
  for (let j = 0; j < fpCols; j++) {
    const v0 = rawFps[0][j];
    if (rawFps.some((r) => r[j] !== v0)) keptFpIdx.push(j);
  }
  if (keptFpIdx.length === 0) keptFpIdx.push(0);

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
  // Also validate any substrate SMILES upfront if RDKit is loaded
  for (const sub of spec.substrates || []) {
    const smi = (sub.smiles || "").trim();
    if (smi && RDKitModule) {
      let mol = null;
      try {
        mol = RDKitModule.get_mol(smi);
        if (!mol || !mol.is_valid()) {
          throw new Error(`Invalid SMILES for substrate "${sub.name}": ${smi}`);
        }
        const desc = JSON.parse(mol.get_descriptors());
        if (Number.isFinite(desc.amw)) mwCache.set(smi, Number(desc.amw));
        mol.delete();
      } catch (err) {
        if (mol) mol.delete();
        throw err;
      }
    }
  }

  const effectiveParameters = getEffectiveParameters(spec);
  const encoders = [];
  let totalFp = 0;
  let totalCont = 0;
  const paramSlices = {};

  for (const p of effectiveParameters) {
    const pName = p.name.trim();
    if (p.kind === "chemical") {
      const validItems = (p.items || []).filter((it) => it.name?.trim() && it.smiles?.trim());
      if (!validItems.length) throw new Error(`Chemical parameter "${pName}" needs at least 1 SMILES.`);
      const enc = featurizeChemicalParameter(validItems);
      paramSlices[pName] = { fpStart: totalFp, fpLen: enc.fpDim, contStart: totalCont, contLen: enc.contDim };
      totalFp += enc.fpDim;
      totalCont += enc.contDim;
      encoders.push({ name: pName, kind: "chemical", unit: p.unit || "", choices: enc.choices, encode: enc.encode });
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
        unit: p.unit || "",
        choices: uniqueVals,
        encode: (val) => ({ fp: [], cont: [(Number(val) - mn) / span] }),
      });
    }
  }

  let rawTotalCombos = 1;
  encoders.forEach((e) => (rawTotalCombos *= e.choices.length));

  const poolRows = [];
  let prunedCount = 0;
  if (rawTotalCombos <= 12000) {
    const helper = (depth, current) => {
      if (depth === encoders.length) {
        const candidate = { ...current };
        const check = getRowSafetyCheck(candidate, spec, effectiveParameters);
        if (check.excluded) {
          prunedCount++;
          return;
        }
        poolRows.push(candidate);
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
    while (poolRows.length < 10000 && guard < 35000) {
      guard++;
      const rec = {};
      encoders.forEach((e) => {
        rec[e.name] = e.choices[Math.floor(Math.random() * e.choices.length)];
      });
      const k = encoders.map((e) => rec[e.name]).join("|");
      if (!seen.has(k)) {
        seen.add(k);
        const check = getRowSafetyCheck(rec, spec, effectiveParameters);
        if (check.excluded) {
          prunedCount++;
        } else {
          poolRows.push(rec);
        }
      }
    }
  }

  if (poolRows.length === 0) {
    throw new Error(
      "All reaction combinations were excluded by your boiling-point or incompatibility rules! Relax at least one constraint."
    );
  }
  const totalCombos = poolRows.length;

  const encodeRow = (row) => {
    const fp = [];
    const cont = [];
    for (const enc of encoders) {
      const rawVal = row[enc.name] !== undefined ? row[enc.name] : enc.choices[0];
      const part = enc.encode(rawVal) || enc.encode(enc.choices[0]);
      for (let i = 0; i < part.fp.length; i++) fp.push(part.fp[i]);
      for (let i = 0; i < part.cont.length; i++) cont.push(part.cont[i]);
    }
    return { fp, cont, full: fp.concat(cont) };
  };

  const poolFeats = poolRows.map(encodeRow);
  const rowKey = (row) =>
    encoders.map((e) => (e.kind === "numerical" ? Number(row[e.name]).toFixed(4) : String(row[e.name]))).join("|");

  return {
    effectiveParameters,
    encoders,
    paramSlices,
    rawTotalCombos,
    prunedCount,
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

  const obsFeats = history.map((r) => space.encodeRow(r));
  const baseGps = objectives.map((obj) => {
    const sign = obj.direction === "minimize" ? -1.0 : 1.0;
    const yMax = history.map((r) => Number(r[obj.name]) * sign);
    return { obj, sign, gp: fitExactGP(obsFeats, yMax) };
  });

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

function formatPlateWells(rows, objectives, roundNum, plateFormat, spec = null) {
  const { rows: nRows, cols: nCols } = PLATE_DIMS[plateFormat] || PLATE_DIMS[24];
  return rows.map((r, idx) => {
    const plateNum = Math.floor(idx / plateFormat) + 1;
    const local = idx % plateFormat;
    const rIdx = Math.floor(local / nCols);
    const cNum = (local % nCols) + 1;
    const rLet = String.fromCharCode(65 + rIdx);
    const wellId = `${rLet}${String(cNum).padStart(2, "0")}`;
    let out = {
      round: roundNum,
      plate_number: plateNum,
      well_id: wellId,
      row: rLet,
      column: cNum,
      ...r,
    };
    if (spec) {
      out = enrichWellWithStoichiometryAndVolumes(out, spec);
    }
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

  let importance = [];
  if (history.length >= 4) {
    const firstObj = objectives[0];
    const sign = firstObj.direction === "minimize" ? -1 : 1;
    const obsFeats = history.map((r) => space.encodeRow(r));
    const y = history.map((r) => Number(r[firstObj.name]) * sign);
    const gp = fitExactGP(obsFeats, y);
    const basePreds = obsFeats.map((f) => gp.predictSingle(f).mean);

    const effParams = space.effectiveParameters || spec.parameters;
    const rawImp = effParams.map((p) => {
      let diffSq = 0;
      for (let i = 0; i < history.length; i++) {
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
  CHEMICAL_ROLES,
  SUBSTRATE_ROLES,
  NUMERICAL_CONDITION_PRESETS,
  SOLVENT_BOILING_POINTS_C,
  REAGENT_PRESETS,
  STARTER_TEMPLATES,
  initRDKitEngine,
  getMolecularWeight,
  renderMoleculeSVG,
  smilesToMolblock,
  canonicalizeSmiles,
  resolveNameOrCasToSmiles,
  getSolventBoilingPointC,
  getRowSafetyCheck,
  parseNumericList,
  slugLoadingColName,
  getEffectiveParameters,
  enrichWellWithStoichiometryAndVolumes,
  computeWellRecipe,
  computeStockMasterMixPlan,
  computeYieldFromAreas,
  computeChiralMetrics,
  buildReactionSpace,
  proposeNextBatch,
  formatPlateWells,
  computeCampaignAnalytics,
};
