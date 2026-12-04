#!/usr/bin/env node
/**
 * GrapeCondensatome — Express web UI over bundled SQLite + PlantLLPS JS scorer.
 * Listens on 0.0.0.0:$PORT (default 8765).
 */

import express from "express";
import { createGunzip } from "node:zlib";
import { createReadStream, existsSync, readFileSync, readdirSync } from "node:fs";
import { createInterface } from "node:readline";
import { basename, dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { DatabaseSync } from "node:sqlite";
import {
  openDb,
  getMeta,
  summarize,
  getProtein,
  searchProteins,
  listByTier,
  topProteins,
  filterProteins,
  getStringNeighborhood,
  listStringEnrichment,
  stringNetworkMeta,
  loadStringTopNeighbors,
  loadStressSidecar,
  loadStressModulesUi,
  getStressModulesUi,
  stressModulesMeta,
  loadAtlasAnalysesUi,
  getFamilyEnrichmentUi,
  getComparatorDisagreementUi,
  getStructureScoreUi,
  familyEnrichmentMeta,
  comparatorDisagreementMeta,
  structureScoreMeta,
  listLlpsGold,
  llpsCrosswalkMeta,
  listUniqueCandidates,
  loadRbpSidecar,
  loadRbpUiTables,
  getRbpUiTables,
  rbpCrosswalkMeta,
  DEFAULT_DB,
} from "./lib/db.js";
import { loadModel, scoreSequence } from "./lib/model.js";
import { FEATURE_NAMES, disorderProxyTrajectory } from "./lib/features.js";
import { explainFeatures } from "./lib/explain.js";
import { parseFasta, validateScoreBatch, SCORE_LIMITS } from "./lib/fasta.js";
import { loadSortedScores, empiricalPercentile } from "./lib/percentile.js";
import {
  openTracksDb,
  loadInterproEntries,
  getResidueTracks,
  getTracksCoverage,
  annotateInterproIds,
  downsample,
} from "./lib/tracks.js";

const __dirname = dirname(fileURLToPath(import.meta.url));
const PORT = Number(process.env.PORT || 8765);
const HOST = process.env.HOST || "0.0.0.0";
const PAGE_SIZE = 40;
const DB_PATH = process.env.GRAPE_DB || DEFAULT_DB;
const MODEL_PATH =
  process.env.GRAPE_MODEL || join(__dirname, "data", "model_formal.json");
const FASTA_PATH =
  process.env.GRAPE_FASTA || join(__dirname, "data", "UP000009183.fasta.gz");
const SOY_DB_PATH =
  process.env.SOY_DB ||
  join(__dirname, "data", "second_crop", "soybean_condensatome.sqlite");
const TOM_DB_PATH =
  process.env.TOM_DB ||
  join(__dirname, "data", "second_crop", "tomato_condensatome.sqlite");
const FRUIT_DIR =
  process.env.FRUIT_CROPS_DIR || join(__dirname, "data", "fruit_crops");
const FRUIT_INDEX_PATH = join(FRUIT_DIR, "index.json");
const FRUIT_CROSS_DIR = join(FRUIT_DIR, "cross_species");
const FRUIT_CROSS_SUMMARY_PATH = join(FRUIT_CROSS_DIR, "summary.json");
const FRUIT_CROSS_BROWSE_PATH = join(FRUIT_CROSS_DIR, "browse.json");
const EXPLAIN_PATH =
  process.env.GRAPE_EXPLAIN ||
  join(__dirname, "data", "explainability", "attributions.json.gz");
const APP_VERSION = (() => {
  try {
    return readFileSync(join(__dirname, "VERSION"), "utf8").trim() || "0.0.0";
  } catch {
    return "0.0.0";
  }
})();

if (!existsSync(DB_PATH)) {
  console.error(`SQLite not found: ${DB_PATH}`);
  process.exit(1);
}

const db = openDb(DB_PATH);
const model = loadModel(MODEL_PATH);
/** Cached at open so /api/health stays cheap under Fly's check timeout. */
const PROTEIN_COUNT = summarize(db).n_proteins;
/** @type {DatabaseSync | null} */
let soyDb = null;
/** @type {DatabaseSync | null} */
let tomDb = null;
function loadSecondCropDbs() {
  if (!soyDb && existsSync(SOY_DB_PATH)) {
    soyDb = new DatabaseSync(SOY_DB_PATH, { readOnly: true });
    console.log(`Second-crop SQLite: ${SOY_DB_PATH}`);
  } else if (!existsSync(SOY_DB_PATH)) {
    console.warn(`Soybean condensatome DB not found (${SOY_DB_PATH}); /hooks crop panel limited.`);
  }
  if (!tomDb && existsSync(TOM_DB_PATH)) {
    tomDb = new DatabaseSync(TOM_DB_PATH, { readOnly: true });
    console.log(`Tomato condensatome SQLite: ${TOM_DB_PATH}`);
  } else if (!existsSync(TOM_DB_PATH)) {
    console.warn(`Tomato condensatome DB not found (${TOM_DB_PATH}); /hooks tomato panel limited.`);
  }
}

/** @type {Map<string, DatabaseSync>} */
const fruitDbs = new Map();
/** @type {object | null} */
let fruitIndex = null;
/** @type {object | null} */
let fruitCrossSummary = null;
/** @type {object | null} */
let fruitCrossBrowse = null;
function loadFruitCrossSpecies() {
  fruitCrossSummary = null;
  fruitCrossBrowse = null;
  if (existsSync(FRUIT_CROSS_SUMMARY_PATH)) {
    try {
      fruitCrossSummary = JSON.parse(readFileSync(FRUIT_CROSS_SUMMARY_PATH, "utf8"));
    } catch (e) {
      console.warn(`Fruit cross-species summary unreadable: ${e}`);
    }
  }
  if (existsSync(FRUIT_CROSS_BROWSE_PATH)) {
    try {
      fruitCrossBrowse = JSON.parse(readFileSync(FRUIT_CROSS_BROWSE_PATH, "utf8"));
      console.log(
        `Fruit cross-species browse: ${fruitCrossBrowse?.conservative?.length || 0} conserved + ` +
          `${Object.keys(fruitCrossBrowse?.species_specific_by_peak || {}).length} peak species`
      );
    } catch (e) {
      console.warn(`Fruit cross-species browse unreadable: ${e}`);
    }
  } else {
    console.warn(
      `Fruit cross-species deposit missing (${FRUIT_CROSS_DIR}); run scripts/analyze_fruit_cross_species.py`
    );
  }
}
/** Paths only until first request — avoids opening ~18 SQLite files at boot. */
/** @type {Map<string, string>} */
const fruitDbPaths = new Map();

function ensureFruitDb(slug) {
  if (fruitDbs.has(slug)) return fruitDbs.get(slug);
  const path = fruitDbPaths.get(slug);
  if (!path) return null;
  try {
    const dbh = new DatabaseSync(path, { readOnly: true });
    fruitDbs.set(slug, dbh);
    return dbh;
  } catch (e) {
    console.warn(`Fruit-crop DB open failed ${slug}: ${e}`);
    return null;
  }
}

function loadFruitCrops() {
  fruitDbs.clear();
  fruitDbPaths.clear();
  fruitIndex = null;
  if (existsSync(FRUIT_INDEX_PATH)) {
    try {
      fruitIndex = JSON.parse(readFileSync(FRUIT_INDEX_PATH, "utf8"));
    } catch (e) {
      console.warn(`Fruit-crop index unreadable: ${e}`);
    }
  }
  if (!existsSync(FRUIT_DIR)) {
    console.warn(`Fruit-crop dir missing (${FRUIT_DIR}); /hooks fruit panel limited.`);
    loadFruitCrossSpecies();
    return;
  }
  const files = readdirSync(FRUIT_DIR).filter((f) => f.endsWith("_condensatome.sqlite"));
  for (const f of files) {
    const slug = basename(f, "_condensatome.sqlite");
    fruitDbPaths.set(slug, join(FRUIT_DIR, f));
  }
  console.log(
    `Fruit-crop SQLite: ${fruitDbPaths.size} species registered (lazy-open) under ${FRUIT_DIR}`
  );
  loadFruitCrossSpecies();
}
/** @type {Map<string, string>} */
const seqById = new Map();
/** @type {Map<string, object>} */
let explainById = new Map();
const app = express();
app.use(express.urlencoded({ extended: true, limit: "2mb" }));
app.use(express.json({ limit: "2mb" }));
app.use(express.static(join(__dirname, "public")));

/** Set true after background sidecars finish; scoring works as soon as listen starts. */
let bootReady = false;

/** @type {number[]|null} */
let grapeScoresSorted = null;

async function loadExplainability(path = EXPLAIN_PATH) {
  if (!existsSync(path)) {
    explainById = new Map();
    console.warn(`Explainability sidecar missing: ${path}`);
    return explainById;
  }
  const gunzip = createGunzip();
  const chunks = [];
  await new Promise((resolve, reject) => {
    createReadStream(path)
      .pipe(gunzip)
      .on("data", (c) => chunks.push(c))
      .on("end", resolve)
      .on("error", reject);
  });
  const obj = JSON.parse(Buffer.concat(chunks).toString("utf8"));
  explainById = new Map(Object.entries(obj));
  console.log(`Explainability: ${explainById.size} proteins from ${path}`);
  return explainById;
}

async function loadFastaIndex(path) {
  if (!existsSync(path)) {
    console.warn(`FASTA not found (${path}); /api/download FASTA will be empty.`);
    return;
  }
  const stream = path.endsWith(".gz")
    ? createReadStream(path).pipe(createGunzip())
    : createReadStream(path);
  const rl = createInterface({ input: stream, crlfDelay: Infinity });
  let pid = null;
  let chunks = [];
  for await (const line of rl) {
    if (line.startsWith(">")) {
      if (pid) seqById.set(pid, chunks.join(""));
      const header = line.slice(1).split(/\s+/)[0];
      const parts = header.split("|");
      pid = parts.length > 1 ? parts[1] : header;
      chunks = [];
    } else {
      chunks.push(line.trim());
    }
  }
  if (pid) seqById.set(pid, chunks.join(""));
  console.log(`FASTA index: ${seqById.size} sequences from ${path}`);
}

function esc(s) {
  return String(s ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function fmtScore(x) {
  const n = Number(x);
  return Number.isFinite(n) ? n.toFixed(4) : "—";
}

function fmtPct(x) {
  const n = Number(x);
  return Number.isFinite(n) ? n.toFixed(2) : "—";
}

/** UniProt accession shape (canonical + optional isoform suffix). */
const UNIPROT_ACC_RE =
  /^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$/i;

function looksLikeUniprotAccession(id) {
  return UNIPROT_ACC_RE.test(String(id || "").trim());
}

const SCORE_FIELD_GLOSSES = Object.freeze({
  plantllps:
    "Hybrid PlantLLPS score (v13): 0.5 × companion + 0.5 × logistic when trained. Hypothesis score, not wet-lab proof.",
  companion:
    "Composition/grammar companion composite (MAP / Ser-rich–aware terms).",
  logistic: "Logistic head from the standardized PlantLLPS feature vector.",
  tier: "A–D confidence tier from grape proteome score cutoffs (atlas-relative).",
  percentile_grape:
    "Empirical percentile vs deposited UP000009183 PlantLLPS scores: 100 × (# scores ≤ query) / N.",
  percentile_batch:
    "Within-paste rank percentile (CLI plantllps score style; only when n>1).",
});

function gloss(key, label) {
  const tip = SCORE_FIELD_GLOSSES[key] || "";
  if (!tip) return esc(label);
  return `<abbr class="gloss" title="${esc(tip)}">${esc(label)}</abbr>`;
}

/** Outbound links when the FASTA id looks like a UniProt accession. */
function scoreOutboundLinksHtml(proteinId) {
  const id = String(proteinId || "").trim();
  if (!looksLikeUniprotAccession(id)) return "";
  const links = [];
  try {
    const p = getProtein(db, id);
    if (p?.protein_id) {
      links.push(
        `<a href="/summary/${encodeURIComponent(p.protein_id)}">Summary</a>`
      );
      links.push(
        `<a href="/protein/${encodeURIComponent(p.protein_id)}">Atlas detail</a>`
      );
    }
  } catch {
    /* atlas optional */
  }
  links.push(
    `<a href="https://www.uniprot.org/uniprotkb/${encodeURIComponent(id)}/entry" target="_blank" rel="noopener">UniProt</a>`
  );
  links.push(
    `<a href="https://alphafold.ebi.ac.uk/entry/${encodeURIComponent(id)}" target="_blank" rel="noopener">AlphaFold</a>`
  );
  links.push(
    `<a href="https://github.com/pingyguan-glitch/grape-condensatome" target="_blank" rel="noopener">GitHub tip</a>`
  );
  return `<p class="score-outlinks muted">Links: ${links.join(" · ")}</p>`;
}

/** Stress RNA-seq one-liner from deposited expr_stress sidecar. */
function stressHitSummary(exprStress) {
  if (!exprStress || typeof exprStress !== "object") return null;
  const hits = [];
  for (const [acc, info] of Object.entries(exprStress)) {
    const n = Number(info?.n_significant ?? 0);
    const label = info?.stress || info?.title || acc;
    if (n > 0) hits.push(`${label} (${n} sig. contrast${n === 1 ? "" : "s"})`);
  }
  if (!hits.length) return null;
  return hits.slice(0, 3).join("; ");
}

/** Light module-hub hit from deposited ui_tables.json (hub_protein_id only). */
function stressModuleHitNote(proteinId) {
  const ui = getStressModulesUi();
  const mods = ui?.modules;
  if (!Array.isArray(mods) || !mods.length) return null;
  const id = String(proteinId || "");
  const hits = [];
  for (const m of mods) {
    if (String(m.hub_protein_id || "") === id) {
      hits.push(`${m.module_id} hub`);
      if (hits.length >= 3) break;
    }
  }
  return hits.length ? hits.join(", ") : null;
}

/**
 * Aggregate existing atlas fields into ≤5 English “read this first” lines.
 * No new science — only deposited scores / joins / badges.
 */
function proteinReadSummaryLines(p) {
  const lines = [];
  const gene = p.gene_name ? ` (${p.gene_name})` : "";
  const name = p.protein_name || "Unnamed UniProt entry";
  const pct =
    p.percentile != null && Number.isFinite(Number(p.percentile))
      ? Number(p.percentile).toFixed(1)
      : null;
  lines.push(
    `${p.protein_id}${gene}: ${name}. PlantLLPS ${fmtScore(p.score)} · tier ${
      p.tier || "?"
    }${pct != null ? ` · grape percentile ${pct}` : ""}` +
      (Number(p.map65_tail_like) >= 0.5 ? " · MAP65-tail-like grammar flagged." : ".")
  );

  const comps = [];
  if (p.score_psap != null && Number.isFinite(Number(p.score_psap))) {
    comps.push(`PSAP ${fmtScore(p.score_psap)}`);
  }
  if (
    p.score_llphyscore_percentile != null &&
    Number.isFinite(Number(p.score_llphyscore_percentile))
  ) {
    comps.push(`LLPhyScore %ile ${fmtScore(p.score_llphyscore_percentile)}`);
  }
  if (p.plaac_nllr_approx != null && Number.isFinite(Number(p.plaac_nllr_approx))) {
    comps.push(`PLAAC≈ NLLR ${fmtScore(p.plaac_nllr_approx)}`);
  }
  if (comps.length) {
    lines.push(
      `Comparators (deposited): ${comps.join(" · ")}` +
        (p.comparator_set ? ` [${p.comparator_set}]` : " (gold-only set when marked).")
    );
  } else {
    lines.push(
      "Comparators: no deposited PSAP / LLPhyScore / PLAAC values for this accession."
    );
  }

  const idrN = p.idr_n_residues != null ? Number(p.idr_n_residues) : null;
  const disorderBits = [
    p.frac_disorder_proxy != null
      ? `disorder proxy ${fmtScore(p.frac_disorder_proxy)}`
      : null,
    p.frac_disorder_metapredict != null
      ? `metapredict frac ${fmtScore(p.frac_disorder_metapredict)}`
      : null,
    p.af_mean_plddt != null ? `AF mean pLDDT ${fmtScore(p.af_mean_plddt)}` : null,
    p.af_frac_very_low != null
      ? `AF frac<pLDDT50 ${fmtScore(p.af_frac_very_low)}`
      : null,
    idrN != null && Number.isFinite(idrN)
      ? `IDR residues ${idrN}${p.idr_sources ? ` (${p.idr_sources})` : ""}`
      : null,
  ].filter(Boolean);
  lines.push(
    disorderBits.length
      ? `Disorder / structure rails: ${disorderBits.join(" · ")}.`
      : "Disorder / structure rails: not deposited for this accession."
  );

  const evidence = [];
  if (Number(p.llps_gold) > 0) evidence.push("curated LLPS gold join");
  if (Number(p.ext_llps_unique) === 1) {
    evidence.push("unique vs PhaSePro/LLPSDB/DrLLPS/CD-CODE under deposit rules");
  } else if (p.ext_llps_dbs) {
    evidence.push(`shared external LLPS DBs: ${p.ext_llps_dbs}`);
  } else {
    evidence.push("no external LLPS DB match under deposit rules");
  }
  if (Number(p.rbp_flag) > 0) {
    evidence.push(
      `RBP triage (${(p.rbp?.sources || []).join(", ") || "see /rbp"})`
    );
  }
  if (p.rbp?.rg_motif_call) evidence.push("RG/RGG motif call");
  lines.push(`Evidence badges: ${evidence.join("; ")}.`);

  const ortho = [];
  if (p.ortholog_ath) {
    ortho.push(
      `Ath ${p.ortholog_ath}${p.ortholog_ath_gene ? ` (${p.ortholog_ath_gene})` : ""}`
    );
  }
  if (p.ortholog_gma) {
    ortho.push(
      `soy ${p.ortholog_gma}${
        p.ortholog_gma_tier ? ` tier ${p.ortholog_gma_tier}` : ""
      }`
    );
  }
  if (p.ortholog_sly) {
    ortho.push(
      `tomato ${p.ortholog_sly}${
        p.ortholog_sly_tier ? ` tier ${p.ortholog_sly_tier}` : ""
      }`
    );
  }
  const stress = stressHitSummary(p.expr_stress);
  const modHit = stressModuleHitNote(p.protein_id);
  const tail = [];
  if (ortho.length) tail.push(`Orthologs: ${ortho.join("; ")}`);
  else tail.push("Orthologs: none deposited");
  if (stress) tail.push(`stress DE: ${stress}`);
  if (modHit) tail.push(`stress-module note: ${modHit}`);
  if (p.expr_mean_tpm != null && Number.isFinite(Number(p.expr_mean_tpm))) {
    tail.push(`berry mean TPM ${Number(p.expr_mean_tpm).toFixed(2)}`);
  }
  lines.push(`${tail.join(" · ")}.`);
  return lines.slice(0, 5);
}

/** Compact JSON used by /api/protein/:id (summary fields only). */
function proteinSummaryPayload(p) {
  return {
    ok: true,
    protein_id: p.protein_id,
    gene_name: p.gene_name || "",
    protein_name: p.protein_name || "",
    length: p.length,
    tier: p.tier,
    score: p.score,
    score_companion: p.score_companion,
    score_logistic: p.score_logistic,
    percentile: p.percentile,
    map65_tail_like: p.map65_tail_like,
    frac_disorder_proxy: p.frac_disorder_proxy,
    frac_disorder_metapredict: p.frac_disorder_metapredict,
    af_mean_plddt: p.af_mean_plddt,
    af_frac_very_low: p.af_frac_very_low,
    idr_n_residues: p.idr_n_residues,
    idr_sources: p.idr_sources || "",
    score_psap: p.score_psap,
    score_llphyscore_percentile: p.score_llphyscore_percentile,
    plaac_nllr_approx: p.plaac_nllr_approx,
    comparator_set: p.comparator_set || "",
    llps_gold: Number(p.llps_gold) > 0,
    ext_llps_unique: Number(p.ext_llps_unique) === 1,
    ext_llps_dbs: p.ext_llps_dbs || "",
    rbp_flag: Number(p.rbp_flag) > 0,
    rg_motif: Boolean(p.rbp?.rg_motif_call),
    ortholog_ath: p.ortholog_ath || "",
    ortholog_gma: p.ortholog_gma || "",
    ortholog_sly: p.ortholog_sly || "",
    cross_crop_family: p.cross_crop_family || "",
    orthodb_id: p.orthodb_id || "",
    expr_mean_tpm: p.expr_mean_tpm,
    read_summary: proteinReadSummaryLines(p),
    links: {
      summary: `/summary/${encodeURIComponent(p.protein_id)}`,
      detail: `/protein/${encodeURIComponent(p.protein_id)}`,
      uniprot: `https://www.uniprot.org/uniprotkb/${encodeURIComponent(p.protein_id)}/entry`,
    },
  };
}

function proteinSummaryCardHtml(p, { mode = "detail" } = {}) {
  const lines = proteinReadSummaryLines(p);
  const list = lines
    .map((line, i) => `<li><span class="summary-n">${i + 1}.</span> ${esc(line)}</li>`)
    .join("");
  const badges = `${
    Number(p.llps_gold) > 0 ? `<span class="badge gold">LLPS evidence</span>` : ""
  }${extLlpsBadgesHtml(p)}${
    Number(p.rbp_flag) > 0 ? `<span class="badge rbp">RBP evidence</span>` : ""
  }${p.rbp?.rg_motif_call ? `<span class="badge rg">RG/RGG</span>` : ""}`;
  const nav =
    mode === "summary"
      ? `<p><a href="/protein/${encodeURIComponent(p.protein_id)}">Full atlas detail</a>
           · <a href="/api/protein/${encodeURIComponent(p.protein_id)}">summary JSON</a>
           · <a href="https://www.uniprot.org/uniprotkb/${encodeURIComponent(
             p.protein_id
           )}/entry" target="_blank" rel="noopener">UniProt</a>
           · <a href="/search?q=${encodeURIComponent(p.protein_id)}">Search</a></p>`
      : `<p><a href="/summary/${encodeURIComponent(p.protein_id)}">Open summary view</a>
           · <a href="/api/protein/${encodeURIComponent(p.protein_id)}">summary JSON</a></p>`;
  return `
    <div class="card protein-summary" id="read-summary">
      <h2>${mode === "summary" ? "Protein summary" : "Read this first"}
        <span class="mono">${esc(p.protein_id)}</span> ${badges}</h2>
      <p class="muted">Aggregated from deposited PlantLLPS scores + atlas joins
         (comparators, IDR/AF, crosswalk, RBP, orthologs, stress). Hypothesis generator —
         not wet-lab proof. <a href="/limitations">Limitations</a>.</p>
      <ol class="read-summary">${list}</ol>
      <div class="features summary-grid">
        <div><span class="k">PlantLLPS</span><span class="v">${fmtScore(p.score)}</span></div>
        <div><span class="k">Tier</span><span class="v"><span class="tier ${esc(
          p.tier || "?"
        )}">${esc(p.tier || "?")}</span></span></div>
        <div><span class="k">Percentile</span><span class="v">${fmtPct(p.percentile)}</span></div>
        <div><span class="k">MAP65-like</span><span class="v">${fmtScore(
          p.map65_tail_like
        )}</span></div>
        <div><span class="k">PSAP</span><span class="v">${fmtScore(p.score_psap)}</span></div>
        <div><span class="k">LLPhy %ile</span><span class="v">${fmtScore(
          p.score_llphyscore_percentile
        )}</span></div>
        <div><span class="k">metapredict</span><span class="v">${fmtScore(
          p.frac_disorder_metapredict
        )}</span></div>
        <div><span class="k">AF pLDDT&lt;50</span><span class="v">${fmtScore(
          p.af_frac_very_low
        )}</span></div>
      </div>
      ${nav}
    </div>`;
}

function citationBlurbHtml() {
  return `Cite tip <span class="mono">v${esc(APP_VERSION)}</span>
    (<a href="https://github.com/pingyguan-glitch/grape-condensatome" target="_blank" rel="noopener">GitHub</a>
    · <a href="/license">MIT</a>; Zenodo DOI pending — see
    <a href="https://github.com/pingyguan-glitch/grape-condensatome/blob/main/docs/ZENODO.md" target="_blank" rel="noopener">docs/ZENODO.md</a>
    / <span class="mono">CITATION.cff</span>)`;
}

function vitGeneName(geneName) {
  const g = String(geneName || "").trim();
  if (!g) return null;
  const m = g.match(/VIT_\d+s\d+g\d+/i);
  return m ? m[0] : null;
}

function genomeLinksHtml(p) {
  const vit = vitGeneName(p.gene_name);
  const links = [];
  if (vit) {
    const ens = `https://plants.ensembl.org/Vitis_vinifera/Gene/Summary?g=${encodeURIComponent(vit)}`;
    const loc = `https://plants.ensembl.org/Vitis_vinifera/Location/View?g=${encodeURIComponent(vit)}`;
    links.push(
      `<a href="${ens}" target="_blank" rel="noopener">Ensembl Plants · ${esc(vit)}</a>`
    );
    links.push(
      `<a href="${loc}" target="_blank" rel="noopener">Ensembl location / JBrowse</a>`
    );
  }
  links.push(
    `<a href="https://www.uniprot.org/uniprotkb/${encodeURIComponent(p.protein_id)}/entry" target="_blank" rel="noopener">UniProt</a>`
  );
  if ((p.domain_pfam_ids || []).length) {
    const pf = p.domain_pfam_ids[0];
    links.push(
      `<a href="https://www.ebi.ac.uk/interpro/entry/pfam/${encodeURIComponent(pf)}/" target="_blank" rel="noopener">InterPro/Pfam ${esc(pf)}</a>`
    );
  }
  return links.join(" · ");
}

function trackHtml(length, segments, { title, tone }) {
  const L = Math.max(1, Number(length) || 1);
  const bars = (segments || [])
    .map((s) => {
      const start = Number(s.start) || 1;
      const end = Number(s.end) || start;
      const left = ((start - 1) / L) * 100;
      const width = Math.max(0.15, ((end - start + 1) / L) * 100);
      const tip = `${s.label || s.source || "seg"} ${start}–${end}`;
      return `<span class="track-seg ${tone}" style="left:${left}%;width:${width}%" title="${esc(tip)}"></span>`;
    })
    .join("");
  return `<div class="track">
    <div class="track-label">${esc(title)} <span class="muted">1–${esc(L)}</span></div>
    <div class="track-bar">${bars || `<span class="muted" style="font-size:0.8rem;padding:0.2rem">no segments</span>`}</div>
  </div>`;
}

/** SVG sparkline for per-residue float tracks (disorder 0–1 or pLDDT 0–100). */
function residueSparklineHtml(values, { title, ymin = 0, ymax = 1, stroke = "#2f5d3a", thr = null } = {}) {
  if (!values || !values.length) {
    return `<div class="track"><div class="track-label">${esc(title)}</div>
      <p class="muted" style="margin:0.25rem 0">No deposited trajectory.</p></div>`;
  }
  const pts = downsample(values, 900);
  const n = pts.length;
  const W = 900;
  const H = 64;
  const pad = 2;
  const span = Math.max(1e-9, ymax - ymin);
  const coords = pts
    .map((v, i) => {
      const x = pad + (i / Math.max(1, n - 1)) * (W - 2 * pad);
      const y = H - pad - ((Number(v) - ymin) / span) * (H - 2 * pad);
      return `${x.toFixed(1)},${y.toFixed(1)}`;
    })
    .join(" ");
  let thrLine = "";
  if (thr != null && Number.isFinite(Number(thr))) {
    const y =
      H - pad - ((Number(thr) - ymin) / span) * (H - 2 * pad);
    thrLine = `<line class="spark-thr" x1="${pad}" x2="${W - pad}" y1="${y.toFixed(
      1
    )}" y2="${y.toFixed(1)}" />`;
  }
  const mean = values.reduce((a, b) => a + Number(b), 0) / values.length;
  return `<div class="track spark-track">
    <div class="track-label">${esc(title)}
      <span class="muted">n=${esc(values.length)} · mean ${mean.toFixed(3)}
      · axis ${esc(ymin)}–${esc(ymax)}</span></div>
    <svg class="sparkline" viewBox="0 0 ${W} ${H}" role="img"
         aria-label="${esc(title)}">${thrLine}
      <polyline fill="none" stroke="${esc(stroke)}" stroke-width="1.6"
                points="${coords}" /></svg>
  </div>`;
}

/** Orthogonal disorder cross-check: metapredict ≥ thr vs AF pLDDT < plddtThr. */
function orthogonalCrossCheckHtml(disorder, plddt, { dThr = 0.5, pThr = 50 } = {}) {
  if (!disorder?.length || !plddt?.length) {
    return `<p class="muted">Cross-check needs both metapredict and pLDDT trajectories deposited.</p>`;
  }
  const n = Math.min(disorder.length, plddt.length);
  let nDis = 0;
  let nLow = 0;
  let nBoth = 0;
  let nEither = 0;
  for (let i = 0; i < n; i++) {
    const d = Number(disorder[i]) >= dThr;
    const p = Number(plddt[i]) < pThr;
    if (d) nDis++;
    if (p) nLow++;
    if (d && p) nBoth++;
    if (d || p) nEither++;
  }
  const jaccard = nEither > 0 ? nBoth / nEither : 0;
  const fracDis = nDis / n;
  const fracLow = nLow / n;
  const covBoth = nBoth / n;
  return `<div class="crosscheck">
    <h4 style="margin:0.75rem 0 0.35rem">Orthogonal disorder cross-check</h4>
    <p class="muted">Per-residue agreement between metapredict disorder ≥ ${esc(dThr)}
       and AF pLDDT &lt; ${esc(pThr)} (NAR A2). Not a gold-standard IDR call — two
       independent deposited rails.</p>
    <div class="features">
      <div><span class="k">length (min)</span><span class="v">${esc(n)}</span></div>
      <div><span class="k">frac metapredict≥${esc(dThr)}</span><span class="v">${fracDis.toFixed(3)} (${esc(nDis)})</span></div>
      <div><span class="k">frac pLDDT&lt;${esc(pThr)}</span><span class="v">${fracLow.toFixed(3)} (${esc(nLow)})</span></div>
      <div><span class="k">frac both</span><span class="v">${covBoth.toFixed(3)} (${esc(nBoth)})</span></div>
      <div><span class="k">Jaccard (both / either)</span><span class="v">${jaccard.toFixed(3)}</span></div>
    </div>
  </div>`;
}

function expressionBarsHtml(exprTpm, experiment) {
  if (!exprTpm || typeof exprTpm !== "object") return "";
  const entries = Object.entries(exprTpm).filter(([, v]) => Number.isFinite(Number(v)));
  if (!entries.length) return "";
  const max = Math.max(...entries.map(([, v]) => Number(v)), 1e-9);
  const rows = entries
    .sort((a, b) => Number(b[1]) - Number(a[1]))
    .map(([k, v]) => {
      const n = Number(v);
      const pct = Math.max(0.5, (n / max) * 100);
      return `<div class="expr-row">
        <div class="expr-label" title="${esc(k)}">${esc(k)}</div>
        <div class="expr-track"><span class="expr-fill" style="width:${pct}%"></span></div>
        <div class="expr-val mono">${n.toFixed(2)}</div>
      </div>`;
    })
    .join("");
  return `<div class="card" style="margin-top:1rem"><h3>Grape expression atlas (TPM)</h3>
    <p class="muted">EMBL-EBI Expression Atlas baseline
      <span class="mono">${esc(experiment || "E-MTAB-8758")}</span>
      (Pinot Noir berry RNA-seq; GeneID = <span class="mono">VIT_*</span>).
      Offline deposit in SQLite <span class="mono">expr_tpm_json</span>.
      Stress differentials below when joined.</p>
    <div class="expr-bars">${rows}</div></div>`;
}

function interproListHtml(ids) {
  const ann = annotateInterproIds(ids || []);
  if (!ann.length) return "—";
  return ann
    .slice(0, 24)
    .map((e) => {
      const tip = e.name ? `${e.accession} · ${e.name}` : e.accession;
      const label = e.name
        ? `<span class="mono">${esc(e.accession)}</span> ${esc(e.name)}${
            e.type ? ` <span class="muted">(${esc(e.type)})</span>` : ""
          }`
        : `<span class="mono">${esc(e.accession)}</span>`;
      return `<a href="https://www.ebi.ac.uk/interpro/entry/InterPro/${encodeURIComponent(
        e.accession
      )}/" target="_blank" rel="noopener" title="${esc(tip)}">${label}</a>`;
    })
    .join("; ");
}

function shapBarHtml(label, value, { maxAbs = 0.2, companion = null } = {}) {
  const v = Number(value) || 0;
  const m = Math.max(maxAbs, Math.abs(v), 1e-6);
  const pct = Math.min(50, (Math.abs(v) / m) * 50);
  const side = v >= 0 ? "pos" : "neg";
  const left = v >= 0 ? 50 : 50 - pct;
  const comp =
    companion != null && Number.isFinite(Number(companion))
      ? `<span class="muted"> · companion ${Number(companion).toFixed(3)}</span>`
      : "";
  return `<div class="shap-row">
    <div class="shap-label">${esc(label)}</div>
    <div class="shap-track"><span class="shap-zero"></span>
      <span class="shap-fill ${side}" style="left:${left}%;width:${pct}%"></span>
    </div>
    <div class="shap-val mono">${v >= 0 ? "+" : ""}${v.toFixed(4)}${comp}</div>
  </div>`;
}

function explainabilityHtml(expl, { length = 0, live = false } = {}) {
  if (!expl) {
    return `<div class="card" style="margin-top:1rem">
      <h3>Explainability (Ser-rich / charge-block / IDR)</h3>
      <p class="muted">No deposited SHAP attribution for this protein.
         Gold ∪ Tier A proteins are precomputed
         (<span class="mono">data/explainability/</span>); live paste-score shows
         feature SHAP without window occlusion.</p>
    </div>`;
  }
  const axes = expl.grammar_axes || expl.grammar?.axes || {};
  const axisOrder = ["ser_rich", "charge_block", "idr_disorder"];
  const axisLabels = {
    ser_rich: "Ser-rich / MAP65 grammar",
    charge_block: "Charge blockiness",
    idr_disorder: "IDR / disorder + LC",
  };
  const absVals = axisOrder.map((k) => {
    const a = axes[k] || {};
    const shap = a.logistic_shap_prob ?? a.hybrid ?? 0;
    return Math.abs(Number(shap) || 0);
  });
  const maxAbs = Math.max(0.08, ...absVals);
  const axisBars = axisOrder
    .map((k) => {
      const a = axes[k] || {};
      const shap = Number(a.logistic_shap_prob ?? a.hybrid ?? 0) || 0;
      return shapBarHtml(axisLabels[k] || k, shap, {
        maxAbs,
        companion: a.companion,
      });
    })
    .join("");
  const topFeats = (expl.top_features || [])
    .slice(0, 8)
    .map((f) => {
      const shap = Number(f.shap_prob_local || 0);
      return `<div><span class="k">${esc(f.feature)}</span>
        <span class="v">${shap >= 0 ? "+" : ""}${shap.toFixed(4)}
        <span class="muted">(x=${esc(
          Number.isFinite(Number(f.value)) ? Number(f.value).toFixed(4) : f.value
        )})</span></span></div>`;
    })
    .join("");
  const L = Math.max(1, Number(length) || Number(expl.length) || 1);
  const winSegs = (expl.grammar_windows || expl.occlusion?.windows || [])
    .filter((w) => Math.abs(Number(w.delta_score) || 0) > 1e-4)
    .map((w) => ({
      start: w.start,
      end: w.end,
      label: `${w.label || "win"} Δ=${Number(w.delta_score).toFixed(4)}`,
      source: w.label,
    }));
  const occTrack =
    winSegs.length > 0
      ? trackHtml(L, winSegs, { title: "Occlusion windows (Ser/charge tagged)", tone: "tone-shap" })
      : live
        ? `<p class="muted">Live score: feature SHAP only (no Gly-occlusion windows).</p>`
        : `<p class="muted">No high-|Δ| occlusion windows deposited.</p>`;
  const idrAttr = ((expl.segment_attributions || {}).idr || [])
    .slice(0, 6)
    .map(
      (s) =>
        `<div><span class="k">${esc(s.start)}–${esc(s.end)}</span>
         <span class="v">Δ̄ ${esc(Number(s.mean_window_delta).toFixed(4))}
         · ${esc(s.label || s.source || "idr")}</span></div>`
    )
    .join("");
  const method =
    expl.method_summary ||
    "Logistic: exact linear SHAP (φ=w·z). Companion terms shown beside bars. Window occlusion = Gly leave-one-window-out.";
  return `<div class="card" style="margin-top:1rem">
    <h3>Explainability (Ser-rich / charge-block / IDR)</h3>
    <p class="muted">${esc(method)}${
      live ? " · <strong>live</strong> paste-score" : " · deposited gold ∪ Tier A sidecar"
    }</p>
    <h4 style="margin-top:0.75rem">Grammar SHAP axes</h4>
    <div class="shap-panel">${axisBars}</div>
    <h4 style="margin-top:1rem">Top feature SHAP (probability-local)</h4>
    <div class="features">${topFeats || '<span class="muted">none</span>'}</div>
    ${occTrack}
    ${
      idrAttr
        ? `<h4 style="margin-top:1rem">IDR segment attributions</h4><div class="features">${idrAttr}</div>`
        : ""
    }
  </div>`;
}

function stressExprHtml(exprStress) {
  if (!exprStress || typeof exprStress !== "object") return "";
  const blocks = Object.entries(exprStress)
    .map(([acc, info]) => {
      const comps = info?.comparisons || {};
      const rows = Object.entries(comps)
        .map(([label, c]) => {
          const sig = c?.significant
            ? ' <span class="tier A" title="p&lt;0.05 and |log2FC|≥1">sig</span>'
            : "";
          return `<div><span class="k">${esc(label)}</span><span class="v">log2FC ${esc(
            c?.log2fc
          )} · p ${esc(c?.pvalue)}${sig}</span></div>`;
        })
        .join("");
      return `<h4 style="margin-top:0.75rem"><span class="mono">${esc(acc)}</span>
        · ${esc(info?.title || "")}</h4>
        <p class="muted">${esc(info?.stress || "")}
           · ${esc(info?.n_significant ?? 0)} significant contrast(s)</p>
        <div class="features">${rows || '<span class="muted">no contrasts</span>'}</div>`;
    })
    .join("");
  if (!blocks) return "";
  return `<div class="card" style="margin-top:1rem"><h3>Stress RNA-seq differentials</h3>
    <p class="muted">Expression Atlas analytics joined on <span class="mono">VIT_*</span> gene name.
       Call rule: nominal p&lt;0.05 and |log2FC|≥1.</p>
    ${blocks}</div>`;
}

function layout(title, body, query = "") {
  return `<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>${esc(title)} · GrapeCondensatome</title>
<link rel="stylesheet" href="/style.css"/>
</head>
<body>
<div class="wrap">
  <header class="site-header">
    <div class="brand">
      <h1>GrapeCondensatome</h1>
      <p>Browse PlantLLPS scores for the grapevine reference proteome (UniProt UP000009183).</p>
    </div>
    <nav class="nav">
      <a href="/">Home</a>
      <a href="/tiers/A">Tier A</a>
      <a href="/tiers/B">Tier B</a>
      <a href="/tiers/C">Tier C</a>
      <a href="/tiers/D">Tier D</a>
      <a href="/compare">Compare</a>
      <a href="/gold">LLPS gold</a>
      <a href="/crosswalk">DB crosswalk</a>
      <a href="/map">MAP screen</a>
      <a href="/hooks">Cross-crop</a>
      <a href="/network">STRING</a>
      <a href="/expression">Expression</a>
      <a href="/modules">Stress modules</a>
      <a href="/analyses">Atlas analyses</a>
      <a href="/rbp">RBP / RG</a>
      <a href="/download">Download</a>
      <a href="/score">Score FASTA</a>
      <a href="/methods">Methods</a>
      <a href="/limitations">Limits</a>
    </nav>
  </header>
  <div class="banner">
    PlantLLPS hybrid model (v13) · tool <span class="mono">v${esc(APP_VERSION)}</span>.
    Disorder: composition proxy by default; metapredict trajectories +
    AlphaFold pLDDT tracks deposited under <span class="mono">data/tracks/</span> and plotted on protein pages.
    Paste-FASTA live scoring on <a href="/score">/score</a> (same features/weights as CLI).
    Curated LLPS gold badges + reconstructed MAP-screen ρ on /gold and /map.
    Orthologs (Ath/rice + soybean via OrthoDB), STRING Vitis neighborhoods (/network),
    stress DE × condensatome enrichment + modules (/modules), atlas analyses
    (family enrichment / comparator disagreement / structure–score on /analyses),
    RNA-binding crosswalk (RBP2GO Ath / ATtRACT / UniProt / RG–RGG) on /rbp,
    and side-by-side PSAP/LLPhyScore/PLAAC-approx on gold (+ proteome PLAAC).
    Soybean + tomato + multi-species fruit-crop condensatomes, fruit cross-species high-score
    comparison, and conserved grape↔soy↔Ath overlap on /hooks. Treat ranks as hypotheses.
    See <a href="/methods">methods</a> · <a href="/limitations">limitations</a>.
  </div>
  <form class="inline card" method="get" action="/search" style="margin-bottom:1.25rem">
    <label for="q" class="muted">Search UniProt ID, gene name, GO, or keyword</label>
    <input id="q" type="text" name="q" value="${esc(query)}" placeholder="e.g. F6HET4, MAP65, VIT_19s0090g01230"/>
    <button type="submit">Search</button>
  </form>
  ${body}
  <footer class="site-footer">
    PlantLLPS + GrapeCondensatome <span class="mono">v${esc(APP_VERSION)}</span>
    · ${esc(model.train_note?.slice(0, 140) || "")}…
    · <a href="/license">MIT License</a>
    · ${citationBlurbHtml()}
    · <a href="/privacy">Privacy</a>
    · <a href="/score?example=1">Sample score</a>
    · <a href="/methods">Methods</a>
    · <a href="/limitations">Limitations</a>
    · <a href="/openapi.yaml">OpenAPI</a>
  </footer>
</div>
</body>
</html>`;
}

function proteinTable(rows, empty = "No proteins found.") {
  if (!rows.length) return `<p class="muted">${esc(empty)}</p>`;
  const cells = rows
    .map((r) => {
      const pid = esc(r.protein_id);
      const tier = esc(r.tier || "?");
      const gene = esc(r.gene_name || "—");
      const pname = esc((r.protein_name || "").slice(0, 72) || "—");
      const tpm =
        r.expr_mean_tpm != null && Number.isFinite(Number(r.expr_mean_tpm))
          ? Number(r.expr_mean_tpm).toFixed(2)
          : "—";
      const ath = esc(r.ortholog_ath_gene || r.ortholog_ath || "—");
      const gma = esc(r.ortholog_gma_gene || r.ortholog_gma || "—");
      const gmaTier = r.ortholog_gma_tier
        ? `<span class="tier ${esc(r.ortholog_gma_tier)}">${esc(r.ortholog_gma_tier)}</span>`
        : "—";
      const gold =
        Number(r.llps_gold) > 0
          ? `<span class="badge gold" title="Curated LLPS evidence join">LLPS</span>`
          : "";
      const xwalk = extLlpsBadgesHtml(r, { compact: true });
      const rbpBadge =
        Number(r.rbp_flag) > 0
          ? `<span class="badge rbp" title="${esc(
              (r.rbp?.motif_note || r.rbp?.sources?.join("; ") || "RBP evidence").slice(0, 180)
            )}">RBP</span>`
          : "";
      const rgBadge =
        r.rbp?.rg_motif_call
          ? `<span class="badge rg" title="${esc(r.rbp.rg_motif_note || "RG/RGG motif call")}">RG</span>`
          : "";
      return `<tr>
        <td class="mono"><a href="/summary/${pid}">${pid}</a>
          <a class="muted" href="/protein/${pid}" title="Full atlas detail">detail</a>
          ${gold}${xwalk}${rbpBadge}${rgBadge}</td>
        <td class="mono">${gene}</td>
        <td><span class="tier ${tier}">${tier}</span></td>
        <td>${fmtScore(r.score)}</td>
        <td>${fmtPct(r.percentile)}</td>
        <td>${fmtScore(r.map65_tail_like)}</td>
        <td>${fmtScore(r.frac_disorder_proxy)}</td>
        <td>${fmtScore(r.frac_disorder_metapredict)}</td>
        <td>${fmtScore(r.af_frac_very_low)}</td>
        <td>${fmtScore(r.plaac_nllr_approx)}</td>
        <td class="mono">${ath}</td>
        <td class="mono">${gma} ${gmaTier}</td>
        <td>${esc(tpm)}</td>
        <td class="muted">${pname}</td>
      </tr>`;
    })
    .join("");
  return `<div class="card" style="overflow-x:auto">
    <table>
      <thead><tr>
        <th>Protein</th><th>Gene</th><th>Tier</th><th>PlantLLPS</th><th>Percentile</th>
        <th>MAP65-like</th><th>Disorder proxy</th><th>metapredict</th><th>AF pLDDT&lt;50</th>
        <th>PLAAC≈</th><th>Ath ortholog</th><th>Soybean ortholog</th><th>Mean TPM</th><th>Protein name</th>
      </tr></thead>
      <tbody>${cells}</tbody>
    </table>
  </div>`;
}

function pager(base, page, total) {
  const nPages = Math.max(1, Math.ceil(total / PAGE_SIZE));
  const sep = base.includes("?") ? "&" : "?";
  const prev = page > 1 ? `${base}${sep}page=${page - 1}` : "#";
  const next = page < nPages ? `${base}${sep}page=${page + 1}` : "#";
  return `<div class="pager">
    <a class="btn secondary" href="${esc(prev)}">← Prev</a>
    <span class="muted">Page ${page} / ${nPages} · ${total} proteins</span>
    <a class="btn secondary" href="${esc(next)}">Next →</a>
  </div>`;
}

function cropDbMeta(cropDb, path, joinKey) {
  const meta = getMeta(db);
  let join = null;
  try {
    join = meta[joinKey] ? JSON.parse(meta[joinKey]) : null;
  } catch {
    join = null;
  }
  let crop = null;
  if (cropDb) {
    try {
      const n = cropDb.prepare("SELECT COUNT(*) AS n FROM proteins").get().n;
      const tiers = {};
      for (const r of cropDb.prepare("SELECT tier, COUNT(*) AS c FROM proteins GROUP BY tier").all()) {
        tiers[r.tier] = r.c;
      }
      crop = { path, n_proteins: n, tiers };
    } catch {
      crop = { path, error: "unreadable" };
    }
  }
  return { join, crop };
}

function fruitCropsMeta() {
  const species = [];
  for (const slug of [...fruitDbPaths.keys()].sort()) {
    const fdb = ensureFruitDb(slug);
    if (!fdb) {
      species.push({ slug, error: "unreadable" });
      continue;
    }
    try {
      const n = fdb.prepare("SELECT COUNT(*) AS n FROM proteins").get().n;
      const tiers = {};
      for (const r of fdb.prepare("SELECT tier, COUNT(*) AS c FROM proteins GROUP BY tier").all()) {
        tiers[r.tier] = r.c;
      }
      let metaSpecies = null;
      let proteome = null;
      try {
        const rows = fdb.prepare("SELECT key, value FROM meta").all();
        const m = Object.fromEntries(rows.map((x) => [x.key, x.value]));
        metaSpecies = m.species || null;
        proteome = m.proteome || null;
      } catch {
        /* ignore */
      }
      species.push({ slug, n_proteins: n, tiers, species: metaSpecies, proteome });
    } catch {
      species.push({ slug, error: "unreadable" });
    }
  }
  return {
    dir: FRUIT_DIR,
    n_registered: fruitDbPaths.size,
    n_open: fruitDbs.size,
    index: fruitIndex
      ? {
          n_scored_species: fruitIndex.n_scored_species,
          n_failed_species: fruitIndex.n_failed_species,
          unavailable: (fruitIndex.unavailable || []).map((u) => u.slug || u),
          generated_at_utc: fruitIndex.generated_at_utc,
        }
      : null,
    species,
    cross_species: fruitCrossSummary
      ? {
          dir: FRUIT_CROSS_DIR,
          n_panel_species: fruitCrossSummary.n_panel_species,
          n_conservative: fruitCrossSummary.n_conservative,
          n_species_specific: fruitCrossSummary.n_species_specific,
          n_species_specific_panel_contrast:
            fruitCrossSummary.n_species_specific_panel_contrast,
          n_species_specific_orphan_high: fruitCrossSummary.n_species_specific_orphan_high,
          n_species_with_orthodb_ab: fruitCrossSummary.n_species_with_orthodb_ab,
          thresholds: fruitCrossSummary.thresholds,
          generated_at_utc: fruitCrossSummary.generated_at_utc,
          browse_loaded: Boolean(fruitCrossBrowse),
        }
      : null,
  };
}

function secondCropMeta() {
  const soy = cropDbMeta(soyDb, SOY_DB_PATH, "second_crop_soybean");
  const tom = cropDbMeta(tomDb, TOM_DB_PATH, "second_crop_tomato");
  let conserved = null;
  try {
    const raw = getMeta(db).cross_crop_conserved;
    conserved = raw ? JSON.parse(raw) : null;
  } catch {
    conserved = null;
  }
  return {
    join: soy.join,
    soy: soy.crop,
    tomato_join: tom.join,
    tomato: tom.crop,
    conserved,
    fruit_crops: fruitCropsMeta(),
  };
}

/** Liveness for Fly/Render. Default body is tiny so checks stay under timeout
 *  while secondary SQLite + sidecars warm. Pass ?full=1 for diagnostics. */
app.get("/api/health", (req, res) => {
  const base = {
    ok: true,
    ready: bootReady,
    version: APP_VERSION,
    n: PROTEIN_COUNT,
  };
  const wantFull =
    req.query.full === "1" ||
    req.query.full === "true" ||
    req.query.detail === "1";
  if (!wantFull) {
    return res.json(base);
  }
  const sn = stringNetworkMeta(db);
  const sm = stressModulesMeta(db);
  const fe = familyEnrichmentMeta(db);
  const cd = comparatorDisagreementMeta(db);
  const ss = structureScoreMeta(db);
  let explainMeta = null;
  let atlasAnalyses = null;
  try {
    const raw = getMeta(db).explainability;
    explainMeta = raw ? JSON.parse(raw) : null;
  } catch {
    explainMeta = null;
  }
  try {
    const raw = getMeta(db).atlas_analyses_stress_network_isoforms;
    atlasAnalyses = raw ? JSON.parse(raw) : null;
  } catch {
    atlasAnalyses = null;
  }
  const deep = atlasAnalyses?.analyses?.["2_stress_module_deepdive"];
  const hubs = atlasAnalyses?.analyses?.["6_string_stress_seed_hubs"];
  const iso = atlasAnalyses?.analyses?.["7_isoform_multi_protein_genes"];
  let residueTracksMeta = null;
  try {
    const raw = getMeta(db).residue_tracks;
    residueTracksMeta = raw ? JSON.parse(raw) : getTracksCoverage();
  } catch {
    residueTracksMeta = getTracksCoverage();
  }
  let interproEntriesMeta = null;
  try {
    const raw = getMeta(db).interpro_entries;
    interproEntriesMeta = raw ? JSON.parse(raw) : null;
  } catch {
    interproEntriesMeta = null;
  }
  res.json({
    ...base,
    db: DB_PATH,
    feature_names: FEATURE_NAMES,
    n_features: FEATURE_NAMES.length,
    score_limits: SCORE_LIMITS,
    grape_score_background_n: grapeScoresSorted?.length ?? 0,
    residue_tracks: residueTracksMeta,
    interpro_entries: interproEntriesMeta,
    second_crop: secondCropMeta(),
    string: sn.version
      ? {
          version: sn.version,
          taxon: sn.taxon,
          min_score: sn.min_score,
          mapped: sn.mapped,
          seed_edges: sn.seed_edges,
        }
      : null,
    stress_modules: sm
      ? {
          n_modules: sm.n_modules,
          n_enrichment_tests: sm.n_enrichment_tests,
          n_enrichment_fdr_lt_0_05: sm["n_enrichment_fdr_lt_0.05"],
          n_gene_sets: sm.n_gene_sets,
          accessions: sm.accessions,
        }
      : null,
    atlas_analyses: {
      stress_network_isoforms: atlasAnalyses
        ? {
            version: atlasAnalyses.version,
            deepdive_primary_fdr_terms: deep?.n_primary_term_fdr_lt_0_05 ?? deep?.["n_primary_term_fdr_lt_0.05"],
            hubs_top_n: hubs?.top_n_deposited,
            isoform_multi_vit: iso?.n_multi_accession_vit,
          }
        : null,
      family_enrichment: fe
        ? {
            n_pfam_fdr_lt_0_05: fe["n_pfam_fdr_lt_0.05"],
            n_pfam_tested: fe.n_pfam_tested,
            n_interpro_fdr_lt_0_05: fe["n_interpro_fdr_lt_0.05"],
          }
        : null,
      comparator_disagreement: cd
        ? {
            n_disagreement: cd.n_disagreement,
            n_low_both: cd.n_low_both,
            n_ser_map_focus: cd.n_ser_map_focus,
          }
        : null,
      structure_score: ss
        ? {
            n_joint: ss.n_joint_high_plantllps_low_plddt,
            n_enrichment_fdr_lt_0_05: ss["n_enrichment_fdr_lt_0.05"],
          }
        : null,
    },
    explainability: {
      loaded: explainById.size,
      meta: explainMeta,
      sidecar: EXPLAIN_PATH,
    },
    llps_crosswalk: llpsCrosswalkMeta(db),
    rbp_crosswalk: (() => {
      const meta = rbpCrosswalkMeta(db);
      const ui = getRbpUiTables();
      return meta
        ? {
            n_with_rbp_annotation: meta.n_with_rbp_annotation,
            hit_rate_proteome: meta.hit_rate_proteome,
            n_grape_via_rbp2go: meta.n_grape_via_rbp2go,
            n_grape_via_attract: meta.n_grape_via_attract,
            n_rg_motif_call: meta.n_rg_motif_call,
            species_coverage: meta.species_coverage,
            ui_loaded: Boolean(ui),
          }
        : { ui_loaded: Boolean(ui) };
    })(),
  });
});

app.get("/api/crosswalk", (req, res) => {
  const meta = llpsCrosswalkMeta(db);
  const tiers = String(req.query.tiers || "A,B,C");
  const page = Math.max(1, Number(req.query.page) || 1);
  const { rows, total } = listUniqueCandidates(db, {
    tiers,
    limit: PAGE_SIZE,
    offset: (page - 1) * PAGE_SIZE,
  });
  res.json({
    meta,
    tiers,
    page,
    total,
    results: rows.map((r) => ({
      protein_id: r.protein_id,
      gene_name: r.gene_name || "",
      tier: r.tier,
      score: r.score,
      ext_llps_unique: r.ext_llps_unique,
      ext_llps_dbs: r.ext_llps_dbs,
    })),
  });
});

app.get("/rbp", (req, res) => {
  const meta = rbpCrosswalkMeta(db);
  const ui = getRbpUiTables();
  const tab = String(req.query.tab || "tier_ab").trim().toLowerCase();
  const tabOk = tab === "rg" ? "rg" : "tier_ab";
  if (!ui || !meta) {
    const body = `<div class="card"><h2>RNA-binding / RG crosswalk</h2>
      <p class="muted">Deposit missing. Run
      <span class="mono">python3 scripts/import_rbp_sources.py</span> then
      <span class="mono">python3 scripts/enrich_rbp_crosswalk.py</span>.</p></div>`;
    return res.type("html").send(layout("RBP / RG", body));
  }
  const rows =
    tabOk === "rg" ? ui.rg_motif_hits || [] : ui.tier_ab_rbp || [];
  const cells = rows
    .map((r) => {
      const src = (r.sources || []).join(", ");
      return `<tr>
        <td class="mono"><a href="/protein/${esc(r.protein_id)}">${esc(r.protein_id)}</a>
          ${r.rg_motif_call ? `<span class="badge rg">RG</span>` : ""}
          <span class="badge rbp">RBP</span></td>
        <td class="mono">${esc(r.gene_name || "—")}</td>
        <td><span class="tier ${esc(r.tier)}">${esc(r.tier)}</span></td>
        <td>${fmtScore(r.score)}</td>
        <td>${esc(r.n_rgg ?? "—")} / ${esc(r.n_rg ?? "—")}</td>
        <td>${r.rbp2go_score != null ? esc(Number(r.rbp2go_score).toFixed(1)) : "—"}</td>
        <td class="mono">${esc(r.ortholog_ath || "—")}</td>
        <td class="muted">${esc(src)}</td>
        <td class="muted">${esc((r.motif_note || "").slice(0, 120))}</td>
      </tr>`;
    })
    .join("");
  const sc = meta.species_coverage || {};
  const body = `
    <div class="card">
      <h2>RNA-binding annotation crosswalk</h2>
      <p>NAR nucleic-acid scope: cross PlantLLPS candidates against <strong>RBP2GO 2.0 Ath</strong>
         (OrthoDB), <strong>ATtRACT</strong> Ath motifs, native UniProt GO:0003723 / KW RNA-binding,
         and RG/RGG sequence grammar. Methods:
         <span class="mono">data/rbp/METHOD.md</span>.</p>
      <p class="muted">${esc(meta.honesty || "")}</p>
      <p>Annotated proteins: <strong>${esc(meta.n_with_rbp_annotation)}</strong>
         / ${esc(meta.n_atlas_proteins)}
         (${esc(((meta.hit_rate_proteome || 0) * 100).toFixed(2))}%) ·
         RBP2GO joins <strong>${esc(meta.n_grape_via_rbp2go)}</strong> ·
         ATtRACT joins <strong>${esc(meta.n_grape_via_attract)}</strong> ·
         RG/RGG calls <strong>${esc(meta.n_rg_motif_call)}</strong> ·
         RG∩RBP2GO <strong>${esc(meta.n_rg_and_rbp2go)}</strong></p>
      <p class="muted">Species: RBP2GO Vitis=${esc(String(sc.rbp2go_includes_vitis))} ·
         ATtRACT Vitis=${esc(String(sc.attract_includes_vitis))} ·
         ATtRACT Ath genes=${esc(sc.attract_ath_genes)} ·
         grape UniProt GO:0003723=${esc(sc.grape_native_uniprot_go3723)}</p>
      <p>
        <a href="/rbp?tab=tier_ab">${tabOk === "tier_ab" ? "<strong>" : ""}Tier A∪B with RBP${tabOk === "tier_ab" ? "</strong>" : ""}</a> ·
        <a href="/rbp?tab=rg">${tabOk === "rg" ? "<strong>" : ""}RG/RGG motif hits${tabOk === "rg" ? "</strong>" : ""}</a> ·
        <a href="/download?evidence=rbp">Download RBP filter</a>
      </p>
    </div>
    <div class="card table-wrap">
      <table>
        <thead><tr>
          <th>Protein</th><th>Gene</th><th>Tier</th><th>PlantLLPS</th>
          <th>RGG/RG</th><th>RBP2GO</th><th>Ath ortho</th><th>Sources</th><th>Notes</th>
        </tr></thead>
        <tbody>${cells || `<tr><td colspan="9" class="muted">No rows</td></tr>`}</tbody>
      </table>
    </div>`;
  res.type("html").send(layout("RBP / RG", body));
});

app.get("/api/search", (req, res) => {
  const q = String(req.query.q || "");
  const { rows, total } = searchProteins(db, q, { limit: 20, offset: 0 });
  res.json({
    query: q,
    total,
    results: rows.map((r) => ({
      protein_id: r.protein_id,
      gene_name: r.gene_name || "",
      protein_name: r.protein_name || "",
      score: r.score,
      tier: r.tier,
      percentile: r.percentile,
      map65_tail_like: r.map65_tail_like,
      go_terms: r.go_terms || [],
      keywords: r.keywords || [],
    })),
  });
});

app.get("/", (_req, res) => {
  const summary = summarize(db);
  const meta = getMeta(db);
  const top = topProteins(db, 15);
  const tiers = summary.tiers || {};
  const stats = ["A", "B", "C", "D"]
    .map(
      (t) =>
        `<div class="card stat"><div class="n">${esc(tiers[t] || 0)}</div>
         <div class="l"><a href="/tiers/${t}">Tier ${t}</a></div></div>`
    )
    .join("");
  let exprMeta = "";
  try {
    const ea = meta.expression_atlas ? JSON.parse(meta.expression_atlas) : null;
    if (ea) {
      exprMeta = ` · Expression Atlas <span class="mono">${esc(ea.experiment || "")}</span>
        matched ${esc(ea.n_proteins_matched || "—")} / ${esc(summary.n_proteins)}`;
    }
    const sr = meta.stress_rnaseq ? JSON.parse(meta.stress_rnaseq) : null;
    if (sr?.accessions?.length) {
      exprMeta += ` · stress RNA-seq <span class="mono">${esc(sr.accessions.join(", "))}</span>
        matched ${esc(sr.n_proteins_with_any_stress || "—")} / ${esc(summary.n_proteins)}`;
    }
    const af = meta.alphafold_plddt ? JSON.parse(meta.alphafold_plddt) : null;
    if (af?.n_with_segments_field != null || af?.n_with_af_n_disorder != null) {
      exprMeta += ` · AF segments ${esc(
        af.n_with_segments_field ?? af.n_with_af_n_disorder
      )} / ${esc(af.n_with_mean || "—")} models`;
    }
  } catch {
    /* ignore */
  }
  const body = `
    <div class="card" style="margin-bottom:1rem">
      <h2>Public web server</h2>
      <p>No login required. <strong>PlantLLPS</strong> is a plant-wide sequence scorer —
         paste any plant FASTA on <a href="/score">/score</a> — with the grapevine condensatome
         as a demonstration atlas (UniProt UP000009183).</p>
      <p><a href="/score?example=1">/score sample</a>
         · <a href="/summary/F6HET4">/summary/F6HET4</a>
         · <a href="/methods">/methods</a>
         · <a href="/limitations">/limitations</a>
         · <a href="/license">MIT License</a>
         · <a href="/privacy">Privacy (FASTA)</a>
         · <a href="/openapi.yaml">OpenAPI</a></p>
      <p class="muted">Programmatic scoring:
         <span class="mono">python3 examples/score_client.py</span>
         (Fly default) or <span class="mono">--local</span> after
         <span class="mono">npm start</span> — see README.</p>
      <p class="muted"><strong>License:</strong> MIT — free to use, copy, modify, and redistribute
         under the terms in <a href="/license">/license</a> (full text also in the repository
         <span class="mono">LICENSE</span> file). ${citationBlurbHtml()}.</p>
      <p class="muted"><strong>Submitted sequences:</strong> paste/upload FASTA is scored in request
         memory only — not written to the proteome DB, and there is no public job listing.
         See <a href="/privacy">/privacy</a>.</p>
    </div>
    <div class="grid stats">
      <div class="card stat"><div class="n">${summary.n_proteins}</div><div class="l">Proteins in DB</div></div>
      ${stats}
    </div>
    <div class="card" style="margin-bottom:1rem">
      <h2>Atlas</h2>
      <p>Status: <strong>${esc(meta.status || "unknown")}</strong>
         · ${esc(meta.proteome || "—")}
         · n_scored: ${esc(meta.n_scored || "—")}${exprMeta}</p>
      <p class="muted">${esc(meta.disclaimer || "")}</p>
    </div>
    <h2 style="font-family:var(--font-display)">Top scores</h2>
    ${proteinTable(top)}`;
  res.type("html").send(layout("Home", body));
});

app.get("/expression", (_req, res) => {
  const meta = getMeta(db);
  const summary = summarize(db);
  let ea = null;
  let sr = null;
  try {
    ea = meta.expression_atlas ? JSON.parse(meta.expression_atlas) : null;
  } catch {
    ea = null;
  }
  try {
    sr = meta.stress_rnaseq ? JSON.parse(meta.stress_rnaseq) : null;
  } catch {
    sr = null;
  }
  const baseline = ea
    ? `<div class="card"><h3>Baseline TPM · <span class="mono">${esc(
        ea.experiment || ""
      )}</span></h3>
       <p>Matched <strong>${esc(ea.n_proteins_matched)}</strong> / ${esc(
         summary.n_proteins
       )}
       · Atlas genes ${esc(ea.n_genes_in_atlas || "—")}</p>
       <p class="muted mono">${esc(ea.source || "")}</p></div>`
    : `<p class="muted">No baseline Expression Atlas join in meta.</p>`;
  const stressCards = sr?.experiments
    ? Object.entries(sr.experiments)
        .map(
          ([acc, info]) => `<div class="card" style="margin-top:1rem">
        <h3><span class="mono">${esc(acc)}</span> · ${esc(info.title || "")}</h3>
        <p>${esc(info.stress || "")}</p>
        <p>Technology: ${esc(info.technology || "—")}
           · matched <strong>${esc(info.n_proteins_matched)}</strong> / ${esc(
             sr.n_proteins
           )}
           (${esc(info.match_rate)}%)</p>
        <p class="muted">${esc(info.citation || "")}</p>
        <p class="muted">Contrasts: ${esc(
          Object.values(info.contrasts || {}).join(" · ")
        )}</p>
        <p class="muted">${esc(info.call_rule || "")}</p>
        <p class="muted mono">${esc(info.source || "")}</p>
      </div>`
        )
        .join("")
    : "";
  const body = `
    <div class="card"><h2>Expression joins</h2>
      <p class="muted">Baseline berry TPM plus multi-stress RNA-seq differentials from
      EMBL-EBI Expression Atlas (public experiment files). Gene join key:
      UniProt <span class="mono">gene_name</span> = Atlas <span class="mono">VIT_*</span>.</p>
      ${
        sr?.choice_rationale
          ? `<p class="muted">${esc(sr.choice_rationale)}</p>`
          : ""
      }
    </div>
    ${baseline}
    ${stressCards || '<p class="muted">No stress RNA-seq join yet.</p>'}
    <div class="card" style="margin-top:1rem">
      <h3>Condensatome × stress enrichment</h3>
      <p class="muted">DE ∩ Tier A∪B hypergeometric tests and response-pattern modules
         for high-tier proteins are on
         <a href="/modules">/modules</a>
         (gene sets under <span class="mono">data/stress_modules/</span>).</p>
    </div>`;
  res.type("html").send(layout("Expression", body));
});

app.get("/modules", (req, res) => {
  const sm = stressModulesMeta(db);
  const ui = getStressModulesUi();
  const tab = String(req.query.tab || "enrichment") === "modules" ? "modules" : "enrichment";
  const page = Math.max(1, Number(req.query.page) || 1);
  const params = ui?.parameters || sm?.parameters || {};
  const honesty = sm?.honesty || ui?.honesty || "";

  if (!ui && !sm) {
    const body = `
      <div class="card">
        <h2>Stress condensatome modules</h2>
        <p class="muted">Not deposited yet. Run
          <span class="mono">python3 scripts/enrich_stress_condensatome_modules.py</span>.</p>
      </div>`;
    return res.type("html").send(layout("Stress modules", body));
  }

  const enrich = ui?.enrichment || sm?.top_enrichment || [];
  const modules = ui?.modules || [];
  const rows = tab === "modules" ? modules : enrich;
  const total = rows.length;
  const pages = Math.max(1, Math.ceil(total / PAGE_SIZE));
  const slice = rows.slice((page - 1) * PAGE_SIZE, page * PAGE_SIZE);

  let tableHtml = "";
  if (tab === "enrichment") {
    const trs = slice
      .map((r) => {
        const fold =
          r.enrichment_fold != null && Number.isFinite(Number(r.enrichment_fold))
            ? Number(r.enrichment_fold).toFixed(3)
            : "—";
        const fdr =
          r.bh_fdr != null && Number.isFinite(Number(r.bh_fdr))
            ? Number(r.bh_fdr) < 0.001
              ? Number(r.bh_fdr).toExponential(2)
              : Number(r.bh_fdr).toFixed(4)
            : "—";
        return `<tr>
          <td class="mono">${esc(r.accession)}</td>
          <td class="mono">${esc(r.contrast_id)}</td>
          <td>${esc(r.direction)}</td>
          <td>${esc(r.n_de)}</td>
          <td>${esc(r.n_de_tier_ab)}</td>
          <td>${fold}</td>
          <td>${fmtP(r.hypergeom_pvalue)}</td>
          <td>${esc(fdr)}</td>
          <td class="mono">${esc(r.gene_set_id || "")}</td>
        </tr>`;
      })
      .join("");
    tableHtml = `<div class="table-wrap"><table>
      <thead><tr>
        <th>Accession</th><th>Contrast</th><th>Dir</th>
        <th>n DE</th><th>∩ A∪B</th><th>Fold</th><th>p</th><th>FDR</th><th>Gene set</th>
      </tr></thead>
      <tbody>${trs || '<tr><td colspan="9" class="muted">No enrichment rows.</td></tr>'}</tbody>
    </table></div>`;
  } else {
    const trs = slice
      .map((r) => {
        const hub = r.hub_protein_id
          ? `<a class="mono" href="/protein/${esc(r.hub_protein_id)}">${esc(
              r.hub_protein_id
            )}</a>`
          : "—";
        const tops = String(r.top_members || "")
          .split(",")
          .filter(Boolean)
          .slice(0, 5)
          .map(
            (id) =>
              `<a class="mono" href="/protein/${esc(id.trim())}">${esc(id.trim())}</a>`
          )
          .join(" ");
        return `<tr>
          <td class="mono">${esc(r.module_id)}</td>
          <td>${esc(r.n_members)}</td>
          <td>${esc(r.n_tier_a)} / ${esc(r.n_tier_b)}</td>
          <td class="mono">${esc(r.pattern || "")}</td>
          <td>${esc(r.pattern_label || "")}</td>
          <td>${hub}</td>
          <td>${tops}</td>
        </tr>`;
      })
      .join("");
    tableHtml = `<div class="table-wrap"><table>
      <thead><tr>
        <th>Module</th><th>n</th><th>A / B</th><th>Pattern</th>
        <th>Label</th><th>Hub</th><th>Top members</th>
      </tr></thead>
      <tbody>${trs || '<tr><td colspan="7" class="muted">No modules.</td></tr>'}</tbody>
    </table></div>`;
  }

  const body = `
    <div class="card">
      <h2>Stress condensatome modules</h2>
      <p>Condensatome × stress DE enrichment for
         <span class="mono">${esc((params.accessions || sm?.accessions || []).join(", "))}</span>
         and response-pattern modules among Tier A∪B proteins.</p>
      <p class="muted">Background stress-matched <strong>${esc(
        params.n_background || "—"
      )}</strong>
         · Tier A∪B rate ≈ <strong>${esc(params.background_tier_ab_rate ?? "—")}</strong>
         · enrichment tests <strong>${esc(sm?.n_enrichment_tests ?? enrich.length)}</strong>
         (FDR&lt;0.05: <strong>${esc(sm?.["n_enrichment_fdr_lt_0.05"] ?? "—")}</strong>)
         · pattern modules <strong>${esc(sm?.n_modules ?? modules.length)}</strong>
         · gene sets <strong>${esc(sm?.n_gene_sets ?? "—")}</strong>
         · seed neighborhoods <strong>${esc(sm?.n_seed_neighborhoods ?? "—")}</strong>.</p>
      <p class="muted">${esc(honesty)}</p>
      <p>Deposits:
        <span class="mono">data/stress_modules/de_enrichment.tsv</span> ·
        <span class="mono">coexpression_modules.tsv</span> ·
        <span class="mono">gene_sets.gmt.gz</span> ·
        <span class="mono">module_members.tsv.gz</span> ·
        <span class="mono">deepdive/</span> (v1.5 GO/keyword + heatmap) ·
        <span class="mono">data/string/stress_seed_hubs.tsv</span> ·
        <span class="mono">data/isoforms/</span>
      </p>
      <p class="muted">Deep-dive / hubs / isoform deltas:
         <span class="mono">python3 scripts/analyze_stress_network_isoforms.py</span>
         (primary = FDR Botrytis stage-3 down ∩ Tier A∪B; other contrasts exploratory).</p>
      <p>
        Table:
        <a href="/modules?tab=enrichment">DE enrichment</a> ·
        <a href="/modules?tab=modules">Pattern modules</a>
      </p>
      <p class="muted">${esc(total)} rows (page ${esc(page)} / ${esc(pages)}).</p>
      ${tableHtml}
      ${pagerHtml("/modules", page, pages, { tab })}
    </div>`;
  res.type("html").send(layout("Stress modules", body));
});

app.get("/analyses", (req, res) => {
  const tabRaw = String(req.query.tab || "family");
  const tab = ["family", "disagreement", "structure"].includes(tabRaw)
    ? tabRaw
    : "family";
  const page = Math.max(1, Number(req.query.page) || 1);
  const feMeta = familyEnrichmentMeta(db);
  const cdMeta = comparatorDisagreementMeta(db);
  const ssMeta = structureScoreMeta(db);
  const feUi = getFamilyEnrichmentUi();
  const cdUi = getComparatorDisagreementUi();
  const ssUi = getStructureScoreUi();

  if (!feUi && !cdUi && !ssUi && !feMeta && !cdMeta && !ssMeta) {
    const body = `
      <div class="card">
        <h2>Atlas analyses</h2>
        <p class="muted">Not deposited yet. Run
          <span class="mono">python3 scripts/enrich_family_enrichment.py</span>,
          <span class="mono">python3 scripts/enrich_comparator_disagreement.py</span>,
          <span class="mono">python3 scripts/enrich_structure_score_joint.py</span>.
        </p>
      </div>`;
    return res.type("html").send(layout("Atlas analyses", body));
  }

  let tableHtml = "";
  let honesty = "";
  let total = 0;
  let headline = "";

  if (tab === "family") {
    honesty = feUi?.honesty || feMeta?.honesty || "";
    const dbFilter = String(req.query.db || "pfam").toLowerCase() === "interpro"
      ? "interpro"
      : "pfam";
    const rows = (dbFilter === "interpro" ? feUi?.interpro : feUi?.pfam) || [];
    total = rows.length;
    const pages = Math.max(1, Math.ceil(total / PAGE_SIZE));
    const slice = rows.slice((page - 1) * PAGE_SIZE, page * PAGE_SIZE);
    headline = `Pfam tested <strong>${esc(feMeta?.n_pfam_tested ?? "—")}</strong>
      (FDR&lt;0.05: <strong>${esc(feMeta?.["n_pfam_fdr_lt_0.05"] ?? "—")}</strong>)
      · InterPro tested <strong>${esc(feMeta?.n_interpro_tested ?? "—")}</strong>
      (FDR&lt;0.05: <strong>${esc(feMeta?.["n_interpro_fdr_lt_0.05"] ?? "—")}</strong>)
      · background Tier A∪B rate ≈ <strong>${esc(
        feMeta?.background_tier_ab_rate ?? feUi?.parameters?.background_tier_ab_rate ?? "—"
      )}</strong>`;
    const trs = slice
      .map((r) => {
        const fold =
          r.enrichment_fold != null ? Number(r.enrichment_fold).toFixed(3) : "—";
        const fdr =
          r.bh_fdr != null && Number(r.bh_fdr) < 0.001
            ? Number(r.bh_fdr).toExponential(2)
            : r.bh_fdr != null
              ? Number(r.bh_fdr).toFixed(4)
              : "—";
        return `<tr>
          <td class="mono">${esc(r.family_id)}</td>
          <td>${esc(r.label || "")}</td>
          <td>${esc(r.n_tier_ab)} / ${esc(r.n_background)}</td>
          <td>${fold}</td>
          <td>${fmtP(r.hypergeom_pvalue)}</td>
          <td>${esc(fdr)}</td>
        </tr>`;
      })
      .join("");
    tableHtml = `
      <p>Family DB:
        <a href="/analyses?tab=family&db=pfam">Pfam</a> ·
        <a href="/analyses?tab=family&db=interpro">InterPro</a>
        · figure <a href="${esc(feUi?.figure || "/figures/top_families_pfam.svg")}">SVG</a>
      </p>
      <div class="table-wrap"><table>
        <thead><tr>
          <th>Family</th><th>Label</th><th>A∪B / bg</th><th>Fold</th><th>p</th><th>FDR</th>
        </tr></thead>
        <tbody>${trs || '<tr><td colspan="6" class="muted">No rows.</td></tr>'}</tbody>
      </table></div>
      ${pagerHtml("/analyses", page, pages, { tab: "family", db: dbFilter })}`;
  } else if (tab === "disagreement") {
    honesty = cdUi?.honesty || cdMeta?.honesty || "";
    const rows = cdUi?.rows || [];
    total = rows.length;
    const pages = Math.max(1, Math.ceil(total / PAGE_SIZE));
    const slice = rows.slice((page - 1) * PAGE_SIZE, page * PAGE_SIZE);
    headline = `Disagreement <strong>${esc(cdMeta?.n_disagreement ?? "—")}</strong>
      · both-low <strong>${esc(cdMeta?.n_low_both ?? "—")}</strong>
      · Ser/MAP focus <strong>${esc(cdMeta?.n_ser_map_focus ?? "—")}</strong>
      · PSAP ≤ <strong>${esc(cdMeta?.psap_low_threshold ?? "—")}</strong>
      · LLPhy %ile ≤ <strong>${esc(cdMeta?.llphyscore_low_threshold ?? "—")}</strong>`;
    const trs = slice
      .map((r) => {
        const flags = [
          r.low_both ? "both" : null,
          r.low_psap ? "PSAP↓" : null,
          r.low_llphyscore ? "LLPhy↓" : null,
          r.ser_map_focus ? "Ser/MAP" : null,
        ]
          .filter(Boolean)
          .join(" ");
        return `<tr>
          <td>${esc(r.rank)}</td>
          <td><a class="mono" href="/protein/${esc(r.protein_id)}">${esc(
            r.protein_id
          )}</a></td>
          <td><span class="tier ${esc(r.tier)}">${esc(r.tier)}</span></td>
          <td>${fmtScore(r.score_plantllps)}</td>
          <td>${esc(r.score_psap)}</td>
          <td>${esc(r.score_llphyscore_percentile)}</td>
          <td>${esc(flags)}</td>
        </tr>`;
      })
      .join("");
    tableHtml = `
      <p class="muted">Full ranked deposit:
        <span class="mono">data/comparator_disagreement/disagreement_ranked.tsv</span>
        · method <span class="mono">METHOD.md</span></p>
      <div class="table-wrap"><table>
        <thead><tr>
          <th>#</th><th>Protein</th><th>Tier</th><th>PlantLLPS</th>
          <th>PSAP</th><th>LLPhy %ile</th><th>Flags</th>
        </tr></thead>
        <tbody>${trs || '<tr><td colspan="7" class="muted">No rows.</td></tr>'}</tbody>
      </table></div>
      ${pagerHtml("/analyses", page, pages, { tab: "disagreement" })}`;
  } else {
    honesty = ssUi?.honesty || ssMeta?.honesty || "";
    const enrich = ssUi?.enrichment || ssMeta?.enrichment || [];
    const flags = ssUi?.flags || [];
    const show = String(req.query.view || "enrichment") === "flags" ? "flags" : "enrichment";
    const rows = show === "flags" ? flags : enrich;
    total = rows.length;
    const pages = Math.max(1, Math.ceil(total / PAGE_SIZE));
    const slice = rows.slice((page - 1) * PAGE_SIZE, page * PAGE_SIZE);
    headline = `AF-covered <strong>${esc(ssMeta?.n_af_covered ?? "—")}</strong>
      · Tier A∪B∩AF <strong>${esc(ssMeta?.n_tier_ab_af ?? "—")}</strong>
      · joint (af_frac≥${esc(ssMeta?.flag_threshold ?? 0.25)}) <strong>${esc(
        ssMeta?.n_joint_high_plantllps_low_plddt ?? "—"
      )}</strong>
      · enrichment FDR&lt;0.05: <strong>${esc(
        ssMeta?.["n_enrichment_fdr_lt_0.05"] ?? "—"
      )}</strong>`;
    if (show === "enrichment") {
      const trs = slice
        .map((r) => {
          const fold =
            r.enrichment_fold != null ? Number(r.enrichment_fold).toFixed(3) : "—";
          const fdr =
            r.bh_fdr != null && Number(r.bh_fdr) < 0.001
              ? Number(r.bh_fdr).toExponential(2)
              : r.bh_fdr != null
                ? Number(r.bh_fdr).toFixed(4)
                : "—";
          return `<tr>
            <td class="mono">${esc(r.test)}</td>
            <td>${esc(r.n_high_intersect_tier_ab)} / ${esc(r.n_high_low_plddt)}</td>
            <td>${fold}</td>
            <td>${fmtP(r.hypergeom_pvalue)}</td>
            <td>${esc(fdr)}</td>
          </tr>`;
        })
        .join("");
      tableHtml = `
        <p>View:
          <a href="/analyses?tab=structure&view=enrichment">Threshold enrichment</a> ·
          <a href="/analyses?tab=structure&view=flags">Per-protein flags</a>
        </p>
        <div class="table-wrap"><table>
          <thead><tr>
            <th>Test</th><th>∩ A∪B / high</th><th>Fold</th><th>p</th><th>FDR</th>
          </tr></thead>
          <tbody>${trs || '<tr><td colspan="5" class="muted">No rows.</td></tr>'}</tbody>
        </table></div>
        ${pagerHtml("/analyses", page, pages, { tab: "structure", view: "enrichment" })}`;
    } else {
      const trs = slice
        .map((r) => {
          return `<tr>
            <td>${esc(r.rank)}</td>
            <td><a class="mono" href="/protein/${esc(r.protein_id)}">${esc(
              r.protein_id
            )}</a></td>
            <td><span class="tier ${esc(r.tier)}">${esc(r.tier)}</span></td>
            <td>${fmtScore(r.score_plantllps)}</td>
            <td>${esc(r.af_frac_very_low)}</td>
            <td>${esc(r.af_n_disorder_residues)}</td>
            <td>${r.joint_high_plantllps_low_plddt ? "yes" : "—"}</td>
          </tr>`;
        })
        .join("");
      tableHtml = `
        <p>View:
          <a href="/analyses?tab=structure&view=enrichment">Threshold enrichment</a> ·
          <a href="/analyses?tab=structure&view=flags">Per-protein flags</a>
        </p>
        <div class="table-wrap"><table>
          <thead><tr>
            <th>#</th><th>Protein</th><th>Tier</th><th>PlantLLPS</th>
            <th>af_frac&lt;50</th><th>n low-pLDDT</th><th>Joint</th>
          </tr></thead>
          <tbody>${trs || '<tr><td colspan="7" class="muted">No rows.</td></tr>'}</tbody>
        </table></div>
        ${pagerHtml("/analyses", page, pages, { tab: "structure", view: "flags" })}`;
    }
  }

  const body = `
    <div class="card">
      <h2>Atlas analyses</h2>
      <p>Three deposited atlas layers: Tier A∪B domain enrichment, comparator
         disagreement (PlantLLPS high / PSAP·LLPhy low), and structure–score joint
         (high PlantLLPS ∩ low-pLDDT).</p>
      <p class="muted">${headline}</p>
      <p class="muted">${esc(honesty)}</p>
      <p>
        <a href="/analyses?tab=family">Family enrichment</a> ·
        <a href="/analyses?tab=disagreement">Comparator disagreement</a> ·
        <a href="/analyses?tab=structure">Structure–score</a>
      </p>
      <p class="muted">${esc(total)} UI rows (page ${esc(page)}).</p>
      ${tableHtml}
    </div>`;
  res.type("html").send(layout("Atlas analyses", body));
});

app.get("/search", (req, res) => {
  const q = String(req.query.q || "");
  const page = Math.max(1, Number(req.query.page || 1));
  const { rows, total } = searchProteins(db, q, {
    limit: PAGE_SIZE,
    offset: (page - 1) * PAGE_SIZE,
  });
  const base = `/search?q=${encodeURIComponent(q)}`;
  const body = `
    <div class="card"><h2>Search results</h2>
    <p class="muted">Query: <span class="mono">${esc(q)}</span> · ${total} hit(s)</p></div>
    ${proteinTable(rows)}
    ${total > PAGE_SIZE ? pager(base, page, total) : ""}`;
  res.type("html").send(layout(`Search: ${q}`, body, q));
});

app.get("/tiers/:tier", (req, res) => {
  const tier = String(req.params.tier || "").toUpperCase();
  const page = Math.max(1, Number(req.query.page || 1));
  const { rows, total } = listByTier(db, tier, {
    limit: PAGE_SIZE,
    offset: (page - 1) * PAGE_SIZE,
  });
  const body = `
    <div class="card">
      <h2>Tier <span class="tier ${esc(tier)}">${esc(tier)}</span></h2>
      <p class="muted">${total} proteins · sorted by PlantLLPS score</p>
    </div>
    ${proteinTable(rows)}
    ${pager(`/tiers/${tier}`, page, total)}`;
  res.type("html").send(layout(`Tier ${tier}`, body));
});

app.get("/api/protein/:id/tracks", (req, res) => {
  const id = String(req.params.id || "").trim();
  const tracks = getResidueTracks(id);
  if (!tracks) {
    return res.status(404).json({
      ok: false,
      error: "no_tracks",
      protein_id: id,
      hint: "Run scripts/deposit_residue_tracks.py --species grape --disorder --plddt",
    });
  }
  const maxPts = Math.min(2000, Math.max(50, Number(req.query.max_points) || 900));
  res.json({
    ok: true,
    protein_id: tracks.protein_id,
    length: tracks.length,
    disorder_source: tracks.disorder_source,
    plddt_source: tracks.plddt_source,
    disorder_mean: tracks.disorder_mean,
    plddt_mean: tracks.plddt_mean,
    disorder: downsample(tracks.disorder, maxPts),
    plddt: downsample(tracks.plddt, maxPts),
    disorder_n: tracks.disorder?.length ?? 0,
    plddt_n: tracks.plddt?.length ?? 0,
    downsampled_to: maxPts,
  });
});

/** Aggregated atlas summary JSON (scores + joins; no new science). */
app.get("/api/protein/:id", (req, res) => {
  const p = getProtein(db, req.params.id);
  if (!p) {
    return res.status(404).json({
      ok: false,
      error: "not_found",
      protein_id: String(req.params.id || "").trim(),
    });
  }
  res.json(proteinSummaryPayload(p));
});

/** One-screen readable summary for a UniProt / atlas accession. */
app.get("/summary/:id", (req, res) => {
  const p = getProtein(db, req.params.id);
  if (!p) {
    return res
      .status(404)
      .type("html")
      .send(
        layout(
          "Missing",
          `<div class="card"><p>Protein <span class="mono">${esc(
            req.params.id
          )}</span> not in the grape atlas DB.
             Try <a href="/search?q=${encodeURIComponent(
               String(req.params.id || "")
             )}">search</a> or
             <a href="/score">score FASTA</a>.</p></div>`
        )
      );
  }
  const body = `
    ${proteinSummaryCardHtml(p, { mode: "summary" })}
    <div class="card" style="margin-top:1rem">
      <h3>Identity</h3>
      <p><strong>${esc(p.gene_name || "—")}</strong>
         · <span class="tier ${esc(p.tier)}">${esc(p.tier)}</span>
         · length ${esc(p.length)}</p>
      <p>${esc(p.protein_name || "No UniProt protein name in DB.")}</p>
      <p><span class="muted">Links:</span> ${genomeLinksHtml(p)}</p>
      <p class="muted">Family: <strong>${esc(p.cross_crop_family || "—")}</strong>
         · OrthoDB: <span class="mono">${esc(p.orthodb_id || "—")}</span></p>
    </div>`;
  res.type("html").send(layout(`Summary ${p.protein_id}`, body));
});

app.get("/protein/:id", (req, res) => {
  const p = getProtein(db, req.params.id);
  if (!p) {
    // NAR A2: fruit/crop candidate accessions may have tracks without a grape row
    const tracksOnly = getResidueTracks(req.params.id);
    if (tracksOnly) {
      const disorderSpark = residueSparklineHtml(tracksOnly.disorder, {
        title: "metapredict disorder",
        ymin: 0,
        ymax: 1,
        stroke: "#b86b2a",
        thr: 0.5,
      });
      const plddtSpark = residueSparklineHtml(tracksOnly.plddt, {
        title: "AlphaFold pLDDT",
        ymin: 0,
        ymax: 100,
        stroke: "#2f5d3a",
        thr: 50,
      });
      const body = `
        <div class="card">
          <h2 class="mono">${esc(tracksOnly.protein_id)}</h2>
          <p class="muted">Not in the grape atlas SQLite — showing deposited residue tracks
             (fruit/crop high-score candidate set, NAR A2). Length ${esc(tracksOnly.length)}.</p>
          <p><a href="/hooks#fruit-cross-species">Cross-species candidates</a>
             · <a href="/api/protein/${encodeURIComponent(tracksOnly.protein_id)}/tracks">tracks JSON</a></p>
        </div>
        <div class="card" style="margin-top:1rem">
          <h3>Per-residue tracks</h3>
          ${disorderSpark}
          ${plddtSpark}
          ${orthogonalCrossCheckHtml(tracksOnly.disorder, tracksOnly.plddt)}
        </div>`;
      return res.type("html").send(layout(tracksOnly.protein_id, body));
    }
    return res
      .status(404)
      .type("html")
      .send(
        layout(
          "Missing",
          `<div class="card"><p>Protein <span class="mono">${esc(req.params.id)}</span> not in DB.</p></div>`
        )
      );
  }
  const feats = p.features || {};
  const featHtml = Object.keys(feats)
    .sort()
    .map(
      (k) =>
        `<div><span class="k">${esc(k)}</span><span class="v">${esc(feats[k])}</span></div>`
    )
    .join("");
  const go = (p.go_terms || []).slice(0, 24).map((g) => esc(g)).join(", ") || "—";
  const kw = (p.keywords || []).slice(0, 24).map((g) => esc(g)).join(", ") || "—";
  const pfamList =
    (p.domain_pfam_ids || []).map((x) => esc(x)).join(", ") || "—";
  const iprList = interproListHtml((p.domain_interpro_ids || []).slice(0, 24));
  const tracks = getResidueTracks(p.protein_id);
  const disorderSpark = residueSparklineHtml(tracks?.disorder, {
    title: "metapredict disorder",
    ymin: 0,
    ymax: 1,
    stroke: "#b86b2a",
    thr: 0.5,
  });
  const plddtSpark = residueSparklineHtml(tracks?.plddt, {
    title: "AlphaFold pLDDT",
    ymin: 0,
    ymax: 100,
    stroke: "#2f5d3a",
    thr: 50,
  });
  const afdbLink = p.af_model_id
    ? `https://alphafold.ebi.ac.uk/entry/${encodeURIComponent(
        String(p.protein_id)
      )}`
    : `https://alphafold.ebi.ac.uk/search/text/${encodeURIComponent(
        String(p.protein_id)
      )}`;
  const domainTrack = trackHtml(p.length, p.domains, {
    title: "Domains (UniProt / InterPro)",
    tone: "tone-domain",
  });
  const idrTrack = trackHtml(p.length, p.idr_segments, {
    title: "IDR segments",
    tone: "tone-idr",
  });
  const domainRows = (p.domains || [])
    .slice(0, 40)
    .map(
      (d) =>
        `<div><span class="k">${esc(d.start)}–${esc(d.end)}</span><span class="v">${esc(
          d.label || d.accession || d.source || ""
        )}${d.accession ? ` · <span class="mono">${esc(d.accession)}</span>` : ""} · ${esc(
          d.source || ""
        )}</span></div>`
    )
    .join("");
  const idrRows = (p.idr_segments || [])
    .slice(0, 40)
    .map(
      (d) =>
        `<div><span class="k">${esc(d.start)}–${esc(d.end)}</span><span class="v">${esc(
          d.source || ""
        )}${d.label ? ` · ${esc(d.label)}` : ""}</span></div>`
    )
    .join("");
  const body = `
    ${proteinSummaryCardHtml(p, { mode: "detail" })}
    <div class="detail-hero" style="margin-top:1rem">
      <div class="card">
        <h2 class="mono">${esc(p.protein_id)}
          ${
            Number(p.llps_gold) > 0
              ? `<span class="badge gold">LLPS evidence</span>`
              : ""
          }${extLlpsBadgesHtml(p)}${
            Number(p.rbp_flag) > 0
              ? `<span class="badge rbp">RBP evidence</span>`
              : ""
          }${
            p.rbp?.rg_motif_call
              ? `<span class="badge rg">RG/RGG</span>`
              : ""
          }</h2>
        <p><strong>${esc(p.gene_name || "—")}</strong>
           · <span class="tier ${esc(p.tier)}">${esc(p.tier)}</span>
           · length ${esc(p.length)}</p>
        <p>${esc(p.protein_name || "No UniProt protein name in DB.")}</p>
        <p><span class="muted">Links:</span> ${genomeLinksHtml(p)}</p>
        <p><span class="muted">GO:</span> ${go}</p>
        <p><span class="muted">Keywords:</span> ${kw}</p>
        <p><span class="muted">Pfam:</span> ${pfamList}
           · <span class="muted">InterPro:</span> ${iprList}</p>
        <p class="muted mono">hash=${esc(p.sequence_hash)} · source=${esc(p.source)}</p>
      </div>
      <div class="card">
        <h3>Scores</h3>
        <p>PlantLLPS: <strong>${fmtScore(p.score)}</strong></p>
        <p>Companion: ${fmtScore(p.score_companion)}</p>
        <p>Logistic: ${fmtScore(p.score_logistic)}</p>
        <p>Percentile: ${fmtPct(p.percentile)}</p>
        <p>MAP65-tail-like: ${fmtScore(p.map65_tail_like)}</p>
        <p>Disorder proxy: ${fmtScore(p.frac_disorder_proxy)}</p>
        <p>metapredict frac: ${fmtScore(p.frac_disorder_metapredict)}</p>
        <p>AF mean pLDDT: ${fmtScore(p.af_mean_plddt)}
           · frac&lt;50: ${fmtScore(p.af_frac_very_low)}</p>
        <p>PLAAC-approx NLLR: ${fmtScore(p.plaac_nllr_approx)}</p>
        <p>PSAP: ${fmtScore(p.score_psap)}
           · LLPhyScore %ile: ${fmtScore(p.score_llphyscore_percentile)}
           ${p.comparator_set ? `(<span class="mono">${esc(p.comparator_set)}</span>)` : "<span class='muted'>(gold only)</span>"}</p>
        <p>Expr. mean TPM: ${
          p.expr_mean_tpm != null && Number.isFinite(Number(p.expr_mean_tpm))
            ? Number(p.expr_mean_tpm).toFixed(2)
            : "—"
        }
           ${p.expr_experiment ? `(<span class="mono">${esc(p.expr_experiment)}</span>)` : ""}</p>
        <p>Expr. max TPM: ${
          p.expr_max_tpm != null && Number.isFinite(Number(p.expr_max_tpm))
            ? Number(p.expr_max_tpm).toFixed(2)
            : "—"
        }</p>
      </div>
    </div>
    ${
      p.llps_gold_entries && p.llps_gold_entries.length
        ? `<div class="card" style="margin-top:1rem">
            <h3>Curated LLPS evidence</h3>
            <p class="muted">Joined from <span class="mono">data/curated/llps_experimental_gold.tsv</span>
               (companion gold + modest literature / LLPSDB rows). Not an exhaustive catalog.</p>
            <div class="features">${p.llps_gold_entries
              .map(
                (e) =>
                  `<div><span class="k">${esc(e.gene_symbol || e.protein_id)}</span>
                   <span class="v">${esc(e.label)} · ${esc(e.condensate_type)} · ${esc(
                     e.citation
                   )}</span></div>`
              )
              .join("")}</div></div>`
        : ""
    }
    ${
      p.rbp
        ? `<div class="card" style="margin-top:1rem">
            <h3>RNA-binding / RG motif notes</h3>
            <p class="muted">NAR nucleic-acid layer: RBP2GO Ath OrthoDB transfer · ATtRACT Ath motifs (sparse) ·
               UniProt GO/KW · sequence RG/RGG grammar. Not grape CLIP proof.
               Browse: <a href="/rbp">/rbp</a></p>
            <p>Sources: <strong>${esc((p.rbp.sources || []).join(", ") || "—")}</strong>
               ${p.rbp.rna_score_context ? " · <span class='badge rg'>RNA-score context</span>" : ""}</p>
            <p class="muted">${esc(p.rbp.motif_note || "")}</p>
            <div class="features">
              <div><span class="k">RGG count</span><span class="v">${esc(p.rbp.n_rgg)}</span></div>
              <div><span class="k">RG count</span><span class="v">${esc(p.rbp.n_rg)}</span></div>
              <div><span class="k">Max RGG run</span><span class="v">${esc(p.rbp.max_rgg_run)}</span></div>
              <div><span class="k">RBP2GO Ath</span><span class="v">${
                p.rbp.ortholog_ath
                  ? `<span class="mono">${esc(p.rbp.ortholog_ath)}</span>${
                      p.rbp.rbp2go_gene ? ` (${esc(p.rbp.rbp2go_gene)})` : ""
                    }${
                      p.rbp.rbp2go_score != null
                        ? ` · score ${esc(Number(p.rbp.rbp2go_score).toFixed(1))}`
                        : ""
                    }`
                  : "—"
              }</span></div>
              <div><span class="k">ATtRACT motifs</span><span class="v">${
                p.rbp.attract_n
                  ? esc(
                      (p.rbp.attract_motifs || [])
                        .map((m) => `${m.motif}${m.family ? ` (${m.family})` : ""}`)
                        .join(", ")
                    )
                  : "— (Ath catalog sparse / no OrthoDB join)"
              }</span></div>
              <div><span class="k">UniProt RNA-binding</span><span class="v">GO ${
                p.rbp.uniprot_go ? "yes" : "no"
              } · KW ${p.rbp.uniprot_kw ? "yes" : "no"}</span></div>
            </div>
          </div>`
        : ""
    }
    <div class="card" style="margin-top:1rem">
      <h3>External LLPS DB crosswalk</h3>
      <p class="muted">Orthogonal annotation vs PhaSePro / LLPSDB / DrLLPS / CD-CODE
        (<a href="/crosswalk">methods + counts</a>).
        Unique = absent under deposited match rules (direct UniProt, Ath ortholog, or DrLLPS Vitis gene).</p>
      <p>Status: ${
        Number(p.ext_llps_unique) === 1
          ? `<span class="badge unique">unique to GrapeCondensatome</span>`
          : `<span class="badge shared">already catalogued</span>`
      }
        ${extLlpsBadgesHtml({ ...p, ext_llps_unique: 0 })}</p>
      <div class="features">${
        p.ext_llps && p.ext_llps.dbs && Object.keys(p.ext_llps.dbs).length
          ? Object.entries(p.ext_llps.dbs)
              .map(
                ([db, how]) =>
                  `<div><span class="k">${esc(db)}</span><span class="v">${esc(how)}</span></div>`
              )
              .join("")
          : `<div><span class="k">matches</span><span class="v">none</span></div>`
      }</div>
    </div>
    <div class="card" style="margin-top:1rem">
      <h3>Orthologs / cross-crop</h3>
      <p>Family: <strong>${esc(p.cross_crop_family || "—")}</strong>
         · OrthoDB: <span class="mono">${esc(p.orthodb_id || "—")}</span></p>
      <p>Arabidopsis: <span class="mono">${esc(p.ortholog_ath || "—")}</span>
         ${p.ortholog_ath_gene ? `(${esc(p.ortholog_ath_gene)})` : ""}
         ${
           p.ortholog_ath
             ? `· <a href="https://www.uniprot.org/uniprotkb/${encodeURIComponent(p.ortholog_ath)}/entry" target="_blank" rel="noopener">UniProt</a>`
             : ""
         }</p>
      <p>Rice: <span class="mono">${esc(p.ortholog_osa || "—")}</span>
         ${p.ortholog_osa_gene ? `(${esc(p.ortholog_osa_gene)})` : ""}
         ${
           p.ortholog_osa
             ? `· <a href="https://www.uniprot.org/uniprotkb/${encodeURIComponent(p.ortholog_osa)}/entry" target="_blank" rel="noopener">UniProt</a>`
             : ""
         }</p>
      <p>Soybean (<em>Glycine max</em>): <span class="mono">${esc(p.ortholog_gma || "—")}</span>
         ${p.ortholog_gma_gene ? `(${esc(p.ortholog_gma_gene)})` : ""}
         ${
           p.ortholog_gma_tier
             ? `· <span class="tier ${esc(p.ortholog_gma_tier)}">${esc(p.ortholog_gma_tier)}</span>`
             : ""
         }
         ${
           p.ortholog_gma_score != null && Number.isFinite(Number(p.ortholog_gma_score))
             ? `· score ${fmtScore(p.ortholog_gma_score)}`
             : ""
         }
         ${
           p.ortholog_gma
             ? `· <a href="https://www.uniprot.org/uniprotkb/${encodeURIComponent(p.ortholog_gma)}/entry" target="_blank" rel="noopener">UniProt</a>`
             : ""
         }</p>
      <p>Tomato (<em>Solanum lycopersicum</em>): <span class="mono">${esc(p.ortholog_sly || "—")}</span>
         ${p.ortholog_sly_gene ? `(${esc(p.ortholog_sly_gene)})` : ""}
         ${
           p.ortholog_sly_tier
             ? `· <span class="tier ${esc(p.ortholog_sly_tier)}">${esc(p.ortholog_sly_tier)}</span>`
             : ""
         }
         ${
           p.ortholog_sly_score != null && Number.isFinite(Number(p.ortholog_sly_score))
             ? `· score ${fmtScore(p.ortholog_sly_score)}`
             : ""
         }
         ${
           p.ortholog_sly
             ? `· <a href="https://www.uniprot.org/uniprotkb/${encodeURIComponent(p.ortholog_sly)}/entry" target="_blank" rel="noopener">UniProt</a>`
             : ""
         }</p>
    </div>
    <div class="card" style="margin-top:1rem">
      <h3>Per-residue tracks</h3>
      <p class="muted">Offline deposit in <span class="mono">data/tracks/grape_residue_tracks.sqlite</span>
         (uint8-quantized). Disorder = metapredict trajectory (threshold 0.5 dashed).
         pLDDT = AlphaFold DB confidence JSON
         (<a href="${afdbLink}" target="_blank" rel="noopener">AFDB entry</a>
         ${p.af_model_id ? `· <span class="mono">${esc(p.af_model_id)}</span>` : ""}).
         JSON: <a href="/api/protein/${encodeURIComponent(p.protein_id)}/tracks"><span class="mono">/api/protein/…/tracks</span></a>.</p>
      ${disorderSpark}
      ${plddtSpark}
      ${orthogonalCrossCheckHtml(tracks?.disorder, tracks?.plddt)}
    </div>
    <div class="card" style="margin-top:1rem">
      <h3>Domain / IDR track</h3>
      <p class="muted">Domains: UniProt FT Domain + InterPro member-DB locations (Pfam backfill +
         Tier A∪B InterPro API refresh). Same residue axis as sparklines above.
         IDR: AlphaFold pLDDT&lt;50 ∪ UniProt REGION Disordered (MobiDB-lite).</p>
      ${domainTrack}
      ${idrTrack}
      ${
        domainRows
          ? `<h4 style="margin-top:1rem">Domain intervals</h4><div class="features">${domainRows}</div>`
          : `<p class="muted">No domain coordinates for this protein.</p>`
      }
      ${
        idrRows
          ? `<h4 style="margin-top:1rem">IDR intervals (${esc(
              p.idr_n_residues ?? ""
            )} residues · ${esc(p.idr_sources || "")})</h4><div class="features">${idrRows}</div>`
          : `<p class="muted">No IDR segments deposited for this protein.</p>`
      }
    </div>
    ${
      p.af_disorder_segments && p.af_disorder_segments.length
        ? `<div class="card" style="margin-top:1rem"><h3>AlphaFold low-pLDDT segments (&lt;50)</h3>
           <p class="muted">${esc(p.af_n_disorder_residues ?? "")} residues in
           ${p.af_disorder_segments.length} segment(s)
           ${p.af_model_id ? `· <span class="mono">${esc(p.af_model_id)}</span>` : ""}</p>
           <div class="features">${p.af_disorder_segments
             .slice(0, 40)
             .map(
               (s) =>
                 `<div><span class="k">${esc(s.start)}–${esc(s.end)}</span><span class="v">len ${esc(s.length)}</span></div>`
             )
             .join("")}</div></div>`
        : ""
    }
    ${expressionBarsHtml(p.expr_tpm, p.expr_experiment)}
    ${stressExprHtml(p.expr_stress)}
    ${stringNeighborhoodHtml(p.protein_id)}
    ${explainabilityHtml(explainById.get(p.protein_id), { length: p.length })}
    <div class="card" style="margin-top:1rem">
      <h3>Features</h3>
      <div class="features">${featHtml}</div>
    </div>`;
  res.type("html").send(layout(p.protein_id, body));
});

function fmtP(x) {
  const n = Number(x);
  if (!Number.isFinite(n)) return "—";
  if (n < 1e-4) return n.toExponential(2);
  return n.toFixed(4);
}

function stringNeighborhoodHtml(proteinId) {
  const nb = getStringNeighborhood(db, proteinId);
  if (!nb) {
    return `<div class="card" style="margin-top:1rem">
      <h3>STRING neighborhood</h3>
      <p class="muted">No STRING neighborhood deposited for this protein (unmapped or no edges
         ≥ medium confidence). See <a href="/network">/network</a>.</p>
    </div>`;
  }
  const top = nb.top_neighbors || [];
  const rows = top
    .slice(0, 15)
    .map((t) => {
      const pid = t.protein_id;
      return `<tr>
        <td class="mono"><a href="/protein/${esc(pid)}">${esc(pid)}</a></td>
        <td>${esc(t.gene_name || "—")}</td>
        <td><span class="tier ${esc(t.tier || "")}">${esc(t.tier || "—")}</span></td>
        <td>${fmtScore(t.score)}</td>
        <td>${esc(t.combined_score)}</td>
      </tr>`;
    })
    .join("");
  const fold =
    nb.enrichment_fold != null && Number.isFinite(Number(nb.enrichment_fold))
      ? Number(nb.enrichment_fold).toFixed(2)
      : "—";
  return `<div class="card" style="margin-top:1rem">
    <h3>STRING neighborhood</h3>
    <p class="muted">Vitis STRING (taxid 29760) combined_score ≥ medium (see meta).
       Enrichment = Tier A∪B fraction among neighbors vs proteome background.
       Combined scores mix experiments, databases, coexpression, and <em>textmining</em> —
       not LLPS evidence. <a href="/network">Enrichment table</a></p>
    <p>STRING id: <span class="mono">${esc(nb.string_id || "—")}</span>
       · neighbors: <strong>${esc(nb.n_neighbors)}</strong>
       · Tier A∪B: ${esc(nb.n_neighbors_tier_ab)}
         (${nb.frac_tier_ab != null ? (100 * Number(nb.frac_tier_ab)).toFixed(1) : "—"}%)
       · fold: <strong>${fold}</strong>
       · hypergeom p: ${fmtP(nb.hypergeom_pvalue)}
       ${nb.is_seed ? "· <span class=\"muted\">Tier A seed</span>" : ""}</p>
    ${
      rows
        ? `<div class="table-wrap"><table>
            <thead><tr><th>Neighbor</th><th>Gene</th><th>Tier</th><th>PlantLLPS</th><th>STRING</th></tr></thead>
            <tbody>${rows}</tbody>
          </table></div>`
        : `<p class="muted">No neighbors above threshold.</p>`
    }
  </div>`;
}

app.get("/network", (req, res) => {
  const order = String(req.query.order || "pvalue") === "fold" ? "fold" : "pvalue";
  const minN = Math.max(1, Number(req.query.min_n) || 5);
  const page = Math.max(1, Number(req.query.page) || 1);
  const { rows, total, available } = listStringEnrichment(db, {
    seedsOnly: true,
    minNeighbors: minN,
    limit: PAGE_SIZE,
    offset: (page - 1) * PAGE_SIZE,
    order,
  });
  const sn = stringNetworkMeta(db);
  const pages = Math.max(1, Math.ceil(total / PAGE_SIZE));
  const tableRows = rows
    .map((r) => {
      const fold =
        r.enrichment_fold != null && Number.isFinite(Number(r.enrichment_fold))
          ? Number(r.enrichment_fold).toFixed(2)
          : "—";
      return `<tr>
        <td class="mono"><a href="/protein/${esc(r.protein_id)}">${esc(r.protein_id)}</a></td>
        <td>${esc(r.gene_name || "—")}</td>
        <td><span class="tier ${esc(r.tier || "")}">${esc(r.tier || "—")}</span></td>
        <td>${fmtScore(r.plantllps_score)}</td>
        <td>${esc(r.n_neighbors)}</td>
        <td>${esc(r.n_neighbors_tier_ab)}</td>
        <td>${fold}</td>
        <td>${fmtP(r.hypergeom_pvalue)}</td>
      </tr>`;
    })
    .join("");
  const body = `
    <div class="card">
      <h2>STRING neighborhood enrichment</h2>
      <p>1-hop neighbors of <strong>Tier A</strong> seeds in native <em>Vitis vinifera</em>
         STRING (NCBI ${esc(sn.taxon || "29760")}), combined_score ≥
         <strong>${esc(sn.min_score || "400")}</strong>. Mapped
         ${esc(sn.mapped || "—")} / 25 972 atlas IDs; deposited seed edges:
         ${esc(sn.seed_edges || "—")}.</p>
      <p class="muted">Fold = (neighbor Tier A∪B fraction) / (proteome A∪B rate ≈ 0.149).
         Hypergeometric p is descriptive only — STRING channels include textmining;
         this is <strong>not</strong> experimental condensate membership.
         Gold LLPS overlay (/gold) is separate; seeds here are score tiers.</p>
      <p>
        Sort:
        <a href="/network?order=pvalue&min_n=${minN}">p-value</a> ·
        <a href="/network?order=fold&min_n=${minN}">fold</a>
        · min neighbors:
        <a href="/network?order=${order}&min_n=3">3</a> /
        <a href="/network?order=${order}&min_n=5">5</a> /
        <a href="/network?order=${order}&min_n=10">10</a>
      </p>
      ${
        !available
          ? `<p class="muted">STRING tables not in this DB. Run
             <span class="mono">python3 scripts/enrich_string_neighborhood.py</span>.</p>`
          : total === 0
            ? `<p class="muted">No seed neighborhoods with ≥${esc(minN)} neighbors.</p>`
            : `<p class="muted">${esc(total)} seed rows (page ${esc(page)} / ${esc(pages)}).</p>
               <div class="table-wrap"><table>
                 <thead><tr>
                   <th>Protein</th><th>Gene</th><th>Tier</th><th>PlantLLPS</th>
                   <th>N</th><th>N A∪B</th><th>Fold</th><th>p</th>
                 </tr></thead>
                 <tbody>${tableRows}</tbody>
               </table></div>
               ${pagerHtml("/network", page, pages, { order, min_n: minN })}`
      }
    </div>`;
  res.type("html").send(layout("STRING network", body));
});

function pagerHtml(base, page, pages, query = {}) {
  if (pages <= 1) return "";
  const q = new URLSearchParams(
    Object.fromEntries(
      Object.entries(query).map(([k, v]) => [k, String(v)])
    )
  );
  const mk = (p) => {
    const qq = new URLSearchParams(q);
    qq.set("page", String(p));
    return `${base}?${qq.toString()}`;
  };
  const prev = page > 1 ? `<a class="btn secondary" href="${esc(mk(page - 1))}">← Prev</a>` : "";
  const next =
    page < pages ? `<a class="btn secondary" href="${esc(mk(page + 1))}">Next →</a>` : "";
  return `<div class="pager" style="margin-top:1rem">${prev} ${next}</div>`;
}

app.get("/gold", (req, res) => {
  const page = Math.max(1, Number(req.query.page || 1));
  const { rows, total } = listLlpsGold(db, {
    limit: PAGE_SIZE,
    offset: (page - 1) * PAGE_SIZE,
  });
  let curatedMeta = "";
  try {
    const m = getMeta(db);
    const g = m.llps_curated_gold ? JSON.parse(m.llps_curated_gold) : null;
    if (g) {
      curatedMeta = `Curated table rows: <strong>${esc(g.n_curated_rows)}</strong>
        · grape proteins marked: <strong>${esc(g.n_grape_proteins_marked)}</strong>`;
    }
  } catch {
    /* ignore */
  }
  const body = `
    <div class="card">
      <h2>Curated experimentally anchored LLPS</h2>
      <p class="muted">${curatedMeta || "Run scripts/enrich_curated_llps_gold.py"}</p>
      <p>Filter download: <a href="/download?evidence=llps">/download?evidence=llps</a>
         · source TSV <span class="mono">data/curated/llps_experimental_gold.tsv</span></p>
    </div>
    ${proteinTable(rows, "No curated LLPS joins in DB.")}
    ${pager("/gold", page, total)}`;
  res.type("html").send(layout("LLPS gold", body));
});

app.get("/crosswalk", (req, res) => {
  const page = Math.max(1, Number(req.query.page || 1));
  const tiers = String(req.query.tiers || "A,B,C");
  const meta = llpsCrosswalkMeta(db) || {};
  const { rows, total } = listUniqueCandidates(db, {
    tiers,
    limit: PAGE_SIZE,
    offset: (page - 1) * PAGE_SIZE,
  });
  const gold = meta.gold_panel || {};
  const ab = meta.proteome?.tier_AB || {};
  const abc = meta.proteome?.tier_ABC || {};
  const ext = meta.external_id_counts || {};
  const tierRows = ["A", "B", "C", "D"]
    .map((t) => {
      const s = meta.proteome?.tiers?.[t] || {};
      return `<tr>
        <td><span class="tier ${t}">${t}</span></td>
        <td>${esc(s.n ?? "—")}</td>
        <td>${esc(s.unique ?? "—")}</td>
        <td>${esc(s.shared ?? "—")}</td>
      </tr>`;
    })
    .join("");
  const qsBase = new URLSearchParams({ tiers });
  const body = `
    <div class="card">
      <h2>Orthogonal LLPS database crosswalk</h2>
      <p>Answers “how do you differ from existing LLPS DBs?” with UniProt/gene joins against
        <strong>PhaSePro</strong>, <strong>LLPSDB</strong>, <strong>DrLLPS</strong>, and <strong>CD-CODE</strong>.
        Methods: <span class="mono">docs/LLPS_CROSSWALK.md</span>
        · deposits <span class="mono">data/llps_crosswalk/</span>.</p>
      <p class="muted">${esc(meta.honesty || "")}</p>
      <div class="features" style="margin-top:0.75rem">
        <div><span class="k">External ID freeze</span>
          <span class="v">PhaSePro ${esc(ext.phasepro ?? "—")} · LLPSDB ${esc(ext.llpsdb ?? "—")}
          · DrLLPS exp ${esc(ext.drllps_experimental ?? "—")} · CD-CODE ${esc(ext.cdcode ?? "—")}
          · DrLLPS Vitis genes ${esc(ext.drllps_vitis_genes ?? "—")}</span></div>
        <div><span class="k">PlantLLPS gold panel</span>
          <span class="v">n=${esc(gold.n ?? "—")} · unique ${esc(gold.unique ?? "—")} · shared ${esc(gold.shared ?? "—")}</span></div>
        <div><span class="k">Tier A∪B candidates</span>
          <span class="v">n=${esc(ab.n ?? "—")} · <span class="badge unique">unique</span> ${esc(ab.unique ?? "—")}
          · shared ${esc(ab.shared ?? "—")}</span></div>
        <div><span class="k">Tier A∪B∪C</span>
          <span class="v">n=${esc(abc.n ?? "—")} · unique ${esc(abc.unique ?? "—")} · shared ${esc(abc.shared ?? "—")}</span></div>
      </div>
      <table class="data" style="margin-top:1rem">
        <thead><tr><th>Tier</th><th>n</th><th>Unique</th><th>Shared</th></tr></thead>
        <tbody>${tierRows}</tbody>
      </table>
      <p style="margin-top:0.75rem">Download unique Tier B:
        <a href="/download?tier=B&amp;evidence=unique">/download?tier=B&amp;evidence=unique</a>
        · API <span class="mono">GET /api/crosswalk</span></p>
    </div>
    <div class="card" style="margin-top:1rem">
      <h3>Unique-to-us candidates (Tier ${esc(tiers)})</h3>
      <form method="get" action="/crosswalk" class="inline">
        <label>Tiers <input name="tiers" value="${esc(tiers)}" placeholder="A,B,C"/></label>
        <button type="submit">Filter</button>
      </form>
      <p class="muted">${esc(total)} proteins · page ${esc(page)}</p>
    </div>
    ${proteinTable(rows, "No unique candidates for these tiers.")}
    ${pagerHtml("/crosswalk", page, Math.max(1, Math.ceil(total / PAGE_SIZE)), Object.fromEntries(qsBase))}`;
  res.type("html").send(layout("DB crosswalk", body));
});

app.get("/map", (_req, res) => {
  const sidePath = join(__dirname, "data", "map_screen", "map_screen_spearman.json");
  let report = null;
  if (existsSync(sidePath)) {
    try {
      report = JSON.parse(readFileSync(sidePath, "utf8"));
    } catch {
      report = null;
    }
  }
  const ann = report?.metrics?.annotation;
  const go = report?.metrics?.go8017_only;
  const body = `
    <div class="card">
      <h2>MAP screen (reconstructed)</h2>
      <p class="muted">Companion Supplemental Data S1 (208 GO-annotated MAPs + original PSAP columns)
        was never deposited. This page summarizes the <strong>annotation reconstruction</strong>
        in <span class="mono">data/map_screen/</span> with native proteome PSAP / LLPhyScore.</p>
      ${
        ann
          ? `<p>Annotation set n=<strong>${esc(ann.n)}</strong>
               (GO:0008017 n=${esc(ann.n_go8017)}) ·
               ρ(companion vs native PSAP)≈<strong>${esc(
                 Number(ann.spearman_companion_vs_psap.rho).toFixed(3)
               )}</strong> ·
               ρ(PlantLLPS vs PSAP)≈<strong>${esc(
                 Number(ann.spearman_plantllps_vs_psap.rho).toFixed(3)
               )}</strong></p>
             <p class="muted">Companion-cited ρ=0.368 remains the manuscript transfer-gap number;
               recomputed ρ uses atlas native PSAP (see map_screen README).</p>
             <p>F6HET4 native PSAP rank ${esc(ann.F6HET4.psap_rank)} / ${esc(
                 ann.F6HET4.psap_n
               )}
               · LLPhyScore rank ${esc(ann.F6HET4.llphyscore_rank)} / ${esc(
                 ann.F6HET4.llphyscore_n
               )}
               · PlantLLPS ${fmtScore(ann.F6HET4.score_plantllps)}</p>
             <p class="muted">GO-only n=${esc(go?.n)} ·
               ρ(companion vs LLPhyScore)≈${esc(
                 Number(go?.spearman_companion_vs_llphyscore?.rho ?? NaN).toFixed(3)
               )}</p>`
          : `<p class="err">Missing data/map_screen/map_screen_spearman.json — run scripts/deposit_map_screen.py</p>`
      }
      <p><a href="/download?keyword=Microtubule">Download KW-Microtubule</a> ·
         <a href="/protein/F6HET4">VvMAP65-1 F6HET4</a></p>
    </div>`;
  res.type("html").send(layout("MAP screen", body));
});


app.get("/compare", (_req, res) => {
  // Prefer deposited gold side-by-side (includes Ath/human IDs not in grape proteome)
  const sidePath = join(__dirname, "data", "benchmarks", "comparator_side_by_side.json");
  let goldRows = [];
  if (existsSync(sidePath)) {
    try {
      goldRows = JSON.parse(readFileSync(sidePath, "utf8")).rows || [];
    } catch {
      goldRows = [];
    }
  }
  const goldCells = goldRows
    .map((r) => {
      const pid = esc(r.protein_id);
      const inDb = getProtein(db, r.protein_id);
      const link = inDb
        ? `<a href="/protein/${pid}">${pid}</a>`
        : `<span title="not in grape proteome DB">${pid}</span>`;
      return `<tr>
        <td class="mono">${link}</td>
        <td>${esc(r.label || "—")}</td>
        <td class="muted">${esc(r.note || "")}</td>
        <td>${fmtScore(r.score_plantllps)}</td>
        <td>${fmtScore(r.score_psap)}</td>
        <td>${fmtScore(r.score_llphyscore_percentile)}</td>
        <td>${fmtScore(r.plaac_nllr_approx)}</td>
        <td>${fmtScore(r.frac_disorder_metapredict)}</td>
        <td>${fmtScore(r.af_frac_very_low)}</td>
      </tr>`;
    })
    .join("");
  const meta = getMeta(db);
  let psapCov = "—";
  let llphyCov = "—";
  try {
    const psapMeta = meta.psap_proteome ? JSON.parse(meta.psap_proteome) : null;
    const llphyMeta = meta.llphyscore_proteome ? JSON.parse(meta.llphyscore_proteome) : null;
    const nProt = Number(meta.n_scored || 25972);
    if (psapMeta?.n != null) psapCov = `${psapMeta.n} / ${nProt}`;
    if (llphyMeta?.n != null) llphyCov = `${llphyMeta.n} / ${nProt}`;
  } catch {
    /* ignore */
  }
  // Proteome sample with native comparators (top PlantLLPS scores)
  const proteomeSample = db
    .prepare(
      `SELECT protein_id, gene_name, tier, score, score_psap, score_llphyscore_percentile,
              plaac_nllr_approx, frac_disorder_metapredict, af_frac_very_low FROM proteins
       ORDER BY score DESC LIMIT 40`
    )
    .all();
  const protCells = proteomeSample
    .map((r) => {
      const pid = esc(r.protein_id);
      return `<tr>
        <td class="mono"><a href="/protein/${pid}">${pid}</a></td>
        <td class="mono">${esc(r.gene_name || "—")}</td>
        <td><span class="tier ${esc(r.tier || "?")}">${esc(r.tier || "?")}</span></td>
        <td>${fmtScore(r.score)}</td>
        <td>${fmtScore(r.score_psap)}</td>
        <td>${fmtScore(r.score_llphyscore_percentile)}</td>
        <td>${fmtScore(r.plaac_nllr_approx)}</td>
        <td>${fmtScore(r.frac_disorder_metapredict)}</td>
        <td>${fmtScore(r.af_frac_very_low)}</td>
      </tr>`;
    })
    .join("");
  const body = `
    <div class="card">
      <h2>Side-by-side comparators</h2>
      <p class="muted">Gold panel: PlantLLPS vs native PSAP / LLPhyScore + PLAAC-approx.
      Proteome-wide native coverage — PSAP: <strong>${esc(psapCov)}</strong>;
      LLPhyScore: <strong>${esc(llphyCov)}</strong>.
      See <span class="mono">docs/EXTERNAL_TOOLS.md</span>.</p>
    </div>
    <h2 style="font-family:var(--font-display)">Gold standard (13+15)</h2>
    <div class="card" style="overflow-x:auto">
      <table>
        <thead><tr>
          <th>Protein</th><th>Label</th><th>Note</th><th>PlantLLPS</th>
          <th>PSAP</th><th>LLPhyScore %ile</th><th>PLAAC≈</th>
          <th>metapredict</th><th>AF pLDDT&lt;50</th>
        </tr></thead>
        <tbody>${goldCells || `<tr><td colspan="9" class="muted">Run scripts/enrich_comparator_scores.py</td></tr>`}</tbody>
      </table>
    </div>
    <h2 style="font-family:var(--font-display)">Proteome top-40 (PlantLLPS rank)</h2>
    <div class="card" style="overflow-x:auto">
      <table>
        <thead><tr>
          <th>Protein</th><th>Gene</th><th>Tier</th><th>PlantLLPS</th>
          <th>PSAP</th><th>LLPhyScore %ile</th><th>PLAAC≈</th>
          <th>metapredict</th><th>AF pLDDT&lt;50</th>
        </tr></thead>
        <tbody>${protCells}</tbody>
      </table>
    </div>`;
  res.type("html").send(layout("Compare", body));
});

const DOWNLOAD_TSV_COLS = [
  "protein_id",
  "gene_name",
  "tier",
  "score",
  "score_companion",
  "score_logistic",
  "score_psap",
  "score_llphyscore_percentile",
  "plaac_nllr_approx",
  "frac_disorder_metapredict",
  "af_mean_plddt",
  "af_frac_very_low",
  "domain_pfam_ids",
  "cross_crop_family",
  "keywords",
  "llps_gold",
  "ext_llps_dbs",
  "ext_llps_unique",
  "rbp_flag",
  "rbp_sources",
  "rg_motif_call",
  "n_rgg",
  "n_rg",
];

function downloadFilters(query) {
  return {
    tier: String(query.tier || "").trim(),
    family: String(query.family || "").trim(),
    keyword: String(query.keyword || query.keywords || "").trim(),
    q: String(query.q || "").trim(),
    evidence: String(query.evidence || "").trim(),
    limit: Number(query.limit || 0) || 0,
  };
}

const EXT_LLPS_BADGE = {
  phasepro: { label: "PhaSePro", title: "Present in PhaSePro (curated LLPS drivers)" },
  llpsdb: { label: "LLPSDB", title: "Present in LLPSDB v2 unambiguous PS proteins" },
  drllps: {
    label: "DrLLPS",
    title: "Present in DrLLPS (experimental UniProt or Vitis ortholog-expansion gene)",
  },
  cdcode: { label: "CD-CODE", title: "Present in CD-CODE protein dump (CC BY-NC)" },
};

function extLlpsBadgesHtml(p, { compact = false } = {}) {
  const dbs = Array.isArray(p.ext_llps_dbs)
    ? p.ext_llps_dbs
    : String(p.ext_llps_dbs || "")
        .split(";")
        .map((s) => s.trim())
        .filter(Boolean);
  const parts = [];
  if (Number(p.ext_llps_unique) === 1) {
    parts.push(
      `<span class="badge unique" title="Not found in PhaSePro / LLPSDB / DrLLPS / CD-CODE under deposited match rules">unique</span>`
    );
  }
  for (const db of dbs) {
    const meta = EXT_LLPS_BADGE[db];
    if (!meta) continue;
    const cls = `badge ext ${esc(db)}`;
    parts.push(
      `<span class="${cls}" title="${esc(meta.title)}">${esc(
        compact ? meta.label.replace("PhaSePro", "PhaSe").slice(0, 8) : meta.label
      )}</span>`
    );
  }
  return parts.length ? ` ${parts.join("")}` : "";
}

function rowsToTsv(rows) {
  const lines = [DOWNLOAD_TSV_COLS.join("\t")];
  for (const r of rows) {
    lines.push(
      DOWNLOAD_TSV_COLS.map((c) => {
        let v = r[c];
        if (c === "rbp_flag") v = r.rbp_flag || 0;
        if (c === "rbp_sources") v = (r.rbp?.sources || []).join(";");
        if (c === "rg_motif_call") v = r.rbp?.rg_motif_call ? 1 : 0;
        if (c === "n_rgg") v = r.rbp?.n_rgg ?? "";
        if (c === "n_rg") v = r.rbp?.n_rg ?? "";
        if (c === "domain_pfam_ids" && Array.isArray(v)) v = v.join(";");
        if (c === "keywords" && Array.isArray(v)) v = v.join(";");
        if (v == null) return "";
        return String(v).replace(/[\t\n\r]/g, " ");
      }).join("\t")
    );
  }
  return lines.join("\n") + "\n";
}

function rowsToFasta(rows) {
  const chunks = [];
  let missing = 0;
  for (const r of rows) {
    const seq = seqById.get(r.protein_id);
    if (!seq) {
      missing += 1;
      continue;
    }
    const gene = r.gene_name || "";
    chunks.push(`>${r.protein_id}${gene ? ` ${gene}` : ""} tier=${r.tier} score=${r.score}`);
    for (let i = 0; i < seq.length; i += 60) chunks.push(seq.slice(i, i + 60));
  }
  return { text: chunks.join("\n") + (chunks.length ? "\n" : ""), missing };
}

app.get("/api/download", (req, res) => {
  const filters = downloadFilters(req.query);
  const format = String(req.query.format || "tsv").toLowerCase();
  const rows = filterProteins(db, filters);
  const stamp = [
    filters.tier && `tier${filters.tier}`,
    filters.family && `fam-${filters.family}`,
    filters.keyword && `kw`,
    filters.q && `q`,
  ]
    .filter(Boolean)
    .join("_") || "proteome";
  if (format === "fasta" || format === "fa") {
    const { text, missing } = rowsToFasta(rows);
    res.setHeader("Content-Type", "text/x-fasta; charset=utf-8");
    res.setHeader(
      "Content-Disposition",
      `attachment; filename="grape_condensatome_${stamp}.fasta"`
    );
    if (missing) res.setHeader("X-Missing-Sequences", String(missing));
    return res.send(text);
  }
  res.setHeader("Content-Type", "text/tab-separated-values; charset=utf-8");
  res.setHeader(
    "Content-Disposition",
    `attachment; filename="grape_condensatome_${stamp}.tsv"`
  );
  res.send(rowsToTsv(rows));
});

app.get("/download", (req, res) => {
  const filters = downloadFilters(req.query);
  const preview = filterProteins(db, { ...filters, limit: filters.limit || 20 });
  const count = filterProteins(db, filters).length;
  const qs = new URLSearchParams(
    Object.fromEntries(
      Object.entries(filters).filter(([k, v]) => v && k !== "limit")
    )
  ).toString();
  const body = `
    <div class="card">
      <h2>Bulk download</h2>
      <p class="muted">Filter the scored proteome by tier, cross-crop family, keyword, curated LLPS evidence,
      unique-to-us / external-DB overlap, or free-text,
      then download TSV (score columns) or FASTA (sequences from UP000009183).
      API: <span class="mono">GET /api/download?tier=B&amp;evidence=unique&amp;format=tsv|fasta</span></p>
      <form method="get" action="/download" class="inline">
        <label>Tier
          <select name="tier">
            <option value="">Any</option>
            ${["A", "B", "C", "D"]
              .map(
                (t) =>
                  `<option value="${t}" ${filters.tier === t ? "selected" : ""}>${t}</option>`
              )
              .join("")}
          </select>
        </label>
        <label>Evidence
          <select name="evidence">
            <option value="">Any</option>
            <option value="llps" ${filters.evidence === "llps" ? "selected" : ""}>LLPS gold join</option>
            <option value="unique" ${filters.evidence === "unique" ? "selected" : ""}>Unique to GrapeCondensatome</option>
            <option value="shared" ${filters.evidence === "shared" ? "selected" : ""}>In external LLPS DB</option>
            <option value="phasepro" ${filters.evidence === "phasepro" ? "selected" : ""}>PhaSePro</option>
            <option value="llpsdb" ${filters.evidence === "llpsdb" ? "selected" : ""}>LLPSDB</option>
            <option value="drllps" ${filters.evidence === "drllps" ? "selected" : ""}>DrLLPS</option>
            <option value="cdcode" ${filters.evidence === "cdcode" ? "selected" : ""}>CD-CODE</option>
            <option value="rbp" ${filters.evidence === "rbp" ? "selected" : ""}>RBP evidence</option>
            <option value="rg" ${filters.evidence === "rg" ? "selected" : ""}>RG/RGG motif call</option>
          </select>
        </label>
        <label>Family <input name="family" value="${esc(filters.family)}" placeholder="MAP65"/></label>
        <label>Keyword <input name="keyword" value="${esc(filters.keyword)}" placeholder="Kinase"/></label>
        <label>Search <input name="q" value="${esc(filters.q)}" placeholder="VIT_ / Pfam / name"/></label>
        <button type="submit">Preview</button>
      </form>
      <p style="margin-top:0.75rem">${count} proteins match.
        <a href="/api/download?${qs}&format=tsv">Download TSV</a> ·
        <a href="/api/download?${qs}&format=fasta">Download FASTA</a>
      </p>
    </div>
    <h2 style="font-family:var(--font-display)">Preview (up to 20)</h2>
    ${proteinTable(preview)}`;
  res.type("html").send(layout("Download", body, filters.q || filters.family || filters.keyword));
});

function fruitCrossSpeciesPanel(req) {
  if (!fruitCrossBrowse || !fruitCrossSummary) {
    return `<div class="card"><h2>Fruit cross-species high-score comparison</h2>
      <p class="muted">Deposit missing under <span class="mono">data/fruit_crops/cross_species/</span>.
      Run <span class="mono">python3 scripts/analyze_fruit_cross_species.py</span>.</p></div>`;
  }
  const mode = String(req.query.xsp_mode || "conservative").trim().toLowerCase();
  const modeOk = mode === "species_specific" ? "species_specific" : "conservative";
  const speciesFilter = String(req.query.xsp_species || "").trim();
  const q = String(req.query.xsp_q || "").trim().toLowerCase();
  const minHigh = Math.max(0, Number(req.query.xsp_min_high) || 0);
  const minScore = Number(req.query.xsp_min_score);
  const hasMinScore = Number.isFinite(minScore) && String(req.query.xsp_min_score || "") !== "";
  const page = Math.max(1, Number(req.query.xsp_page) || 1);
  const speciesList = (fruitCrossBrowse.species || []).map((s) => s.slug);

  /** @type {object[]} */
  let rows = [];
  if (modeOk === "conservative") {
    rows = [...(fruitCrossBrowse.conservative || [])];
    if (speciesFilter) {
      rows = rows.filter((r) => (r.species_high || []).includes(speciesFilter));
    }
  } else {
    const byPeak = fruitCrossBrowse.species_specific_by_peak || {};
    if (speciesFilter && byPeak[speciesFilter]) {
      rows = [...byPeak[speciesFilter]];
    } else {
      rows = speciesList.flatMap((s) => byPeak[s] || []);
    }
  }
  if (minHigh > 0) {
    rows = rows.filter((r) => Number(r.n_species_high || 0) >= minHigh);
  }
  if (hasMinScore) {
    rows = rows.filter((r) => {
      const v = Number(r.median_high_score ?? r.max_high_score);
      return Number.isFinite(v) && v >= minScore;
    });
  }
  if (q) {
    rows = rows.filter((r) => {
      const blob = [
        r.cluster_id,
        r.gene_symbol,
        r.protein_name_example,
        r.orthodb_id,
        r.grape_ortholog,
        ...(r.species_high || []),
        ...(r.peak_species || []),
      ]
        .join(" ")
        .toLowerCase();
      return blob.includes(q);
    });
  }

  const total = rows.length;
  const nPages = Math.max(1, Math.ceil(total / PAGE_SIZE));
  const pageClamped = Math.min(page, nPages);
  const slice = rows.slice((pageClamped - 1) * PAGE_SIZE, pageClamped * PAGE_SIZE);

  const qsBase = new URLSearchParams();
  // Preserve fruit browser selection when present
  if (req.query.fruit) qsBase.set("fruit", String(req.query.fruit));
  qsBase.set("xsp_mode", modeOk);
  if (speciesFilter) qsBase.set("xsp_species", speciesFilter);
  if (q) qsBase.set("xsp_q", q);
  if (minHigh > 0) qsBase.set("xsp_min_high", String(minHigh));
  if (hasMinScore) qsBase.set("xsp_min_score", String(minScore));
  const pageBase = `/hooks?${qsBase.toString()}&`;
  const prev = pageClamped > 1 ? `${pageBase}xsp_page=${pageClamped - 1}` : "#";
  const next = pageClamped < nPages ? `${pageBase}xsp_page=${pageClamped + 1}` : "#";

  const th = fruitCrossSummary.thresholds || {};
  const table = slice
    .map((r) => {
      const rank =
        modeOk === "conservative"
          ? esc(r.conservation_rank ?? "—")
          : esc((r.peak_species || [])[0] || "—");
      const score =
        modeOk === "conservative"
          ? fmtScore(r.median_high_score)
          : fmtScore(r.max_high_score);
      const grape = r.grape_ortholog
        ? `<a class="mono" href="/protein/${esc(r.grape_ortholog)}">${esc(r.grape_ortholog)}</a>`
        : "—";
      const highs = (r.species_high || []).map((s) => esc(s)).join(", ") || "—";
      const members = Object.entries(r.members || {})
        .slice(0, 6)
        .map(([s, m]) => {
          const id = m?.protein_id
            ? `<a class="mono" href="/protein/${esc(m.protein_id)}" title="Residue tracks (A2)">${esc(m.protein_id)}</a>`
            : "—";
          return `<span class="muted">${esc(s)}</span> ${id}` +
            (m?.tier ? ` <span class="tier ${esc(m.tier)}">${esc(m.tier)}</span>` : "");
        })
        .join("<br/>");
      return `<tr>
        <td>${rank}</td>
        <td class="mono">${esc(r.gene_symbol || "—")}</td>
        <td><span class="muted">${esc(r.key_type || "")}</span><br/><span class="mono">${esc((r.cluster_id || "").slice(0, 42))}</span></td>
        <td>${esc(r.n_species_high)} / ${esc(r.n_species_present)}</td>
        <td>${score}</td>
        <td class="muted">${highs}</td>
        <td>${grape}</td>
        <td class="muted">${esc((r.protein_name_example || "").slice(0, 64) || "—")}</td>
        <td>${members || "—"}</td>
      </tr>`;
    })
    .join("");

  const speciesOpts = [
    `<option value="">Any</option>`,
    ...speciesList.map(
      (s) =>
        `<option value="${esc(s)}" ${s === speciesFilter ? "selected" : ""}>${esc(s)}</option>`
    ),
  ].join("");

  return `
    <div class="card" id="fruit-cross-species">
      <h2>Fruit cross-species high-score comparison</h2>
      <p class="muted">Near-ortholog / gene-proxy clusters across the <strong>${esc(
        fruitCrossSummary.n_panel_species
      )}</strong> scored fruit-crop proteomes.
      Conservative (≥${esc(th.min_species_conserved)} species Tier A∪B):
      <strong>${esc(fruitCrossSummary.n_conservative)}</strong>.
      Species-specific (≤${esc(th.max_species_specific)} high;
      panel-contrast ${esc(fruitCrossSummary.n_species_specific_panel_contrast)},
      orphan-high ${esc(fruitCrossSummary.n_species_specific_orphan_high)}):
      <strong>${esc(fruitCrossSummary.n_species_specific)}</strong>.
      OrthoDB-linked species in panel: ${esc(fruitCrossSummary.n_species_with_orthodb_ab)}.
      Methods: <span class="mono">data/fruit_crops/cross_species/README.md</span>.
      ${esc(fruitCrossSummary.honesty || "")}</p>
      <form method="get" action="/hooks" class="inline" style="flex-wrap:wrap;gap:0.5rem">
        ${req.query.fruit ? `<input type="hidden" name="fruit" value="${esc(String(req.query.fruit))}"/>` : ""}
        <label>Table
          <select name="xsp_mode">
            <option value="conservative" ${modeOk === "conservative" ? "selected" : ""}>Conservative</option>
            <option value="species_specific" ${modeOk === "species_specific" ? "selected" : ""}>Species-specific</option>
          </select>
        </label>
        <label>Species
          <select name="xsp_species">${speciesOpts}</select>
        </label>
        <label>Min spp high
          <input name="xsp_min_high" type="number" min="0" step="1" value="${minHigh > 0 ? esc(minHigh) : ""}" style="width:4rem"/>
        </label>
        <label>Min score
          <input name="xsp_min_score" type="number" min="0" max="1" step="0.01" value="${hasMinScore ? esc(minScore) : ""}" style="width:5rem"/>
        </label>
        <label>Search
          <input name="xsp_q" value="${esc(q)}" placeholder="gene / OrthoDB / species"/>
        </label>
        <button type="submit">Filter</button>
      </form>
    </div>
    <div class="card" style="overflow-x:auto">
      <table>
        <thead><tr>
          <th>${modeOk === "conservative" ? "Rank" : "Peak"}</th>
          <th>Gene</th><th>Cluster</th><th>High / present</th>
          <th>${modeOk === "conservative" ? "Median high" : "Max high"}</th>
          <th>High species</th><th>Grape ortholog</th><th>Name</th><th>Members</th>
        </tr></thead>
        <tbody>${table || `<tr><td colspan="9" class="muted">No rows match filters (UI browse slice; full TSV under data/fruit_crops/cross_species/).</td></tr>`}</tbody>
      </table>
    </div>
    <div class="pager">
      <a class="btn secondary" href="${esc(prev)}">← Prev</a>
      <span class="muted">Page ${pageClamped} / ${nPages} · ${total} rows
        (browse cap; full tables in deposit TSV.gz)</span>
      <a class="btn secondary" href="${esc(next)}">Next →</a>
    </div>`;
}

function cropBrowsePanel({
  cropDb,
  join,
  cropLabel,
  proteome,
  speciesEm,
  tierParam,
  pageParam,
  page,
  emptyHint,
}) {
  if (!cropDb) {
    return `<div class="card"><p class="muted">${esc(emptyHint)}</p></div>`;
  }
  const tier = String(tierParam || "").trim().toUpperCase();
  const clauses = [];
  const params = [];
  if (["A", "B", "C", "D"].includes(tier)) {
    clauses.push("tier = ?");
    params.push(tier);
  }
  const where = clauses.length ? `WHERE ${clauses.join(" AND ")}` : "";
  const total = cropDb.prepare(`SELECT COUNT(*) AS n FROM proteins ${where}`).get(...params).n;
  const offset = (page - 1) * PAGE_SIZE;
  const rows = cropDb
    .prepare(
      `SELECT protein_id, gene_name, protein_name, score, tier, percentile, grape_ortholog, grape_ortholog_gene
       FROM proteins ${where} ORDER BY score DESC LIMIT ? OFFSET ?`
    )
    .all(...params, PAGE_SIZE, offset);
  const tierCounts = {};
  for (const r of cropDb.prepare("SELECT tier, COUNT(*) AS c FROM proteins GROUP BY tier").all()) {
    tierCounts[r.tier] = r.c;
  }
  const table = rows
    .map((r) => {
      const grape = r.grape_ortholog
        ? `<a class="mono" href="/protein/${esc(r.grape_ortholog)}">${esc(r.grape_ortholog)}</a>
           ${r.grape_ortholog_gene ? `(${esc(r.grape_ortholog_gene)})` : ""}`
        : "—";
      return `<tr>
        <td class="mono"><a href="https://www.uniprot.org/uniprotkb/${encodeURIComponent(r.protein_id)}/entry" target="_blank" rel="noopener">${esc(r.protein_id)}</a></td>
        <td class="mono">${esc(r.gene_name || "—")}</td>
        <td><span class="tier ${esc(r.tier)}">${esc(r.tier)}</span></td>
        <td>${fmtScore(r.score)}</td>
        <td>${fmtPct(r.percentile)}</td>
        <td>${grape}</td>
        <td class="muted">${esc((r.protein_name || "").slice(0, 72) || "—")}</td>
      </tr>`;
    })
    .join("");
  // pageParam is e.g. soy_page / tom_page; tier query keys soy_tier / tom_tier
  const tierKey = pageParam.replace(/_?page$/, "_tier").replace(/^page$/, "tier");
  const baseQs = new URLSearchParams();
  if (tier) baseQs.set(tierKey, tier);
  const base = `/hooks${baseQs.toString() ? `?${baseQs}` : ""}`;
  const pageBase = base.includes("?") ? `${base}&` : `${base}?`;
  // pager() appends page=; for multi panels use custom pager with pageParam
  const nPages = Math.max(1, Math.ceil(total / PAGE_SIZE));
  const prev = page > 1 ? `${pageBase}${pageParam}=${page - 1}` : "#";
  const next = page < nPages ? `${pageBase}${pageParam}=${page + 1}` : "#";
  const pagerHtml = `<div class="pager">
    <a class="btn secondary" href="${esc(prev)}">← Prev</a>
    <span class="muted">Page ${page} / ${nPages} · ${total} proteins</span>
    <a class="btn secondary" href="${esc(next)}">Next →</a>
  </div>`;
  return `
    <div class="card">
      <h2>${esc(cropLabel)} condensatome <span class="mono">${esc(proteome)}</span></h2>
      <p class="muted">PlantLLPS v13 (composition-proxy disorder) scored on <em>${speciesEm}</em> reference
      proteome; tiers recalibrated on this proteome. Not a species-retrained model.
      OrthoDB join to grape: <strong>${esc(join?.n_matched ?? "—")}</strong> / ${esc(join?.n_grape ?? "—")}
      (${esc(join?.n_matched_with_crop_score ?? "—")} with crop scores).</p>
      <p>Tiers:
        ${["A", "B", "C", "D"]
          .map((t) => {
            const tQs = new URLSearchParams();
            tQs.set(tierKey, t);
            return `<a href="/hooks?${tQs}">${t}=${esc(tierCounts[t] || 0)}</a>`;
          })
          .join(" · ")}
        · <a href="/hooks">all</a>
        · n=${esc(total)}${tier ? ` (filter Tier ${esc(tier)})` : ""}
      </p>
    </div>
    <div class="card" style="overflow-x:auto">
      <table>
        <thead><tr>
          <th>${esc(cropLabel)} ID</th><th>Gene</th><th>Tier</th><th>PlantLLPS</th><th>Percentile</th>
          <th>Grape ortholog</th><th>Protein name</th>
        </tr></thead>
        <tbody>${table || `<tr><td colspan="7" class="muted">No rows</td></tr>`}</tbody>
      </table>
    </div>
    ${pagerHtml}`;
}

app.get("/hooks", (req, res) => {
  const meta = getMeta(db);
  let hooks = { hooks: [] };
  try {
    hooks = meta.cross_crop_hooks ? JSON.parse(meta.cross_crop_hooks) : hooks;
  } catch {
    /* ignore */
  }
  let soyJoin = null;
  let tomJoin = null;
  let conserved = null;
  try {
    soyJoin = meta.second_crop_soybean ? JSON.parse(meta.second_crop_soybean) : null;
  } catch {
    soyJoin = null;
  }
  try {
    tomJoin = meta.second_crop_tomato ? JSON.parse(meta.second_crop_tomato) : null;
  } catch {
    tomJoin = null;
  }
  try {
    conserved = meta.cross_crop_conserved ? JSON.parse(meta.cross_crop_conserved) : null;
  } catch {
    conserved = null;
  }
  const soyPage = Math.max(1, Number(req.query.soy_page) || Number(req.query.page) || 1);
  const tomPage = Math.max(1, Number(req.query.tom_page) || 1);
  const fruitPage = Math.max(1, Number(req.query.fruit_page) || 1);
  const soyTier = String(req.query.soy_tier || "").trim().toUpperCase();
  const tomTier = String(req.query.tom_tier || "").trim().toUpperCase();
  const fruitTier = String(req.query.fruit_tier || "").trim().toUpperCase();
  const fruitSlugs = [...fruitDbPaths.keys()].sort();
  const fruitSlug = String(req.query.fruit || fruitSlugs[0] || "").trim();
  const dbHooks = db
    .prepare(
      `SELECT protein_id, gene_name, tier, score, cross_crop_family, ortholog_ath, ortholog_ath_gene,
              ortholog_osa, ortholog_osa_gene, ortholog_gma, ortholog_gma_gene, ortholog_gma_score, ortholog_gma_tier,
              ortholog_sly, ortholog_sly_gene, ortholog_sly_score, ortholog_sly_tier
       FROM proteins WHERE cross_crop_family IS NOT NULL AND cross_crop_family != ''
       ORDER BY cross_crop_family, score DESC`
    )
    .all();
  const hookCards = (hooks.hooks || [])
    .map((h) => {
      const g = (h.grape || []).map((x) => `<a class="mono" href="/protein/${esc(x)}">${esc(x)}</a>`).join(", ") || "—";
      const a = (h.arabidopsis || []).map((x) => esc(x)).join(", ") || "—";
      const r = (h.rice || []).map((x) => esc(x)).join(", ") || "—";
      const soy = ((h.other_crops || {}).soybean || [])
        .map((x) => `<span class="mono">${esc(x)}</span>`)
        .join(", ") || "—";
      const tom = ((h.other_crops || {}).tomato || [])
        .map((x) => `<span class="mono">${esc(x)}</span>`)
        .join(", ") || "—";
      return `<div class="card" style="margin-bottom:0.75rem">
        <h3>${esc(h.family)}</h3>
        <p class="muted">${esc(h.note || "")}</p>
        <p>Grape: ${g}</p>
        <p>Arabidopsis: <span class="mono">${a}</span></p>
        <p>Rice: <span class="mono">${r}</span></p>
        <p>Soybean: ${soy}</p>
        <p>Tomato: ${tom}</p>
      </div>`;
    })
    .join("");

  const soyPanel = cropBrowsePanel({
    cropDb: soyDb,
    join: soyJoin,
    cropLabel: "Soybean",
    proteome: "UP000008827",
    speciesEm: "Glycine max",
    tierParam: soyTier,
    pageParam: "soy_page",
    page: soyPage,
    emptyHint: "Soybean condensatome SQLite not loaded — run scripts/score_second_crop_proteome.py --crop soybean.",
  });
  const tomPanel = cropBrowsePanel({
    cropDb: tomDb,
    join: tomJoin,
    cropLabel: "Tomato",
    proteome: "UP000004994",
    speciesEm: "Solanum lycopersicum",
    tierParam: tomTier,
    pageParam: "tom_page",
    page: tomPage,
    emptyHint: "Tomato condensatome SQLite not loaded — run scripts/score_second_crop_proteome.py --crop tomato.",
  });

  let fruitJoin = null;
  let fruitSpeciesEm = fruitSlug || "fruit crop";
  let fruitProteome = "—";
  let fruitLabel = fruitSlug || "Fruit crop";
  const fruitDb = fruitSlug ? ensureFruitDb(fruitSlug) : null;
  if (fruitDb) {
    try {
      const rows = fruitDb.prepare("SELECT key, value FROM meta").all();
      const m = Object.fromEntries(rows.map((x) => [x.key, x.value]));
      fruitSpeciesEm = m.species || fruitSpeciesEm;
      fruitProteome = m.proteome || fruitProteome;
      fruitLabel = m.label || m.crop || fruitLabel;
      if (m.grape_join) fruitJoin = JSON.parse(m.grape_join);
    } catch {
      /* ignore */
    }
  }
  const fruitNav =
    fruitSlugs.length > 0
      ? `<div class="card"><p class="muted">Fruit-crop condensatomes (PlantLLPS v13 grape-trained; not species-retrained).
        Deposits under <span class="mono">data/fruit_crops/</span>.
        ${fruitIndex?.unavailable?.length ? `Unavailable (no UniProt proteome): ${(fruitIndex.unavailable || []).map((u) => esc(u.slug || u)).join(", ")}.` : ""}</p>
        <p>Browse:
          ${fruitSlugs
            .map((s) => {
              const active = s === fruitSlug ? "font-weight:600" : "";
              return `<a style="${active}" href="/hooks?fruit=${encodeURIComponent(s)}">${esc(s)}</a>`;
            })
            .join(" · ")}
        </p></div>`
      : `<div class="card"><p class="muted">No fruit-crop SQLite yet — run
        <span class="mono">python3 scripts/score_fruit_crop_proteomes.py --all</span>.</p></div>`;

  // Preserve fruit= when paging/filtering fruit panel
  const fruitPanelRaw = cropBrowsePanel({
    cropDb: fruitDb || null,
    join: fruitJoin,
    cropLabel: fruitLabel,
    proteome: fruitProteome,
    speciesEm: fruitSpeciesEm,
    tierParam: fruitTier,
    pageParam: "fruit_page",
    page: fruitPage,
    emptyHint: "Select a fruit crop above, or score proteomes via scripts/score_fruit_crop_proteomes.py.",
  });
  const fruitPanel = fruitPanelRaw
    .replaceAll("/hooks?", `/hooks?fruit=${encodeURIComponent(fruitSlug)}&`)
    .replaceAll('href="/hooks"', `href="/hooks?fruit=${encodeURIComponent(fruitSlug)}"`);

  const po = conserved?.protein_overlap || {};
  const conservedCard = conserved
    ? `<div class="card"><h2>Conserved condensatome (grape ↔ soybean ↔ Ath)</h2>
      <p class="muted">Tier A∪B OrthoDB overlap deposited under <span class="mono">data/cross_crop/</span>.
      Grape Tier A∪B: <strong>${esc(conserved.n_grape_tier_ab)}</strong>.
      Shared grape∩soy Tier A/B: <strong>${esc(po.grape_ab_with_soy_ab)}</strong>.
      Triple Tier A/B: <strong>${esc(po.triple_tier_ab)}</strong>.
      Grape-specific Tier A/B: <strong>${esc(po.grape_specific_ab)}</strong>.</p></div>`
    : "";

  const fruitCrossPanel = fruitCrossSpeciesPanel(req);

  const body = `
    <div class="card"><h2>Cross-crop condensatome hooks</h2>
    <p class="muted">Curated family anchors plus OrthoDB-joined Ath/rice/<strong>soybean</strong>/<strong>tomato</strong> columns on grape rows.
    Crop atlases under <span class="mono">data/second_crop/</span>; fruit trees under <span class="mono">data/fruit_crops/</span>
    (incl. <a href="#fruit-cross-species">cross-species high-score comparison</a>);
    conserved overlap under <span class="mono">data/cross_crop/</span>.</p></div>
    ${conservedCard}
    ${hookCards || `<p class="muted">No hooks in meta — load data/cross_crop_hooks.json via enrich_orthologs.py</p>`}
    <h2 style="font-family:var(--font-display)">Grape proteome rows with family tag</h2>
    ${proteinTable(dbHooks.map((r) => getProtein(db, r.protein_id)).filter(Boolean))}
    <h2 style="font-family:var(--font-display);margin-top:1.5rem">Second crop · soybean</h2>
    ${soyPanel}
    <h2 style="font-family:var(--font-display);margin-top:1.5rem">Third crop · tomato</h2>
    ${tomPanel}
    <h2 style="font-family:var(--font-display);margin-top:1.5rem">Fruit-crop condensatomes</h2>
    ${fruitNav}
    ${fruitPanel}
    <h2 style="font-family:var(--font-display);margin-top:1.5rem">Fruit cross-species comparison</h2>
    ${fruitCrossPanel}`;
  res.type("html").send(layout("Cross-crop", body));
});

app.get("/api/fruit-cross-species", (req, res) => {
  if (!fruitCrossSummary) {
    return res.status(404).json({
      ok: false,
      error: "Fruit cross-species deposit not loaded",
      hint: "python3 scripts/analyze_fruit_cross_species.py",
    });
  }
  const mode = String(req.query.mode || "summary").trim().toLowerCase();
  if (mode === "browse" && fruitCrossBrowse) {
    return res.json({ ok: true, summary: fruitCrossSummary, browse: fruitCrossBrowse });
  }
  res.json({
    ok: true,
    summary: fruitCrossSummary,
    browse_loaded: Boolean(fruitCrossBrowse),
    ui: "/hooks#fruit-cross-species",
  });
});

function ensureGrapeScoreBackground() {
  if (grapeScoresSorted) return grapeScoresSorted;
  try {
    grapeScoresSorted = loadSortedScores(db);
    console.log(`Grape score background: ${grapeScoresSorted.length} deposited scores`);
  } catch (err) {
    console.warn("Failed to load grape score background:", err);
    grapeScoresSorted = [];
  }
  return grapeScoresSorted;
}

function scoreOneRecord(rec) {
  const scored = scoreSequence(rec.sequence, model);
  const bg = ensureGrapeScoreBackground();
  const percentile_grape = empiricalPercentile(bg, scored.score_plantllps);
  const liveExpl = explainFeatures(model, scored);
  const disorder = disorderProxyTrajectory(rec.sequence);
  const features = {};
  for (const name of FEATURE_NAMES) features[name] = scored[name];
  return {
    protein_id: rec.id,
    length: rec.sequence.length,
    score_plantllps: scored.score_plantllps,
    score_companion: scored.score_companion,
    score_logistic: scored.score_logistic,
    tier: scored.tier,
    percentile_grape,
    background_n: bg.length,
    features,
    disorder_proxy_track: downsample(disorder, 900),
    explain: {
      grammar_axes: liveExpl.grammar?.axes || liveExpl.grammar,
      top_features: liveExpl.top_features,
      method_summary:
        "Logistic: exact linear SHAP (φ=w·z). Companion terms shown beside bars. Live paste-score.",
    },
  };
}

function runScoreRequest({ fasta, protein_id }) {
  const raw = String(fasta || "");
  const defaultId = String(protein_id || "QUERY").trim() || "QUERY";
  const parsed = parseFasta(raw, { defaultId });
  const check = validateScoreBatch(parsed, { fastaChars: raw.length });
  if (!check.ok) {
    return { ok: false, status: 400, error: check.error, code: check.code, limits: SCORE_LIMITS };
  }
  const t0 = Date.now();
  const results = check.records.map((rec) => scoreOneRecord(rec));
  // Within-batch rank percentile (CLI `plantllps score` style) when n>1.
  if (results.length > 1) {
    const scores = results.map((r) => r.score_plantllps);
    const order = scores
      .map((s, i) => [s, i])
      .sort((a, b) => a[0] - b[0]);
    const ranks = new Array(results.length);
    let i = 0;
    while (i < order.length) {
      let j = i;
      while (j < order.length && order[j][0] === order[i][0]) j++;
      const avg = (i + j - 1) / 2;
      for (let k = i; k < j; k++) ranks[order[k][1]] = avg;
      i = j;
    }
    for (let idx = 0; idx < results.length; idx++) {
      results[idx].percentile_batch = (100.0 * ranks[idx]) / results.length;
    }
  }
  return {
    ok: true,
    version: APP_VERSION,
    model_mode: model.mode || "hybrid",
    model_note: model.train_note || null,
    n_features: FEATURE_NAMES.length,
    feature_names: FEATURE_NAMES,
    limits: SCORE_LIMITS,
    background: {
      source: "grape_condensatome.sqlite PlantLLPS scores (UP000009183)",
      n: ensureGrapeScoreBackground().length,
      percentile_definition:
        "100 × (# deposited grape scores ≤ query score) / N",
    },
    elapsed_ms: Date.now() - t0,
    n: results.length,
    results,
  };
}

function renderScoreResultCard(r) {
  const featHtml = Object.keys(r.features || {})
    .sort()
    .map(
      (k) =>
        `<div><span class="k">${esc(k)}</span><span class="v">${esc(r.features[k])}</span></div>`
    )
    .join("");
  const disorderSpark = residueSparklineHtml(r.disorder_proxy_track, {
    title: "Composition-proxy disorder (live)",
    ymin: 0,
    ymax: 1,
    stroke: "#b86b2a",
    thr: 0.5,
  });
  const pctGrape =
    r.percentile_grape != null && Number.isFinite(Number(r.percentile_grape))
      ? Number(r.percentile_grape).toFixed(2)
      : "—";
  const pctBatch =
    r.percentile_batch != null && Number.isFinite(Number(r.percentile_batch))
      ? ` · ${gloss("percentile_batch", "batch %ile")} ${Number(r.percentile_batch).toFixed(2)}`
      : "";
  return `
    <div class="card score-result" style="margin-top:1rem" id="result-${esc(r.protein_id)}">
      <h3>Result for <span class="mono">${esc(r.protein_id)}</span></h3>
      ${scoreOutboundLinksHtml(r.protein_id)}
      <p>Length ${esc(r.length)} · ${gloss("tier", "Tier")}
         <span class="tier ${esc(r.tier)}" title="${esc(SCORE_FIELD_GLOSSES.tier)}">${esc(r.tier)}</span></p>
      <p>${gloss("plantllps", "PlantLLPS")}: <strong>${fmtScore(r.score_plantllps)}</strong>
         · ${gloss("companion", "companion")} ${fmtScore(r.score_companion)}
         · ${gloss("logistic", "logistic")} ${fmtScore(r.score_logistic)}</p>
      <p>${gloss("percentile_grape", "Grape background percentile")}: <strong>${esc(pctGrape)}</strong>
         <span class="muted">(n=${esc(r.background_n ?? "—")}${pctBatch})</span></p>
      <p class="muted score-gloss-legend">Hover score labels for short glosses.
         Live track uses the same composition-proxy disorder heuristic as the model
         feature <span class="mono">frac_disorder_proxy</span>. Deposited metapredict / AF pLDDT
         dual-rails remain on atlas protein pages when available — not recomputed in-browser.</p>
      ${disorderSpark}
      <h4 style="margin-top:0.85rem;font-family:var(--font-display)">Features (${esc(
        Object.keys(r.features || {}).length
      )} · CLI vector)</h4>
      <div class="features">${featHtml}</div>
    </div>
    ${explainabilityHtml(
      {
        grammar_axes: r.explain?.grammar_axes,
        top_features: r.explain?.top_features,
        method_summary: r.explain?.method_summary,
      },
      { length: r.length, live: true }
    )}`;
}

function scoreForm(resultHtml = "", { preset = "" } = {}) {
  const L = SCORE_LIMITS;
  return `
    <div class="card">
      <h2>Score FASTA</h2>
      <p class="muted">Paste multi-FASTA or upload a <span class="mono">.fasta</span> file.
         <strong>Plant-wide scorer</strong> — any plant FASTA; grape atlas is demonstration depth.
         Bundled PlantLLPS v13 weights — the same
         <span class="mono">${esc(FEATURE_NAMES.length)}</span> features + hybrid logistic/companion
         logic as <span class="mono">plantllps score</span> (tool
         <span class="mono">v${esc(APP_VERSION)}</span>). Results are <em>not</em> written back to the proteome DB.
         No account required. <a href="/privacy">Privacy note</a>.</p>
      <p class="muted">Caps: ≤${esc(L.max_sequences)} sequences · ${esc(L.min_length)}–${esc(
        L.max_length
      )} aa each · ≤${esc(L.max_total_residues.toLocaleString())} total residues ·
         suggested browser timeout ${esc(L.suggested_timeout_ms / 1000)}s.
         Larger jobs → CLI. <a href="/examples/score_demo.fasta">Sample FASTA</a> ·
         <a href="/methods">Methods</a> · <a href="/limitations">Limitations</a> ·
         <a href="/license">MIT License</a> · <a href="/openapi.yaml">OpenAPI</a>.</p>
      <div id="score-ui">
        <p><label>Optional default ID (used when paste has no <span class="mono">&gt;</span> header)<br/>
          <input id="score-id" type="text" name="protein_id" placeholder="QUERY" value="" style="min-width:12rem"/>
        </label></p>
        <p><label>Upload FASTA
          <input id="score-file" type="file" accept=".fa,.fasta,.txt,text/plain"/>
        </label></p>
        <p><label>Sequence(s)<br/>
          <textarea id="score-fasta" name="sequence" placeholder=">QUERY1&#10;MKT...&#10;>QUERY2&#10;...">${esc(
            preset
          )}</textarea>
        </label></p>
        <p style="display:flex;gap:0.5rem;flex-wrap:wrap;align-items:center">
          <button type="button" id="score-run">Score</button>
          <button type="button" id="score-load-sample" class="btn secondary">Load sample</button>
          <a class="muted" href="/score?example=1" style="font-size:0.9rem">or open sample URL</a>
          <span id="score-status" class="muted" aria-live="polite"></span>
        </p>
        <div id="score-progress" class="score-progress" hidden>
          <div class="score-progress-bar"><span id="score-progress-fill"></span></div>
        </div>
      </div>
      <noscript>
        <form method="post" action="/score">
          <p class="muted">JavaScript is off — using synchronous form POST (no live progress).
             <a href="/score?example=1">Load sample</a> first, then submit.</p>
          <p><label>Optional ID<br/>
            <input type="text" name="protein_id" placeholder="QUERY" style="min-width:12rem"/>
          </label></p>
          <p><label>Sequence<br/>
            <textarea name="sequence" placeholder=">QUERY1&#10;MKT...">${esc(preset)}</textarea>
          </label></p>
          <button type="submit">Score</button>
        </form>
      </noscript>
    </div>
    <div id="score-results">${resultHtml}</div>
    <script>
    (function () {
      const fastaEl = document.getElementById("score-fasta");
      const idEl = document.getElementById("score-id");
      const fileEl = document.getElementById("score-file");
      const runBtn = document.getElementById("score-run");
      const loadBtn = document.getElementById("score-load-sample");
      const statusEl = document.getElementById("score-status");
      const prog = document.getElementById("score-progress");
      const fill = document.getElementById("score-progress-fill");
      const out = document.getElementById("score-results");
      if (!fastaEl || !runBtn) return;
      const TIMEOUT_MS = ${SCORE_LIMITS.suggested_timeout_ms};

      loadBtn?.addEventListener("click", async () => {
        statusEl.textContent = "Loading sample…";
        try {
          const res = await fetch("/examples/score_demo.fasta", { headers: { Accept: "text/plain" } });
          if (!res.ok) throw new Error("HTTP " + res.status);
          fastaEl.value = await res.text();
          statusEl.textContent = "Loaded sample FASTA (score_demo.fasta)";
        } catch (err) {
          statusEl.textContent = "";
          window.location.href = "/score?example=1";
        }
      });

      fileEl?.addEventListener("change", async () => {
        const f = fileEl.files && fileEl.files[0];
        if (!f) return;
        if (f.size > ${SCORE_LIMITS.max_fasta_chars}) {
          statusEl.textContent = "File too large for browser paste caps.";
          return;
        }
        fastaEl.value = await f.text();
        statusEl.textContent = "Loaded " + f.name;
      });

      async function runScore() {
        const fasta = fastaEl.value || "";
        if (!fasta.trim()) {
          statusEl.textContent = "Paste or upload a FASTA first.";
          return;
        }
        runBtn.disabled = true;
        statusEl.textContent = "Scoring…";
        prog.hidden = false;
        fill.style.width = "15%";
        out.innerHTML = "";
        const ctrl = new AbortController();
        const timer = setTimeout(() => ctrl.abort(), TIMEOUT_MS);
        const tick = setInterval(() => {
          const w = parseFloat(fill.style.width) || 15;
          if (w < 90) fill.style.width = Math.min(90, w + 4) + "%";
        }, 400);
        try {
          const res = await fetch("/api/score", {
            method: "POST",
            headers: { "Content-Type": "application/json", Accept: "application/json" },
            body: JSON.stringify({ fasta, protein_id: idEl?.value || "QUERY" }),
            signal: ctrl.signal,
          });
          const data = await res.json();
          fill.style.width = "100%";
          if (!data.ok) {
            statusEl.textContent = "";
            out.innerHTML = '<div class="card err"><p>' + escapeHtml(data.error || "Score failed") +
              "</p><p class=\\"muted\\">code=" + escapeHtml(data.code || res.status) + "</p></div>";
            return;
          }
          statusEl.textContent =
            "Done · " + data.n + " sequence(s) · " + data.elapsed_ms + " ms · v" + data.version;
          // Re-render via HTML endpoint fragment for track/explain parity
          const htmlRes = await fetch("/score/render", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify(data),
            signal: ctrl.signal,
          });
          out.innerHTML = await htmlRes.text();
        } catch (err) {
          const msg =
            err && err.name === "AbortError"
              ? "Timed out after " + TIMEOUT_MS / 1000 +
                "s. Try fewer/shorter sequences, or use the CLI."
              : String(err.message || err);
          statusEl.textContent = "";
          out.innerHTML = '<div class="card err"><p>' + escapeHtml(msg) + "</p></div>";
        } finally {
          clearTimeout(timer);
          clearInterval(tick);
          runBtn.disabled = false;
          setTimeout(() => { prog.hidden = true; fill.style.width = "0%"; }, 600);
        }
      }

      function escapeHtml(s) {
        return String(s)
          .replace(/&/g, "&amp;")
          .replace(/</g, "&lt;")
          .replace(/>/g, "&gt;")
          .replace(/"/g, "&quot;");
      }

      runBtn.addEventListener("click", runScore);
    })();
    </script>`;
}

app.get("/score", async (req, res) => {
  let preset = "";
  if (String(req.query.example || "") === "1") {
    try {
      preset = readFileSync(
        join(__dirname, "public", "examples", "score_demo.fasta"),
        "utf8"
      );
    } catch {
      preset = "";
    }
  }
  res.type("html").send(layout("Score FASTA", scoreForm("", { preset })));
});

app.post("/score", (req, res) => {
  const raw = String(req.body.sequence || "");
  const pid = String(req.body.protein_id || "QUERY").trim() || "QUERY";
  const payload = runScoreRequest({ fasta: raw, protein_id: pid });
  if (!payload.ok) {
    return res
      .status(payload.status || 400)
      .type("html")
      .send(
        layout(
          "Score FASTA",
          scoreForm(
            `<div class="card err"><p>${esc(payload.error)}</p></div>`,
            { preset: raw }
          )
        )
      );
  }
  const resultHtml = payload.results.map(renderScoreResultCard).join("");
  res.type("html").send(layout("Score FASTA", scoreForm(resultHtml, { preset: raw })));
});

app.post("/api/score", (req, res) => {
  const body = req.body || {};
  const fasta =
    body.fasta != null
      ? String(body.fasta)
      : Array.isArray(body.sequences)
        ? body.sequences
            .map((s) => `>${s.id || "QUERY"}\n${s.sequence || ""}`)
            .join("\n")
        : String(body.sequence || "");
  const payload = runScoreRequest({
    fasta,
    protein_id: body.protein_id || body.id || "QUERY",
  });
  if (!payload.ok) {
    return res.status(payload.status || 400).json(payload);
  }
  res.json(payload);
});

/** HTML fragment for scored results (used by the browser UI after /api/score). */
app.post("/score/render", (req, res) => {
  const results = req.body?.results;
  if (!Array.isArray(results) || !results.length) {
    return res.status(400).type("html").send(`<div class="card err"><p>No results to render.</p></div>`);
  }
  res.type("html").send(results.map(renderScoreResultCard).join(""));
});

function methodsPage() {
  const L = SCORE_LIMITS;
  const bgN = ensureGrapeScoreBackground().length;
  return `
    <div class="card">
      <h2>Methods — PlantLLPS web scoring</h2>
      <p>Tool version <span class="mono">v${esc(APP_VERSION)}</span> (identical
         <span class="mono">VERSION</span> file, Node UI, and
         <span class="mono">plantllps</span> package). Model: bundled
         <span class="mono">data/model_formal.json</span> (v13 hybrid logistic + companion).</p>
      <h3>Plant-wide scorer (not grape-only)</h3>
      <p><strong>PlantLLPS</strong> scores any plant FASTA on <a href="/score">/score</a>.
         The *Vitis* condensatome is a demonstration depth layer for a specialty crop —
         complementary to multi-species plant portals and general LLPS knowledgebases.</p>
      <p class="muted">Related resources (competitors &amp; complements):
         <a href="https://ppsproteins.com" target="_blank" rel="noopener">Plant PS proteins / ProX</a>,
         <a href="https://ricepsp.github.io" target="_blank" rel="noopener">ricePSP</a>,
         <a href="https://db.phasep.pro" target="_blank" rel="noopener">PhaSepDB</a>
         (also CD-CODE, PICNIC, PSAP / LLPhyScore for broader LLPS tooling).
         PlantLLPS emphasizes plant/MAP sequence grammar + an open MIT scorer; it does not
         replace curated experimental catalogs.</p>
      <h3>How to read a result</h3>
      <ol>
        <li><strong>${esc(SCORE_FIELD_GLOSSES.plantllps.split(".")[0])}.</strong>
            Companion and logistic heads are shown beside the hybrid.</li>
        <li><strong>Tier + grape percentile</strong> place the score on the UP000009183 background
            (n=${esc(bgN)}); high percentile ≠ experimental LLPS proof.</li>
        <li>When the FASTA id is a UniProt accession, follow UniProt / AlphaFold / atlas links;
            use <a href="/score?example=1">Load sample</a> for a worked MAP65-1-class path.</li>
      </ol>
      <h3>What is computed</h3>
      <ul>
        <li><strong>${esc(FEATURE_NAMES.length)} sequence features</strong> matching the CLI vector:
          <span class="mono">${esc(FEATURE_NAMES.join(", "))}</span>.</li>
        <li><strong>Scores:</strong> companion composite, logistic head, PlantLLPS hybrid
          (<span class="mono">0.5 × companion + 0.5 × logistic</span> when trained), plus tier A–D
          using deposited proteome cutoffs.</li>
        <li><strong>Grammar / disorder tracks:</strong> live composition-proxy disorder trajectory
          (same window rule as <span class="mono">frac_disorder_proxy</span>) and logistic SHAP
          grammar axes (Ser-rich / charge-block / IDR). Deposited metapredict + AF pLDDT dual-rails
          are atlas-only (not run in the browser).</li>
        <li><strong>Reference percentile:</strong> empirical CDF vs deposited grape proteome PlantLLPS
          scores (n=${esc(bgN)}):
          <span class="mono">100 × (# scores ≤ query) / N</span>. Multi-sequence pastes also report a
          within-batch rank percentile (CLI <span class="mono">plantllps score</span> style).</li>
      </ul>
      <h3>Batch limits &amp; browser expectations</h3>
      <ul>
        <li>≤ ${esc(L.max_sequences)} sequences; ${esc(L.min_length)}–${esc(L.max_length)} aa each;
            ≤ ${esc(L.max_total_residues.toLocaleString())} total residues;
            paste ≤ ${esc(L.max_fasta_chars.toLocaleString())} characters.</li>
        <li>Suggested client timeout ${esc(L.suggested_timeout_ms / 1000)}s; progress bar is
            UX-only (server scores synchronously per request).</li>
        <li>Endpoints: UI <span class="mono">/score</span>, JSON
            <span class="mono">POST /api/score</span>, schema
            <a href="/openapi.yaml"><span class="mono">/openapi.yaml</span></a>.</li>
      </ul>
      <p><a href="/score">Open scoring UI</a> ·
         <a href="/examples/score_demo.fasta">Sample FASTA</a> ·
         <a href="/openapi.yaml">OpenAPI</a> ·
         <a href="/limitations">Limitations</a></p>
    </div>`;
}

function limitationsPage() {
  const L = SCORE_LIMITS;
  return `
    <div class="card">
      <h2>Limitations</h2>
      <p>PlantLLPS / GrapeCondensatome is a <strong>hypothesis generator</strong>, not a wet-lab
         condensate assay. Tool <span class="mono">v${esc(APP_VERSION)}</span>.</p>
      <ul>
        <li>Default disorder is a <strong>composition proxy</strong>, not metapredict or pLDDT.
            Live paste-score tracks use that proxy; deposited dual-rails are shown only for atlas
            accessions with sidecars under <span class="mono">data/tracks/</span>.</li>
        <li>Scores and tiers are relative to the grape-trained v13 model and UP000009183 background.
            High percentile ≠ experimental LLPS proof.</li>
        <li>Plant positives remain scarce; benchmarks are leakage-controlled but not a substitute for
            microscopy / FRAP / in vitro phase separation.</li>
        <li>Browser scoring caps (≤${esc(L.max_sequences)} seq / ${esc(
          L.max_length
        )} aa) exist for responsiveness — use the CLI for proteome-scale jobs.</li>
        <li>Long pastes can hit reverse-proxy body limits on some hosts; prefer local
            <span class="mono">npm start</span> or CLI for oversized jobs.</li>
        <li>Independent long-term HTTPS hosting: follow <span class="mono">docs/DEPLOY.md</span>
            (Fly.io recommended). Cursor <span class="mono">apps.grok.bot</span> is gated and
            is <em>not</em> the NAR anonymous-demo target. Zenodo DOI minting remains separate.</li>
      </ul>
      <p><a href="/score">Score FASTA</a> · <a href="/methods">Methods</a> ·
         <a href="/privacy">Privacy</a> · <a href="/license">License</a> ·
         <a href="/">Atlas home</a></p>
    </div>`;
}

function licensePage() {
  let text = "";
  try {
    text = readFileSync(join(__dirname, "LICENSE"), "utf8");
  } catch {
    text = "MIT License — see the repository LICENSE file.";
  }
  return `
    <div class="card">
      <h2>License</h2>
      <p>GrapeCondensatome / PlantLLPS is released under the <strong>MIT License</strong>.</p>
      <pre class="mono" style="white-space:pre-wrap;font-size:0.85rem">${esc(text)}</pre>
      <p><a href="/">Home</a> · <a href="/score?example=1">Sample score</a> ·
         <a href="/privacy">Privacy</a></p>
    </div>`;
}

function privacyPage() {
  return `
    <div class="card">
      <h2>Privacy — submitted FASTA</h2>
      <p>Tool <span class="mono">v${esc(APP_VERSION)}</span>. No account or login is required to
         browse the atlas or use <a href="/score">/score</a>.</p>
      <ul>
        <li><strong>Retention:</strong> sequences pasted or uploaded for scoring are held in
            process memory for that HTTP request only. The Express app does <em>not</em> write
            them to <span class="mono">grape_condensatome.sqlite</span>, disk caches, or any
            job queue.</li>
        <li><strong>No public job listing:</strong> there is no shared results board, history
            page, or multi-user queue that would expose your FASTA to other visitors.</li>
        <li><strong>Atlas data:</strong> the proteome tables already shipped with the app are
            public research deposits (UniProt UP000009183 scores and joins), not user uploads.</li>
        <li><strong>Operator logs:</strong> the hosting platform (e.g. Fly.io) may retain standard
            access logs (timestamp, IP, path, status). Operators should not enable request-body
            logging for <span class="mono">/score</span> or <span class="mono">/api/score</span>.
            This application does not log sequence bodies.</li>
        <li><strong>Sensitive sequences:</strong> do not submit unpublished or confidential
            sequences to a shared public instance if institutional policy forbids it — run
            <span class="mono">npm start</span> or the CLI locally instead.</li>
      </ul>
      <p><a href="/score?example=1">Sample score</a> · <a href="/methods">Methods</a> ·
         <a href="/limitations">Limitations</a> · <a href="/license">License</a></p>
    </div>`;
}

app.get("/methods", (_req, res) => {
  res.type("html").send(layout("Methods", methodsPage()));
});

app.get("/limitations", (_req, res) => {
  res.type("html").send(layout("Limitations", limitationsPage()));
});

app.get("/license", (_req, res) => {
  res.type("html").send(layout("License", licensePage()));
});

app.get("/privacy", (_req, res) => {
  res.type("html").send(layout("Privacy", privacyPage()));
});

app.get("/openapi.yaml", (_req, res) => {
  const path = join(__dirname, "docs", "openapi.yaml");
  try {
    res.type("text/yaml").send(readFileSync(path, "utf8"));
  } catch {
    res.status(404).type("text").send("openapi.yaml not found");
  }
});

/** Yield so Fly health checks can answer during sync SQLite/JSON warm-up. */
function yieldEventLoop() {
  return new Promise((resolve) => setImmediate(resolve));
}

async function warmSidecarsSequentially() {
  const steps = [
    ["second-crop DBs", () => loadSecondCropDbs()],
    ["fruit-crop index", () => loadFruitCrops()],
    ["grape score background", () => ensureGrapeScoreBackground()],
    ["tracks DB", () => openTracksDb()],
    ["stress modules UI", () => loadStressModulesUi()],
    ["atlas analyses UI", () => loadAtlasAnalysesUi()],
    ["RBP UI tables", () => loadRbpUiTables()],
    ["STRING neighbors", () => loadStringTopNeighbors()],
    ["stress sidecar", () => loadStressSidecar()],
    ["RBP sidecar", () => loadRbpSidecar()],
    ["explainability", () => loadExplainability()],
    ["InterPro entries", () => loadInterproEntries()],
    ["FASTA index", () => loadFastaIndex(FASTA_PATH)],
  ];
  for (const [label, fn] of steps) {
    await yieldEventLoop();
    try {
      await fn();
    } catch (err) {
      console.error(`${label} failed:`, err);
    }
  }
}

// Bind early so platform healthchecks succeed while secondary DBs + sidecars warm.
app.listen(PORT, HOST, () => {
  console.log(
    `GrapeCondensatome → http://${HOST === "0.0.0.0" ? "127.0.0.1" : HOST}:${PORT}/`
  );
  console.log(`Bound ${HOST}:${PORT}`);
  console.log(`Version: ${APP_VERSION}`);
  console.log(`SQLite: ${DB_PATH}`);
  console.log(`Model: ${MODEL_PATH}`);
});

warmSidecarsSequentially()
  .catch((err) => {
    console.error("Sidecar warm failed:", err);
  })
  .finally(() => {
    bootReady = true;
    console.log(`FASTA sequences indexed: ${seqById.size}`);
    console.log(`Explainability attributions: ${explainById.size}`);
    console.log(`Grape score background: ${grapeScoresSorted?.length ?? 0}`);
    const tc = getTracksCoverage();
    if (tc) console.log(`Residue tracks coverage: ${JSON.stringify(tc)}`);
    console.log("Boot sidecars ready");
  });
