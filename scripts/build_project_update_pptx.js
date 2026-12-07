// Build the full project-update deck (.pptx, opens in Google Slides) from results to 3 Nov 2026.
// Usage: NODE_PATH=<dir with pptxgenjs> node build_project_update_pptx.js <apply_theme.js> <out.pptx> <figure.png>
// Every number on the slides comes from deliverables/microglia_repressor_loss_CREs (see speaker notes).
const pptxgen = require("pptxgenjs");
const { applyTheme } = require(process.argv[2]);
const OUT = process.argv[3];
const FIGURE = process.argv[4];

const THEME = {
  name: "Microglia CRE",
  headFontFace: "Arial",
  bodyFontFace: "Arial",
  colors: {
    dk1: "14213D", lt1: "FFFFFF", dk2: "4A5568", lt2: "EEF1F5",
    accent1: "2A78D6", accent2: "EB6834", accent3: "A3A29C",
    accent4: "2E7D4F", accent5: "D9A21B", accent6: "B83227",
    hlink: "2A78D6", folHlink: "6B4FA0",
  },
};
const HEX = THEME.colors;

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE"; // 13.333 x 7.5 in
pres.title = "Microglia repressor-CRE project update";
pres.author = "Microglia CRE project";
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
const C = pres.SchemeColor;
const W = 13.333;
const FOOT = "Microglia repressor–CRE project · update 3 Nov 2026";

// ---------- layouts ----------
pres.defineSlideMaster({
  title: "TITLE_DARK",
  background: { color: C.text1 },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.8, y: 2.1, w: 11.7, h: 1.9, fontSize: 40, bold: true, color: C.background1, valign: "bottom", align: "left", margin: 0 }, text: "" } },
    { placeholder: { options: { name: "body", type: "body", x: 0.8, y: 4.25, w: 11.7, h: 1.2, fontSize: 18, color: C.background2, valign: "top", margin: 0 }, text: "" } },
  ],
});
pres.defineSlideMaster({
  title: "SECTION_DARK",
  background: { color: C.text1 },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.8, y: 2.4, w: 11.7, h: 1.4, fontSize: 36, bold: true, color: C.background1, valign: "bottom", align: "left", margin: 0 }, text: "" } },
    { placeholder: { options: { name: "body", type: "body", x: 0.8, y: 4.0, w: 11.7, h: 1.4, fontSize: 18, color: C.background2, valign: "top", margin: 0 }, text: "" } },
  ],
  slideNumber: { x: 12.2, y: 7.0, w: 0.7, h: 0.3, fontSize: 10, color: C.background2, align: "right" },
});
pres.defineSlideMaster({
  title: "CONTENT",
  background: { color: C.background1 },
  objects: [
    { placeholder: { options: { name: "kicker", type: "body", x: 0.6, y: 0.3, w: 12.1, h: 0.3, fontSize: 12, bold: true, color: C.accent1, margin: 0, valign: "top" }, text: "" } },
    { placeholder: { options: { name: "title", type: "title", x: 0.6, y: 0.62, w: 12.1, h: 0.75, fontSize: 26, bold: true, color: C.text1, margin: 0, valign: "top", align: "left" }, text: "" } },
    { text: { text: FOOT, options: { x: 0.6, y: 7.0, w: 8, h: 0.3, fontSize: 10, color: C.text2, margin: 0 } } },
  ],
  slideNumber: { x: 12.2, y: 7.0, w: 0.5, h: 0.3, fontSize: 10, color: C.text2, align: "right" },
});

// ---------- helpers ----------
let N = 0;
function content(section, kicker, title) {
  const s = pres.addSlide({ masterName: "CONTENT", sectionTitle: section });
  s.addText(kicker, { placeholder: "kicker" });
  s.addText(title, { placeholder: "title" });
  return s;
}
function txt(s, text, o) {
  N += 1;
  s.addText(text, Object.assign({ isTextBox: true, fontSize: 14, color: C.text1, margin: 0, valign: "top", objectName: "t" + N }, o));
}
function card(s, x, y, w, h, fill, line) {
  N += 1;
  const o = { x, y, w, h, rectRadius: 0.08, fill: { color: fill || C.background2 }, objectName: "card" + N };
  o.line = line ? Object.assign({}, line) : { type: "none" };
  s.addShape(pres.shapes.ROUNDED_RECTANGLE, o);
}
function circleNum(s, x, y, d, label, fill) {
  N += 1;
  s.addShape(pres.shapes.OVAL, { x, y, w: d, h: d, fill: { color: fill || C.accent1 }, line: { type: "none" }, objectName: "num" + N });
  txt(s, label, { x, y, w: d, h: d, fontSize: 14, bold: true, color: C.background1, align: "center", valign: "middle" });
}
function chip(s, x, y, w, label, fill, textColor) {
  N += 1;
  s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y, w, h: 0.3, rectRadius: 0.06, fill: { color: fill }, line: { type: "none" }, objectName: "chip" + N });
  txt(s, label, { x, y, w, h: 0.3, fontSize: 11, bold: true, color: textColor || C.background1, align: "center", valign: "middle" });
}
function arrow(s, x, y, w, h, flipH, color, dash) {
  N += 1;
  s.addShape(pres.shapes.LINE, {
    x, y, w, h, flipH: !!flipH, objectName: "arrow" + N,
    line: { color: color || C.text2, width: 1.75, endArrowType: "triangle", dashType: dash || "solid" },
  });
}
function notes(s, t) { s.addNotes(t); }

// status styles for logic-chain steps
const STATUS = {
  done: { fill: C.accent1, line: null, head: C.background1, label: "Done" },
  progress: { fill: C.background2, line: { color: C.accent1, width: 2 }, head: C.text1, label: "In progress" },
  planned: { fill: C.background1, line: { color: C.accent3, width: 1.5, dashType: "dash" }, head: C.text1, label: "Planned (agreed)" },
  proposed: { fill: C.background1, line: { color: C.accent2, width: 1.5, dashType: "dash" }, head: C.text1, label: "Proposed (needs your OK)" },
};
function step(s, x, y, w, h, status, head, result) {
  const st = STATUS[status];
  card(s, x, y, w, h, st.fill, st.line);
  txt(s, head, { x: x + 0.12, y: y + 0.08, w: w - 0.24, h: h - 0.16, fontSize: 13, bold: true, color: st.head, valign: "middle" });
  if (result) txt(s, result, { x, y: y + h + 0.1, w, h: 1.0, fontSize: 11, color: C.text2 });
}
function legend(s, y, keys) {
  let x = 0.6;
  keys.forEach((k) => {
    const st = STATUS[k];
    card(s, x, y + 0.04, 0.38, 0.22, st.fill, st.line);
    txt(s, st.label, { x: x + 0.48, y, w: 2.4, h: 0.3, fontSize: 11, color: C.text2, valign: "middle" });
    x += 2.85;
  });
}

const QC_FILL = { PASS: C.accent4, WARN: C.accent5, FAIL: C.accent6 };
const QC_TEXT = { PASS: C.background1, WARN: C.text1, FAIL: C.background1 };
function th(t) { return { text: t, options: { bold: true, color: C.background1, fill: { color: C.text1 }, fontSize: 12 } }; }
function td(t, o) { return { text: t, options: Object.assign({ fontSize: 12, color: C.text1 }, o || {}) }; }
function qc(t) { return td(t, { bold: true, align: "center", fill: { color: QC_FILL[t] }, color: QC_TEXT[t] }); }

const CHART_TEXT = { catAxisLabelColor: HEX.dk2, valAxisLabelColor: HEX.dk2, catAxisLabelFontFace: "+mn-lt", valAxisLabelFontFace: "+mn-lt", dataLabelFontFace: "+mn-lt", legendFontFace: "+mn-lt", titleFontFace: "+mn-lt", catAxisLabelFontSize: 12, valAxisLabelFontSize: 11, dataLabelFontSize: 11, legendFontSize: 11, titleFontSize: 13, titleColor: HEX.dk1, dataLabelColor: HEX.dk1 };
function chartOpts(extra) {
  return Object.assign({}, CHART_TEXT, { valGridLine: { color: "E2E6EC", size: 0.75 }, catGridLine: { style: "none" } }, extra);
}

// =====================================================================
// FRONT DECK
// =====================================================================
pres.addSection({ title: "Overview" });
let s = pres.addSlide({ masterName: "TITLE_DARK", sectionTitle: "Overview" });
s.addText("An acute-activation CRE set in mouse microglia, and where it reappears in disease", { placeholder: "title" });
s.addText("Project update · every result to 3 Nov 2026 · mouse microglia ATAC-seq, with human iPSC-microglia analysed separately", { placeholder: "body" });
notes(s, "This deck collects every result so far, in the order of the logic: data and QC, objective 1 (repressors), objective 2 (marker CREs), objective 3 (disease), then logic-chain diagrams for each objective and the decisions I need.");

// ---- Summary ----
s = content("Overview", "SUMMARY", "Main line: an acute-activation CRE set; repressors are unresolved");
const sums = [
  ["A core acute-activation CRE set", "211 CREs open and 10 close in all four LPS comparisons under 24 mo: AP-1 and C/EBP elements near TNFα/NF-κB genes."],
  ["Repressor branch: three approaches, none decisive", "Footprints track accessibility; LXR/NR4A1 motif OR ≤ 1.5 everywhere, GFI1/GR borderline; ATF3, NFE2L2, NFIL3 share activator sites. Needs occupancy."],
  ["Per-CRE reuse in two interpretable models", "94 of 211 core CREs reopen significantly in 5xFAD CD11c+ (DAM state), 18 in Sgsh KO, also without GSE201815. Bulk 5xFAD: weak or none."],
  ["The set is not LPS-specific", "Irf8 KO opens it as strongly (92–93% same direction), so it marks activation or loss of homeostasis in general."],
  ["Disease is mostly something else", "26% of CD11c+ opened DARs are LPS-responsive (34% of those with a peak in the LPS data); 19% for Sgsh KO."],
];
sums.forEach((r, i) => {
  const y = 1.6 + i * 1.0;
  circleNum(s, 0.6, y + 0.05, 0.5, String(i + 1));
  txt(s, r[0], { x: 1.3, y, w: 7.2, h: 0.35, fontSize: 15, bold: true });
  txt(s, r[1], { x: 1.3, y: y + 0.36, w: 7.2, h: 0.62, fontSize: 12, color: C.text2 });
});
card(s, 8.95, 1.6, 3.75, 4.9, C.background2);
txt(s, "Read every result with these caveats", { x: 9.2, y: 1.8, w: 3.3, h: 0.6, fontSize: 15, bold: true });
txt(s, [
  { text: "QC-failed samples are excluded where ≥ 2 replicates remain (X04+, CD11c−). GSE201815 fails throughout but is kept; the disease result holds without it.", options: { bullet: true, breakLine: true } },
  { text: "CD11c+ is a microglial state compared with all WT microglia, so it mixes state with disease.", options: { bullet: true, breakLine: true } },
  { text: "Denominators: all 211 core CREs, or only those detected in a study; each slide says which.", options: { bullet: true, breakLine: true } },
  { text: "No repressor occupancy or RNA data yet. Nothing here shows repressor loss causes disease.", options: { bullet: true } },
], { x: 9.2, y: 2.5, w: 3.3, h: 3.9, fontSize: 13, color: C.text1, paraSpaceAfter: 8 });
notes(s, "Revised 28 Oct after review: the main result is the acute-activation CRE set. The repressor question is kept as a branch where three approaches were tried and none isolates repressor activity from activator activity.");

// ---- Objectives ----
s = content("Overview", "PROJECT OBJECTIVES", "Four objectives: objective 2 carries the main result");
const objs = [
  ["1", "Repressor changes", "Which repressors change their activity in microglia across acute and chronic inflammation?", "Unresolved", C.accent2, "Footprints, DAR motifs and a matched 2×2 test done; none isolates repressor activity. Needs occupancy data."],
  ["2", "Specific CREs", "Which CREs carry the change? DARs → motif enrichment → nearest genes.", "In progress", C.accent1, "Core (211 / 10) and supplementary (969 / 97) LPS marker CREs built and annotated."],
  ["3", "Disease and human brain", "Are these CREs used in disease? Human postmortem brain ATAC, Alzheimer's first.", "Started", C.accent1, "Mouse disease mapping done. Human brain not started; human iPSC-microglia analysed separately."],
  ["4", "Other brain cell types", "Is the response specific to microglia?", "Not started", C.accent3, "Existing data could start it: GSE278447 has NeuN+ and Olig2+ nuclei; GSE271652 is astrocyte-enriched."],
];
objs.forEach((o, i) => {
  const x = 0.6 + i * 3.1;
  card(s, x, 1.6, 2.85, 5.0, C.background2);
  circleNum(s, x + 0.25, 1.85, 0.55, o[0], C.text1);
  txt(s, o[1], { x: x + 0.95, y: 1.85, w: 1.8, h: 0.55, fontSize: 16, bold: true, valign: "middle" });
  txt(s, o[2], { x: x + 0.25, y: 2.65, w: 2.4, h: 1.6, fontSize: 13 });
  chip(s, x + 0.25, 4.35, 1.4, o[3], o[4], o[3] === "Not started" ? C.text1 : C.background1);
  txt(s, o[5], { x: x + 0.25, y: 4.8, w: 2.4, h: 1.7, fontSize: 12, color: C.text2 });
});
notes(s, "The four objectives as restated on 19 Oct. Objective 3 now says human data are analysed on their own genome reference; mouse CRE coordinates are not mapped onto human data.");

// =====================================================================
pres.addSection({ title: "Data and QC" });
s = content("Data and QC", "DATA · MOUSE (mm10)", "Mouse data: 32 comparisons from 8 studies, each labelled with age");
const mrows = [
  [th("Study · comparison"), th("Age"), th("Perturbation vs control"), th("Used for"), th("DARs up / down"), th("QC")],
  [td("GSE201815 · LPS"), td("8–10 wk, male"), td("LPS i.p., 18 h vs saline"), td("LPS markers"), td("1,393 / 186"), qc("FAIL")],
  [td("GSE201815 · MIA_LPS"), td("8–10 wk, male"), td("MIA offspring: LPS 18 h vs saline"), td("LPS markers"), td("1,885 / 177"), qc("FAIL")],
  [td("GSE208346 · 3 mo"), td("3 mo, female"), td("LPS i.p., 2 h vs PBS"), td("LPS markers"), td("651 / 50"), qc("PASS")],
  [td("GSE208346 · 14 mo"), td("14 mo, female"), td("LPS i.p., 2 h vs PBS"), td("LPS markers"), td("881 / 30"), qc("WARN")],
  [td("GSE208346 · 24 mo"), td("24 mo, female"), td("LPS i.p., 2 h vs PBS"), td("LPS markers (sign only)"), td("11 / 0"), qc("PASS")],
  [td("GSE271652 · 3 pairs"), td("2–3 mo"), td("LPS vs saline, n = 1 vs 1"), td("Excluded: astrocyte-enriched sort"), td("—"), qc("WARN")],
  [td("GSE122768 · 18 pairs"), td("~10.5 mo"), td("LPS vs untreated, n = 1 vs 1"), td("Footprints only"), td("—"), qc("WARN")],
  [td("GSE266421 · 5xFAD X04+"), td("10 mo"), td("5xFAD vs WT, methoxy-X04 dye (2 vs 2*)"), td("Disease mapping"), td("12 / 6"), qc("WARN")],
  [td("GSE296025 · 5xFAD CD11c−"), td("~20 wk, female"), td("5xFAD CD11c− vs all WT (2 vs 3*)"), td("Disease mapping"), td("3 / 0"), qc("PASS")],
  [td("GSE296025 · 5xFAD CD11c+"), td("~20 wk, female"), td("5xFAD CD11c+ vs all WT microglia"), td("Disease mapping (DAM state)"), td("2,475 / 266"), qc("PASS")],
  [td("GSE278447 · Sgsh KO"), td("4 mo"), td("Sgsh KO (MPS IIIA) vs WT"), td("Disease mapping"), td("460 / 30"), qc("WARN")],
  [td("GSE266421 · Irf8 KO"), td("P9 + P14 pooled"), td("Irf8 KO vs WT"), td("Genetic perturbation"), td("8,594 / 7,551"), qc("WARN")],
  [td("GSE231401 · Irf8 KO"), td("3 mo"), td("Irf8 KO vs WT"), td("Genetic perturbation"), td("4,941 / 4,731"), qc("PASS")],
];
s.addTable(mrows, { x: 0.6, y: 1.5, w: 12.1, colW: [2.65, 1.55, 3.3, 2.6, 1.3, 0.7], rowH: 0.36, border: { type: "solid", pt: 0.5, color: "D5DAE1" }, valign: "middle", margin: [0, 0.06, 0, 0.06], fontFace: "Arial" });
txt(s, "DARs: DESeq2 padj < 0.05, tested against |log2FC| > 0.5. QC: ENCODE-style thresholds on depth, FRiP, TSS enrichment and replicate correlation (qc/qc_comparisons_mouse.tsv). Ages are age at sampling; LPS ages are age at injection. * after excluding QC-failed samples.", { x: 0.6, y: 6.6, w: 12.1, h: 0.35, fontSize: 10, color: C.text2 });
notes(s, "All mouse comparisons. GSE271652 is ACSA-2+ astrocyte-enriched cortex, so it is not microglia and was dropped. GSE122768 single pairs have no replicates, so they only entered the footprint overview. GSE296025 age is ~20 wk from Ardura 2025 Fig. 3a.");

s = content("Data and QC", "DATA · HUMAN (hg38)", "Human iPSC-microglia: own genome, never pooled with mouse");
s.addTable([
  [th("Study"), th("Cells and age"), th("Perturbation vs control"), th("DARs up / down"), th("QC")],
  [td("GSE206479"), td("iPSC/ESC-microglia, ~2 wk maturation; donors 30 y male (WTC11) and embryo male (H1)"), td("IFN-β vs resting"), td("190 / 0"), qc("WARN")],
  [td("GSE309354"), td("iPSC-microglia, day 22–28; donor neonatal female (cord blood)"), td("IFN-γ vs untreated"), td("47,724 / 43,773"), qc("WARN")],
], { x: 0.6, y: 1.6, w: 12.1, colW: [1.6, 5.2, 2.4, 1.9, 1.0], rowH: [0.4, 0.75, 0.75], border: { type: "solid", pt: 0.5, color: "D5DAE1" }, valign: "middle", margin: [0, 0.08, 0, 0.08], fontFace: "Arial" });
[
  ["Why separate", "Human (hg38) and mouse (mm10) have different genome references, so CRE coordinates do not transfer. Mouse LPS markers are not mapped onto human data; the two species are compared only at the level of motifs and genes."],
  ["GSE309354 is inflated", "Its replicates come from one 10x multiome pseudobulk and look technical, so ~90,000 DARs overstate the IFN-γ effect."],
  ["Human QC", "0 of 20 human samples FAIL; 16 WARN, mostly on depth. Both comparisons warn because between-group correlation is as high as within-group."],
].forEach((c, i) => {
  const x = 0.6 + i * 4.1;
  card(s, x, 3.9, 3.85, 2.6, C.background2);
  txt(s, c[0], { x: x + 0.25, y: 4.1, w: 3.35, h: 0.4, fontSize: 15, bold: true });
  txt(s, c[1], { x: x + 0.25, y: 4.55, w: 3.35, h: 1.9, fontSize: 13, color: C.text2 });
});
notes(s, "Standing rule: human and mouse are never in one table, and LPS markers defined in mouse are not projected onto human data. In vitro human cells are labelled with differentiation time plus donor age.");

s = content("Data and QC", "QUALITY CONTROL", "Two LPS comparisons rest on weak libraries");
s.addChart(pres.charts.BAR, [{ name: "Mouse samples", labels: ["PASS", "WARN", "FAIL"], values: [5, 60, 43] }], chartOpts({
  x: 0.6, y: 1.55, w: 4.3, h: 4.6, barDir: "col", chartColors: [HEX.accent4, HEX.accent5, HEX.accent6],
  showValue: true, dataLabelPosition: "outEnd", showLegend: false, showTitle: true, title: "Mouse samples by QC verdict (n = 108)",
  valAxisMinVal: 0, valAxisMaxVal: 70, valAxisMajorUnit: 10,
}));
txt(s, "Most WARNs are depth below 25 M reads. Human: 0 FAIL, 16 WARN, 4 PASS (n = 20).", { x: 0.6, y: 6.2, w: 4.3, h: 0.6, fontSize: 11, color: C.text2 });
const qcIssues = [
  ["GSE201815 LPS and MIA_LPS", "FAIL", "FRiP ~0.10, TSS enrichment 5–8, 40 of 46 runs FAIL; groups correlate as well as replicates. The libraries are the cause: ~12k sorted cells, 1 µl Tn5, 77% of reads adapter-trimmed. The same pipeline gives FRiP 0.4 on GSE296025."],
  ["GSE266421 5xFAD X04+", "WARN", "2 of 4 5xFAD samples failed (TSS ~4) and are excluded: now 2 vs 2, 12 / 6 DARs, groups barely separate (between-group rho ≥ within)."],
  ["GSE296025 CD11c−", "PASS", "SRR33388155 failed and is excluded: now 2 vs 3. Still only 3 DARs, so the near-null is real."],
  ["GSE278447 Sgsh KO", "WARN", "2 vs 2 at ~11 M reads; only 47% of peaks pass the count filter."],
  ["Pipeline setting", "WARN", "fastp -f 16 trims 16 bp from every read's 5′ end. That shifts Tn5 cut sites, which matters for footprints more than for counts."],
];
qcIssues.forEach((r, i) => {
  const y = 1.55 + i * 1.03;
  chip(s, 5.3, y + 0.02, 0.75, r[1], QC_FILL[r[1]], QC_TEXT[r[1]]);
  txt(s, r[0], { x: 6.25, y, w: 6.45, h: 0.3, fontSize: 13, bold: true });
  txt(s, r[2], { x: 6.25, y: y + 0.32, w: 6.45, h: 0.7, fontSize: 11, color: C.text2 });
});
notes(s, "QC from scripts/qc_microglia_datasets.py. Thresholds: reads < 10 M FAIL, < 25 M WARN; FRiP < 0.1 / < 0.2; TSS (mm10) < 7 / < 10; duplication > 0.5; replicate rho < 0.8. The -f 16 trim is hard-coded in the paired-end branch of run_pipeline_steps1_4_array.sh and defaulted in submit_workflow.py.");

// --- added 3 Nov 2026: sample exclusion rule ---
s = content("Data and QC", "QC · SAMPLE EXCLUSION RULE", "Failed samples are dropped by a rule, applied everywhere");
[
  ["1", "Drop a FAIL sample if its group keeps ≥ 2 passing replicates", "FAIL = mapped reads < 10 M, FRiP < 0.1 or TSS < 7 (mm10). Set before rerunning; applies to every comparison."],
  ["2", "If a group has < 2 passing replicates, keep the study whole and flag it", "Only GSE201815 (every group has ≤ 1 passing GSM). Instead of dropping it, test whether results depend on it."],
].forEach((r, i) => {
  const y = 1.6 + i * 1.45;
  circleNum(s, 0.6, y + 0.05, 0.5, r[0], C.accent1);
  txt(s, r[1], { x: 1.3, y, w: 5.3, h: 0.6, fontSize: 15, bold: true });
  txt(s, r[2], { x: 1.3, y: y + 0.62, w: 5.3, h: 0.75, fontSize: 12, color: C.text2 });
});
card(s, 0.6, 4.65, 6.0, 1.85, C.background2);
txt(s, "Why two levels", { x: 0.85, y: 4.8, w: 5.5, h: 0.35, fontSize: 14, bold: true });
txt(s, "An outlier library in a good study is noise to remove; a study where every library is weak cannot be rescued by removing samples, only tested for influence.", { x: 0.85, y: 5.2, w: 5.5, h: 1.2, fontSize: 12, color: C.text2 });
s.addTable([
  [th("Comparison"), th("Excluded"), th("n"), th("Core CREs LPS way"), th("DARs")],
  [td("5xFAD X04+"), td("SRR28875806, -807 (TSS 4)"), td("2 v 2"), td("70% → 58% (n.s.)", { bold: true }), td("8/4 → 12/6")],
  [td("5xFAD CD11c−"), td("SRR33388155 (FRiP 0.05)"), td("2 v 3"), td("75% → 65%", { bold: true }), td("3/0 → 3/0")],
  [td("CD11c+, Sgsh KO"), td("none"), td("—"), td("same"), td("same")],
], { x: 7.0, y: 1.6, w: 5.7, colW: [1.25, 1.75, 0.6, 1.2, 0.9], rowH: 0.5, border: { type: "solid", pt: 0.5, color: "D5DAE1" }, valign: "middle", margin: [0, 0.05, 0, 0.05], fontFace: "Arial", fontSize: 11 });
card(s, 7.0, 4.0, 5.7, 2.5, "FDEFE7");
txt(s, "What it changed", { x: 7.25, y: 4.15, w: 5.2, h: 0.35, fontSize: 14, bold: true, color: C.accent2 });
txt(s, [
  { text: "The weak bulk-5xFAD shift was partly an artefact of the failed libraries.", options: { bullet: true, breakLine: true } },
  { text: "CD11c−'s near-null is real: still 3 DARs without the failed sample.", options: { bullet: true, breakLine: true } },
  { text: "Per-CRE results (CD11c+, Sgsh KO) are untouched.", options: { bullet: true } },
], { x: 7.25, y: 4.55, w: 5.2, h: 1.85, fontSize: 12, paraSpaceAfter: 6 });
notes(s, "Rule file: config/microglia_sample_exclusions.tsv, read by scripts/run_microglia_repressor_cre.sh before DESeq2 (each comparison folder records samples_used.tsv and excluded_samples.tsv). The X04+ DAR count before exclusion was 8 up / 4 down. No human sample fails. Old results: archive/superseded_with_qc_failed_samples_20261103/. TOBIAS footprints were not re-run, so footprint calls for these two comparisons still pool all libraries.");

// =====================================================================
pres.addSection({ title: "Objective 1 · repressors" });
s = content("Objective 1 · repressors", "OBJECTIVE 1 · REPRESSOR FOOTPRINTS", "Repressor footprint changes mostly track chromatin accessibility");
const mech = ["A region closes", "Tn5 cuts fall at the site and in its flanks", "TOBIAS scores a weaker footprint, whatever the repressor does"];
mech.forEach((m, i) => {
  const y = 1.7 + i * 1.45;
  card(s, 0.6, y, 4.6, 1.0, i === 2 ? C.text1 : C.background2);
  txt(s, m, { x: 0.85, y: y + 0.1, w: 4.1, h: 0.8, fontSize: 15, bold: true, valign: "middle", color: i === 2 ? C.background1 : C.text1 });
  if (i < 2) arrow(s, 2.9, y + 1.05, 0, 0.35);
});
txt(s, "156 / 156", { x: 5.9, y: 1.6, w: 6.8, h: 1.1, fontSize: 60, bold: true, color: C.accent1 });
txt(s, "motif × comparison cells where peaks that lose a footprint are less accessible than peaks that keep it. At peaks that do not close, footprints are gained more often than lost.", { x: 5.9, y: 2.75, w: 6.8, h: 1.0, fontSize: 15 });
card(s, 5.9, 4.1, 6.8, 2.4, C.background2);
txt(s, [
  { text: "Direction summary (19 Oct): ", options: { bold: true } },
  { text: "repressor footprints fall in aged-mouse LPS and 5xFAD, and rise in human IFN-β.", options: { breakLine: true } },
  { text: " ", options: { breakLine: true, fontSize: 8 } },
  { text: "Decision: ", options: { bold: true } },
  { text: "find CREs by accessibility first (DARs), then test which motifs they carry. Footprints are kept as a second layer, not as the selector." },
], { x: 6.15, y: 4.3, w: 6.3, h: 2.1, fontSize: 14 });
notes(s, "A footprint is scored against the accessible flanks, so a closing region loses its footprint whatever the bound factor does. That is why footprint loss cannot locate de-repressed CREs. ATF3 (AP-1) behaves the same way.");

s = content("Objective 1 · repressors", "OBJECTIVE 1 · FOOTPRINT INCREASE / DECREASE CREs", "Footprint-change CREs overlap within a study, rarely across");
s.addChart(pres.charts.BAR, [{ name: "Median Jaccard", labels: ["Within one study", "LPS vs LPS, across studies", "LPS vs disease", "Other pairs"], values: [0.189, 0.064, 0.038, 0.025] }], chartOpts({
  x: 0.6, y: 1.55, w: 6.3, h: 4.9, barDir: "bar", chartColors: [HEX.accent1], showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0.00",
  showLegend: false, showTitle: true, title: "Overlap of same-direction footprint-change CREs (median over 21 motifs)", valAxisMinVal: 0, valAxisMaxVal: 0.25, valAxisLabelFormatCode: "0.00",
  catAxisOrientation: "maxMin",
}));
card(s, 7.3, 1.55, 5.4, 2.3, C.background2);
txt(s, "Opposite-direction share of the overlap", { x: 7.55, y: 1.7, w: 4.9, h: 0.35, fontSize: 14, bold: true });
txt(s, [
  { text: "20% within a study", options: { bullet: true, breakLine: true } },
  { text: "27% between LPS studies", options: { bullet: true, breakLine: true } },
  { text: "38% between LPS and disease, close to chance", options: { bullet: true } },
], { x: 7.55, y: 2.1, w: 4.9, h: 1.6, fontSize: 13, paraSpaceAfter: 6 });
card(s, 7.3, 4.1, 5.4, 2.35, C.background2);
txt(s, "Genes near footprint-change CREs", { x: 7.55, y: 4.25, w: 4.9, h: 0.35, fontSize: 14, bold: true });
txt(s, "93 of 924 motif × comparison × gene-set tests are BH < 0.05; 83 of them are inflammation sets near footprint-increase CREs, led by EHF (15), KLF4 (11), KLF2 (10), PATZ1 (9) and LXR (7).", { x: 7.55, y: 4.65, w: 4.9, h: 1.7, fontSize: 13, color: C.text2 });
notes(s, "This follows the PI's wording for objective 2: per condition, CREs where a repressor footprint increases or decreases, then overlap across conditions. Within-study overlap is driven by shared samples and batch, so cross-condition overlap is a weak filter. Files: summary_mouse/footprint_overlap/, footprint_overlap_pairwise_mouse.tsv, footprint_gene_function_mouse.tsv.");

s = content("Objective 1 · repressors", "OBJECTIVE 1 · MOTIF ENRICHMENT IN DARs (19 OCT)", "The 19 Oct ranking: significant, but mostly small odds ratios");
const rk = [
  ["1", "LXR (NR1H2/3)", "1", "Transrepresses NF-κB / AP-1 targets", "5 / 5"],
  ["2", "NR4A1", "1", "Transrepresses NF-κB; motif shared by NR4A1/2/3", "3 / 5"],
  ["3", "GR (NR3C1)", "1", "Classic transrepressor; site shared with MR/PR/AR", "3 / 5"],
  ["4", "GFI1", "1", "Obligate repressor; short motif", "3 / 5"],
  ["5", "ATF3", "2", "AP-1 site, also bound by FOS/JUN", "5 / 5"],
  ["6", "KLF4", "2", "Context-dependent; SP/KLF site", "5 / 5"],
  ["7", "KLF2", "2", "Quiescence factor; SP/KLF site", "5 / 5"],
  ["8", "NFIL3", "2", "Site shared with PAR bZIP activators", "5 / 5"],
  ["9", "BACH1/2 (NFE2L2 site)", "2", "BACH represses where NRF2 activates", "4 / 5"],
  ["10", "NFKB2 (p52)", "2", "p52 dimers repress; RelA binds the same site", "4 / 5"],
];
s.addTable([[th("#"), th("Repressor"), th("Specificity tier"), th("Why it counts, and the catch"), th("q < 0.05 in")]].concat(
  rk.map((r) => [td(r[0], { align: "center" }), td(r[1], { bold: true }), td(r[2], { align: "center" }), td(r[3]), td(r[4], { align: "center" })])),
  { x: 0.6, y: 1.5, w: 7.9, colW: [0.4, 2.1, 1.2, 3.2, 1.0], rowH: 0.43, border: { type: "solid", pt: 0.5, color: "D5DAE1" }, valign: "middle", margin: [0, 0.06, 0, 0.06], fontFace: "Arial" });
card(s, 8.85, 1.5, 3.85, 4.75, C.background2);
txt(s, "How to read it", { x: 9.1, y: 1.7, w: 3.4, h: 0.35, fontSize: 15, bold: true });
txt(s, [
  { text: "Mantel–Haenszel OR, opened DARs vs all stable peaks, stratified by GC × promoter.", options: { bullet: true, breakLine: true } },
  { text: "The 5 comparisons: GSE201815 LPS (FAIL library), GSE208346 3 mo and 14 mo, 5xFAD CD11c+, Sgsh KO. LPS and disease mixed; MIA_LPS was not in the group.", options: { bullet: true, breakLine: true } },
  { text: "Effect sizes are small: LXR OR 1.25–1.48, NR4A1 1.12–1.44, GFI1 0.97–1.41. Significance came from sets of 460–2,475 DARs.", options: { bullet: true } },
], { x: 9.1, y: 2.15, w: 3.4, h: 4.0, fontSize: 13, paraSpaceAfter: 6 });
txt(s, "Read \"q < 0.05 in\" as \"detectable\", not as \"strong\". The 2×2 test in the next section shows the small effects hold under every set and background.", { x: 0.6, y: 6.35, w: 12.1, h: 0.5, fontSize: 12, color: C.accent2, bold: true });
notes(s, "Ranking from scripts/rank_repressor_cres.py, summary_mouse/repressor_ranked_mouse.tsv. LXR is reported once because NR1H2 and NR1H3 motifs give identical results (same half-site). BACH1/2 are not yet in the curated repressor list; their site overlaps the AP-1 core.");

// =====================================================================
pres.addSection({ title: "Objective 2 · LPS marker CREs" });
s = content("Objective 2 · LPS marker CREs", "OBJECTIVE 2 · DEFINING MARKER CREs", "Marker CREs are defined from five acute LPS comparisons only");
card(s, 0.6, 1.55, 3.6, 2.1, C.background2);
txt(s, "GSE201815", { x: 0.85, y: 1.7, w: 3.1, h: 0.35, fontSize: 15, bold: true });
txt(s, "Male, 8–10 wk. One LPS i.p. injection, harvested 18 h later.\n· LPS vs saline\n· MIA offspring: LPS vs saline", { x: 0.85, y: 2.08, w: 3.1, h: 1.5, fontSize: 12, color: C.text2 });
card(s, 4.45, 1.55, 3.6, 2.1, C.background2);
txt(s, "GSE208346", { x: 4.7, y: 1.7, w: 3.1, h: 0.35, fontSize: 15, bold: true });
txt(s, "Female. 0.5 mg/kg LPS i.p., harvested 2 h later.\n· injected at 3 mo\n· injected at 14 mo\n· injected at 24 mo", { x: 4.7, y: 2.08, w: 3.1, h: 1.5, fontSize: 12, color: C.text2 });
card(s, 0.6, 3.9, 7.45, 1.25, C.text1);
txt(s, [
  { text: "Tier 1 (core): ", options: { bold: true } },
  { text: "significant in all 4 comparisons under 24 mo, with the same sign at 24 mo." },
], { x: 0.85, y: 4.0, w: 7.0, h: 1.05, fontSize: 15, color: C.background1, valign: "middle" });
card(s, 0.6, 5.35, 7.45, 1.15, C.background2);
txt(s, [
  { text: "Tier 2 (supplementary): ", options: { bold: true } },
  { text: "significant in both studies, or in at least 2 comparisons." },
], { x: 0.85, y: 5.45, w: 7.0, h: 0.95, fontSize: 15, valign: "middle" });
s.addChart(pres.charts.BAR, [
  { name: "Opened by LPS", labels: ["Tier 1", "Tier 2"], values: [211, 969] },
  { name: "Closed by LPS", labels: ["Tier 1", "Tier 2"], values: [10, 97] },
], chartOpts({
  x: 8.35, y: 1.55, w: 4.35, h: 4.95, barDir: "col", barGrouping: "clustered", chartColors: [HEX.accent1, HEX.accent2],
  showValue: true, dataLabelPosition: "outEnd", showLegend: true, legendPos: "b", showTitle: true, title: "Marker CREs per tier", valAxisMinVal: 0, valAxisMaxVal: 1100, valAxisMajorUnit: 200,
}));
txt(s, "DESeq2 padj < 0.05 (|log2FC| > 0.5 tested). No disease data used. 2 h vs 18 h are different time points of the acute response, which likely keeps the core set small.", { x: 0.6, y: 6.6, w: 12.1, h: 0.35, fontSize: 10, color: C.text2 });
notes(s, "Ages are age at injection, not exposure length. 24 mo is kept but only for sign because it has only 11 DARs. The selection rules are written as # header lines into every marker TSV. Files: summary_mouse/inflammation_markers/lps_tier1_CREs_mouse.tsv and lps_tier2_CREs_mouse.tsv.");

s = content("Objective 2 · LPS marker CREs", "OBJECTIVE 2 · WHAT THE CORE CREs CONTAIN", "Core opened CREs are AP-1 / C/EBP elements near NF-κB genes");
const mot = [["FOSL1", 12.0, 0], ["JUN", 11.1, 0], ["FOSL2", 9.9, 0], ["FOS", 9.6, 0], ["JUNB", 9.2, 0], ["ATF3", 0, 8.8], ["JUND", 8.3, 0], ["CEBPB", 3.1, 0], ["NFE2L2 / BACH", 0, 2.1], ["NFIL3", 0, 1.9], ["KLF4", 0, 1.7], ["REL", 1.7, 0], ["STAT1", 1.7, 0], ["KLF2", 0, 1.6], ["RELA", 1.6, 0]];
s.addChart(pres.charts.BAR, [
  { name: "Activator motif", labels: mot.map((m) => m[0]), values: mot.map((m) => m[1]) },
  { name: "Curated repressor motif", labels: mot.map((m) => m[0]), values: mot.map((m) => m[2]) },
], chartOpts({
  x: 0.6, y: 1.5, w: 6.4, h: 5.1, barDir: "bar", barGrouping: "stacked", chartColors: [HEX.accent3, HEX.accent1],
  showValue: true, dataLabelPosition: "inEnd", dataLabelFormatCode: "0.0;;;", dataLabelColor: HEX.lt1, catAxisOrientation: "maxMin",
  showLegend: true, legendPos: "b", showTitle: true, title: "Odds ratio vs matched background, tier-1 opened CREs (all BH < 0.05)", valAxisMinVal: 0, valAxisMaxVal: 13, catAxisLabelFontSize: 11,
}));
const mc = [
  ["Genes", "TNFα signalling via NF-κB: 26 of 192 tier-1 genes (OR 9.4, BH 1e-12), e.g. Nfkbia, Tlr2, Il1a, Socs3, Zc3h12a."],
  ["Closed CREs", "MEF2C motif enriched (OR 2.4, tier 1+2). Near homeostatic genes Gpr34, Sall1, Slc1a3."],
  ["LXR, NR4A1: OR ≈ 1.1", "Not enriched in the core set. GFI1 (OR 1.4) and GR (1.65) are borderline (BH 0.05–0.1). The 2×2 test (next slide) shows why."],
];
mc.forEach((c, i) => {
  const y = 1.5 + i * 1.72;
  card(s, 7.35, y, 5.35, 1.55, i === 2 ? "FDEFE7" : C.background2);
  txt(s, c[0], { x: 7.6, y: y + 0.12, w: 4.9, h: 0.35, fontSize: 14, bold: true, color: i === 2 ? C.accent2 : C.text1 });
  txt(s, c[1], { x: 7.6, y: y + 0.5, w: 4.9, h: 1.0, fontSize: 12, color: C.text2 });
});
txt(s, "Gene = nearest protein-coding TSS to the CRE midpoint (a proxy). Gene background = nearest genes of the 3,854 matched background CREs (2,748 genes, marker genes removed); matched at CRE level, not gene level.", { x: 0.6, y: 6.62, w: 12.1, h: 0.35, fontSize: 10, color: C.text2 });
notes(s, "Background: 3,854 LPS-stable CREs matched on GC, promoter overlap and baseMean. Motif sites are sequence-based TOBIAS sites (p < 1e-4). NFE2L2 is a curated repressor because BACH1/2 bind its site (Kobayashi 2016 shows NRF2 itself represses Il6/Il1b). ATF3 appears twice in the motif list (two matrices); the higher OR is shown.");

s = content("Objective 2 · LPS marker CREs", "OBJECTIVE 1 × 2 · SET × BACKGROUND TEST", "2×2 test: LXR and NR4A1 were weak in every set and background");
const X = (v) => td(v, { align: "center", bold: v.endsWith("*"), color: v.endsWith("*") ? C.text1 : C.text2 });
const g2 = [
  ["LXR (NR1H3)", "1.34*", "1.25*", "1.21*", "1.24*", "1.09", "1.12"],
  ["NR4A1", "1.16", "1.23", "1.05", "1.18", "1.22", "1.10"],
  ["GFI1", "1.21", "1.16", "1.24*", "1.18", "1.47", "1.59*"],
  ["GR (NR3C1)", "1.11", "1.26", "1.21", "1.22", "1.28", "1.68*"],
  ["ATF3", "4.95*", "5.40*", "6.49*", "7.23*", "8.18*", "6.97*"],
  ["NFE2L2 / BACH", "1.94*", "1.98*", "2.29*", "2.27*", "1.66*", "1.77*"],
  ["NFIL3", "1.46*", "1.50*", "1.52*", "1.50*", "1.66*", "2.07*"],
  ["FOSL1 (AP-1)", "6.21*", "6.65*", "7.82*", "8.84*", "10.31*", "10.81*"],
];
const hdr2 = (t) => ({ text: t, options: { bold: true, color: C.background1, fill: { color: C.text1 }, fontSize: 11, align: "center" } });
s.addTable([
  [hdr2("Motif"), hdr2("DARs 3 mo\nGC×prom"), hdr2("DARs 3 mo\n+ baseMean"), hdr2("DARs 14 mo\nGC×prom"), hdr2("DARs 14 mo\n+ baseMean"), hdr2("Core set\nGC×prom"), hdr2("Core set\n+ baseMean")],
].concat(g2.map((r) => [td(r[0], { bold: true })].concat(r.slice(1).map(X)))),
  { x: 0.6, y: 1.5, w: 7.9, colW: [1.9, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0], rowH: [0.55, 0.42, 0.42, 0.42, 0.42, 0.42, 0.42, 0.42, 0.42], border: { type: "solid", pt: 0.5, color: "D5DAE1" }, valign: "middle", margin: [0, 0.05, 0, 0.05], fontFace: "Arial" });
txt(s, "Odds ratio, set vs stable CREs matched 3:1; * = BH < 0.05. Sets: 650 (3 mo) and 880 (14 mo) opened DARs; 211 core CREs. One CRE universe and one motif-site source for all cells.", { x: 0.6, y: 5.55, w: 7.9, h: 0.6, fontSize: 10, color: C.text2 });
card(s, 8.85, 1.5, 3.85, 4.95, C.background2);
txt(s, "What changed between 19 and 25 Oct", { x: 9.1, y: 1.7, w: 3.4, h: 0.6, fontSize: 15, bold: true });
txt(s, [
  { text: "LXR and NR4A1: OR 0.9–1.3 in all 10 cells (GSE201815 included). Neither set nor background removed them; the effect was always small, made significant on 19 Oct by large DAR sets.", options: { bullet: true, breakLine: true } },
  { text: "GFI1 and GR: OR 1.5–1.7 in the core set, BH < 0.05 only with the baseMean background. Borderline, not removed.", options: { bullet: true, breakLine: true } },
  { text: "Adding baseMean moves ORs by ≤ 0.4, mostly upward.", options: { bullet: true, breakLine: true } },
  { text: "GR is strongest in GSE201815 DARs (1.7–2.1), the FAIL library.", options: { bullet: true } },
], { x: 9.1, y: 2.35, w: 3.4, h: 4.0, fontSize: 12, paraSpaceAfter: 6 });
notes(s, "scripts/explore_motif_set_background_2x2.py -> inflammation_markers/exploratory_20261028_2x2/motif_set_x_background_mouse.tsv (exploratory folder; existing tables unchanged). Two-sided Fisher on CREs carrying a TOBIAS site. GSE201815 LPS and MIA_LPS DAR columns are in the TSV: LXR 0.88-1.01, NR4A1 0.87-1.05, GFI1 0.98-1.16.");

// =====================================================================
pres.addSection({ title: "Objective 3 · disease" });
s = content("Objective 3 · disease", "OBJECTIVE 3 · CORE CREs IN MOUSE DISEASE", "Core LPS CREs reopen strongly in CD11c+, weakly elsewhere");
s.addImage({ path: FIGURE, x: 0.6, y: 1.45, w: 5.6, h: 5.29, altText: "Six-panel figure: scatter plots of LPS log2 fold change against disease log2 fold change for 5xFAD X04+, 5xFAD CD11c−, 5xFAD CD11c+, Sgsh KO and their mean, plus a bar chart of the fate of the 211 LPS-opened CREs in each model." });
txt(s, "How to read it", { x: 6.6, y: 1.5, w: 6.1, h: 0.35, fontSize: 15, bold: true });
txt(s, "Each dot is a CRE. y = change after acute LPS; x = change in the disease model vs its own control. Blue = opened by LPS, orange = closed by LPS, grey = matched LPS-stable background. Solid = padj < 0.05 in the disease comparison.", { x: 6.6, y: 1.9, w: 6.1, h: 1.25, fontSize: 12, color: C.text2 });
s.addTable([
  [th("Model (age)"), th("Open, sig."), th("Open, n.s."), th("Closed"), th("No peak"), th("MWU P")],
  [td("5xFAD X04+ (10 mo)"), td("0"), td("43"), td("31"), td("137"), td("0.04")],
  [td("5xFAD CD11c− (~20 wk)"), td("0"), td("89"), td("48"), td("74"), td("1e-4")],
  [td("5xFAD CD11c+ (~20 wk)", { bold: true }), td("94", { bold: true }), td("72"), td("1"), td("44"), td("4e-92")],
  [td("Sgsh KO (4 mo)"), td("18"), td("120"), td("8"), td("65"), td("5e-61")],
], { x: 6.6, y: 3.3, w: 6.1, colW: [2.1, 0.85, 0.85, 0.7, 0.75, 0.85], rowH: 0.36, border: { type: "solid", pt: 0.5, color: "D5DAE1" }, valign: "middle", margin: [0, 0.05, 0, 0.05], fontFace: "Arial" });
txt(s, "Denominator here and in the figure: all 211 core opened CREs (CD11c+ 94/211 = 45%). The direction slide uses CREs detected in each study (94/167 = 56%). QC-failed samples excluded (X04+ 2 vs 2, CD11c− 2 vs 3): direction only, no per-CRE evidence.", { x: 6.6, y: 5.2, w: 6.1, h: 1.2, fontSize: 12, color: C.accent2, bold: true });
notes(s, "Figure: summary_mouse/inflammation_markers/disease_mapping/plots/figure_lps_vs_disease_mouse.pdf, with a full caption in figure_lps_vs_disease_caption_mouse.txt. MWU = one-sided Mann-Whitney test, LPS-opened vs background, on the disease axis. Before excluding QC-failed samples X04+ was 83 / 35 / 93, P 6e-17 and CD11c− 96 / 32 / 83, P 5e-12 (archive/superseded_with_qc_failed_samples_20261103/). The mean-of-4 panel E is dominated by CD11c+ (see the CD11c+ slide).");

// --- added 3 Nov 2026: scientific reading of the figure, panel by panel ---
s = content("Objective 3 · disease", "OBJECTIVE 3 · READING THE FIGURE", "Reopening sits in the CD11c+ state and recurs without amyloid");
txt(s, "The y-axis separates groups by construction (they were selected on LPS); the result is the horizontal shift of blue vs grey.", { x: 0.6, y: 1.45, w: 12.1, h: 0.35, fontSize: 13, color: C.text2, italic: true });
[
  ["A, B · bulk 5xFAD", "X04+ 10 mo · CD11c− ~20 wk", "0 / 211", "significant; 58–65% shift the LPS way (background 52–55%)", "At most a small nudge (CD11c− P 2e-4; X04+ n.s.). Part of the earlier shift came from the QC-failed libraries."],
  ["C · 5xFAD CD11c+", "~20 wk, same mice as B", "ρ = 0.33", "LPS vs CD11c+ log2FC (P = 1e-5); 94/211 significant, 99% shift the LPS way", "The more LPS opens a CRE, the more CD11c+ opens it (other models ρ 0.15–0.20). With B: the opening sits in the DAM-like state."],
  ["D · Sgsh KO", "4 mo, lysosomal storage", "18 / 211", "significant with only 2 vs 2; 95% shift the LPS way", "No amyloid, yet the same CREs reopen: reuse is not specific to Alzheimer-type pathology."],
  ["F · fate", "all 4 models", "0", "LPS-opened CREs significantly closed in any disease model", "Concordance is one-sided. 33 CREs are never tested: candidates for acute-only elements."],
].forEach((c, i) => {
  const x = 0.6 + i * 3.1;
  card(s, x, 1.95, 2.85, 3.85, C.background2);
  txt(s, c[0], { x: x + 0.2, y: 2.1, w: 2.45, h: 0.32, fontSize: 14, bold: true });
  txt(s, c[1], { x: x + 0.2, y: 2.42, w: 2.45, h: 0.3, fontSize: 11, color: C.text2 });
  txt(s, c[2], { x: x + 0.2, y: 2.75, w: 2.45, h: 0.7, fontSize: 32, bold: true, color: i === 3 ? C.accent2 : C.accent1 });
  txt(s, c[3], { x: x + 0.2, y: 3.45, w: 2.45, h: 0.8, fontSize: 11, color: C.text2 });
  txt(s, c[4], { x: x + 0.2, y: 4.3, w: 2.45, h: 1.4, fontSize: 12, bold: true });
});
card(s, 0.6, 6.0, 12.1, 0.75, C.text1);
txt(s, "Acute-activation CREs are reopened in chronic disease, strongly in disease-associated microglia and lysosomal storage, weakly in bulk 5xFAD, and never reversed.", { x: 0.85, y: 6.0, w: 11.6, h: 0.75, fontSize: 14, bold: true, color: C.background1, valign: "middle" });
notes(s, "Spearman rho between mean LPS log2FC and disease log2FC over detected tier-1 opened CREs: X04+ 0.18 (P 0.1, n 74), CD11c− 0.20 (P 0.02, n 137), CD11c+ 0.33 (P 1e-5, n 167), Sgsh KO 0.15 (P 0.06, n 146); computed 3 Nov from tier1_in_disease_mouse.tsv after QC exclusions, not yet in the pipeline outputs. opposite_sig = 0 in every disease column. Caveat for C: CD11c+ is compared with all WT microglia, so part of the signal is cell state (see the CD11c+ slide). Not shown here: LPS-like CREs are only 26% (CD11c+) and 19% (Sgsh KO) of disease-opened DARs (reverse-view slide).");

const SHARED15 = [["Tlr2", 4.40, 1.52], ["Ets2", 4.30, 2.25], ["Runx1", 3.73, 3.71], ["Gpcpd1", 3.50, 2.31], ["Chst14", 2.67, 2.29], ["Tomm20", 2.56, 2.30], ["Pdpn", 2.53, 2.54], ["Dcp1a", 2.36, 1.82], ["Fgr", 2.28, 1.76], ["Trcg1", 2.23, 2.04], ["Raf1", 2.17, 2.22], ["Parp11", 2.11, 2.10], ["Rab20", 2.08, 1.63], ["Samsn1", 2.05, 2.64], ["Gpr157", 1.72, 1.95]];
s = content("Objective 3 · disease", "OBJECTIVE 3 · SHARED CORE", "15 core CREs reopen significantly in both CD11c+ and Sgsh KO");
s.addChart(pres.charts.BAR, [
  { name: "5xFAD CD11c+ (~20 wk)", labels: SHARED15.map((r) => r[0]), values: SHARED15.map((r) => r[1]) },
  { name: "Sgsh KO (4 mo)", labels: SHARED15.map((r) => r[0]), values: SHARED15.map((r) => r[2]) },
], chartOpts({
  x: 0.6, y: 1.5, w: 6.9, h: 5.2, barDir: "bar", barGrouping: "clustered", chartColors: [HEX.accent1, HEX.accent4],
  showValue: false, showLegend: true, legendPos: "b", catAxisOrientation: "maxMin", catAxisLabelFontSize: 11,
  showTitle: true, title: "Disease vs control log2FC (padj < 0.05 in both), by nearest gene", valAxisMinVal: 0, valAxisMaxVal: 5, valAxisMajorUnit: 1,
}));
[
  ["Two unrelated insults, one CRE set", "Amyloid plaques (5xFAD) and heparan sulfate storage (Sgsh KO, MPS IIIA) reopen the same elements as acute LPS."],
  ["What the nearest genes suggest", "Innate sensing and signalling (Tlr2, Fgr, Raf1, Samsn1), phagosome and membrane (Rab20, Pdpn), activation TFs (Runx1, Ets2)."],
  ["Limits", "Nearest gene is not a confirmed target. Sgsh KO is 2 vs 2 at ~11M reads. CD11c+ mixes state with disease."],
].forEach((r, i) => {
  const y = 1.55 + i * 1.75;
  card(s, 7.9, y, 4.8, 1.55, i === 2 ? "FDEFE7" : C.background2);
  txt(s, r[0], { x: 8.1, y: y + 0.12, w: 4.4, h: 0.35, fontSize: 14, bold: true, color: i === 2 ? C.accent2 : C.text1 });
  txt(s, r[1], { x: 8.1, y: y + 0.5, w: 4.4, h: 1.0, fontSize: 12, color: C.text2 });
});
notes(s, "From disease_mapping/tier1_in_disease_mouse.tsv: tier-1 opened CREs with class same_sig in both GSE296025_5xFAD_CD11cpos and GSE278447_SgshKO (15 of 211). Sorted by CD11c+ log2FC. These are the best candidates for follow-up: robust in acute LPS (all 4 core comparisons) and in two independent chronic models.");

s = content("Objective 3 · disease", "OBJECTIVE 3 · DIRECTION OF CHANGE", "Two models shift strongly, CD11c− weakly, X04+ not significantly");
s.addChart(pres.charts.BAR, [
  { name: "Core LPS-opened CREs", labels: ["5xFAD X04+ (10 mo)", "5xFAD CD11c− (~20 wk)", "5xFAD CD11c+ (~20 wk)", "Sgsh KO (4 mo)"], values: [58.1, 65.0, 99.4, 94.5] },
  { name: "Matched background", labels: ["5xFAD X04+ (10 mo)", "5xFAD CD11c− (~20 wk)", "5xFAD CD11c+ (~20 wk)", "Sgsh KO (4 mo)"], values: [52.5, 54.7, 45.4, 44.1] },
], chartOpts({
  x: 0.6, y: 1.5, w: 7.4, h: 5.1, barDir: "col", barGrouping: "clustered", chartColors: [HEX.accent1, HEX.accent3],
  showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0\"%\"", showLegend: true, legendPos: "b",
  showTitle: true, title: "% of detected CREs that shift in the LPS direction", valAxisMinVal: 0, valAxisMaxVal: 110, valAxisMajorUnit: 20, catAxisLabelFontSize: 11,
}));
s.addTable([
  [th("Model"), th("Detected"), th("Sig. / detected"), th("Sig. / 211")],
  [td("X04+ (2 vs 2)"), td("74"), td("0"), td("0")],
  [td("CD11c− (2 vs 3)"), td("137"), td("0"), td("0")],
  [td("CD11c+", { bold: true }), td("167"), td("94 (56%)", { bold: true }), td("94 (45%)")],
  [td("Sgsh KO"), td("146"), td("18 (12%)"), td("18 (9%)")],
], { x: 8.4, y: 1.6, w: 4.3, colW: [1.3, 0.9, 1.1, 1.0], rowH: 0.4, border: { type: "solid", pt: 0.5, color: "D5DAE1" }, valign: "middle", margin: [0, 0.06, 0, 0.06], fontFace: "Arial" });
card(s, 8.4, 3.85, 4.3, 2.6, C.background2);
txt(s, [
  { text: "After QC exclusion, CD11c− still leans the LPS way (Fisher P 0.02) but X04+ does not (P 0.35); CD11c± also share one WT control.", options: { bullet: true, breakLine: true } },
  { text: "Per-CRE evidence: CD11c+ and Sgsh KO only.", options: { bullet: true, breakLine: true } },
  { text: "The 10 LPS-closed core CREs show no significant shift (all P > 0.1).", options: { bullet: true } },
], { x: 8.6, y: 4.0, w: 3.9, h: 2.35, fontSize: 12, paraSpaceAfter: 5 });
notes(s, "From disease_mapping/tier1_in_disease_summary_mouse.tsv. Fisher P (markers vs background, same direction), after QC exclusions: X04+ 0.35, CD11c- 0.02, CD11c+ 6e-54, Sgsh 7e-38 (before exclusion X04+ 2e-10 at 70% vs 41%, CD11c- 3e-6 at 75%). X04+ at 2 vs 2 tests only 74 CREs because DESeq2 independent filtering leaves many peaks with padj NA. Denominator here = CREs detected (tested) in the disease study. With all 211 as the denominator: CD11c+ 79%, Sgsh 65%, CD11c− 42%, X04+ 20%.");

// --- added 3 Nov 2026: robustness without GSE201815 ---
s = content("Objective 3 · disease", "OBJECTIVE 3 · ROBUSTNESS", "The disease result does not depend on GSE201815");
const RB = ["5xFAD X04+", "5xFAD CD11c−", "5xFAD CD11c+", "Sgsh KO"];
s.addChart(pres.charts.BAR, [
  { name: "tier1 (5 LPS comparisons, 211)", labels: RB, values: [58.1, 65.0, 99.4, 94.5] },
  { name: "Added without GSE201815 (272)", labels: RB, values: [48.2, 63.1, 90.2, 73.2] },
  { name: "Matched background", labels: RB, values: [52.5, 54.7, 45.4, 44.1] },
], chartOpts({
  x: 0.6, y: 1.5, w: 7.4, h: 5.1, barDir: "col", barGrouping: "clustered", chartColors: [HEX.accent1, HEX.accent4, HEX.accent3],
  showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0\"%\"", showLegend: true, legendPos: "b",
  showTitle: true, title: "% of detected opened CREs that shift in the LPS direction", valAxisMinVal: 0, valAxisMaxVal: 110, valAxisMajorUnit: 20, catAxisLabelFontSize: 11,
}));
txt(s, "The test", { x: 8.4, y: 1.55, w: 4.3, h: 0.35, fontSize: 15, bold: true });
txt(s, "Rebuild the core from GSE208346 alone (3 and 14 mo significant, 24 mo same sign): 483 opened CREs. tier1 is inside it by construction, so the test is the 272 that only GSE201815 had removed.", { x: 8.4, y: 1.95, w: 4.3, h: 1.6, fontSize: 12, color: C.text2 });
s.addTable([
  [th("Significant, same way"), th("tier1"), th("Added")],
  [td("5xFAD CD11c+"), td("94 (56%)", { bold: true }), td("77 (36%)", { bold: true })],
  [td("Sgsh KO"), td("18 (12%)"), td("1 (1%)")],
  [td("X04+, CD11c−"), td("0"), td("0")],
], { x: 8.4, y: 3.65, w: 4.3, colW: [1.9, 1.2, 1.2], rowH: 0.38, border: { type: "solid", pt: 0.5, color: "D5DAE1" }, valign: "middle", margin: [0, 0.06, 0, 0.06], fontFace: "Arial" });
card(s, 8.4, 5.35, 4.3, 1.25, C.background2);
txt(s, "GSE201815 is a stricter filter, not the source of the signal: it keeps the CREs that reopen most in disease.", { x: 8.6, y: 5.45, w: 3.9, h: 1.05, fontSize: 12, bold: true, valign: "middle" });
notes(s, "scripts/robustness_core_without_GSE201815.py -> summary_mouse/inflammation_markers/robustness_without_GSE201815/ (core_set_comparison_mouse.tsv and .png). Same mapping and background as disease_mapping; the background is stable in all 5 LPS comparisons, so it is slightly conservative. Mann-Whitney BH for added: CD11c+ 3e-73, Sgsh 7e-19, CD11c- 1e-5, X04+ 0.66.");

s = content("Objective 3 · disease", "OBJECTIVE 3 · REVERSE VIEW", "Most of what disease opens is not LPS-responsive");
const rv = [["Core LPS (tier 1)", 3.8, 3.9], ["Supplementary LPS (tier 2)", 13.8, 8.9], ["Other LPS change, same way", 8.4, 5.9], ["LPS change, opposite way", 0.1, 0], ["Accessible, no LPS change", 50.3, 71.3], ["No peak in LPS data", 23.7, 10.0]];
const rvCol = [HEX.accent1, "6FA3E6", "B9D2F2", HEX.accent2, HEX.accent3, "D9D8D3"];
s.addChart(pres.charts.BAR, rv.map((r) => ({ name: r[0], labels: ["CD11c+ (2,475 opened)", "Sgsh KO (460 opened)"], values: [r[1], r[2]] })), chartOpts({
  x: 0.6, y: 1.5, w: 7.2, h: 3.9, barDir: "bar", barGrouping: "percentStacked", chartColors: rvCol,
  showValue: true, dataLabelPosition: "ctr", dataLabelFormatCode: "[<5]\"\";0\"%\"", showLegend: true, legendPos: "b", catAxisOrientation: "maxMin",
  showTitle: true, title: "What disease-opened regions do after acute LPS", valAxisLabelFormatCode: "0%",
}));
txt(s, "LPS-like: 26% of all 2,475 CD11c+ opened DARs, or 34% of the 1,889 that have a peak in the LPS data; Sgsh KO 19% (21%). X04+ and CD11c− have under 20 DARs.", { x: 0.6, y: 5.55, w: 7.2, h: 0.8, fontSize: 13, bold: true, color: C.text1 });
txt(s, "CD11c+ opened DARs (2,475) by LPS behaviour", { x: 8.2, y: 1.5, w: 4.5, h: 0.35, fontSize: 14, bold: true });
[
  ["Shared, LPS same way (643)", "tier 1 94 + tier 2 341 + other 208. C/EBP and AP-1, OR ~6"],
  ["Accessible, no LPS change (1,244)", "Weaker AP-1 and C/EBP (OR ~3), plus MITF/TFE, MEF2C, EGR"],
  ["No peak in the LPS data (586)", "C/EBP strongest (OR 4.3–4.7), AP-1, EGR2"],
  ["LPS opposite way (2)", "Too few to test"],
].forEach((r, i) => {
  const y = 1.95 + i * 1.08;
  card(s, 8.2, y, 4.5, 0.95, C.background2);
  txt(s, r[0], { x: 8.4, y: y + 0.08, w: 4.1, h: 0.32, fontSize: 13, bold: true });
  txt(s, r[1], { x: 8.4, y: y + 0.42, w: 4.1, h: 0.5, fontSize: 11, color: C.text2 });
});
txt(s, "643 + 1,244 + 586 + 2 = 2,475. Motif ORs vs matched background; IRF/STAT is not enriched in the shared set. LPS-only (505) is counted on the LPS side, not here.", { x: 8.2, y: 6.3, w: 4.5, h: 0.6, fontSize: 10, color: C.text2 });
notes(s, "disease_mapping/disease_DARs_vs_LPS_mouse.tsv and exploratory_20261025/three_way_motifs_mouse.tsv. Sgsh KO disease-only regions are 70% promoter and carry KLF/SP GC-rich motifs.");

s = content("Objective 3 · disease", "OBJECTIVE 3 · MISSING VALUES", "Missing values: no called peak, or a peak too weak to test");
s.addChart(pres.charts.BAR, [
  { name: "No peak in the disease study", labels: ["5xFAD X04+", "5xFAD CD11c−", "5xFAD CD11c+", "Sgsh KO"], values: [42, 41, 41, 46] },
  { name: "Peak not tested (count filter or padj NA)", labels: ["5xFAD X04+", "5xFAD CD11c−", "5xFAD CD11c+", "Sgsh KO"], values: [95, 33, 3, 19] },
], chartOpts({
  x: 0.6, y: 1.5, w: 7.0, h: 5.0, barDir: "col", barGrouping: "stacked", chartColors: [HEX.accent3, "D9D8D3"],
  showValue: true, dataLabelPosition: "ctr", dataLabelFormatCode: "0;;;", showLegend: true, legendPos: "b",
  showTitle: true, title: "Core LPS-opened CREs with no disease log2FC (of 211)", valAxisMinVal: 0, valAxisMaxVal: 140, valAxisMajorUnit: 20,
}));
txt(s, "33", { x: 8.0, y: 1.5, w: 4.7, h: 1.0, fontSize: 60, bold: true, color: C.accent1 });
txt(s, "core opened CREs have no test in any disease comparison. In the one passing library (CD11c+), 32 have no called peak; in X04+ and Sgsh KO, 16 and 7 are low-count peaks.", { x: 8.0, y: 2.55, w: 4.7, h: 1.4, fontSize: 14 });
card(s, 8.0, 4.1, 4.7, 2.4, "FDEFE7");
txt(s, "Not yet a conclusion", { x: 8.25, y: 4.25, w: 4.2, h: 0.35, fontSize: 14, bold: true, color: C.accent2 });
txt(s, "They are candidates for acute-only CREs (low baseline, strong LPS induction). No called peak is not zero reads; counting reads at the 33 coordinates in CD11c+ decides it.", { x: 8.25, y: 4.65, w: 4.2, h: 1.75, fontSize: 13, color: C.text2 });
notes(s, "Count filter: >= 10 reads in at least as many samples as the smaller group; padj NA = DESeq2 independent filtering (most of X04+ at 2 vs 2 after QC exclusion). CREs missing in more models have lower LPS baseMean and higher LPS log2FC.");

s = content("Objective 3 · disease", "OBJECTIVE 3 · IRF8 KNOCKOUT", "Irf8 knockout also opens the core CREs: the set is not LPS-specific");
[
  ["GSE266421 Irf8 KO", "P9 + P14 pooled", "93%", "103 significant, 1 opposite"],
  ["GSE231401 Irf8 KO", "3 mo", "92%", "112 significant, 2 opposite"],
].forEach((r, i) => {
  const x = 0.6 + i * 3.25;
  card(s, x, 1.55, 3.0, 3.3, C.background2);
  txt(s, r[0], { x: x + 0.25, y: 1.75, w: 2.5, h: 0.35, fontSize: 14, bold: true });
  txt(s, r[1], { x: x + 0.25, y: 2.1, w: 2.5, h: 0.3, fontSize: 12, color: C.text2 });
  txt(s, r[2], { x: x + 0.25, y: 2.55, w: 2.5, h: 1.0, fontSize: 54, bold: true, color: C.accent1 });
  txt(s, "of detected core CREs shift the LPS way (background 38–44%)", { x: x + 0.25, y: 3.55, w: 2.5, h: 0.7, fontSize: 12, color: C.text2 });
  txt(s, r[3], { x: x + 0.25, y: 4.3, w: 2.5, h: 0.4, fontSize: 12, bold: true });
});
card(s, 7.3, 1.55, 5.4, 3.3, "FDEFE7");
txt(s, "How to read it", { x: 7.55, y: 1.75, w: 4.9, h: 0.35, fontSize: 15, bold: true, color: C.accent2 });
txt(s, [
  { text: "Not a control: Irf8 loss is itself inflammation-related.", options: { bullet: true, breakLine: true } },
  { text: "More significant CREs than CD11c+ (103, 112 vs 94) is power, not a bigger effect: 8,594 and 4,941 opened DARs vs 2,475.", options: { bullet: true, breakLine: true } },
  { text: "P9/P14 Irf8 KO microglia have abnormal identity, so \"loss of the homeostatic programme\" fits as well as \"another activation state\".", options: { bullet: true } },
], { x: 7.55, y: 2.15, w: 4.9, h: 2.65, fontSize: 12, paraSpaceAfter: 5 });
txt(s, "So we call it an acute-activation CRE set, not an LPS module. Which part is LPS-specific needs a non-inflammatory perturbation; we have none yet. GSE266421 Irf8 KO also has weak replicate agreement (rho 0.38).", { x: 0.6, y: 5.2, w: 12.1, h: 0.9, fontSize: 13, color: C.text2 });
notes(s, "Exploratory only, in inflammation_markers/exploratory_20261025/. The 25 Oct deck called Irf8 KO a non-inflammatory control; that framing was wrong and is corrected here.");

s = content("Objective 3 · disease", "OBJECTIVE 3 · HOW TO READ CD11c+", "CD11c+ is a state, so its comparison mixes state with disease");
card(s, 0.6, 1.6, 3.0, 1.0, C.text1);
txt(s, "5xFAD mouse, ~20 wk", { x: 0.6, y: 1.6, w: 3.0, h: 1.0, fontSize: 14, bold: true, color: C.background1, align: "center", valign: "middle" });
card(s, 0.6, 4.6, 3.0, 1.0, C.text1);
txt(s, "WT littermate", { x: 0.6, y: 4.6, w: 3.0, h: 1.0, fontSize: 14, bold: true, color: C.background1, align: "center", valign: "middle" });
card(s, 4.4, 1.0 + 0.6, 2.6, 0.9, C.accent1);
txt(s, "CD11c+ (DAM-like)", { x: 4.4, y: 1.6, w: 2.6, h: 0.9, fontSize: 13, bold: true, color: C.background1, align: "center", valign: "middle" });
card(s, 4.4, 2.8, 2.6, 0.9, C.background2);
txt(s, "CD11c− (homeostatic-like)", { x: 4.4, y: 2.8, w: 2.6, h: 0.9, fontSize: 13, bold: true, align: "center", valign: "middle" });
card(s, 4.4, 4.65, 2.6, 0.9, C.background2);
txt(s, "All microglia (control)", { x: 4.4, y: 4.65, w: 2.6, h: 0.9, fontSize: 13, bold: true, align: "center", valign: "middle" });
arrow(s, 3.6, 2.05, 0.8, 0);
arrow(s, 3.6, 2.3, 0.8, 0.95);
arrow(s, 3.6, 5.1, 0.8, 0);
txt(s, "sorted", { x: 3.65, y: 1.7, w: 0.8, h: 0.3, fontSize: 11, color: C.text2 });
txt(s, [
  { text: "Current: ", options: { bold: true } },
  { text: "CD11c+ vs WT and CD11c− vs WT share one control." },
], { x: 0.6, y: 6.0, w: 6.4, h: 0.6, fontSize: 13 });
txt(s, "Proposed (needs your OK)", { x: 7.5, y: 1.6, w: 5.2, h: 0.35, fontSize: 15, bold: true, color: C.accent2 });
txt(s, [
  { text: "Relabel the panel as a DAM-state comparison, with the sorting caveat in the caption.", options: { bullet: true, breakLine: true } },
  { text: "Drop CD11c+ from the mean-of-4 panel: 94 of its 97 significant CREs come from CD11c+.", options: { bullet: true, breakLine: true } },
  { text: "Treat CD11c+ and CD11c− as dependent, because they share the WT control.", options: { bullet: true, breakLine: true } },
  { text: "Add 5xFAD CD11c+ vs 5xFAD CD11c−: same mice, same genotype, so only the state differs.", options: { bullet: true, breakLine: true } },
  { text: "Check the sort gating: macrophages and dendritic cells also express CD11c.", options: { bullet: true } },
], { x: 7.5, y: 2.05, w: 5.2, h: 4.5, fontSize: 13, paraSpaceAfter: 8 });
notes(s, "GSE296025 (Ardura 2025): female 5xFAD, early stage. Control = 5xFAD-negative (WT) untreated microglia. Most CD11c+ signal (2,475 DARs vs 3 for CD11c-) probably reflects selecting the DAM subpopulation.");

s = content("Objective 3 · disease", "WHERE WE STAND", "What the data support, and what remains untested");
const cols = [
  ["Supported", C.accent1, ["A reproducible core of acute-activation CREs: AP-1 / C/EBP elements near TNFα/NF-κB genes.", "Per-CRE reopening in CD11c+ (DAM state; 94/211) and Sgsh KO (18/211; no amyloid); none opposite; holds without GSE201815.", "The set is not LPS-specific: Irf8 KO opens it too."]],
  ["Suggestive", C.accent5, ["Weak group-level shift in CD11c− (2 vs 3); none in X04+ (2 vs 2) after QC exclusion.", "33 acute-only CREs with no called peak in CD11c+.", "ATF3, NFE2L2/BACH, NFIL3 sites in opened CREs; they share activator sites."]],
  ["Unresolved or untested", C.accent3, ["Repressor activity: three approaches, none decisive; occupancy (CUT&RUN / ChIP) and RNA (GSE175578) needed.", "Chronic inflammation (GSE270935, GSE302858).", "Human postmortem brain, and other brain cell types."]],
];
cols.forEach((c, i) => {
  const x = 0.6 + i * 4.1;
  card(s, x, 1.55, 3.85, 4.0, C.background2);
  chip(s, x + 0.25, 1.8, 2.4, c[0], c[1], i === 1 || i === 2 ? C.text1 : C.background1);
  txt(s, c[2].map((t, j) => ({ text: t, options: { bullet: true, breakLine: j < c[2].length - 1 } })), { x: x + 0.25, y: 2.35, w: 3.35, h: 4.1, fontSize: 13, paraSpaceAfter: 10 });
});
notes(s, "No claim here says repressor loss causes disease.");

// =====================================================================
// LOGIC CHAINS
// =====================================================================
pres.addSection({ title: "Logic chains" });
s = pres.addSlide({ masterName: "SECTION_DARK", sectionTitle: "Logic chains" });
s.addText("Logic chains of the project objectives", { placeholder: "title" });
s.addText("One overview, then one chain per objective: each step, what it found, and what it hands to the next step", { placeholder: "body" });
notes(s, "Colour key on every chain slide: solid blue = done, outlined = in progress, grey dashed = planned and agreed, orange dashed = my proposal, needs a decision.");

s = content("Logic chains", "LOGIC CHAIN · OVERVIEW", "Each objective hands its result to the next one");
const ov = [
  ["1 · Repressor changes", "Which repressors change activity across acute and chronic inflammation?", "Footprints, DAR motifs, set × background 2×2", "None decisive: footprints track accessibility; LXR/NR4A1 OR ≈ 1; GFI1/GR borderline", "progress", "Open branch: needs occupancy"],
  ["2 · Specific CREs (main line)", "Which CREs carry the change, and near which genes?", "Tiered LPS markers from 5 acute comparisons", "211 / 10 core activation CREs; AP-1 / C/EBP; TNFα/NF-κB genes", "progress", "The core CRE set"],
  ["3 · Disease and human", "Do disease states use these CREs? Does human brain?", "Map core CREs onto mouse disease; human analysed on hg38", "Per-CRE reuse in CD11c+ and Sgsh KO, also without GSE201815; bulk 5xFAD weak or none; human brain not started", "progress", "Disease-relevant CREs"],
  ["4 · Other cell types", "Is the response specific to microglia?", "Same pipeline on neurons, oligodendrocytes, astrocytes", "Not started", "planned", "—"],
];
ov.forEach((o, i) => {
  const x = 0.6 + i * 3.13;
  const w = 2.8;
  card(s, x, 1.5, w, 0.75, C.text1);
  txt(s, o[0], { x: x + 0.12, y: 1.5, w: w - 0.24, h: 0.75, fontSize: 14, bold: true, color: C.background1, valign: "middle" });
  if (i < 3) arrow(s, x + w + 0.03, 1.875, 0.27, 0);
  [["QUESTION", o[1]], ["APPROACH", o[2]], ["RESULT SO FAR", o[3]]].forEach((r, j) => {
    const y = 2.45 + j * 1.25;
    card(s, x, y, w, 1.1, C.background2);
    txt(s, r[0], { x: x + 0.12, y: y + 0.08, w: w - 0.24, h: 0.25, fontSize: 10, bold: true, color: C.accent1 });
    txt(s, r[1], { x: x + 0.12, y: y + 0.33, w: w - 0.24, h: 0.75, fontSize: 12 });
  });
  const st = STATUS[o[4]];
  card(s, x, 6.2, w, 0.55, st.fill, st.line);
  txt(s, "Hands on: " + o[5], { x: x + 0.12, y: 6.2, w: w - 0.24, h: 0.55, fontSize: 11, bold: true, color: st.head, valign: "middle" });
});
notes(s, "Read left to right: each objective's output is the next one's input. Objective 3 runs mouse and human separately; human is never scored with mouse coordinates.");

s = content("Logic chains", "LOGIC CHAIN · OBJECTIVE 1 (OPEN BRANCH)", "Repressors: three indirect tests, none decisive; occupancy next");
const o1a = [
  ["done", "TOBIAS footprints per repressor motif", "Fall in aged-mouse LPS and 5xFAD; rise in human IFN-β."],
  ["done", "Are footprint changes independent of accessibility?", "No: coupled in 156 / 156 cells, so footprints cannot select CREs."],
  ["done", "Accessibility first: motif enrichment in DARs", "LXR, NR4A1, GFI1 significant but OR 1.1–1.5; ATF3, NFE2L2 larger."],
  ["done", "Set × background 2×2 test", "LXR / NR4A1 OR 0.9–1.3 in every cell; GFI1, GR borderline; ATF3, NFE2L2, NFIL3 share bZIP sites."],
];
const o1b = [
  ["proposed", "AP-1-conditioned enrichment; add BACH1/2 to curation", "Separates repressor sites from the AP-1 core they overlap."],
  ["planned", "Repressor RNA in acute LPS (GSE175578)", "Is the repressor itself expressed and changed?"],
  ["planned", "Chronic inflammation: repeated LPS, cuprizone", "Acute vs chronic, the comparison objective 1 asks for."],
  ["proposed", "Direct occupancy: CUT&RUN / ChIP", "The only test that shows binding is lost."],
];
function snake(sl, rowA, rowB) {
  const w = 2.65, g = 0.5, h = 0.95;
  rowA.forEach((r, i) => {
    const x = 0.6 + i * (w + g);
    step(sl, x, 1.55, w, h, r[0], r[1], r[2]);
    if (i < rowA.length - 1) arrow(sl, x + w + 0.05, 1.55 + h / 2, g - 0.1, 0);
  });
  const xEnd = 0.6 + (rowA.length - 1) * (w + g) + w / 2;
  arrow(sl, xEnd, 3.55, 0, 0.45);
  rowB.forEach((r, i) => {
    const x = 0.6 + (rowA.length - 1 - i) * (w + g);
    step(sl, x, 4.1, w, h, r[0], r[1], r[2]);
    if (i < rowB.length - 1) arrow(sl, x - g + 0.05, 4.1 + h / 2, g - 0.1, 0, true);
  });
}
snake(s, o1a, o1b);
legend(s, 6.55, ["done", "progress", "planned", "proposed"]);
notes(s, "Top row left to right, bottom row right to left. The switch at step 2 is the key decision of objective 1.");

s = content("Logic chains", "LOGIC CHAIN · OBJECTIVE 2", "Specific CREs: from DARs to a tiered marker set and its genes");
snake(s, [
  ["done", "DESeq2 DARs in each acute LPS comparison", "11–1,885 opened per comparison; 24 mo is nearly flat."],
  ["done", "Tier rules across 5 comparisons, no disease data", "Core 211 opened / 10 closed; supplementary 969 / 97."],
  ["done", "Motif content vs matched background", "AP-1 (OR 8–12), C/EBP, NF-κB, STAT; MEF2C in closed CREs."],
  ["done", "Nearest protein-coding genes", "TNFα/NF-κB set OR 9.4; homeostatic genes near closed CREs."],
], [
  ["done", "Footprint increase / decrease CREs per repressor", "Overlap is study-specific (Jaccard 0.19 within vs 0.06 across)."],
  ["done", "Rebuild core set without the failed GSE201815 libraries", "Disease result holds: 272 added CREs reopen in CD11c+ (90%) and Sgsh KO (73%)."],
  ["proposed", "Link CREs to genes with RNA, not just distance", "Nearest gene is a proxy; RNA would confirm targets."],
  ["planned", "Hand the core set to objective 3", "Done for mouse disease; chronic LPS next."],
]);
legend(s, 6.55, ["done", "progress", "planned", "proposed"]);
notes(s, "Objective 2 follows the PI's wording: DARs, then motif enrichment, then nearest genes, with the footprint increase/decrease selection as a parallel route.");

s = content("Logic chains", "LOGIC CHAIN · OBJECTIVE 3", "Disease and human brain: two separate branches, one per genome");
txt(s, "MOUSE (mm10)", { x: 0.6, y: 1.45, w: 3, h: 0.3, fontSize: 12, bold: true, color: C.accent1 });
const m3 = [
  ["done", "Map core CREs onto 4 mouse disease comparisons", "Per-CRE: CD11c+ 94, Sgsh 18 of 211; bulk 5xFAD weak or none."],
  ["done", "Reverse view: what disease opens", "26% of CD11c+ (34% of those with an LPS peak); Sgsh 19%."],
  ["progress", "Fix inputs: failed samples excluded (done); CD11c+ vs CD11c− (to do)", "X04+ now shows no significant shift; CD11c+ vs CD11c− isolates the DAM state."],
  ["planned", "Score chronic inflammation with the core set", "GSE270935 repeated LPS; GSE302858 cuprizone."],
];
const h3 = [
  ["done", "Human iPSC-microglia, own analysis", "IFN-β 190 DARs; IFN-γ inflated by technical replicates."],
  ["planned", "Human postmortem AD snATAC", "Candidates GSE147672, GSE272082; microglia pseudobulk."],
  ["proposed", "Define human signatures from human data", "No mouse coordinates on hg38."],
  ["proposed", "Compare species at motif and gene level", "Shared motifs and genes, not shared CREs."],
];
function row(sl, items, y) {
  const w = 2.65, g = 0.5, h = 0.95;
  items.forEach((r, i) => {
    const x = 0.6 + i * (w + g);
    step(sl, x, y, w, h, r[0], r[1], r[2]);
    if (i < items.length - 1) arrow(sl, x + w + 0.05, y + h / 2, g - 0.1, 0);
  });
}
row(s, m3, 1.8);
txt(s, "HUMAN (hg38), kept separate", { x: 0.6, y: 3.95, w: 4, h: 0.3, fontSize: 12, bold: true, color: C.accent1 });
row(s, h3, 4.3);
legend(s, 6.55, ["done", "progress", "planned", "proposed"]);
notes(s, "The branches meet only at the level of motifs and genes. This replaces the 25 Oct plan to lift tier 1 to hg38.");

s = content("Logic chains", "LOGIC CHAIN · OBJECTIVE 4", "Other cell types: what has to be in place, and data we already hold");
row(s, [
  ["progress", "Fix the CRE set and repressor list (objectives 2–3)", "Core CREs fixed; repressor list awaits RNA and AP-1 conditioning."],
  ["proposed", "Use cell types already in our data", "GSE278447 NeuN+ and Olig2+ nuclei; GSE271652 ACSA-2+ astrocytes."],
  ["planned", "Run the same pipeline per cell type", "DARs, motif enrichment, core-CRE scoring."],
  ["planned", "Is the activation CRE set microglia-specific?", "Do neurons, oligodendrocytes or astrocytes open the same CREs?"],
], 1.8);
card(s, 0.6, 4.3, 12.1, 1.9, C.background2);
txt(s, "Why it waits", { x: 0.85, y: 4.45, w: 11.6, h: 0.35, fontSize: 15, bold: true });
txt(s, "Running other cell types before the microglial CRE set and repressor list are settled would multiply the open questions. The two existing datasets let us start cheaply once objectives 2–3 are fixed. GSE278447 was already split into microglia, NeuN+ and Olig2+ conditions during the 20 Oct audit.", { x: 0.85, y: 4.85, w: 11.6, h: 1.25, fontSize: 13, color: C.text2 });
legend(s, 6.55, ["done", "progress", "planned", "proposed"]);
notes(s, "GSE271652 was excluded from the microglia analysis because it is astrocyte-enriched; that makes it useful here.");

// =====================================================================
pres.addSection({ title: "Next steps" });
s = content("Next steps", "DECISIONS AND NEXT STEPS", "Four decisions, then the next two weeks");
const dec = [
  ["Main line", "Present the acute-activation CRE set as the main result, and repressors as an open branch that needs occupancy data?"],
  ["CD11c+ framing", "Keep CD11c+ as a DAM-state comparison, drop it from the mean, and add CD11c+ vs CD11c−?"],
  ["QC rule", "Keep the two-level exclusion rule (drop FAIL samples if ≥ 2 replicates remain; keep GSE201815 whole, with the robustness check)?"],
  ["Chronic data", "Process GSE270935 (single vs repeated LPS) and GSE302858 (cuprizone) next?"],
];
dec.forEach((d, i) => {
  const y = 1.55 + i * 1.25;
  circleNum(s, 0.6, y + 0.1, 0.5, String(i + 1), C.accent2);
  txt(s, d[0], { x: 1.3, y, w: 5.4, h: 0.35, fontSize: 15, bold: true });
  txt(s, d[1], { x: 1.3, y: y + 0.38, w: 5.4, h: 0.8, fontSize: 13, color: C.text2 });
});
card(s, 7.2, 1.55, 5.5, 4.95, C.background2);
txt(s, "Next two weeks", { x: 7.45, y: 1.75, w: 5.0, h: 0.35, fontSize: 15, bold: true });
txt(s, [
  { text: "Count reads at the 33 acute-only CREs in CD11c+.", options: { bullet: true, breakLine: true } },
  { text: "Repressors: AP-1-conditioned motif test; add BACH1/2 to the curation.", options: { bullet: true, breakLine: true } },
  { text: "Repressor RNA check in GSE175578.", options: { bullet: true, breakLine: true } },
  { text: "Fix the fastp -f 16 trim before any new footprinting.", options: { bullet: true, breakLine: true } },
  { text: "Look up sex for GSE266421 and GSE278447.", options: { bullet: true, breakLine: true } },
  { text: "Then: chronic datasets, and choose the human postmortem dataset.", options: { bullet: true } },
], { x: 7.45, y: 2.2, w: 5.0, h: 4.2, fontSize: 13, paraSpaceAfter: 8 });
notes(s, "All tables are under deliverables/microglia_repressor_loss_CREs/. The single file to look at first is summary_mouse/inflammation_markers/disease_mapping/tier1_in_disease_mouse.tsv.");

(async () => {
  await pres.writeFile({ fileName: OUT });
  await applyTheme(OUT, THEME);
  console.log("wrote", OUT);
})();
