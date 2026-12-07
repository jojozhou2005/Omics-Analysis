#!/usr/bin/env python3
"""Write README.md files explaining every folder of deliverables/microglia_repressor_loss_CREs.

Dataset READMEs are built from config/microglia_comparisons.tsv and each comparison's
deseq2_summary.txt, so rerun this after the pipeline:

Usage: write_deliverable_readmes.py <comparisons.tsv>
"""

import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from microglia_config import DB, SPECIES, da_dir, load_comparisons, summary_dir  # noqa: E402
from summarize_dar_motif_enrichment import GROUPS, MIN_OPENED, Q  # noqa: E402
import build_inflammation_marker_cres as markers  # noqa: E402

# One paragraph per study: what was done. Add one when a dataset is added.
STUDY = {
    "GSE122768": "Bone-marrow chimeras (Shemer et al. 2018): irradiated WT mice given CD45.1 bone marrow at 6 wk; 9 months later "
                 "LPS (2.5 mg/kg, 12 h) or untreated. Host microglia (CD45.2) and graft-derived macrophages (CD45.1) sorted from the same "
                 "animal. Only host microglia are analysed at CRE level: LPS 1-3 vs untreated 4-6 pooled into groups (3 vs 3) and paired "
                 "with the companion RNA-seq GSE122766 (CD45.2, same design).",
    "GSE227605": "Ercc1 delta/- accelerated-aging mice ('primed' microglia) vs WT littermates at 6 and 12 weeks; whole-brain microglia, "
                 "C57BL/6J x FVB background. Companion RNA-seq GSE227606 (n = 4 per group) is in rna_expression/.",
    "GSE201815": "Adult male mice whose mothers were injected with saline or poly(I:C) during pregnancy "
                 "(maternal immune activation, MIA) were given LPS or saline in adulthood; microglia were sorted "
                 "for ATAC. Two comparisons: LPS vs saline in control offspring, and LPS vs saline in MIA offspring.",
    "GSE208346": "Mice aged 3, 14 and 24 months were injected with LPS or PBS; microglia ATAC. Shows how the "
                 "acute LPS chromatin response changes with age.",
    "GSE296025": "Female 5xFAD (amyloid) mice at an early disease stage. Microglia were sorted into CD11c+ "
                 "(plaque-associated, disease-associated) and CD11c- (homeostatic-like) and each compared with "
                 "microglia from non-transgenic littermates (Ardura-Fabregat et al. 2025).",
    "GSE266421": "Two designs in one GEO series: 5xFAD vs WT microglia at 10 months (Methoxy-X04 sorted), and "
                 "Irf8 knockout vs WT microglia from postnatal pups (P9/P14).",
    "GSE231401": "Irf8 knockout vs WT microglia at 3 months, untreated. IRF8 is a core microglia identity factor.",
    "GSE278447": "Sgsh knockout (mucopolysaccharidosis IIIA, a lysosomal storage disease) vs WT at 4 months; "
                 "single-end ATAC. GEO pooled microglia with NeuN+ and Olig2+ nuclei; only the microglia samples "
                 "are used here (fixed 2026-10-20).",
    "GSE220041": "HDAC3 microglia knockout (Cx3cr1-CreER; tamoxifen at 8 wk) vs WT, sham vs transient focal cerebral "
                 "ischemia (tFCI, 60-min MCAO) 30 days after tamoxifen; CD45int CD11b+ microglia sorted from the ipsilateral "
                 "hemisphere 3 days after surgery (Liu et al. 2024 Sci Adv). Two comparisons: miKO vs WT after stroke, and stroke "
                 "vs sham with genotypes pooled (4 vs 6). The GEO labels of the ATAC sham samples look swapped, so every contrast "
                 "that needs the sham genotype was withdrawn on 2026-11-08 (archive/superseded_GSE220041_sham_label_swap_20261108/). "
                 "Matched RNA-seq (GSE220042, same SuperSeries GSE220043, n = 3 "
                 "per group) is in rna_expression/ and paired with the ATAC in rna_vs_atac/.",
    "GSE206479": "Human microglia made in a dish from WTC11 iPSCs and H1 ESCs, resting vs IFN-beta for 6 h. "
                 "Cell line is modelled as a batch term in DESeq2.",
    "GSE309354": "Human iPSC-derived microglia (A18945 line, LRRK2 wild-type and knockout), untreated vs "
                 "IFN-gamma for 24 h. 10x single-nucleus multiome; ATAC fragments aggregated per library "
                 "(pseudobulk). Genotype is modelled as a batch term.",
}
CAVEATS = {
    "GSE122768": "Host-microglia BAMs were rebuilt on 2026-11-08 (deleted in the 2026-10-21 cleanup). The older 1-vs-1 rows "
                 "(single_pair, cre_level=no) are kept in the config but are not analysed here. The pooled contrast has no TOBIAS run of its own.",
    "GSE227605": "5 of 8 ATAC libraries FAIL the strict QC floor (consensus FRiP < 0.1), leaving 1 vs 1 (6 wk) and 0 vs 1 (12 wk), so both ATAC contrasts are DROPPED (2026-12-06) and are not analysed; older outputs used all libraries. PE 2x41 bp reads. "
                 "Sex is not stated on GEO. RNA sample Ercc_mic_12w_wt_5_6 looks like a pooled library (about twice the depth).",
    "GSE231401": "Only 2 vs 2. RNA pairing uses GSE231403 (same SuperSeries GSE231406): WT_3m controls for IRF8KO vs IRF8KO_3m, n = 4 each.",
    "GSE201815": "Most runs FAIL the strict QC floor (consensus FRiP < 0.1). Since 2026-12-06 only passing runs are used: CON 3 vs 2 "
                 "and MIA 3 vs 3 GSMs (was 5 vs 7 and 6 vs 5). Outputs made before 2026-12-06 (marker CREs, motif enrichment, RNA "
                 "pairing, footprints) still include the failed libraries."" Strict QC rule (2026-12-06): FAIL libraries (reads < 10M, consensus FRiP < 0.1, TSS < 5) are never used (config/microglia_sample_exclusions.tsv).",
    "GSE208346": "Only 2 vs 2 mice per age. 24 months has too few opened DARs for motif enrichment.",
    "GSE296025": "Age (~20 wk) is read from the paper's Fig. 3a timeline, not stated in text or GEO. "
                 "Under the strict rule (2026-12-06; consensus FRiP and TSS 5) SRR33388155 passes, so CD11c- is 3 vs 3 again; "
                 "it was excluded under the 2026-11-03 rule (own-peak FRiP 0.05). CD11c- has almost no DARs either way.",
    "GSE266421": "RNA pairing: IRF8KO with GSE266422 (P9 + P14, age as batch term); 5xFAD with GSE231403 5xFAD_9m vs WT_9m (same lab, "
                 "different SuperSeries; bulk microglia at 9 mo vs Methoxy-X04+ ATAC at 10 mo). IRF8KO pools P9 and P14 pups (age-confounded). 5xFAD is 2 vs 2 after excluding QC-failed "
                 "SRR28875806 and SRR28875807 (config/microglia_sample_exclusions.tsv); its p-value distribution shows no "
                 "signal (pi0 = 1), so it is not used as evidence.",
    "GSE278447": "Only 2 vs 2; single-end reads. Category changed disease -> genetic on 2026-12-03 (PI: do not use Sgsh KO as a "
                 "disease model until the literature supports it); it is no longer in the disease mapping or the "
                 "mouse_inflammatory group (old outputs: archive/superseded_sgsh_as_disease_20261203/).",
    "GSE220041": "Strict QC (2026-12-06): 2 of 6 tFCI libraries FAIL (TSS < 5) and are excluded, so sham vs tFCI is 4 vs 4 and "
                 "miKO vs WT after stroke (1 miKO left) is DROPPED. The remaining tFCI libraries still have lower TSS (5-6) than sham "
                 "(9-13), so stroke and library quality remain partly confounded. Suspected sham label swap in GEO (GSM6783838/39 'WT_Sham' behave as miKO, GSM6783840/41 as WT; evidence in "
                 "the archive README). GEO deposits no sham rep1 for ATAC; batch 1 holds only tFCI rep1. miKO vs WT after stroke "
                 "has ~0 ATAC DARs, so only genome-wide trends are usable there. "
                 "ATAC time point is assumed to be 3 d (stated only for RNA-seq). RNA and ATAC are matched groups, not the same animals.",
    "GSE206479": "In vitro cells: age = differentiation time + donor age of the cell line. "
                 "Zero closed DARs, so closed_* statistics are empty.",
    "GSE309354": "In vitro cells. The 6 'replicates' per group look technical (near-identical on PCA), so "
                 "DESeq2 calls ~30% of peaks significant; treat its statistics as inflated.",
}

COLUMNS = {
    "peak_differential_accessibility.tsv": [
        ("peak_id", "peak coordinates chr:start-end"),
        ("baseMean", "mean normalised fragment count across samples"),
        ("log2FC", "log2 fold change, treatment vs control (positive = more open after treatment)"),
        ("lfcSE", "standard error of log2FC"),
        ("log2FC_shrunk", "log2FC shrunk toward 0 for low-count peaks (better for ranking)"),
        ("pvalue / padj", "test of |log2FC| > 0.5; padj = Benjamini-Hochberg. padj < 0.05 = DAR"),
    ],
    "motif_enrichment": [
        ("comparison, age", "which comparison and its age label"),
        ("motif_id, motif_name", "JASPAR motif"),
        ("curated_repressor", "True if the TF is on the curated repressor list"),
        ("opened_with_motif / opened_total", "opened DARs containing the motif / all opened DARs"),
        ("opened_fraction vs stable_fraction", "share of opened DARs vs unchanged peaks that contain the motif"),
        ("opened_OR_MH", "Mantel-Haenszel odds ratio, adjusted for GC content and promoter status. "
                         ">1 = motif enriched in opened DARs, <1 = depleted"),
        ("opened_p / opened_q", "significance; q = BH across motifs. Use q < 0.05"),
        ("closed_*", "same statistics for DARs that closed (empty when there are no closed DARs)"),
    ],
    "repressor_opened_CREs": [
        ("motif_id, motif_name", "the curated repressor motif found in the peak"),
        ("peak_id, chr, start, end", "the opened DAR"),
        ("log2FC, padj, baseMean", "its accessibility change (from DESeq2)"),
        ("gc, promoter", "GC fraction; True if within 2 kb of a TSS"),
        ("nearest_protein_coding_gene, distance_to_pc_TSS_bp", "nearest protein-coding gene and distance to its TSS"),
    ],
    "sites": [
        ("motif_match_score", "how well the site matches the motif"),
        ("control_footprint / treatment_footprint", "TOBIAS footprint score in each condition"),
        ("control_bound / treatment_bound", "TOBIAS bound call in each condition"),
        ("site_log2fc", "footprint change at the site"),
        ("binding_state", "lost_binding, gained_binding or retained_bound"),
        ("peak_log2FC, peak_padj, accessibility_class",
         "accessibility of the peak holding the site: accessibility_up / _down / _ns / not_tested"),
    ],
    "footprint_change_CREs": [
        ("footprint_direction", "increased (>=1 site gains binding, none lost), decreased (the reverse), or mixed"),
        ("n_sites_gained / lost / retained", "number of sites of each binding state in the peak"),
        ("max_gained_site_log2fc, min_lost_site_log2fc", "strongest footprint gain / loss in the peak"),
        ("peak_*, accessibility_class", "peak accessibility statistics (DESeq2)"),
        ("nearest_protein_coding_gene, distance_to_pc_TSS_bp", "nearest protein-coding gene and distance to its TSS"),
        ("inflammation_sets, aging_sets", "gene sets that contain that gene (MSigDB 2025.1 Hallmark / GO-BP, GenAge)"),
        ("nearest_any_gene, ...", "nearest gene of any type"),
    ],
}


def kv(path):
    out = {}
    if path.exists():
        for line in path.read_text().splitlines():
            key, _, value = line.partition("=")
            out[key] = value
    return out


def table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(lines)


def columns(key):
    return table(["Column", "Meaning"], [(f"`{c}`", m) for c, m in COLUMNS[key]])


def group_of(cid):
    return next((g for g, members in GROUPS.items() if cid in members), "")


def rna_section(folder):
    """RNA-seq paired with this ATAC dataset (scripts/run_rnaseq_deseq2.sh, scripts/compare_rna_atac.py), if any."""
    rna_root = DB / folder / "rna_expression"
    if not rna_root.exists():
        return ""
    rows = []
    for d in sorted(p for p in rna_root.iterdir() if p.is_dir()):
        s = kv(d / "deseq2_summary.txt")
        rows.append((f"`{d.name}`", f"{s.get('control', '')} → {s.get('treatment', '')}",
                     f"{s.get('n_control', '')} vs {s.get('n_treatment', '')}", s.get("design", ""),
                     s.get("padj_lt_0.05_up", ""), s.get("padj_lt_0.05_down", "")))
    return f"""## RNA-seq paired with this ATAC

Processed with nf-core/rnaseq 3.27.0 (STAR + Salmon, mm10 + GENCODE vM25; `rnaseq/`), then DESeq2 per contrast with
`scripts/run_rnaseq_deseq2.sh` (same count filter and |log2FC| > 0.5 test as the ATAC; ~batch + condition when the
GEO batch is usable). Samples and contrasts: `config/microglia_rnaseq_samples.tsv`, `config/microglia_rnaseq_comparisons.tsv`.

{table(["RNA comparison", "Control → treatment", "n", "Design", "Up genes", "Down genes"], rows)}

```
rna_expression/<rna comparison>/
  gene_differential_expression.tsv   DESeq2 per gene (gene_id, gene_name, baseMean, log2FC, lfcSE, log2FC_shrunk, pvalue, padj)
  deseq2_summary.txt, pca_vst.tsv/.pdf
rna_vs_atac/                          made by scripts/compare_rna_atac.py
  <atac comparison>_peak_gene_pairs.tsv   every ATAC peak + its nearest protein-coding gene's RNA result, pair_class
  <atac comparison>_gene_level.tsv        one row per gene: RNA result, # opened / closed DARs, promoter ATAC change
  rna_vs_atac_summary.tsv                 per contrast: Spearman rho, DAR+DEG direction concordance, gene-level Fisher tests
  rna_vs_atac_cross_matrix.tsv            rho for every RNA contrast x ATAC contrast pair
  rna_vs_atac_overview.png/.pdf           scatter per contrast + cross matrix
```

Peaks are linked to the nearest protein-coding TSS only (as elsewhere in the project), so a distal peak may
regulate a different gene. RNA and ATAC are matched conditions, not the same animals.

"""


def dataset_readme(folder, comps):
    study, species = comps[0]["study"], comps[0]["species"]
    rows = []
    for c in comps:
        s = kv(da_dir(c) / "deseq2_summary.txt")
        up = int(s.get("padj_lt_0.05_up", 0) or 0)
        down = s.get("padj_lt_0.05_down", "")
        group = group_of(c["comparison_id"])
        used = f"`{group}`" + ("" if up >= MIN_OPENED else f" (not used: < {MIN_OPENED} opened)") if group else "-"
        rows.append((f"`{c['comparison_id']}`", f"{c['control']} → {c['treatment']}",
                     f"{s.get('n_control', c['n_control'])} vs {s.get('n_treatment', c['n_treatment'])}"
                     + (" (QC exclusions)" if (da_dir(c) / "excluded_samples.tsv").exists() else ""),
                     c["age"], up, down, used))
    motifs = sorted(p.name for p in (DB / folder / "tobias_footprint").glob("*") if p.is_dir())
    caveat = CAVEATS.get(study)
    return f"""# {folder}

**Species:** {species} · **GEO:** [{study}](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={study})

{STUDY.get(study, comps[0]['note'])}

## Comparisons

{table(["Comparison", "Control → treatment", "n", "Age", "Opened DARs", "Closed DARs", "Summary group"], rows)}

Opened/closed DARs: peaks with padj < 0.05 for |log2FC| > 0.5.
{"Age details: " + "; ".join(dict.fromkeys(c["age_note"] for c in comps if c["age_note"])) + " " if any(c["age_note"] for c in comps) else ""}(age source: {"; ".join(dict.fromkeys(c["age_source"] for c in comps if c["age_source"]))}).
{f'''
**Caveats:** {caveat}
''' if caveat else ""}
## What's in this folder

```
accessibility/
  peak_counts.txt, .summary   fragments per peak per sample (featureCounts), over this study's peak set
  peaks.saf                   the peak set
  <comparison>/
    peak_differential_accessibility.tsv   DESeq2 result for every peak  <- start here for "what opened"
    deseq2_summary.txt                     design, samples, DAR counts
    pca_vst.tsv / .pdf                     sample PCA
    batches.tsv                            batch per sample (only when a batch term was used)
motif_enrichment/
  <comparison>_motif_enrichment.tsv        every motif: enriched or depleted in opened / closed DARs?
  <comparison>_repressor_opened_CREs.tsv   opened DARs that contain a curated repressor motif, with nearest gene
tobias_footprint/<motif>/                  footprint change per repressor motif ({len(motifs)} motifs); see note below
  <comparison>_sites.tsv                   every motif site bound in either condition
  <comparison>_footprint_change_CREs.tsv   peaks where the footprint increases or decreases after treatment
  <comparison>_binding_vs_accessibility.tsv  footprint state vs accessibility change, peak counts
```

`motif_enrichment/` asks which repressor motifs sit in opened DARs. `tobias_footprint/` asks, per repressor,
at which CREs its predicted footprint increases or decreases. Footprint changes largely follow accessibility
(decreased footprints sit mostly at closing peaks, increased at opening ones), so read `accessibility_class`
next to `footprint_direction`.

### accessibility/&lt;comparison&gt;/peak_differential_accessibility.tsv

{columns("peak_differential_accessibility.tsv")}

### motif_enrichment/&lt;comparison&gt;_motif_enrichment.tsv

Opened DARs are compared with unchanged peaks (padj ≥ 0.05) in strata of GC content x promoter.

{columns("motif_enrichment")}

### motif_enrichment/&lt;comparison&gt;_repressor_opened_CREs.tsv

One row per opened DAR x repressor motif it contains.

{columns("repressor_opened_CREs")}

### tobias_footprint/&lt;motif&gt;/&lt;comparison&gt;_sites.tsv

{columns("sites")}

### tobias_footprint/&lt;motif&gt;/&lt;comparison&gt;_footprint_change_CREs.tsv

One row per peak with a changed footprint; increased first, then decreased, then mixed, strongest change first.

{columns("footprint_change_CREs")}

{rna_section(folder)}`_binding_vs_accessibility.tsv`: rows = peak groups (lost_only, gained_only, retained_only, mixed, unbound),
columns = number of peaks whose accessibility went up / did not change / went down / was not tested; last line
is a Fisher test of lost_only vs retained_only for "accessibility up".
"""


def summary_readme(species, cfg):
    groups = {g: m for g, m in GROUPS.items() if all(c["species"] == species for c in cfg if c["comparison_id"] in m)}
    age = {c["comparison_id"]: c["age"] for c in cfg}
    grows = [(f"`{g}`", ", ".join(f"{m} ({age.get(m, '?')})" for m in members)) for g, members in groups.items()]
    ranked = ""
    if species == "mouse":
        ranked = f"""
### repressor_ranked_mouse.tsv — the main result (slide 5)

One row per candidate repressor in the `mouse_inflammatory` group (motif models of one factor merged).

{table(["Column", "Meaning"], [
    ("`rank`", "order: tier first, then conditions enriched, then CREs open in all conditions"),
    ("`tier`, `tier_reason`", "1 = transrepressor whose motif is not shared with a common activator; "
                              "2 = motif shared with activators of the same family; 3 = GC-rich motif, likely background"),
    ("`conditions_enriched` / `conditions_informative`", f"in how many usable comparisons the motif is enriched "
                                                         f"(OR > 1, q < {Q}) in opened DARs"),
    ("`CREs_open_4of4`, `_3plus`, `_2plus`", "CREs carrying the motif that opened in 4 / ≥3 / ≥2 comparisons"),
    ("`median_log2FC_3plus`", "median accessibility gain of those CREs"),
    ("`top_genes`", "nearest genes of the most recurrent CREs"),
    ("`conditions_ages`", "the comparisons used, with ages"),
])}

**Caveat (2026-12-03):** this ranking pools acute LPS and 5xFAD comparisons from different labs and uses
the |log2FC| > 0.5 threshold test. GSE278447 Sgsh KO was removed from the group (PI: not a disease model), so it
has 4 usable comparisons again. For unbiased per-contrast statistics and cross-contrast comparison on all CREs, use
`global_cre_differential/`.

### repressor_ranked_CREs_long_mouse.tsv

One row per repressor x CRE: the CRE (`cluster`), how many comparisons it opened in (`n_opened`), nearest gene,
and its log2FC in each comparison (column names carry the age).
"""
    return f"""# summary_{species}

Tables that combine the **{species}** comparisons. Human and mouse are never mixed. Per-comparison inputs are in
the dataset folders (`<GSE>_*/motif_enrichment/`).

## Groups

Comparisons are summarised within groups of similar experiments. A comparison counts ("informative") only if it
has ≥ {MIN_OPENED} opened DARs.

{table(["Group", "Comparisons (age)"], grows)}

## Files

| File | What it answers |
|---|---|
| [`study_table_{species}.tsv`](study_table_{species}.tsv) | **Start here.** One row per contrast: control group, exposure (dose / route / schedule / time to harvest), age, cell population, QC status, matched RNA-seq, CREs tested, opened / closed at FDR < 0.05 |
| [`global_cre_differential/`](global_cre_differential/README.md) | **All CREs, not only markers (2026-12-03).** Each contrast tested against its own control (DESeq2 Wald, no fold-change threshold, BH FDR); then contrasts compared on a global CRE universe: `contrast_stats` (n tested, p-value histogram, pi0, opened / closed), `global_cre_matrix`, `pairwise_contrasts` (rho, overlap OR, opposite-direction counts) |
| `repressor_consistency_{species}.tsv` | Which repressor motifs are enriched in opened DARs, in how many comparisons of each group? |
| `candidate_CREs_<group>.tsv` | Which opened CREs carry a consistently enriched repressor motif and recur across comparisons? |
{"| `repressor_ranked_mouse.tsv` | Ranked repressor candidates (main result) |" + chr(10) + "| `repressor_ranked_CREs_long_mouse.tsv` | The CREs behind each ranked repressor |" + chr(10) if species == "mouse" else ""}| `cre_summary_{species}.tsv` | TOBIAS, per motif x comparison: how many CREs gain / lose the footprint, and how their accessibility changes |
| `footprint_overlap/<motif>/cre_matrix_{species}.tsv` | Every CRE whose footprint changes in any comparison: direction in each comparison, nearest gene, inflammation / aging sets |
| `footprint_overlap_pairwise_{species}.tsv` | Per motif, direction and pair of comparisons: how many changed CREs are shared (same direction vs opposite direction, Jaccard) |
| `shared_summary_{species}.tsv`, `footprint_overlap/<motif>/shared_<group>_{{increased,decreased}}.tsv` | CREs whose footprint changes the same way in ≥ 2 comparisons of a group. tier1 = all comparisons, tier2 = never opposite, tier3 = opposite somewhere. Columns: `n_same_direction` / `n_opposite_direction` (comparisons with that footprint change / the reverse), `n_opened` / `n_closed` (of the same-direction ones, how many also opened / closed), `cluster` (merged CRE coordinates), nearest gene and its inflammation / aging sets, then per comparison `footprint_direction`, `footprint_log2fc` (strongest site change), `peak_log2FC` and `accessibility_class` |
| `footprint_gene_function_{species}.tsv` | Are genes near increased / decreased CREs enriched for inflammation or aging sets, vs other genes near CREs the motif binds? (Fisher, BH over the table) |
{"| [`inflammation_markers/`](inflammation_markers/README.md) | LPS marker CREs: peaks that open or close consistently across the 5 acute LPS comparisons |" + chr(10) if species == "mouse" else ""}| `tf_level/comparisons_{species}.tsv` | Inventory of every {species} comparison (incl. TOBIAS-only ones), with age |
| `tf_level/tf_binding_long_{species}.tsv` | TOBIAS genome-wide binding change per TF per comparison |
{"| `tf_level/single_pair_consistency_mouse.tsv` | For 1-vs-1 designs (GSE122768, GSE271652): in how many pairs binding went down |" + chr(10) if species == "mouse" else ""}
### repressor_consistency_{species}.tsv

One row per curated repressor motif; for each group: `<group>_informative` (usable comparisons),
`_informative_ages`, `_enriched` (OR > 1, q < {Q} in opened DARs), `_depleted` (OR < 1, q < {Q}), and
`_consistent` (enriched in ≥ 2/3 of usable comparisons, at least 2).

### candidate_CREs_&lt;group&gt;.tsv

One row per CRE (overlapping opened DARs merged across comparisons) that carries a consistent repressor motif
and opened in ≥ 2 comparisons. `n_opened` = comparisons it opened in, `opened_in` / `opened_in_age` = which ones,
`repressor_motifs` = motifs it carries, `mean_log2FC` and `<comparison>__log2FC` = accessibility gain.
Sorted by recurrence, then effect size.
{ranked}"""


def markers_readme(cfg):
    age = {c["comparison_id"]: c["age"] for c in cfg}
    comps = ", ".join(f"{c} ({age[c]} old)" for c in markers.MARKER_COMPARISONS)
    disease_list = ", ".join(f"{c['comparison_id']} ({c['age']})" for c in cfg
                             if c["species"] == "mouse" and c["category"] == "disease" and c["cre_level"] == "yes")
    timing = "\n".join(f"- **{c['study']}**: {c['age_note'].split('; dams')[0]}"
                       for c in {c["study"]: c for c in cfg if c["comparison_id"] in markers.MARKER_COMPARISONS}.values())
    return f"""# inflammation_markers (mouse)

**Question:** which CREs respond to inflammation reliably, independent of study and age? Markers are defined from
the acute LPS comparisons only: {comps}. No disease comparison is used, so disease data can be scored
against these markers later without circularity.

**Ages are the age of the mice at LPS injection, not the length of exposure.** "3month_LPS" means 3-month-old mice
given one LPS injection, harvested hours later. Every comparison is an acute response:

{timing}

Made by `scripts/build_inflammation_marker_cres.py config/microglia_comparisons.tsv`.

**Superseded for cross-condition comparison (PI, 2026-12-03).** The markers combine two LPS studies from
different labs (different dose, 2 h vs 18 h, sex, region), and the disease mapping only scores these 211 CREs.
Use `../global_cre_differential/` instead: every CRE detected in treatment or control, each study tested
against its own control, then compared. 2 h vs 18 h is a difference between labs, not an exposure-duration
effect, and neither is chronic. Sgsh KO is no longer mapped as a disease model.

## How a marker is called

1. Peaks of GSE201815 and GSE208346 are merged into common CREs (any overlap). In each comparison a CRE takes the
   DESeq2 result of its overlapping peak with the smallest p-value; if the study has no such peak it is NA.
2. Per comparison: `up` / `down` = padj < {markers.PADJ} (DESeq2 tests |log2FC| > 0.5), otherwise `ns`.
3. Tiers (shown for up; down is the mirror). No marker is significant in the opposite direction anywhere.
   - **tier1 (core)**: significant up in all 4 of {", ".join(markers.CORE_COMPARISONS)}, and log2FC > 0 in
     {markers.MARKER_COMPARISONS[4]} too. 24 mo is not required to be significant: it has only 11 up / 0 down DARs
     (n = 2 per group, weaker LPS response in aged microglia).
   - **tier2 (supplementary)**: not tier1, but passes one rule (column `rule`):
     `both_studies` = significant in ≥ 1 comparison of each study and log2FC > 0 in every tested comparison;
     `sig_2plus` = significant in ≥ 2 comparisons and log2FC > 0 in ≥ {markers.MIN_SAME} tested ones. Both need
     ≥ {markers.MIN_TESTED} comparisons tested. Most `sig_2plus` CREs are significant in GSE201815 only (one lab), and some
     have a non-significant opposite log2FC in one comparison.
4. **Background**: CREs tested in all 5 comparisons with padj > {markers.BG_PADJ} and |log2FC| < {markers.BG_LFC} everywhere,
   sampled {markers.BG_PER_MARKER} per tier1+2 marker within the same GC quintile x promoter x baseMean quintile.

Every TSV here starts with `#` lines that restate these criteria (first line: what the file is). Read with
`pandas.read_csv(path, sep="\\t", comment="#")` or `read.delim(path, comment.char = "#")` in R.

## Files

{table(["File", "What it is"], [
    ("`lps_tier1_CREs_mouse.tsv`", "Main table. tier1 (core) markers, both directions, in genomic order (chr1..chr19, chrX, start); "
                                   "the set mapped onto disease models"),
    ("`lps_tier2_CREs_mouse.tsv`", "tier2 (supplementary) markers, same columns"),
    ("`lps_background_CREs_mouse.tsv`", "Matched stable CREs, same columns; the comparison set for motif / gene / disease tests"),
    ("[`disease_mapping/`](#disease_mapping)", "tier1 markers in the mouse disease comparisons (below)"),
    ("[`robustness_without_GSE201815/`](#robustness_without_gse201815)", "the core set rebuilt without GSE201815 (QC-failed study), "
                                                                         "re-scored in disease (below)"),
    ("`lps_cre_matrix_mouse.tsv`", "Every merged CRE (marker or not): per-comparison log2FC / padj / call"),
    ("`lps_marker_summary_mouse.tsv`", "Number of markers per direction and tier, and how many are significant in each comparison"),
    ("`lps_marker_motifs_mouse.tsv`", "Per marker set (`tier1`, `tier1+2`) and curated repressor or inflammatory activator motif: fraction of markers vs background "
                                      "carrying it (TOBIAS motif sites), Fisher test, BH over the table"),
    ("`lps_marker_gene_sets_mouse.tsv`", "Per marker set (`tier1`, `tier1+2`): genes nearest to markers vs genes nearest to background CREs: inflammation / aging "
                                         "gene sets, Fisher test, BH over the table"),
])}

## Columns of lps_tier1_CREs_mouse.tsv and lps_tier2_CREs_mouse.tsv

{table(["Column", "Meaning"], [
    ("`cre`, `chr`, `start`, `end`", "merged CRE coordinates (mm10)"),
    ("`direction`, `tier`, `rule`", "up / down; tier1 / tier2; rule that admitted it: `sig_all_core`, `both_studies`, `sig_2plus`"),
    ("`n_tested`, `n_sig_up`, `n_sig_down`", "comparisons with a result; significant up / down (all 5)"),
    ("`n_sig_core_up`, `n_sig_core_down`", "significant up / down among the 4 core comparisons (all but 24 mo); tier1 = 4"),
    ("`n_log2FC_pos`, `n_log2FC_neg`", "comparisons with log2FC > 0 / < 0, significant or not"),
    ("`mean_log2FC`, `mean_baseMean`", "mean over tested comparisons"),
    ("`gc`, `promoter`", "GC fraction; overlaps a TSS ± 2 kb"),
    ("`nearest_protein_coding_gene`, `distance_to_pc_TSS_bp`", "nearest protein-coding TSS (RefSeq NM_)"),
    ("`inflammation_sets`, `aging_sets`", "gene sets containing that gene (MSigDB 2025.1, GenAge)"),
    ("`repressor_motifs`", "curated repressor motifs with a TOBIAS site in the CRE"),
    ("`activator_motifs`", "NF-κB / AP-1 / IRF / STAT / C/EBPβ / PU.1 motifs with a site in the CRE"),
    ("`repressor_footprint_changes`", "per analysed repressor motif: footprint direction and in how many LPS comparisons, "
                                      "e.g. `NR1H3_MA2337.1:increased(3)`"),
    ("`<comparison>__log2FC`, `__padj`, `__call`", "DESeq2 result in that comparison (up / down / ns / NA)"),
])}

## Caveats

- Footprint changes track accessibility, so `repressor_footprint_changes` is more common in markers than in the
  stable background by construction. Use it to pick CREs, not as evidence of repressor activity.
- Repressor motifs are shared with activators (ATF3 / AP-1, NFKB2 / RelA, NFE2L2 / BACH). Compare
  `lps_marker_motifs_mouse.tsv` rows of the two kinds before calling a motif a repressor site.
- Down markers are few (tier1 = 10; GSE208346 has 30–50 closed DARs per age), so their tests have little power.
- One background (matched to tier1+2) serves both marker sets; tier1 has slightly higher accessibility
  (median baseMean 97 vs 86).

## disease_mapping

Made by `scripts/map_markers_to_disease.py config/microglia_comparisons.tsv` (run after the marker script). Only
tier1 markers are mapped, onto every mouse comparison with category `disease`: {disease_list}.

Each CRE takes the overlapping peak of the disease study with the smallest p-value and is classed against its LPS
direction: `same_sig` / `opposite_sig` (padj < 0.05 with / against the LPS direction), `same_trend` /
`opposite_trend` (log2FC sign only), `not_detected` (no tested peak). Because most disease comparisons have very
few DARs, the main readout is distributional: are marker log2FCs shifted in the LPS direction compared with the
matched background CREs (Mann-Whitney; Fisher on the fraction moving in the LPS direction)?

**QC exclusions (rule set 2026-11-03, `config/microglia_sample_exclusions.tsv`):** a sample that FAILs QC is removed
before DESeq2 when its group keeps ≥ 2 replicates; a study with no such group is kept whole and flagged. Removed:
5xFAD X04+ SRR28875806 and SRR28875807 (now 2 vs 2), 5xFAD CD11c− SRR33388155 (now 2 vs 3). CD11c+ and Sgsh KO are
unchanged. Removing them weakened the X04+ and CD11c− shifts (X04+: 70% → 58% of tested markers in the LPS direction),
so part of the earlier shift came from the failed libraries. At 2 vs 2, DESeq2 independent filtering leaves many X04+
peaks with padj = NA, and those count as `not_detected`. Results before exclusion are in
`archive/superseded_with_qc_failed_samples_20261103/`.

{table(["File", "What it is"], [
    ("`tier1_in_disease_mouse.tsv`", "One row per tier1 CRE: LPS annotation, `n_disease_same_sig` / `_same_direction` / "
                                     "`_opposite_sig`, then `<comparison>__log2FC`, `__padj`, `__class` per disease comparison"),
    ("`tier1_in_disease_summary_mouse.tsv`", "Per disease comparison x LPS direction: class counts, fraction moving in the LPS "
                                             "direction (markers vs background), median log2FC, Mann-Whitney z / p, BH"),
    ("`disease_DARs_vs_LPS_mouse.tsv`", "The reverse question. Per disease comparison and direction, its DARs (padj < 0.05) split by "
                                        "LPS response: `lps_tier1`, `lps_tier2` (marker, same direction), `lps_sig_same` (significant "
                                        "the same way in ≥ 1 LPS comparison, not a marker), `lps_sig_opposite`, `lps_no_change` (in LPS "
                                        "peaks, never significant), `no_lps_peak` (not called accessible in the LPS studies); counts and %"),
])}

Disease models are chronic (weeks to months of pathology) and sampled at the ages listed; LPS markers are an acute
(2 h / 18 h) response. GSE296025 CD11c+ compares a plaque-associated subpopulation with all microglia of WT
littermates, so part of its overlap reflects cell state composition.

Figure: `plots/figure_lps_vs_disease_mouse.{{png,pdf}}` with caption `plots/figure_lps_vs_disease_caption_mouse.txt`,
made by `scripts/plot_lps_vs_disease_scatter.py config/microglia_comparisons.tsv`.

## robustness_without_GSE201815

GSE201815 supplies 2 of the 5 LPS comparisons but FAILs QC in nearly every library; it is kept (no group has 2
passing replicates), so this folder checks that the disease result does not depend on it. Made by
`scripts/robustness_core_without_GSE201815.py config/microglia_comparisons.tsv` (run after the disease mapping).

`core_208346` = significant the same way in GSE208346 3 mo and 14 mo, same sign at 24 mo, never significant against
it in any LPS comparison. tier1 is a subset of it by construction, so the test is `added` (core_208346 minus tier1:
the CREs GSE201815 filtered out), mapped and scored exactly as in `disease_mapping/` against the same background.

{table(["File", "What it is"], [
    ("`core_GSE208346_only_CREs_mouse.tsv`", "One row per core_208346 CRE: `in_tier1`, LPS log2FC / padj / call, disease "
                                             "log2FC / padj / class"),
    ("`core_set_comparison_mouse.tsv`", "Per set (`tier1`, `core_208346`, `added`) x disease comparison x direction: class counts, "
                                        "fraction in the LPS direction vs background, fraction significant, Mann-Whitney z / p, BH"),
    ("`core_set_comparison_mouse.{{png,pdf}}`", "Opened CREs: % shifting the LPS way and % significant, tier1 vs added"),
])}
"""


def top_readme(cfg):
    by_folder = defaultdict(list)
    for c in cfg:
        if c["cre_level"] == "yes":
            by_folder[c["dataset_folder"]].append(c)
    rows = []
    for sp in SPECIES:
        for folder, comps in sorted(by_folder.items()):
            if comps[0]["species"] == sp:
                rows.append((f"[`{folder}/`]({folder}/README.md)", sp,
                             ", ".join(dict.fromkeys(c["age"] for c in comps)), len(comps)))
    return f"""# Microglia repressor-loss CREs: deliverables

**Question:** when microglia are activated (inflammation, disease), which repressors let go, and at which DNA
switches (CREs)? **Approach:** find peaks that open (DARs), test which repressor motifs are over-represented in
them, and keep CREs that open across several experiments.

Rules: human and mouse are never in the same table; every comparison carries an age label. Every folder has a
README explaining its files and columns.

## Start here

| Path | What it is |
|---|---|
| `microglia_experiment_inventory.xlsx` | Every experiment we have, by category; Mouse and Human sheets (made by `scripts/build_experiment_inventory_xlsx.py`) |
| [`CHANGES_2026-12_PI_feedback_strict_QC.md`](CHANGES_2026-12_PI_feedback_strict_QC.md) | What changed on 3–6 Dec 2026 (PI feedback + strict QC), with every output path |
| [`summary_mouse/global_cre_differential/`](summary_mouse/global_cre_differential/README.md) | All-CRE differential accessibility: each contrast vs its own control, then compared (PI request 2026-12-03) |
| `summary_mouse/study_table_mouse.tsv`, `summary_human/study_table_human.tsv` | Study table: control, exposure, age, cell population, QC, matched RNA-seq |
| `<dataset>/within_study_interaction/` | Within-study comparisons (GSE208346 age x LPS, GSE201815 MIA x LPS) |
| `summary_mouse/repressor_ranked_mouse.tsv` | Main result: ranked repressor candidates, mouse inflammation |
| `enrichment_long_mouse.tsv` | Every motif x every mouse comparison (opened/closed motif enrichment) |
| `enrichment_long_human.tsv` | Same for every human comparison |
| [`summary_mouse/`](summary_mouse/README.md), [`summary_human/`](summary_human/README.md) | Cross-experiment tables for one species |
| [`presentation_deck/`](presentation_deck/README.md) | Slides for the PI |
| `candidate_datasets.md` | Datasets to add (chronic inflammation) |
| [`archive/`](archive/README.md) | Older versions, replaced outputs, and the old→new path map |

`enrichment_long_<species>.tsv` columns are the same as `<comparison>_motif_enrichment.tsv`; see any dataset README.

## Datasets

{table(["Folder", "Species", "Age", "Comparisons"], rows)}

## How it is made

Config: `config/microglia_comparisons.tsv` (one row per comparison: samples, age, dataset folder) and
`config/microglia_sample_exclusions.tsv` (every QC-failed library, written by `qc_microglia_datasets.py`; strict rule
since 2026-12-06: reads < 10M, consensus FRiP < 0.1 or TSS < 5 = never used; QC tables in `qc/`).
Pipeline (`scripts/`): `run_microglia_repressor_cre.sh` (counts, DESeq2, TOBIAS join) →
`run_dar_motif_enrichment.sh` (motif enrichment per study) → `summarize_dar_motif_enrichment.py` →
`rank_repressor_cres.py` → `build_pi_update_deck.py`. This README set: `write_deliverable_readmes.py`.
"""


PI_DECK = """# presentation_deck

PI update slides. The `.pptx` decks are built by `scripts/build_project_update_pptx.js` (usage in its header); the
`.html` decks by `scripts/build_pi_update_deck.py` (open in a browser; arrow keys move, **N** shows speaker notes).

| File | What it is |
|---|---|
| `pi_feedback_deck_2026-12-06/` | **Current deck** (online: https://claude.ai/artifact/8hvSNNbGjfZMnQWGbQWSxu). Source: `deck.json` (slide order) + `slides/*.html` (one file per slide, speaker script in `<aside>`); slide figures in `figures/` (made by `scripts/plot_global_cre_slides.py`). Slides 1–8 answer the PI feedback under the strict QC rule; slides 9–17 predate it |
| `project_update_2026-11-03.pptx` | Previous deck (opens in PowerPoint / Google Slides), built by `scripts/build_project_update_pptx.js`; uses QC-filtered disease results |
| `project_update_2026-10-28.pptx` | Previous full deck (28 Oct) |
| `pi_update_2026-10-25.html` | Older HTML deck (8 slides): footprints, DAR motifs, LPS marker CREs (tier1 / tier2), what they are, tier1 in mouse disease models and the reverse overlap, interpretation, decisions |
| `pi_update_2026-10-19_full.html` | Older long version (19 Oct) with methods and file paths; its repressor ranking is superseded |

Rebuild the HTML deck after the pipeline (marker and disease-mapping scripts first): `python3.11 scripts/build_pi_update_deck.py
scripts/pi_update_deck_template.html deliverables/microglia_repressor_loss_CREs/presentation_deck/pi_update_2026-10-25.html`.
The 19 Oct short-deck template is kept as `scripts/pi_update_deck_template_20261019.html`.
"""

ARCHIVE = """# archive

Nothing here is used by the current analysis. Kept for comparison and traceability.

| Path | What it is |
|---|---|
| `v1_condition_only_no_lfc_threshold/` | First DESeq2 run: no batch term, no fold-change threshold (|log2FC| > 0). Used on the deck to show why the batch term was added (GSE206479 PCA) |
| `v2_human_only_4motifs_20261018/` | Earlier human-only TOBIAS run with 4 motifs, and its deck |
| `superseded_20261020/` | Outputs replaced on 2026-10-20: GSE201815 counts made before MIA_LPS was added (`.stale`), and GSE278447 results that pooled microglia with neuron/oligodendrocyte nuclei (`.pooled_celltypes`) |
| `superseded_combined_species_20261021/` | Tables that mixed human and mouse in one file, replaced by per-species files |
| `superseded_with_qc_failed_samples_20261103/` | Outputs made before QC-failed samples were excluded (`config/microglia_sample_exclusions.tsv`): DESeq2, motif enrichment and footprint tables of GSE266421_5xFAD and GSE296025_5xFAD_CD11cneg, the disease mapping, summary tables, QC tables, and the 3 Nov deck before its update |
| `superseded_lenient_qc_20261206/` | Wald DESeq2 (`accessibility_wald/`), within-study interactions and the global all-CRE tables made under the 2026-11-03 exclusion rule (FAIL libraries kept when a group had < 2 others), replaced when the strict rule was adopted |
| `superseded_sgsh_as_disease_20261203/` | Disease mapping and repressor ranking that still counted Sgsh KO as a disease model |
| `reorg_20261021_moves.tsv` | Old path → new path for every file moved when the folders were reorganised (2026-10-21) |
| `superseded_lost_only_footprint_20261021/` | TOBIAS tables that kept only footprint-loss CREs (`*_lost_binding_CREs.tsv`, `tobias_shared/`), replaced by `*_footprint_change_CREs.tsv` and `summary_*/footprint_overlap/` (increased and decreased); `moves.tsv` lists old → new paths |
"""


def main():
    cfg = load_comparisons(Path(sys.argv[1]))
    by_folder = defaultdict(list)
    for c in cfg:
        if c["cre_level"] == "yes":
            by_folder[c["dataset_folder"]].append(c)
    for folder, comps in by_folder.items():
        (DB / folder / "README.md").write_text(dataset_readme(folder, comps))
    for sp in SPECIES:
        if summary_dir(sp).exists():
            (summary_dir(sp) / "README.md").write_text(summary_readme(sp, cfg))
    if markers.OUTDIR.exists():
        (markers.OUTDIR / "README.md").write_text(markers_readme(cfg))
    (DB / "README.md").write_text(top_readme(cfg))
    (DB / "presentation_deck" / "README.md").write_text(PI_DECK)
    (DB / "archive" / "README.md").write_text(ARCHIVE)
    print(f"wrote READMEs: {len(by_folder)} datasets, summaries, top, presentation_deck, archive")


if __name__ == "__main__":
    main()
