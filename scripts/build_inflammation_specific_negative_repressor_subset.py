#!/usr/bin/env python3
"""Build an auditable signed TF-footprint panel for inflammatory contrasts.

The legacy deliverable retained only negative values. This revision reads raw
BINDetect results, retains both signs, calculates BH FDR across all motifs, and
distinguishes non-significance from an untested TF.
"""

import csv
import math
import re
import statistics
from collections import defaultdict
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEGACY = ROOT / "archive/deliverables_legacy_2026-09-27/legacy_derived/all_cell_types_negative_repressors"
INTERMEDIATE = ROOT / "archive/deliverables_legacy_2026-09-27/intermediate_tobias"
OUT = ROOT / "deliverables/inflammation_specific_negative_repressors"
FDR_THRESHOLD = 0.05
CURATION_FIELDS = [
    "curation_symbol", "curation_tier", "repressor_class", "curation_context",
    "curation_rationale", "curation_source", "motif_availability", "mechanism_class",
    "footprint_readout", "functional_class", "direction_caveat",
]


def read_tsv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def number(value):
    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except (TypeError, ValueError):
        return None


def fmt(value):
    return "" if value is None or not math.isfinite(value) else "%.10g" % value


def bh_adjust(values):
    finite = [(i, value) for i, value in enumerate(values) if value is not None]
    ordered = sorted(finite, key=lambda pair: pair[1])
    adjusted = [None] * len(values)
    running = 1.0
    total = len(ordered)
    for rank_index in range(total - 1, -1, -1):
        original, pvalue = ordered[rank_index]
        running = min(running, pvalue * total / (rank_index + 1))
        adjusted[original] = min(1.0, running)
    return adjusted


def motif_components(name):
    return {part for part in re.split(r"[^A-Z0-9]+", str(name).upper()) if part}


def load_curation():
    interpretation = {
        row["symbol"].upper(): row
        for row in read_tsv(ROOT / "config/curation/repressor_tf_interpretation.tsv")
    }
    curated = {}
    for row in read_tsv(ROOT / "config/curation/repressor_tf_curation.tsv"):
        symbol = row["symbol"].upper()
        curated[symbol] = {
            "curation_symbol": symbol,
            "curation_tier": "literature_contextual",
            "repressor_class": row.get("mechanistic_group", ""),
            "curation_context": row.get("best_supported_cell_context", ""),
            "curation_rationale": row.get("rationale", ""),
            "curation_source": row.get("key_source", ""),
        }
    for row in read_tsv(ROOT / "config/curation/manuscript_repressor_curation.tsv"):
        symbol = row["symbol"].upper()
        if symbol not in curated:
            curated[symbol] = {
                "curation_symbol": symbol,
                "curation_tier": "project_derived_candidate",
                "repressor_class": row.get("manuscript_role", ""),
                "curation_context": row.get("manuscript_context", ""),
                "curation_rationale": row.get("manuscript_location", ""),
                "curation_source": "project manuscript curation; not independent evidence",
            }
    for symbol, metadata in curated.items():
        metadata["motif_availability"] = "pending_inventory"
        note = interpretation.get(symbol, {})
        for field in ("mechanism_class", "footprint_readout", "functional_class", "direction_caveat"):
            metadata[field] = note.get(field, "not reviewed")
    return curated


def classify_contrast(row):
    studies = set(row["study_ids"].split(","))
    numerator = row["change_numerator"]
    if studies & {"GSE206479", "GSE309354"}:
        return "primary", "direct_interferon_stimulation", "yes", "IFN-treated microglia versus untreated/resting microglia."
    if "GSE293963" in studies:
        if numerator == "LPS":
            return "primary", "direct_innate_immune_stimulation", "yes", "LPS versus control."
        if numerator == "1,25D+LPS":
            return "supporting", "stimulus_plus_immunomodulator", "no", "LPS and 1,25D are jointly changed; not an unconfounded LPS effect."
        return "excluded", "immunomodulator_only", "no", "1,25D alone is not an inflammatory stimulus."
    if "GSE267477" in studies:
        if numerator in {"HIT1_IFN", "HIT1_TNF"}:
            return "primary", "direct_cytokine_stimulation", "yes", "Cytokine-treated group versus untreated EGM control."
        return "excluded", "between_groups_under_matched_cytokine", "no", "HIT2 versus CTRL2 under the same cytokine label; not cytokine versus untreated."
    if "GSE273205" in studies:
        return "primary", "direct_cytokine_combination", "yes", "IL-1beta plus TGF-beta versus control."
    if "GSE298902" in studies:
        return "primary", "direct_cytokine_stimulation", "yes", "IL-6 versus matched PBS control."
    if studies & {"GSE300020", "GSE300053"}:
        if numerator == "Tnfa":
            return "primary", "direct_cytokine_stimulation", "yes", "TNF-alpha versus DMSO control."
        return "excluded", "cytokine_plus_BET_inhibitor", "no", "BET inhibitor plus TNF-alpha versus DMSO is intervention-confounded."
    if "GSE297904" in studies:
        return "supporting", "metabolic_inflammatory_context", "no", "oxLDL is a non-cytokine metabolic exposure; contextual evidence only."
    if "GSE254468" in studies:
        return "excluded", "fatty_acid_exposure", "no", "Fatty-acid arms are not specific inflammatory-stimulus tests."
    if studies & {"GSE212878", "GSE212880"}:
        return "excluded", "disease_or_simvastatin_context", "no", "Disease-state and simvastatin contrasts are not direct inflammatory stimulation."
    return None


def resolve_source(source_file):
    relative = Path(source_file)
    direct = ROOT / relative
    if direct.is_file():
        return direct
    if relative.parts and relative.parts[0] == "deliverables":
        archived = INTERMEDIATE.joinpath(*relative.parts[1:])
        if archived.is_file():
            return archived
    raise FileNotFoundError(source_file)


def stat_columns(header):
    means = [column[:-11] for column in header if column.endswith("_mean_score")]
    changes = [column for column in header if column.endswith("_change")]
    pvalues = [column for column in header if column.endswith("_pvalue")]
    highlights = [column for column in header if column.endswith("_highlighted")]
    if len(means) != 2 or len(changes) != 1 or len(pvalues) != 1 or len(highlights) != 1:
        raise ValueError("Unexpected BINDetect columns")
    base = changes[0][:-7]
    if base == means[0] + "_" + means[1]:
        numerator, denominator = means
    elif base == means[1] + "_" + means[0]:
        numerator, denominator = means[1], means[0]
    else:
        raise ValueError("Cannot orient %s" % changes[0])
    return numerator, denominator, changes[0], pvalues[0], highlights[0]


def normalized_scores(raw_rows, change_col):
    changes = [number(row.get(change_col)) for row in raw_rows]
    finite = sorted(value for value in changes if value is not None)
    median = statistics.median(finite)
    mad = statistics.median(abs(value - median) for value in finite)
    scale = 1.4826 * mad
    result = []
    for value in changes:
        if value is None:
            result.append((None, None))
        else:
            percentile = sum(item <= value for item in finite) / float(len(finite))
            result.append((percentile, (value - median) / scale if scale else None))
    return result


def analyze_comparison(manifest, curated):
    path = resolve_source(manifest["source_file"])
    raw_rows = read_tsv(path)
    numerator, denominator, change_col, pvalue_col, highlight_col = stat_columns(list(raw_rows[0]))
    if numerator != manifest["change_numerator"] or denominator != manifest["change_denominator"]:
        raise ValueError("Manifest orientation mismatch for %s" % manifest["comparison_id"])
    pvalues = [number(row.get(pvalue_col)) for row in raw_rows]
    adjusted = bh_adjust(pvalues)
    normalized = normalized_scores(raw_rows, change_col)
    records = []
    for source, pvalue, fdr, (percentile, robust_z) in zip(raw_rows, pvalues, adjusted, normalized):
        matched = sorted(motif_components(source.get("name", "")) & set(curated))
        for symbol in matched:
            change = number(source.get(change_col))
            if change is None:
                call = "not_tested"
            elif fdr is not None and fdr <= FDR_THRESHOLD:
                call = "significant_gain" if change > 0 else "significant_loss" if change < 0 else "no_change"
            else:
                call = "not_significant"
            records.append({
                **{field: manifest.get(field, "") for field in (
                    "cell_type", "study_ids", "comparison_id", "comparison_label",
                    "change_numerator", "change_denominator", "analysis_scope",
                    "contrast_category", "direct_inflammatory_stimulus", "interpretation_note",
                )},
                **curated[symbol],
                "output_prefix": source.get("output_prefix", ""), "motif_name": source.get("name", ""),
                "motif_id": source.get("motif_id", ""), "motif_cluster": source.get("cluster", ""),
                "total_tfbs": source.get("total_tfbs", ""),
                "numerator_mean_score": source.get(numerator + "_mean_score", ""),
                "numerator_bound": source.get(numerator + "_bound", ""),
                "denominator_mean_score": source.get(denominator + "_mean_score", ""),
                "denominator_bound": source.get(denominator + "_bound", ""),
                "differential_binding_score": fmt(change), "pvalue": fmt(pvalue),
                "fdr_bh_all_motifs": fmt(fdr), "significance_call_fdr_0.05": call,
                "change_percentile_all_motifs": fmt(percentile), "robust_z_all_motifs": fmt(robust_z),
                "highlighted_by_bindetect": source.get(highlight_col, ""),
                "source_change_column": change_col, "source_pvalue_column": pvalue_col,
                "source_file": str(path.relative_to(ROOT)),
            })
    return records


def choose_representative(rows):
    tested = [row for row in rows if number(row["differential_binding_score"]) is not None]
    if not tested:
        return None
    return min(tested, key=lambda row: (
        -abs(number(row["differential_binding_score"])),
        number(row["pvalue"]) if number(row["pvalue"]) is not None else float("inf"), row["motif_id"],
    ))


def gene_matrices_for_scope(rows, manifests, curated, scopes, names):
    comparisons = [row["comparison_id"] for row in manifests if row["analysis_scope"] in scopes]
    grouped = defaultdict(list)
    for row in rows:
        if row["analysis_scope"] in scopes:
            grouped[(row["curation_symbol"], row["comparison_id"])].append(row)
    matrices = {kind: [] for kind in ("score", "pvalue", "fdr", "significance", "representative_motif", "robust_z")}
    for symbol in sorted(curated, key=lambda item: (curated[item]["curation_tier"], item)):
        output = {kind: dict(curated[symbol]) for kind in matrices}
        for comparison in comparisons:
            representative = choose_representative(grouped[(symbol, comparison)])
            if representative is None:
                for kind in ("score", "pvalue", "fdr", "representative_motif", "robust_z"):
                    output[kind][comparison] = ""
                output["significance"][comparison] = "not_tested"
            else:
                output["score"][comparison] = representative["differential_binding_score"]
                output["pvalue"][comparison] = representative["pvalue"]
                output["fdr"][comparison] = representative["fdr_bh_all_motifs"]
                output["significance"][comparison] = representative["significance_call_fdr_0.05"]
                output["representative_motif"][comparison] = "%s|%s" % (representative["motif_name"], representative["motif_id"])
                output["robust_z"][comparison] = representative["robust_z_all_motifs"]
        for kind in matrices:
            matrices[kind].append(output[kind])
    for kind, matrix_rows in matrices.items():
        write_tsv(OUT / "matrices" / names[kind], matrix_rows, CURATION_FIELDS + comparisons)


def make_gene_matrices(rows, manifests, curated):
    primary_names = {
        "score": "inflammation_specific_repressor_gene_score_matrix.tsv",
        "pvalue": "inflammation_specific_repressor_gene_pvalue_matrix.tsv",
        "fdr": "inflammation_specific_repressor_gene_fdr_matrix.tsv",
        "significance": "inflammation_specific_repressor_gene_significance_matrix.tsv",
        "representative_motif": "inflammation_specific_repressor_gene_representative_motif_matrix.tsv",
        "robust_z": "inflammation_specific_repressor_gene_robust_z_matrix.tsv",
    }
    reviewed_names = {
        kind: "reviewed_contrasts_repressor_gene_%s_matrix.tsv" % suffix
        for kind, suffix in {
            "score": "score", "pvalue": "pvalue", "fdr": "fdr",
            "significance": "significance", "representative_motif": "representative_motif",
            "robust_z": "robust_z",
        }.items()
    }
    gene_matrices_for_scope(rows, manifests, curated, {"primary"}, primary_names)
    gene_matrices_for_scope(rows, manifests, curated, {"primary", "supporting", "excluded"}, reviewed_names)


def make_motif_matrices(rows, manifests):
    base_fields = CURATION_FIELDS + ["output_prefix", "motif_name", "motif_id", "motif_cluster"]

    def build(scopes, prefix):
        comparisons = [row["comparison_id"] for row in manifests if row["analysis_scope"] in scopes]
        grouped = {}
        for row in rows:
            if row["analysis_scope"] not in scopes:
                continue
            key = tuple(row.get(field, "") for field in base_fields)
            item = grouped.setdefault(key, {field: row.get(field, "") for field in base_fields})
            item[(row["comparison_id"], "score")] = row["differential_binding_score"]
            item[(row["comparison_id"], "pvalue")] = row["pvalue"]
            item[(row["comparison_id"], "fdr")] = row["fdr_bh_all_motifs"]
            item[(row["comparison_id"], "significance")] = row["significance_call_fdr_0.05"]
        outputs = {kind: [] for kind in ("score", "pvalue", "fdr", "significance")}
        for item in grouped.values():
            for kind in outputs:
                output = {field: item[field] for field in base_fields}
                for comparison in comparisons:
                    output[comparison] = item.get((comparison, kind), "not_tested" if kind == "significance" else "")
                outputs[kind].append(output)
        for kind in outputs:
            outputs[kind].sort(key=lambda row: (row["curation_tier"], row["curation_symbol"], row["motif_id"]))
            filename = "%s_repressor_motif_%s_matrix.tsv" % (prefix, kind)
            write_tsv(OUT / "matrices" / filename, outputs[kind], base_fields + comparisons)
    build({"primary"}, "inflammation_specific")
    build({"primary", "supporting", "excluded"}, "reviewed_contrasts")


def direction_concordance(rows):
    signs = {1 if number(row["differential_binding_score"]) > 0 else -1 if number(row["differential_binding_score"]) < 0 else 0 for row in rows}
    signs.discard(0)
    if len(rows) == 1:
        return "single_motif"
    if len(signs) > 1:
        return "discordant_motif_directions"
    if signs == {1}:
        return "concordant_gain"
    if signs == {-1}:
        return "concordant_loss"
    return "all_zero_or_missing"


def make_gene_statistics(rows, manifests, curated):
    primary = [row for row in manifests if row["analysis_scope"] == "primary"]
    grouped = defaultdict(list)
    for row in rows:
        if row["analysis_scope"] == "primary":
            grouped[(row["curation_symbol"], row["comparison_id"])].append(row)
    rule = "maximum_absolute_signed_change_then_pvalue_then_motif_id"
    long_rows = []
    wide_rows = []
    for symbol in sorted(curated, key=lambda item: (curated[item]["curation_tier"], item)):
        wide = dict(curated[symbol])
        wide["aggregation_rule"] = rule
        for manifest in primary:
            comparison = manifest["comparison_id"]
            candidates = grouped[(symbol, comparison)]
            representative = choose_representative(candidates)
            concordance = direction_concordance(candidates) if candidates else "not_tested"
            stats = {
                "score": representative["differential_binding_score"] if representative else "",
                "pvalue": representative["pvalue"] if representative else "",
                "fdr": representative["fdr_bh_all_motifs"] if representative else "",
                "significance": representative["significance_call_fdr_0.05"] if representative else "not_tested",
                "selected_motif_name": representative["motif_name"] if representative else "",
                "selected_motif_id": representative["motif_id"] if representative else "",
                "n_matched_motifs": len(candidates),
                "motif_direction_concordance": concordance,
            }
            long_rows.append({
                **curated[symbol],
                "cell_type": manifest["cell_type"], "study_ids": manifest["study_ids"],
                "comparison_id": comparison, "comparison_label": manifest["comparison_label"],
                "change_numerator": manifest["change_numerator"], "change_denominator": manifest["change_denominator"],
                "aggregation_rule": rule, **stats,
            })
            for field, value in stats.items():
                wide[comparison + "__" + field] = value
        wide_rows.append(wide)
    statistic_fields = ["score", "pvalue", "fdr", "significance", "selected_motif_name", "selected_motif_id",
                        "n_matched_motifs", "motif_direction_concordance"]
    long_fields = CURATION_FIELDS + ["cell_type", "study_ids", "comparison_id", "comparison_label", "change_numerator",
                                     "change_denominator", "aggregation_rule"] + statistic_fields
    wide_fields = CURATION_FIELDS + ["aggregation_rule"] + [
        manifest["comparison_id"] + "__" + field for manifest in primary for field in statistic_fields
    ]
    write_tsv(OUT / "matrices/inflammation_specific_repressor_gene_statistics_long.tsv", long_rows, long_fields)
    write_tsv(OUT / "matrices/inflammation_specific_repressor_gene_statistics_matrix.tsv", wide_rows, wide_fields)

    availability = [{
        "curation_symbol": symbol,
        "motif_availability": curated[symbol]["motif_availability"],
        "primary_comparisons_tested": sum(bool(grouped[(symbol, manifest["comparison_id"])]) for manifest in primary),
        "total_primary_comparisons": len(primary),
        "note": "No matching motif name in the BINDetect/JASPAR results; no TF-level score can be estimated." if curated[symbol]["motif_availability"] != "matched_in_bindetect" else "At least one motif matched by TF symbol; family-level attribution may still be ambiguous.",
    } for symbol in sorted(curated)]
    write_tsv(OUT / "manifests/motif_availability.tsv", availability,
              ["curation_symbol", "motif_availability", "primary_comparisons_tested", "total_primary_comparisons", "note"])


def make_prevalence(rows, manifests, curated):
    primary = [row for row in manifests if row["analysis_scope"] == "primary"]
    grouped = defaultdict(list)
    for row in rows:
        if row["analysis_scope"] == "primary":
            grouped[(row["curation_symbol"], row["comparison_id"])].append(row)
    by_cell = defaultdict(list)
    for manifest in primary:
        by_cell[manifest["cell_type"]].append(manifest["comparison_id"])
    output = []
    for cell_type, comparisons in sorted(by_cell.items()):
        for symbol in sorted(curated):
            representatives = [choose_representative(grouped[(symbol, comparison)]) for comparison in comparisons]
            tested = [row for row in representatives if row]
            output.append({
                "cell_type": cell_type, "curation_symbol": symbol,
                "curation_tier": curated[symbol]["curation_tier"],
                "comparisons_tested": len(tested), "total_primary_comparisons": len(comparisons),
                "comparisons_negative": sum(number(row["differential_binding_score"]) < 0 for row in tested),
                "comparisons_positive": sum(number(row["differential_binding_score"]) > 0 for row in tested),
                "comparisons_significant_loss": sum(row["significance_call_fdr_0.05"] == "significant_loss" for row in tested),
                "comparisons_significant_gain": sum(row["significance_call_fdr_0.05"] == "significant_gain" for row in tested),
            })
    write_tsv(
        OUT / "matrices/repressor_prevalence_by_cell_type.tsv", output,
        ["cell_type", "curation_symbol", "curation_tier", "comparisons_tested", "total_primary_comparisons",
         "comparisons_negative", "comparisons_positive", "comparisons_significant_loss", "comparisons_significant_gain"],
    )


def make_cluster_audit(rows, manifests):
    primary_ids = {row["comparison_id"] for row in manifests if row["analysis_scope"] == "primary"}
    membership = defaultdict(lambda: {"clusters": set(), "comparisons": set(), "names": set()})
    cluster_symbols = defaultdict(set)
    for row in rows:
        if row["comparison_id"] not in primary_ids:
            continue
        key = (row["curation_symbol"], row["motif_id"])
        membership[key]["clusters"].add(row["motif_cluster"])
        membership[key]["comparisons"].add(row["comparison_id"])
        membership[key]["names"].add(row["motif_name"])
        cluster_symbols[(row["comparison_id"], row["motif_cluster"])].add(row["curation_symbol"])
    membership_rows = [{
        "curation_symbol": key[0], "motif_id": key[1],
        "motif_names": ";".join(sorted(values["names"])), "observed_clusters": ";".join(sorted(values["clusters"])),
        "n_primary_comparisons": len(values["comparisons"]),
    } for key, values in sorted(membership.items())]
    write_tsv(OUT / "matrices/motif_cluster_membership.tsv", membership_rows,
              ["curation_symbol", "motif_id", "motif_names", "observed_clusters", "n_primary_comparisons"])
    pair_counts, pair_clusters = defaultdict(set), defaultdict(set)
    for (comparison, cluster), symbols in cluster_symbols.items():
        for pair in combinations(sorted(symbols), 2):
            pair_counts[pair].add(comparison)
            pair_clusters[pair].add(cluster)
    pair_rows = [{
        "symbol_1": pair[0], "symbol_2": pair[1], "shared_cluster_primary_comparisons": len(seen),
        "shared_clusters": ";".join(sorted(pair_clusters[pair])),
        "interpretation": "Motif-cluster sharing prevents TF-specific attribution without expression or orthogonal evidence.",
    } for pair, seen in sorted(pair_counts.items())]
    write_tsv(OUT / "matrices/motif_redundant_symbol_pairs.tsv", pair_rows,
              ["symbol_1", "symbol_2", "shared_cluster_primary_comparisons", "shared_clusters", "interpretation"])


def make_microglia_audit(rows, curated):
    micro = [row for row in rows if row["cell_type"] == "Microglia" and row["analysis_scope"] == "primary"]
    comparisons = sorted({row["comparison_id"] for row in micro})
    grouped = defaultdict(list)
    for row in micro:
        grouped[(row["curation_symbol"], row["comparison_id"])].append(row)
    audit = []
    for symbol in sorted(curated):
        tested = [choose_representative(grouped[(symbol, comparison)]) for comparison in comparisons]
        tested = [row for row in tested if row]
        negatives = sum(number(row["differential_binding_score"]) < 0 for row in tested)
        audit.append({
            "curation_symbol": symbol, "curation_tier": curated[symbol]["curation_tier"],
            "microglia_comparisons_tested": len(tested), "microglia_comparisons_with_negative_representative": negatives,
            "microglia_comparisons_with_significant_loss": sum(row["significance_call_fdr_0.05"] == "significant_loss" for row in tested),
            "minimum_representative_score": fmt(min((number(row["differential_binding_score"]) for row in tested), default=None)),
            "maximum_absolute_representative_score": fmt(max((abs(number(row["differential_binding_score"])) for row in tested), default=None)),
            "interpretation": "No negative representative score in either microglia contrast." if tested and not negatives else "Microglia association only; TF identity and repressor function require expression and orthogonal validation.",
        })
    write_tsv(OUT / "matrices/microglia_candidate_evidence_audit.tsv", audit,
              ["curation_symbol", "curation_tier", "microglia_comparisons_tested", "microglia_comparisons_with_negative_representative",
               "microglia_comparisons_with_significant_loss", "minimum_representative_score", "maximum_absolute_representative_score", "interpretation"])


def make_curation_audits(curated):
    shared_source = "https://pmc.ncbi.nlm.nih.gov/articles/PMC7987878/"
    source_rows = [
        {"curation_symbol": "NR1H2", "source": shared_source, "support_level": "family_level_not_isoform_specific",
         "assessment": "The review discusses LXR-alpha/beta jointly in macrophage inflammation and resolution; it does not provide independent NR1H2-specific evidence for the proposed motif-loss mechanism."},
        {"curation_symbol": "NR1H3", "source": shared_source, "support_level": "family_level_not_isoform_specific",
         "assessment": "The review discusses LXR-alpha/beta jointly in macrophage inflammation and resolution; it does not provide independent NR1H3-specific evidence for the proposed motif-loss mechanism."},
        {"curation_symbol": "NR3C1", "source": shared_source, "support_level": "receptor_level_contextual",
         "assessment": "The review supports context- and duration-dependent glucocorticoid-receptor effects and discusses both tethering and DNA-binding models; it does not validate loss of an NR3C1 motif footprint as repression loss."},
    ]
    write_tsv(OUT / "manifests/shared_source_audit_PMC7987878.tsv", source_rows,
              ["curation_symbol", "source", "support_level", "assessment"])
    expression_rows = [{
        "curation_symbol": symbol,
        "microglia_expression_checked": "no",
        "reason": "No matched RNA-seq expression matrix was found in the packaged project inputs.",
        "interpretation": "Do not assign a shared motif footprint to this TF without expression or orthogonal evidence.",
    } for symbol in sorted(curated)]
    write_tsv(OUT / "manifests/microglia_expression_evidence_status.tsv", expression_rows,
              ["curation_symbol", "microglia_expression_checked", "reason", "interpretation"])


def main():
    curated = load_curation()
    reviewed = []
    for row in read_tsv(LEGACY / "manifests/comparison_manifest.tsv"):
        classification = classify_contrast(row)
        if classification is None:
            continue
        scope, category, direct, note = classification
        item = dict(row)
        item.update({"analysis_scope": scope, "contrast_category": category,
                     "direct_inflammatory_stimulus": direct, "interpretation_note": note})
        reviewed.append(item)
    reviewed.sort(key=lambda row: ({"primary": 0, "supporting": 1, "excluded": 2}[row["analysis_scope"]], row["cell_type"], row["comparison_id"]))
    rows = []
    for index, manifest in enumerate(reviewed, 1):
        rows.extend(analyze_comparison(manifest, curated))
        print("[%d/%d] %s" % (index, len(reviewed), manifest["comparison_id"]))
    matched_symbols = {row["curation_symbol"] for row in rows}
    for symbol in curated:
        availability = "matched_in_bindetect" if symbol in matched_symbols else "not_tested_no_matching_motif"
        curated[symbol]["motif_availability"] = availability
    for row in rows:
        row["motif_availability"] = curated[row["curation_symbol"]]["motif_availability"]
    rows.sort(key=lambda row: (row["analysis_scope"], row["cell_type"], row["comparison_id"], row["curation_tier"], row["curation_symbol"], row["motif_id"]))

    manifest_fields = ["cell_type", "study_ids", "comparison_id", "comparison_label", "change_numerator", "change_denominator",
                       "analysis_scope", "contrast_category", "direct_inflammatory_stimulus", "interpretation_note",
                       "source_change_column", "source_pvalue_column", "n_all_motifs", "source_file"]
    write_tsv(OUT / "manifests/reviewed_comparison_manifest.tsv", reviewed, manifest_fields)
    write_tsv(OUT / "manifests/inflammation_specific_comparison_manifest.tsv", [r for r in reviewed if r["analysis_scope"] == "primary"], manifest_fields)
    write_tsv(OUT / "manifests/nonprimary_comparison_manifest.tsv", [r for r in reviewed if r["analysis_scope"] != "primary"], manifest_fields)
    write_tsv(OUT / "manifests/excluded_comparison_manifest.tsv", [r for r in reviewed if r["analysis_scope"] == "excluded"], manifest_fields)

    long_fields = ["cell_type", "study_ids", "comparison_id", "comparison_label", "change_numerator", "change_denominator",
                   "analysis_scope", "contrast_category", "direct_inflammatory_stimulus", "interpretation_note"] + CURATION_FIELDS + [
        "output_prefix", "motif_name", "motif_id", "motif_cluster", "total_tfbs", "numerator_mean_score", "numerator_bound",
        "denominator_mean_score", "denominator_bound", "differential_binding_score", "pvalue", "fdr_bh_all_motifs",
        "significance_call_fdr_0.05", "change_percentile_all_motifs", "robust_z_all_motifs", "highlighted_by_bindetect",
        "source_change_column", "source_pvalue_column", "source_file"]
    write_tsv(OUT / "matrices/all_reviewed_contrasts_signed_repressor_motif_long.tsv", rows, long_fields)
    primary_rows = [row for row in rows if row["analysis_scope"] == "primary"]
    write_tsv(OUT / "matrices/inflammation_specific_signed_repressor_motif_long.tsv", primary_rows, long_fields)
    make_gene_matrices(rows, reviewed, curated)
    make_gene_statistics(rows, reviewed, curated)
    make_motif_matrices(rows, reviewed)
    make_prevalence(rows, reviewed, curated)
    make_cluster_audit(rows, reviewed)
    make_microglia_audit(rows, curated)
    make_curation_audits(curated)

    counts = {scope: sum(row["analysis_scope"] == scope for row in reviewed) for scope in ("primary", "supporting", "excluded")}
    readme = """# Signed inflammatory TF-footprint panel (revised)

This revision replaces the negative-only matrix. The primary panel contains only unconfounded inflammatory stimulus-versus-untreated/vehicle contrasts. Non-cytokine context, combination-intervention, disease-state, matched-stimulus group, and anti-inflammatory treatment contrasts are separated in the reviewed manifest.

Counts: **{primary} primary**, **{supporting} supporting**, and **{excluded} excluded/non-primary** reviewed contrasts.

## What a cell means

The gene score matrix is signed. A blank means `not_tested`, as confirmed by the paired significance matrix. Positive, negative, and non-significant tested results are retained. P-values and BH FDR values are in separate matrices with identical dimensions. BH adjustment is performed across all 878 motifs in each raw BINDetect result.

Because several genes have multiple motifs, gene-level matrices consistently select the motif with the largest absolute signed change, breaking ties by p-value and then motif ID. `inflammation_specific_repressor_gene_statistics_long.tsv` places the selected score, p-value, FDR, significance, motif, motif count, and direction-concordance flag in one record. A `discordant_motif_directions` flag means the gene-level sign is not a motif consensus. The motif-level signed table remains authoritative.

SALL1 is retained as an explicit `not_tested_no_matching_motif` row rather than silently dropped; no motif name in these BINDetect/JASPAR results matched SALL1.

## Interpretation limits

- `literature_contextual` means literature relevance, not proof of a motif-bound repressor mechanism.
- `project_derived_candidate` is hypothesis-generating and is not independent validation.
- Mechanism, footprint suitability, dual-function status, and feedback-direction caveats accompany every row.
- Motif-cluster files identify family members that cannot be assigned from a shared footprint alone.
- The microglia audit keeps endothelial evidence separate from microglial evidence.
- RNA expression is unavailable in packaged project inputs, so factor-specific naming remains provisional.
- Files under `plots/` and `matrices/per_comparison/` are retained legacy visual artifacts and are not regenerated by this revision; use the signed tables for inference.

## Contrast audit

The primary manifest excludes fatty-acid, diabetes/simvastatin, 1,25D-alone, BET-inhibitor-plus-TNF, and `HIT2_* minus CTRL2_*` arms. The last compare groups under matched cytokine labels, not stimulus versus untreated. oxLDL and 1,25D+LPS are supporting context only.

## CRE follow-up

IFN-gamma site overviews are extracted by `extract_microglia_candidate_cre.py` for EHF, ATF3, MEF2C, and MAFB. The packaged IFN-beta output has no per-site overviews, so IFN-beta CRE extraction requires restoration or rerunning BINDetect.

## Regeneration

```bash
python3 scripts/build_inflammation_specific_negative_repressor_subset.py
python3 scripts/extract_microglia_candidate_cre.py
```
""".format(**counts)
    (OUT / "README.md").write_text(readme)
    print("Wrote %s" % OUT)
    print("Primary=%d supporting=%d excluded=%d signed motif rows=%d" % (counts["primary"], counts["supporting"], counts["excluded"], len(primary_rows)))


if __name__ == "__main__":
    main()
