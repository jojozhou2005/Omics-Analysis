#!/usr/bin/env python3

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path


DELIVERABLES_ROOT = Path(
    "ATAC_pipeline/archive/deliverables_legacy_2026-09-27/intermediate_tobias"
)
HUMAN_QC_COLUMNS = [
    "reads_before",
    "reads_after",
    "fastp_retention_rate",
    "alignment_rate",
    "pct_chrM",
    "frip",
    "tss_enrichment_score",
    "n_peaks_broad_sample",
    "qc_flag",
    "warn_reason",
    "status",
]

CONDITION_EXPLANATIONS = {
    "Activated under iTreg condition for 24 hours": (
        "CD4 T cells under induced regulatory T cell (iTreg) conditions for 24 hours."
    ),
    "Activated under iTreg condition for 72 hours": (
        "CD4 T cells under induced regulatory T cell (iTreg) conditions for 72 hours."
    ),
    "Buffer": "Buffer-only reference control.",
    "CD4+T cell were transfected with SMAR1 lentivirus vector": (
        "CD4 T cells transfected with a lentiviral vector expressing SMAR1."
    ),
    "CD4+T cell were transfected with empty vector": (
        "CD4 T cells transfected with an empty vector; reference control."
    ),
    "Eicosapentaenoic Acid": "Treatment with eicosapentaenoic acid (EPA), an omega-3 fatty acid.",
    "Ethanol": "Ethanol vehicle control.",
    "Oleic Acid": "Treatment with oleic acid.",
    "Palmitic Acid": "Treatment with palmitic acid.",
    "oxLDL": "Treatment with oxidized low-density lipoprotein (oxLDL).",
    "CTRL1_EGM": "Control group 1 in endothelial growth medium (EGM); reference control.",
    "CTRL2_IFN": "Control group 2 paired to the interferon comparison; reference control.",
    "CTRL2_TNF": "Control group 2 paired to the TNF comparison; reference control.",
    "Control": "Reference condition used as the baseline comparator for this experiment.",
    "DMSO": "Dimethyl sulfoxide (DMSO) vehicle control.",
    "Day 0": "Baseline sample collected at day 0.",
    "Day 9": "Differentiation day 9 reference state.",
    "Day 16": "Differentiation day 16 reference state.",
    "Day 44": "Differentiation day 44 reference state.",
    "Day 44, Lot.2-2": "Differentiation day 44 sample from lot 2-2.",
    "Day 16, with or without CHIR99021": "Day 16 condition involving CHIR99021 exposure status.",
    "Day 16, with or without CHIR99021": (
        "Day 16 sample in a comparison involving CHIR99021 treatment status; "
        "CHIR99021 is a small-molecule GSK3 inhibitor commonly used to activate Wnt/beta-catenin signaling during differentiation, not a gene."
    ),
    "Day 44, with or without CHIR99021": (
        "Day 44 sample in a comparison involving CHIR99021 treatment status; "
        "CHIR99021 is a small-molecule GSK3 inhibitor commonly used to activate Wnt/beta-catenin signaling during differentiation, not a gene."
    ),
    "Day 9, with or without CHIR99021": (
        "Day 9 sample in a comparison involving CHIR99021 treatment status; "
        "CHIR99021 is a small-molecule GSK3 inhibitor commonly used to activate Wnt/beta-catenin signaling during differentiation, not a gene."
    ),
    "Day 16, Forced expression of FOXA3, HNF1A and HNF6": (
        "Day 16 sample with forced expression of FOXA3, HNF1A, and HNF6."
    ),
    "Day 9, Forced expression of FOXA3, HNF1A and HNF6": (
        "Day 9 sample with forced expression of FOXA3, HNF1A, and HNF6."
    ),
    "Forced expression of FOXA3, HNF1A and HNF6, Day 16": (
        "Day 16 sample with forced expression of FOXA3, HNF1A, and HNF6; these are transcription factor genes used here to drive cell-state programming."
    ),
    "Forced expression of FOXA3, HNF1A and HNF6, Day 44": (
        "Day 44 sample with forced expression of FOXA3, HNF1A, and HNF6; these are transcription factor genes used here to drive cell-state programming."
    ),
    "Forced expression of FOXA3, HNF1A and HNF6, Day 9": (
        "Day 9 sample with forced expression of FOXA3, HNF1A, and HNF6; these are transcription factor genes used here to drive cell-state programming."
    ),
    "Diabetic": "Diabetic condition.",
    "HIT1_IFN": "HIT replicate 1 treated with interferon (IFN), an inflammatory cytokine signaling condition.",
    "HIT1_TNF": "HIT replicate 1 treated with tumor necrosis factor alpha (TNF-alpha), a pro-inflammatory cytokine.",
    "HIT2_IFN": "HIT replicate 2 treated with interferon (IFN), an inflammatory cytokine signaling condition.",
    "HIT2_TNF": "HIT replicate 2 treated with tumor necrosis factor alpha (TNF-alpha), a pro-inflammatory cytokine.",
    "IL-1Î² + TGF-Î²": "Combined interleukin-1 beta (IL-1beta) and transforming growth factor beta (TGF-beta) treatment.",
    "IL6_72h": "Interleukin-6 (IL6) treatment for 72 hours; IL6 is an inflammatory cytokine, not a gene symbol here.",
    "IL6_72h_W48h": "Interleukin-6 (IL6) treatment for 72 hours followed by a 48-hour washout or recovery period; IL6 is an inflammatory cytokine.",
    "PBS_72h": "Phosphate-buffered saline (PBS) control for 72 hours.",
    "PBS_72h_W48h": "Phosphate-buffered saline (PBS) control with a 48-hour washout/recovery period.",
    "Simvastatin 12h": "Simvastatin treatment for 12 hours.",
    "Simvastatin 24h": "Simvastatin treatment for 24 hours.",
    "Simvastatin 72h": "Simvastatin treatment for 72 hours.",
    "Tnfa": "Tumor necrosis factor alpha (TNF-alpha) treatment; TNF-alpha is a pro-inflammatory cytokine.",
    "control": "Reference condition used as the baseline comparator for this experiment.",
    "iBET151+Tnfa": "Combined iBET151 and TNF-alpha treatment; iBET151 is a BET bromodomain inhibitor and TNF-alpha is a pro-inflammatory cytokine.",
    "iBET152+Tnfa": "Combined iBET152 and TNF-alpha treatment; iBET152 is a BET bromodomain inhibitor and TNF-alpha is a pro-inflammatory cytokine.",
    "negative control": "Negative reference condition included to benchmark nonspecific background signal.",
    "siRNA against ZBTB16": "ZBTB16 knockdown using small interfering RNA (siRNA); ZBTB16 is the target gene being reduced.",
    "1,25D": "Treatment with 1,25-dihydroxyvitamin D3, the active hormonal form of vitamin D.",
    "1,25D+LPS": "Combined treatment with 1,25-dihydroxyvitamin D3 and lipopolysaccharide (LPS); LPS is a bacterial cell-wall component used to trigger inflammatory signaling.",
    "LPS": "Lipopolysaccharide (LPS) treatment; LPS is a bacterial cell-wall component used to trigger inflammatory signaling.",
    "0 minutes_depolarization": "Reference baseline collected immediately before depolarization treatment.",
    "30 minutes_depolarization": "Sample collected 30 minutes after depolarization treatment.",
    "90 minutes_depolarization": "Sample collected 90 minutes after depolarization treatment.",
    "20CAG control": "Control sample with 20 CAG repeats; reference genotype.",
    "22CAG control": "Control sample with 22 CAG repeats; reference genotype.",
    "56CAG": "Sample with 56 CAG trinucleotide repeats in the disease-associated locus.",
    "72CAG": "Sample with 72 CAG trinucleotide repeats in the disease-associated locus.",
    "AD": "Alzheimer disease (AD) condition.",
    "C9-ALS": "C9orf72-associated amyotrophic lateral sclerosis (ALS) condition; C9 refers to the C9orf72 disease-associated genotype.",
    "CHMP2B G26403C heterozygous": "CHMP2B G26403C variant in the heterozygous state; CHMP2B is the gene carrying the sequence change.",
    "CHMP2B G26403C homozygous": "CHMP2B G26403C variant in the homozygous state; CHMP2B is the gene carrying the sequence change.",
    "CHMP2B wild type": "CHMP2B wild-type reference genotype; baseline control with no engineered CHMP2B mutation.",
    "CTL": "Reference condition used as the baseline comparator for this experiment.",
    "CTRL": "Reference condition used as the baseline comparator for this experiment.",
    "HTT KO": "HTT knockout (KO); the HTT gene, which encodes huntingtin, is disrupted.",
    "Isogenic CTRL": "Isogenic control line; matched genetic background reference.",
    "KO_Ngn, Day9": "Knockout (KO) sample collected at neurogenin-driven differentiation day 9; Ngn refers to neurogenin-driven neuronal differentiation.",
    "WT_Ngn, Day9": "Wild-type (WT) sample collected at neurogenin-driven differentiation day 9; Ngn refers to neurogenin-driven neuronal differentiation and this is the reference control.",
    "case": "Comparison condition representing the perturbed, disease-associated, or non-reference state in this experiment.",
    "CHIR+LIF": "Combined CHIR99021 and leukemia inhibitory factor (LIF) treatment; CHIR99021 is a small-molecule GSK3 inhibitor and LIF is a cytokine used to support stem-cell-like states.",
    "CHIR+TTNPB": "Combined CHIR99021 and TTNPB treatment; CHIR99021 is a small-molecule GSK3 inhibitor and TTNPB is a retinoic acid receptor agonist, not a gene.",
    "CT": "Reference condition used as the baseline comparator for this experiment.",
    "FAD": "Familial Alzheimer disease (FAD) condition.",
    "FAD-cJun": "Familial Alzheimer disease (FAD) condition with c-Jun perturbation; c-Jun is the JUN transcription factor pathway target.",
    "K755R/+": "Heterozygous K755R variant genotype; K755R indicates an amino-acid substitution from lysine (K) to arginine (R) at position 755.",
    "K755R/+ hNPCs_FOSL1, FOSL2 and JUNB siRNA for 72 hours": (
        "K755R heterozygous human neural progenitor cells (hNPCs) treated for 72 hours with siRNA targeting the transcription factor genes FOSL1, FOSL2, and JUNB."
    ),
    "K755R/+_non-targeting siRNA for 72 hours": (
        "K755R heterozygous cells treated for 72 hours with non-targeting siRNA; reference control for the siRNA perturbation."
    ),
    "FOXP2KE": "FOXP2 knock-engineered comparison condition.",
    "FOXP2WT": "FOXP2 wild-type comparison condition in the matched experimental series.",
    "FOXP2KE genotype_Lentiviral infection": "FOXP2 knock-engineered condition sampled in the lentiviral infection context.",
    "FOXP2WT_Lentiviral infection": "FOXP2 wild-type condition sampled in the lentiviral infection context.",
    "FOXP2KE_4 days or 28 days after lentiviral infection": "FOXP2 knock-engineered condition sampled 4 or 28 days after lentiviral infection.",
    "FOXP2WT_4 days or 28 days after lentiviral infection": "FOXP2 wild-type condition sampled 4 or 28 days after lentiviral infection.",
    "PSCM": "Pluripotent stem cell medium (PSCM) condition.",
    "R1159Q/+": "Heterozygous R1159Q variant genotype; R1159Q indicates an amino-acid substitution from arginine (R) to glutamine (Q) at position 1159.",
    "R1159Q/+ genotype": "Heterozygous R1159Q variant genotype; R1159Q indicates an amino-acid substitution from arginine (R) to glutamine (Q) at position 1159.",
    "SAD": "Sporadic Alzheimer disease (SAD) condition.",
    "SAD-cJun": "Sporadic Alzheimer disease (SAD) condition with c-Jun perturbation; c-Jun is the JUN transcription factor pathway target.",
    "UTX & JMJD3 KO": "Double knockout (KO) of UTX and JMJD3, two chromatin-regulating genes also known as KDM6A and KDM6B-related demethylase targets in this context.",
    "WT": "Wild-type (WT) reference genotype; baseline control.",
    "wild type": "Wild-type reference genotype; baseline control.",
}


def find_qc_summary(study_dir: Path) -> Path | None:
    preferred = [
        study_dir / "qc_from_batch_2026-07-16" / "report" / "qc_summary.tsv",
        study_dir / "qc_from_batch_2026-07-14" / "report" / "qc_summary.tsv",
        study_dir / "qc_from_batch_2026-07-13" / "report" / "qc_summary.tsv",
        study_dir / "qc_from_batch_2026-07-09" / "report" / "qc_summary.tsv",
        study_dir / "qc_from_batch_2026-07-09" / "qc_summary.tsv",
        study_dir / "qc_from_batch_2026-07-08" / "report" / "qc_summary.tsv",
        study_dir / "qc_from_batch_2026-07-07" / "report" / "qc_summary.tsv",
        study_dir / "qc_from_batch_2026-06-08" / "report" / "qc_summary.tsv",
    ]
    for path in preferred:
        if path.exists():
            return path

    matches = sorted(study_dir.glob("**/qc_summary.tsv"))
    return matches[0] if matches else None


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def merge_fieldnames(existing: list[str], new_fields: list[str]) -> list[str]:
    merged = list(existing)
    for field in new_fields:
        if field not in merged:
            merged.append(field)
    return merged


def sample_id_for_row(row: dict[str, str]) -> str:
    for key in ("run_accession", "sample_id", "srr", "gsm"):
        value = row.get(key, "").strip()
        if value:
            return value
    return ""


def condition_explanation(condition: str) -> str:
    condition = condition.strip()
    if condition in CONDITION_EXPLANATIONS:
        return CONDITION_EXPLANATIONS[condition]
    pretty = condition.replace("_", " ")
    return (
        f"Condition labeled '{pretty}' in the source study metadata; "
        "no more specific abbreviation expansion was available in the deliverables generator."
    )


def condition_role(condition: str) -> str:
    lower = condition.strip().lower()
    reference_tokens = [
        "wild type",
        "control",
        "ctrl",
        "ctl",
        "buffer",
        "dmso",
        "pbs",
        "non-targeting",
        "vehicle",
        "isogenic",
    ]
    perturbation_tokens = [
        "case",
        "familial alzheimer",
        "sporadic alzheimer",
        "k755r",
        "r1159q",
        "56cag",
        "72cag",
        "c9-als",
        "siRNA".lower(),
        "knockdown",
        "tnf",
        "ifn",
        "il6",
        "simvastatin",
        "oxldl",
        "lps",
        "fatty acid",
        "chmp2b g26403c",
    ]
    if any(token in lower for token in reference_tokens):
        return "reference condition"
    if "ko" in lower or "knockout" in lower:
        return "genetic perturbation"
    if lower in {"wt", "ct", "control", "ctrl", "ctl"}:
        return "reference condition"
    if lower in {"ad", "fad", "sad"}:
        return "disease-associated comparison condition"
    if any(token in lower for token in perturbation_tokens) or any(
        token in lower for token in ["heterozygous", "homozygous"]
    ):
        return "comparison condition or perturbation"
    return "experimental condition"


def comparison_note(reference: str, comparison: str) -> str:
    return (
        f"Reference condition {reference}: {condition_explanation(reference)} "
        f"Comparison condition {comparison}: {condition_explanation(comparison)}"
    )


def comparison_description(
    study_name: str,
    reference: str,
    comparison: str,
    reference_count: int,
    comparison_count: int,
) -> str:
    return (
        f"Reference condition {reference} is contrasted with comparison condition {comparison} "
        f"in {study_name} ({reference_count} reference samples and "
        f"{comparison_count} comparison samples)."
    )


def collect_sample_metadata_rows(
    study_dir: Path,
    cell_type_label: str,
    qc_rows: list[dict[str, str]],
) -> tuple[list[dict[str, str]], list[str]]:
    sample_rows = read_tsv(study_dir / "samples.tsv")
    qc_by_accession = {
        row.get("run_accession", "").strip(): row
        for row in qc_rows
        if row.get("run_accession", "").strip()
    }
    qc_columns = [column for column in HUMAN_QC_COLUMNS if qc_rows and column in qc_rows[0]]

    merged_rows: list[dict[str, str]] = []
    for sample_row in sample_rows:
        accession = sample_row.get("run_accession", "").strip()
        qc_row = qc_by_accession.get(accession, {})
        merged = {
            "cell_type": cell_type_label,
            "experiment": sample_row.get("study_id", "").strip() or study_dir.name,
            "condition": sample_row.get("condition", "").strip(),
            "condition_role": condition_role(sample_row.get("condition", "")),
            "condition_explanation": condition_explanation(sample_row.get("condition", "")),
            "sample_id": accession or sample_id_for_row(sample_row),
            "replicate": sample_row.get("replicate", "").strip(),
            "sample_accession": sample_row.get("gsm", "").strip() or sample_row.get("srr", "").strip(),
        }
        for column in qc_columns:
            merged[column] = qc_row.get(column, "").strip()
        merged_rows.append(merged)

    fieldnames = [
        "cell_type",
        "experiment",
        "condition",
        "condition_role",
        "condition_explanation",
        "sample_id",
        "replicate",
        "sample_accession",
    ]
    for column in qc_columns:
        if column not in fieldnames:
            fieldnames.append(column)
    return merged_rows, fieldnames


def build_condition_to_ids(sample_rows: list[dict[str, str]]) -> dict[str, list[str]]:
    condition_to_ids: dict[str, list[str]] = defaultdict(list)
    for row in sample_rows:
        condition = row.get("condition", "").strip()
        sample_id = sample_id_for_row(row)
        if condition and sample_id:
            condition_to_ids[condition].append(sample_id)
    return dict(condition_to_ids)


def collect_experiments(sample_rows: list[dict[str, str]], condition: str) -> str:
    experiments = sorted(
        {
            row.get("study_id", "").strip()
            for row in sample_rows
            if row.get("condition", "").strip() == condition and row.get("study_id", "").strip()
        }
    )
    return ";".join(experiments)


def build_comparison_rows(study_dir: Path) -> tuple[list[dict[str, str]], list[str]] | None:
    study_pairs_path = study_dir / "study_pairs.tsv"
    if not study_pairs_path.exists():
        return None

    sample_rows = read_tsv(study_dir / "samples.tsv")
    pair_rows = read_tsv(study_pairs_path)
    condition_to_ids = build_condition_to_ids(sample_rows)
    comparison_rows: list[dict[str, str]] = []

    for index, pair_row in enumerate(pair_rows, start=1):
        control = pair_row.get("condition_1", "").strip()
        case = pair_row.get("condition_2", "").strip()
        control_ids = condition_to_ids.get(control, [])
        case_ids = condition_to_ids.get(case, []) if case else []
        source_experiment = ";".join(
            sorted(
                {
                    experiment
                    for experiment in (
                        collect_experiments(sample_rows, control),
                        collect_experiments(sample_rows, case) if case else "",
                    )
                    if experiment
                }
            )
        )
        if not source_experiment:
            source_experiment = pair_row.get("study_id", "").strip()

        if case:
            description = comparison_description(
                study_dir.name,
                control,
                case,
                len(control_ids),
                len(case_ids),
            )
            note = comparison_note(control, case)
        else:
            description = (
                f"Reference-only set for {control} in {study_dir.name} "
                f"({len(control_ids)} reference samples)."
            )
            note = f"Reference condition {control}: {condition_explanation(control)}"

        comparison_rows.append(
            {
                "cell_type": study_dir.name.split("_GSE", 1)[0],
                "experiment": source_experiment or study_dir.name,
                "control_condition": control,
                "case_condition": case,
                "control_sample_ids": ";".join(control_ids),
                "case_sample_ids": ";".join(case_ids),
                "description": description,
                "note": note,
            }
        )

    fieldnames = [
        "cell_type",
        "experiment",
        "control_condition",
        "case_condition",
        "control_sample_ids",
        "case_sample_ids",
        "description",
        "note",
    ]
    return comparison_rows, fieldnames


def main() -> None:
    cell_type_rows: dict[Path, list[dict[str, str]]] = defaultdict(list)
    cell_type_fieldnames: dict[Path, list[str]] = {}
    cell_type_labels: dict[Path, str] = {}
    study_count = 0
    comparison_count = 0

    for cell_type_dir in sorted(DELIVERABLES_ROOT.glob("*_tobias_matrices")):
        if not cell_type_dir.is_dir():
            continue

        study_dirs = sorted(path for path in cell_type_dir.iterdir() if path.is_dir())
        for study_dir in study_dirs:
            if "merged_500bp_matrices" in study_dir.name:
                continue
            samples_path = study_dir / "samples.tsv"
            if not samples_path.exists():
                continue

            qc_summary = find_qc_summary(study_dir)
            qc_rows = read_tsv(qc_summary) if qc_summary else []
            sample_rows, sample_fieldnames = collect_sample_metadata_rows(
                study_dir=study_dir,
                cell_type_label=study_dir.name.split("_GSE", 1)[0],
                qc_rows=qc_rows,
            )
            cell_type_rows[cell_type_dir].extend(sample_rows)
            cell_type_labels[cell_type_dir] = study_dir.name.split("_GSE", 1)[0]
            if cell_type_dir in cell_type_fieldnames:
                cell_type_fieldnames[cell_type_dir] = merge_fieldnames(
                    cell_type_fieldnames[cell_type_dir],
                    sample_fieldnames,
                )
            else:
                cell_type_fieldnames[cell_type_dir] = sample_fieldnames
            study_count += 1

            comparison_result = build_comparison_rows(study_dir)
            if comparison_result:
                comparison_rows, comparison_fieldnames = comparison_result
                comparison_path = study_dir / f"{study_dir.name}_comparison_table.tsv"
                write_tsv(comparison_path, comparison_rows, comparison_fieldnames)
                comparison_count += len(comparison_rows)

        if cell_type_dir in cell_type_rows:
            output_path = cell_type_dir / f"{cell_type_labels[cell_type_dir]}_sample_metadata_qc.tsv"
            write_tsv(output_path, cell_type_rows[cell_type_dir], cell_type_fieldnames[cell_type_dir])

    print(f"Generated sample/QC tables for {len(cell_type_rows)} cell types across {study_count} studies.")
    print(f"Generated {comparison_count} comparison rows across experiment-level tables.")


if __name__ == "__main__":
    main()
