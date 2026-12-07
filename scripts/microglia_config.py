#!/usr/bin/env python3
"""Shared rules for config/microglia_comparisons.tsv and the tables built from it.

1. Every comparison carries an age label (`age`, with `age_note` and `age_source`). Loading
   the config fails if one is missing, so new comparisons cannot enter the outputs unlabelled.
   In vitro human cells are labelled with differentiation time and the donor age of the line.
2. Human and mouse results are never mixed in one table: cross-comparison tables are written
   once per species (write_by_species).
3. Deliverables are organised per dataset (`dataset_folder`, e.g. GSE208346_aging_LPS):

   deliverables/microglia_repressor_loss_CREs/
     enrichment_long_{mouse,human}.tsv     every motif x comparison, all datasets of that species
     <dataset_folder>/
       accessibility/                      featureCounts over the study's peaks
       accessibility/<comparison>/         DESeq2 per comparison
       motif_enrichment/                   <comparison>_motif_enrichment.tsv, _repressor_opened_CREs.tsv
       tobias_footprint/<motif>/           <comparison>_sites / _footprint_change_CREs / _binding_vs_accessibility
     summary_{mouse,human}/                cross-dataset tables of one species (consistency, candidate
                                           CREs, ranking, TOBIAS summaries, footprint_overlap/, tf_level/)
     presentation_deck/  archive/
"""

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "deliverables/microglia_repressor_loss_CREs"
SPECIES = ("mouse", "human")
MISSING_AGE = ("", "na", "n/a", "nr", "n.r.", "unknown", "not reported")


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def missing_age(age):
    age = age.strip().lower()
    return age in MISSING_AGE or age.startswith("n/a")


def load_comparisons(path):
    """Read the comparisons config; stop if any comparison lacks an age, species or dataset folder."""
    rows = read_tsv(path)
    bad_age = [r["comparison_id"] for r in rows if missing_age(r.get("age", ""))]
    if bad_age:
        raise SystemExit(f"{path}: no age label for {bad_age}. Find it in GEO / the paper and fill "
                         f"age, age_note, age_source before running.")
    bad_species = [r["comparison_id"] for r in rows if r["species"] not in SPECIES]
    if bad_species:
        raise SystemExit(f"{path}: species must be one of {SPECIES} for {bad_species}")
    bad_folder = [r["comparison_id"] for r in rows if not r.get("dataset_folder", "").startswith(r["study"])]
    if bad_folder:
        raise SystemExit(f"{path}: dataset_folder must be <study>_<short description> for {bad_folder}")
    return rows


def dataset_dir(cfg):
    return DB / cfg["dataset_folder"]


def counts_dir(cfg):
    return dataset_dir(cfg) / "accessibility"


def da_dir(cfg):
    return counts_dir(cfg) / cfg["comparison_id"]


def enrichment_dir(cfg):
    return dataset_dir(cfg) / "motif_enrichment"


def footprint_dir(cfg, motif_tag):
    return dataset_dir(cfg) / "tobias_footprint" / motif_tag


def summary_dir(species):
    return DB / f"summary_{species}"


def write_by_species(path_for, rows, fields, species_of):
    """Write rows to path_for(species), one file per species; species_of(row) -> 'mouse' | 'human'."""
    for sp in SPECIES:
        sub = [r for r in rows if species_of(r) == sp]
        target = Path(path_for(sp))
        if sub:
            write_tsv(target, sub, fields)
        elif target.exists():
            target.unlink()
