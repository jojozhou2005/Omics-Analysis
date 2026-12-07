#!/usr/bin/env python3
"""TF-level repressor binding for every comparison in config/microglia_comparisons.tsv.

Writes to summary_<species>/tf_level/<name>_<species>.tsv (layout: microglia_config.py):
  comparisons              the comparison inventory (copied from the config, with motif counts)
  tf_binding_long          one row per comparison x candidate motif, native BINDetect values
  single_pair_consistency  per study of single-sample pairs: how many pairs show lower binding

Usage: build_microglia_tf_database.py <comparisons.tsv>
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from microglia_config import load_comparisons, summary_dir, write_by_species  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
BATCH_ROOT = ROOT / "batch/Microglia"
CANDIDATES = {
    "MA0598.4": "EHF", "MA0527.2": "ZBTB33", "MA1513.2": "KLF15", "MA1961.2": "PATZ1", "MA1650.2": "ZBTB14",
    "MA1971.2": "ZBED2", "MA1515.2": "KLF2", "MA1578.2": "VEZF1", "MA0138.3": "REST", "MA0463.3": "BCL6",
    "MA1112.3": "NR4A1", "MA0605.3": "ATF3", "MA1988.2": "ATF3",
}


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main():
    config = Path(sys.argv[1])
    out = lambda name: lambda sp: summary_dir(sp) / "tf_level" / f"{name}_{sp}.tsv"
    comparisons = load_comparisons(config)
    long_rows = []
    for cfg in comparisons:
        source = BATCH_ROOT / cfg["batch_dir"] / cfg["bindetect_dir"] / "bindetect_results.txt"
        t, c = cfg["treatment"], cfg["control"]
        found = 0
        for native in read_tsv(source):
            if native["motif_id"] not in CANDIDATES:
                continue
            found += 1
            score = float(native[f"{t}_{c}_change"])
            long_rows.append({
                "comparison_id": cfg["comparison_id"], "species": cfg["species"], "genome": cfg["genome"],
                "category": cfg["category"], "design": cfg["design"], "study": cfg["study"],
                "n_control": cfg["n_control"], "n_treatment": cfg["n_treatment"], "age": cfg.get("age", ""),
                "TF": CANDIDATES[native["motif_id"]], "motif_id": native["motif_id"], "motif_name_in_source": native["name"],
                "motif_cluster": native["cluster"], "total_TFBS": native["total_tfbs"],
                "control_mean_score": native[f"{c}_mean_score"], "treatment_mean_score": native[f"{t}_mean_score"],
                "differential_binding_score": native[f"{t}_{c}_change"], "pvalue": native[f"{t}_{c}_pvalue"],
                "tobias_highlighted": native[f"{t}_{c}_highlighted"] == "True",
                "direction": "lower" if score < 0 else "higher" if score > 0 else "none",
                "source_file": str(source),
            })
        if found != len(CANDIDATES):
            raise ValueError(f"{cfg['comparison_id']}: found {found} of {len(CANDIDATES)} candidate motifs")
        cfg["candidate_motifs_found"] = found
    fields = list(long_rows[0].keys())
    by_species = lambda r: r["species"]
    write_by_species(out("tf_binding_long"), long_rows, fields, by_species)
    write_by_species(out("comparisons"), comparisons, list(comparisons[0].keys()), by_species)

    # Single-sample pairs are not replicate tests; summarise direction consistency instead.
    pairs = defaultdict(lambda: {"pairs": 0, "lower": 0, "lower_highlighted": 0, "higher_highlighted": 0})
    for r in long_rows:
        if r["design"] != "single_pair":
            continue
        group = r["study"] + (" " + r["comparison_id"].split("_")[1] if r["study"] == "GSE122768" else "")
        p = pairs[(group, r["species"], r["age"], r["TF"], r["motif_id"])]
        p["pairs"] += 1
        p["lower"] += r["direction"] == "lower"
        p["lower_highlighted"] += r["direction"] == "lower" and r["tobias_highlighted"]
        p["higher_highlighted"] += r["direction"] == "higher" and r["tobias_highlighted"]
    write_by_species(out("single_pair_consistency"),
                     [{"group": g, "species": sp, "age": age, "TF": tf, "motif_id": m, **v}
                      for (g, sp, age, tf, m), v in sorted(pairs.items())],
                     ["group", "age", "TF", "motif_id", "pairs", "lower", "lower_highlighted", "higher_highlighted"],
                     by_species)
    print(f"comparisons={len(comparisons)} rows={len(long_rows)} single_pair_groups={len({k[0] for k in pairs})}")


if __name__ == "__main__":
    main()
