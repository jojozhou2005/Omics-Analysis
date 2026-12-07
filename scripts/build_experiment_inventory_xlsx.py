#!/usr/bin/env python3
"""Excel inventory of every microglia ATAC experiment we have, with its category. Mouse and human are on
separate sheets (never in one table).

Sources: summary_<sp>/study_table_<sp>.tsv (contrasts in the all-CRE analysis, incl. QC-dropped ones),
config/microglia_comparisons.tsv, batch/Microglia/*/samples.tsv (other processed batches and the batches
submitted on 2026-12-07).

Usage: python3 scripts/build_experiment_inventory_xlsx.py
Output: deliverables/microglia_repressor_loss_CREs/microglia_experiment_inventory.xlsx
"""
import csv
from collections import Counter, OrderedDict
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "deliverables/microglia_repressor_loss_CREs"
BATCH = ROOT / "batch/Microglia"
OUT = DB / "microglia_experiment_inventory.xlsx"

CATEGORIES = OrderedDict([
    ("Acute inflammation", ("Single stimulus (LPS, IFN, cytokine), harvested within ~3 days", "DCE9F7")),
    ("Post-acute (after single LPS)", ("Single LPS, harvested weeks later (resolution); not 'chronic'", "E4EEF9")),
    ("Repeated inflammation / tolerance", ("Two or more LPS exposures (innate immune memory)", "D6E4F0")),
    ("Chronic inflammation", ("Weeks of ongoing inflammatory insult (e.g. cuprizone demyelination)", "FBE3D0")),
    ("Alzheimer's disease model", ("Amyloid models (5xFAD, APP/PS1), with or without treatment", "F8D7DA")),
    ("Stroke / injury", ("Ischaemic stroke and other CNS injury", "FFF0C2")),
    ("Infection", ("Virus infection of microglia", "E6DDF2")),
    ("Accelerated aging", ("Progeroid models", "EDE7DF")),
    ("Genetic (no stimulus)", ("Knockout / genotype comparison without an inflammatory stimulus", "E8E8E8")),
    ("Other context", ("Genotype, differentiation, xenotransplantation, lipid state", "F2F2F2")),
])

COLS = ["Category", "Stimulus / model", "GEO", "Comparison ID", "Control", "Treatment", "Exposure (dose, route, timing)",
        "Age", "Cell population", "n control", "n treatment", "Status", "QC", "In all-CRE analysis",
        "CREs opened (FDR 5%)", "CREs closed (FDR 5%)", "Matched RNA-seq", "Batch folder", "Notes"]


def read_tsv(p):
    with open(p) as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


# ---- contrasts already in the analysis (study tables) -------------------------------------------------
STIM = {  # comparison_id -> (category, stimulus)
    "GSE122768_CD452_LPS_vs_nt_pooled": ("Acute inflammation", "LPS i.p."),
    "GSE201815_LPS": ("Acute inflammation", "LPS i.p. (control offspring)"),
    "GSE201815_MIA_LPS": ("Acute inflammation", "LPS i.p. (offspring of maternal immune activation)"),
    "GSE208346_3month_LPS": ("Acute inflammation", "LPS i.p."),
    "GSE208346_14month_LPS": ("Acute inflammation", "LPS i.p."),
    "GSE208346_24month_LPS": ("Acute inflammation", "LPS i.p."),
    "GSE220041_sham_vs_tFCI_pooled": ("Stroke / injury", "Transient focal cerebral ischaemia"),
    "GSE220041_tFCI_WT_vs_miKO": ("Genetic (no stimulus)", "Microglial HDAC3 KO after stroke"),
    "GSE266421_5xFAD": ("Alzheimer's disease model", "5xFAD, plaque-associated (X04+) microglia"),
    "GSE296025_5xFAD_CD11cneg": ("Alzheimer's disease model", "5xFAD, CD11c- microglia"),
    "GSE296025_5xFAD_CD11cpos": ("Alzheimer's disease model", "5xFAD, CD11c+ microglia"),
    "GSE231401_IRF8KO": ("Genetic (no stimulus)", "IRF8 KO"),
    "GSE266421_IRF8KO": ("Genetic (no stimulus)", "IRF8 KO"),
    "GSE278447_SgshKO": ("Genetic (no stimulus)", "Sgsh KO (lysosomal storage)"),
    "GSE227605_Ercc1_6wk": ("Accelerated aging", "Ercc1 deficiency"),
    "GSE227605_Ercc1_12wk": ("Accelerated aging", "Ercc1 deficiency"),
    "GSE206479": ("Acute inflammation", "IFN-beta"),
    "GSE309354": ("Acute inflammation", "IFN-gamma"),
}


def existing(sp):
    cfg = {c["comparison_id"]: c for c in read_tsv(ROOT / "config/microglia_comparisons.tsv")}
    rows = []
    for r in read_tsv(DB / f"summary_{sp}/study_table_{sp}.tsv"):
        cid = r["comparison_id"]; c = cfg.get(cid, {})
        cat, stim = STIM[cid]
        dropped = r["qc_status"] == "DROPPED"
        rows.append({
            "Category": cat, "Stimulus / model": stim, "GEO": r["study"], "Comparison ID": cid,
            "Control": r["control_group"], "Treatment": c.get("treatment", r["treatment_group"]),
            "Exposure (dose, route, timing)": r["exposure_dose_schedule_duration"], "Age": r["age"],
            "Cell population": r["cell_population"], "n control": r["n_control"], "n treatment": r["n_treatment"],
            "Status": "Dropped (strict QC: < 2 passing replicates)" if dropped else "Analysed",
            "QC": r["qc_status"], "In all-CRE analysis": "no" if dropped else "yes",
            "CREs opened (FDR 5%)": "" if dropped else r["FDR05_opened"],
            "CREs closed (FDR 5%)": "" if dropped else r["FDR05_closed"],
            "Matched RNA-seq": r["matched_rnaseq"], "Batch folder": c.get("batch_dir", ""), "Notes": r["note"],
        })
    return rows


# ---- other processed batches that are not in the CRE analysis --------------------------------------------
OTHER = {  # folder -> category, stimulus, note
    "mus_musculus/GSE271652_mouse": ("Acute inflammation", "LPS 5 mg/kg i.p., 72 h",
                                     "Excluded: GEO cell type is astrocyte-enriched (ACSA-2+) cortex, not microglia; single LPS/saline pairs"),
    "human/Microglia_GSE205807_HIV-1_Disease-related": ("Infection", "HIV-1 (GKO reporter), active vs latent", ""),
    "human/Microglia_GSE205915_20260723192515_HIV_latency_qc_review": ("Infection", "HIV-1 (GKO reporter), active vs latent", ""),
    "human/Microglia_GSE226690_20260723192019_xenotransplantation_qc_review": ("Other context", "Xenotransplantation time course", ""),
    "human/Microglia_GSE254205_20260723165856_APOE33_iMG_LD": ("Other context", "Lipid-droplet+ vs - iMG (APOE3/3)", ""),
    "human/Microglia_GSE263804_20260723191701_iMG_differentiation": ("Other context", "iMG differentiation / media", ""),
    "human/Microglia_GSE271384_20260723170441_APOE": ("Other context", "APOE2/3/4 vs APOE KO", "AD risk genotype, no stimulus"),
    "human/Microglia_GSE306987_20260720213733_MEF2C": ("Genetic (no stimulus)", "MEF2C KO / HET", ""),
}

# ---- batches submitted 2026-12-07 -----------------------------------------------------------------------
NEW = {  # folder -> category per contrast (by treatment condition), stimulus, exposure, age, cell population, note
    "mus_musculus/GSE157234_LPS_ip_timecourse_mouse": dict(
        cat={"LPS_12h": "Acute inflammation", "LPS_24h": "Acute inflammation", "LPS_2wk": "Post-acute (after single LPS)"},
        stim="LPS i.p. (septicaemia model)", exp="LPS i.p., single injection; harvest 12 h, 24 h or 2 wk",
        age="adult (confirm from PMID 33049219)", cell="CD45int CD11b+ sorted microglia",
        note="Two untreated sets: batch A is the control for 12 h / 24 h, batch B (same sequencing run as 2 wk) for 2 wk"),
    "mus_musculus/GSE218424_IL33_icv_mouse": dict(
        cat="Acute inflammation", stim="IL-33 i.c.v.", exp="IL-33 or vehicle i.c.v., harvest 4 h", age="P30",
        cell="cortical microglia (sorted)", note=""),
    "mus_musculus/GSE270935_repeated_LPS_mouse": dict(
        cat={"PBS_LPS": "Acute inflammation", "PBS_BLZ_LPS": "Acute inflammation"},
        cat_default="Repeated inflammation / tolerance", stim="LPS i.p., single or repeated; +/- BLZ945 microglia repopulation",
        exp="1 mg/kg LPS i.p. at 10 wk and/or 1 wk later; BLZ945 depletion/repopulation in the B arms",
        age="15 wk at harvest (10 wk at first challenge)", cell="sorted microglia, pooled mice per library",
        note="PBS-LPS vs LPS-LPS = tolerance (memory) contrast"),
    "mus_musculus/GSE302858_cuprizone_mouse": dict(
        cat="Chronic inflammation", stim="Cuprizone demyelination", exp="0.2% cuprizone diet 4 wk (WT) or 5 wk (Cx3cr1-Cre)",
        age="adult (confirm from paper)", cell="FACS microglia; treated groups are CD229/CD11c/Clec7a subsets",
        note="Subset and treatment are confounded (untreated = bulk homeostatic microglia)"),
    "mus_musculus/GSE147495_APPPS1_IL33_AD_mouse": dict(
        cat="Alzheimer's disease model", stim="APP/PS1 + IL-33 treatment", exp="IL-33 vs vehicle in APP/PS1 mice",
        age="confirm from PMID 32320664", cell="sorted microglia",
        note="No WT control in the ATAC; this is a treatment effect inside the AD model"),
    "human/Microglia_GSE355989_20261207113959_iMG_LPS": dict(
        cat="Acute inflammation", stim="LPS (iPSC-derived microglia, 3 differentiation protocols)", exp="LPS in vitro (dose/time: see paper)",
        age="in vitro iPSC-MG (KOLF2.1J)", cell="iPSC-derived microglia (Liu iTF, Draeger 6-TF, Abud)", note="One contrast per protocol"),
    "human/Microglia_GSE299828_20261207113959_LPS_IFNg": dict(
        cat="Acute inflammation", stim="LPS + IFN-gamma", exp="LPS 100 ng/ml + IFN-gamma 20 ng/ml, 24 h",
        age="in vitro iPSC-MG, day 18 (KOLF2.1J)", cell="iTF-microglia", note=""),
}


def batch_contrasts(folder):
    d = BATCH / folder
    sm = read_tsv(d / "samples.tsv")
    gsms = {}
    for r in sm:
        gsms.setdefault(r["condition"], set()).add(r.get("gsm") or r["run_accession"])
    pairs = read_tsv(d / "study_pairs.tsv")
    return sm[0]["study_id"], [(p["condition_1"], p["condition_2"], len(gsms.get(p["condition_1"], ())),
                                len(gsms.get(p["condition_2"], ()))) for p in pairs]


def other_rows(sp):
    rows = []
    for folder, (cat, stim, note) in OTHER.items():
        if folder.startswith("human") != (sp == "human"):
            continue
        gse, pairs = batch_contrasts(folder)
        for a, b, na, nb in pairs:
            excluded = "Excluded" in note
            rows.append({"Category": cat, "Stimulus / model": stim, "GEO": gse, "Comparison ID": f"{gse}: {b} vs {a}",
                         "Control": a, "Treatment": b, "n control": na, "n treatment": nb,
                         "Status": "Excluded" if excluded else "Processed in myelin batch (footprints); not in CRE analysis",
                         "In all-CRE analysis": "no", "Batch folder": f"batch/Microglia/{folder}", "Notes": note})
    return rows


def new_rows(sp):
    rows = []
    for folder, m in NEW.items():
        if folder.startswith("human") != (sp == "human"):
            continue
        gse, pairs = batch_contrasts(folder)
        for a, b, na, nb in pairs:
            cat = m["cat"].get(b, m.get("cat_default")) if isinstance(m["cat"], dict) else m["cat"]
            rows.append({"Category": cat, "Stimulus / model": m["stim"], "GEO": gse, "Comparison ID": f"{gse}: {b} vs {a}",
                         "Control": a, "Treatment": b, "Exposure (dose, route, timing)": m["exp"], "Age": m["age"],
                         "Cell population": m["cell"], "n control": na, "n treatment": nb,
                         "Status": "New: submitted to myelin pipeline 2026-12-07 (not yet QC'd)", "QC": "pending",
                         "In all-CRE analysis": "not yet", "Batch folder": f"batch/Microglia/{folder}", "Notes": m["note"]})
    return rows


def write_sheet(ws, rows):
    order = list(CATEGORIES)
    rows.sort(key=lambda r: (order.index(r["Category"]), r["GEO"], r["Comparison ID"]))
    ws.append(COLS)
    for c in ws[1]:
        c.font = Font(bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="1F3A5F")
        c.alignment = Alignment(wrap_text=True, vertical="center")
    for r in rows:
        ws.append([_num(r.get(k, "")) for k in COLS])
        fill = PatternFill("solid", fgColor=CATEGORIES[r["Category"]][1])
        for c in ws[ws.max_row]:
            c.fill = fill; c.alignment = Alignment(wrap_text=True, vertical="top")
    widths = [24, 30, 11, 34, 22, 26, 34, 20, 30, 9, 9, 30, 9, 10, 11, 11, 24, 40, 46]
    for i, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(i)].width = w
    ws.freeze_panes = "E2"
    ws.auto_filter.ref = ws.dimensions


def _num(v):
    try:
        return int(v)
    except (TypeError, ValueError):
        return v


def main():
    wb = Workbook()
    readme = wb.active; readme.title = "README"
    data = {sp: existing(sp) + other_rows(sp) + new_rows(sp) for sp in ("mouse", "human")}
    for sp in ("mouse", "human"):
        write_sheet(wb.create_sheet(sp.capitalize()), data[sp])

    readme.append(["Microglia ATAC-seq experiments: inventory"]); readme["A1"].font = Font(bold=True, size=14)
    readme.append(["One row per contrast (treatment vs its own control, same study). Mouse and human are on separate sheets."])
    readme.append(["Made by scripts/build_experiment_inventory_xlsx.py; rerun it after adding studies."])
    readme.append([])
    readme.append(["Category", "Definition"]); [setattr(c, "font", Font(bold=True)) for c in readme[readme.max_row]]
    for k, (d, col) in CATEGORIES.items():
        readme.append([k, d]); readme.cell(readme.max_row, 1).fill = PatternFill("solid", fgColor=col)
    for sp in ("mouse", "human"):
        readme.append([])
        readme.append([f"{sp.capitalize()}: contrasts per category", "Analysed", "Dropped / excluded", "Other processed", "New (submitted 2026-12-07)", "Total"])
        [setattr(c, "font", Font(bold=True)) for c in readme[readme.max_row]]
        for k in CATEGORIES:
            rs = [r for r in data[sp] if r["Category"] == k]
            if not rs:
                continue
            st = Counter(r["Status"].split(" ")[0].rstrip(":") for r in rs)
            readme.append([k, st["Analysed"], st["Dropped"] + st["Excluded"], st["Processed"], st["New"], len(rs)])
    readme.append([])
    readme.append(["Status", "Meaning"]); [setattr(c, "font", Font(bold=True)) for c in readme[readme.max_row]]
    for s, m in [("Analysed", "In the all-CRE differential analysis under strict QC (summary_<species>/global_cre_differential/)"),
                 ("Dropped", "Failed strict QC (< 2 passing replicates in a group)"),
                 ("Excluded", "Not microglia or no replicates"),
                 ("Processed in myelin batch", "Aligned + footprinted, but not part of the repressor/CRE question"),
                 ("New", "Batch created and submitted 2026-12-07; QC and age check still to do")]:
        readme.append([s, m])
    readme.column_dimensions["A"].width = 38
    for col in "BCDEF":
        readme.column_dimensions[col].width = 22
    readme.column_dimensions["B"].width = 70
    wb.save(OUT)
    print(f"wrote {OUT}: mouse {len(data['mouse'])} contrasts, human {len(data['human'])} contrasts")


if __name__ == "__main__":
    main()
