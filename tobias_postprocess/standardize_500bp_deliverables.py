#!/usr/bin/env python3
"""Copy merged 500bp deliverables and standardize perturbation labels."""

from __future__ import print_function

import csv
import os
import re


ROOT = "/projectnb/cepinet/users/joeisgod/ATAC_pipeline"
SRC_ROOT = os.path.join(ROOT, "deliverables")
OUT_ROOT = os.path.join(ROOT, "deliverables_readable_500bp_matrices")
MOTIF_SUFFIX_RE = re.compile(r"^(.*?_MA\d+\.\d)_(.+)$")


SPECS = [
    {
        "name": "Endothelial",
        "merged_matrix": os.path.join(
            SRC_ROOT,
            "endothelial_tobias_matrices/Endothelial_cell_merged_500bp_matrices/TFBSlog2FCsum_Endothelial_cell_500bpBins_merged.txt",
        ),
        "merged_direction": os.path.join(
            SRC_ROOT,
            "endothelial_tobias_matrices/Endothelial_cell_merged_500bp_matrices/TF_direction_Endothelial_cell_merged.txt",
        ),
        "outdir": os.path.join(
            OUT_ROOT, "endothelial_tobias_matrices/Endothelial_cell_merged_500bp_matrices"
        ),
        "direction_map": {
            "Diabetic": "Endothelial__Control__Diabetic",
            "Simvastatin_12h": "Endothelial__Control__Simvastatin12h",
            "Simvastatin_24h": "Endothelial__Control__Simvastatin24h",
            "HIT1_IFN": "Endothelial__CTRL1_EGM__HIT1_IFN",
            "HIT1_TNF": "Endothelial__CTRL1_EGM__HIT1_TNF",
            "HIT2_IFN": "Endothelial__CTRL2_IFN__HIT2_IFN",
            "HIT2_TNF": "Endothelial__CTRL2_TNF__HIT2_TNF",
            "IL-1Î_TGF-Î": "Endothelial__Control__IL1b+TGFb",
            "Day_16": "Endothelial__Day0__Day16",
            "Day_44": "Endothelial__Day0__Day44",
            "Day_16_Forced_expression_of_FOXA3_HNF1A_and_HNF6": "Endothelial__Day16__Day16_FOXA3+HNF1A+HNF6",
            "Day_16_with_or_without_CHIR99021": "Endothelial__Day16__Day16_CHIR99021",
            "Day_44_with_or_without_CHIR99021": "Endothelial__Day44__Day44_CHIR99021",
            "Forced_expression_of_FOXA3_HNF1A_and_HNF6_Day_44": "Endothelial__Day44__Day44_FOXA3+HNF1A+HNF6",
            "Day_9_Forced_expression_of_FOXA3_HNF1A_and_HNF6": "Endothelial__Day9__Day9_FOXA3+HNF1A+HNF6",
            "Day_9_with_or_without_CHIR99021": "Endothelial__Day9__Day9_CHIR99021",
            "IL6_72h": "Endothelial__PBS72h__IL6_72h",
            "IL6_72h_W48h": "Endothelial__PBS72hW48h__IL6_72hW48h",
            "Tnfa": "Endothelial__DMSO__TNFa",
            "iBET151_Tnfa": "Endothelial__DMSO__iBET151+TNFa",
            "iBET152_Tnfa": "Endothelial__DMSO__iBET152+TNFa",
            "siRNA_against_ZBTB16": "Endothelial__NegCtrl__siZBTB16",
        },
        "matrix_suffix_map": {
            "Diabetic_2_diabetes_simvastatin": "Endothelial__Control__Diabetic",
            "Simvastatin_12h_2_diabetes_simvastatin": "Endothelial__Control__Simvastatin12h",
            "Simvastatin_24h_2_diabetes_simvastatin": "Endothelial__Control__Simvastatin24h",
            "Simvastatin_12h_14_diabetes_simvastatin": "Endothelial__Diabetic__Simvastatin12h",
            "Simvastatin_24h_14_diabetes_simvastatin": "Endothelial__Diabetic__Simvastatin24h",
            "Simvastatin_24h_26_diabetes_simvastatin": "Endothelial__Simvastatin12h__Simvastatin24h",
            "HIT1_IFN_HIT_IFN_TNF": "Endothelial__CTRL1_EGM__HIT1_IFN",
            "HIT1_TNF_HIT_IFN_TNF": "Endothelial__CTRL1_EGM__HIT1_TNF",
            "HIT2_IFN_HIT_IFN_TNF": "Endothelial__CTRL2_IFN__HIT2_IFN",
            "HIT2_TNF_HIT_IFN_TNF": "Endothelial__CTRL2_TNF__HIT2_TNF",
            "IL-1Î_TGF-Î_TGF_beta": "Endothelial__Control__IL1b+TGFb",
            "Day_16_FOXA3_HNF1A_HNF6_CHIR99021": "Endothelial__Day0__Day16",
            "Day_44_FOXA3_HNF1A_HNF6_CHIR99021": "Endothelial__Day0__Day44",
            "Day_16_Forced_expression_of_FOXA3_HNF1A_and_HNF6_FOXA3_HNF1A_HNF6_CHIR99021": "Endothelial__Day16__Day16_FOXA3+HNF1A+HNF6",
            "Day_16_with_or_without_CHIR99021_FOXA3_HNF1A_HNF6_CHIR99021": "Endothelial__Day16__Day16_CHIR99021",
            "Day_44_with_or_without_CHIR99021_FOXA3_HNF1A_HNF6_CHIR99021": "Endothelial__Day44__Day44_CHIR99021",
            "Forced_expression_of_FOXA3_HNF1A_and_HNF6_Day_44_FOXA3_HNF1A_HNF6_CHIR99021": "Endothelial__Day44__Day44_FOXA3+HNF1A+HNF6",
            "Day_9_Forced_expression_of_FOXA3_HNF1A_and_HNF6_FOXA3_HNF1A_HNF6_CHIR99021": "Endothelial__Day9__Day9_FOXA3+HNF1A+HNF6",
            "Day_9_with_or_without_CHIR99021_FOXA3_HNF1A_HNF6_CHIR99021": "Endothelial__Day9__Day9_CHIR99021",
            "IL6_72h_IL6": "Endothelial__PBS72h__IL6_72h",
            "IL6_72h_W48h_IL6": "Endothelial__PBS72hW48h__IL6_72hW48h",
            "Tnfa_TNFa_BET_inhibitor": "Endothelial__DMSO__TNFa",
            "iBET151_Tnfa_TNFa_BET_inhibitor": "Endothelial__DMSO__iBET151+TNFa",
            "iBET152_Tnfa_TNFa_BET_inhibitor": "Endothelial__DMSO__iBET152+TNFa",
            "siRNA_against_ZBTB16_ZBTB16": "Endothelial__NegCtrl__siZBTB16",
        },
    },
    {
        "name": "Monocytes",
        "merged_matrix": os.path.join(
            SRC_ROOT,
            "monocytes_tobias_matrices/Monocytes_merged_500bp_matrices/TFBSlog2FCsum_Monocytes_500bpBins_merged.txt",
        ),
        "merged_direction": os.path.join(
            SRC_ROOT,
            "monocytes_tobias_matrices/Monocytes_merged_500bp_matrices/TF_direction_Monocytes_merged.txt",
        ),
        "outdir": os.path.join(
            OUT_ROOT, "monocytes_tobias_matrices/Monocytes_merged_500bp_matrices"
        ),
        "direction_map": {
            "1_25D": "Monocytes__Control__1_25D",
            "1_25D_LPS": "Monocytes__Control__1_25D+LPS",
            "LPS": "Monocytes__Control__LPS",
        },
        "matrix_suffix_map": {
            "1_25D_1_25D_LPS": "Monocytes__Control__1_25D",
            "1_25D_LPS_1_25D_LPS": "Monocytes__Control__1_25D+LPS",
            "LPS_1_25D_LPS": "Monocytes__Control__LPS",
        },
    },
    {
        "name": "Cd4T",
        "merged_matrix": os.path.join(
            SRC_ROOT,
            "cd4_tobias_matrices/Cd4_T_merged_500bp_matrices/TFBSlog2FCsum_Cd4_T_500bpBins_merged.txt",
        ),
        "merged_direction": os.path.join(
            SRC_ROOT,
            "cd4_tobias_matrices/Cd4_T_merged_500bp_matrices/TF_direction_Cd4_T_merged.txt",
        ),
        "outdir": os.path.join(OUT_ROOT, "cd4_tobias_matrices/Cd4_T_merged_500bp_matrices"),
        "direction_map": {
            "CD4_T_cell_were_transfected_with_SMAR1_lentivirus_vector": "Cd4T__EmptyVec__SMAR1",
            "Eicosapentaenoic_Acid": "Cd4T__Ethanol__EPA",
            "Oleic_Acid": "Cd4T__Ethanol__OleicAcid",
            "Palmitic_Acid": "Cd4T__Ethanol__PalmiticAcid",
            "oxLDL": "Cd4T__Buffer__oxLDL",
        },
        "matrix_suffix_map": {
            "CD4_T_cell_were_transfected_with_SMAR1_lentivirus_vector_SMAR1": "Cd4T__EmptyVec__SMAR1",
            "Eicosapentaenoic_Acid_fattyacid": "Cd4T__Ethanol__EPA",
            "Oleic_Acid_fattyacid": "Cd4T__Ethanol__OleicAcid",
            "Palmitic_Acid_fattyacid": "Cd4T__Ethanol__PalmiticAcid",
            "oxLDL_oxLDL": "Cd4T__Buffer__oxLDL",
        },
    },
]


def ensure_exists(path):
    if not os.path.exists(path):
        raise IOError("Missing expected file: %s" % path)


def rewrite_matrix_header(spec):
    src = spec["merged_matrix"]
    dst = os.path.join(spec["outdir"], os.path.basename(src))
    suffix_map = spec["matrix_suffix_map"]
    ensure_exists(src)
    with open(src, "r") as rf, open(dst, "w") as wf:
        header = rf.readline().rstrip("\n").split("\t")
        new_header = header[:4]
        unseen = set()
        for field in header[4:]:
            match = MOTIF_SUFFIX_RE.match(field)
            if not match:
                new_header.append(field)
                unseen.add(field)
                continue
            motif, suffix = match.groups()
            new_label = suffix_map.get(suffix)
            if new_label is None:
                new_header.append(field)
                unseen.add(suffix)
            else:
                new_header.append("%s__%s" % (motif, new_label))
        wf.write("\t".join(new_header) + "\n")
        for line in rf:
            wf.write(line)
    return unseen


def rewrite_direction_file(spec):
    src = spec["merged_direction"]
    dst = os.path.join(spec["outdir"], os.path.basename(src))
    direction_map = spec["direction_map"]
    ensure_exists(src)
    unseen = set()
    with open(src, "r") as rf, open(dst, "w") as wf:
        reader = csv.reader(rf, delimiter="\t")
        writer = csv.writer(wf, delimiter="\t", lineterminator="\n")
        header = next(reader)
        writer.writerow(header)
        perturb_idx = header.index("perturbation")
        for row in reader:
            old = row[perturb_idx]
            if old in direction_map:
                row[perturb_idx] = direction_map[old]
            else:
                unseen.add(old)
            writer.writerow(row)
    return unseen


def write_mapping(spec):
    outpath = os.path.join(spec["outdir"], "label_mapping.tsv")
    with open(outpath, "w") as wf:
        wf.write("context\told_label\tnew_label\n")
        for old, new in sorted(spec["direction_map"].items()):
            wf.write("direction\t%s\t%s\n" % (old, new))
        for old, new in sorted(spec["matrix_suffix_map"].items()):
            wf.write("matrix_header_suffix\t%s\t%s\n" % (old, new))


def main():
    for spec in SPECS:
        if not os.path.isdir(spec["outdir"]):
            os.makedirs(spec["outdir"])
        unseen_matrix = rewrite_matrix_header(spec)
        unseen_direction = rewrite_direction_file(spec)
        write_mapping(spec)
        if unseen_matrix:
            print("[warn] %s unmapped matrix suffixes: %s" % (spec["name"], sorted(unseen_matrix)))
        if unseen_direction:
            print("[warn] %s unmapped direction labels: %s" % (spec["name"], sorted(unseen_direction)))
        print("[done] %s -> %s" % (spec["name"], spec["outdir"]))


if __name__ == "__main__":
    main()
