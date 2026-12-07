#!/usr/bin/env python3
"""2 x 2 motif test: which change removed LXR / NR4A1 / GFI1 between the DAR ranking and the core-marker test?

The 19 Oct ranking tested opened DARs against stable peaks matched on GC x promoter; the 25 Oct marker test tested
tier1 core CREs against stable CREs matched on GC x promoter x baseMean. Both the set and the background changed.
Here every set is tested against both backgrounds, on one CRE universe and one motif-site source:

  sets        opened DARs of each core LPS comparison (padj < 0.05, log2FC > 0), and tier1 opened CREs
  backgrounds stable CREs (as in build_inflammation_marker_cres.py), BG_PER_MARKER per set CRE, matched on
              gc_prom = GC quintile x promoter, or gc_prom_bm = GC quintile x promoter x mean-baseMean quintile
  test        CREs with >= 1 TOBIAS site of the motif, set vs background, two-sided Fisher, BH over the table

Exploratory: writes only to summary_mouse/inflammation_markers/exploratory_20261028_2x2/.
Usage: explore_motif_set_background_2x2.py <config>
"""
import bisect
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_inflammation_marker_cres import (BG_LFC, BG_PADJ, BG_PER_MARKER, CORE_COMPARISONS, MARKER_COMPARISONS,  # noqa: E402
                                            OUTDIR, SEED, call, cre_features, fnum, merge_cres, motif_sites, peak_key,
                                            tier, write_with_criteria)
from build_repressor_cre_table import bh, fisher_two_sided  # noqa: E402
from microglia_config import da_dir, load_comparisons, read_tsv  # noqa: E402

EXPDIR = OUTDIR / "exploratory_20261028_2x2"
BACKGROUNDS = {"gc_prom": lambda s: s[:2], "gc_prom_bm": lambda s: s}


def main():
    allcfg = {c["comparison_id"]: c for c in load_comparisons(Path(sys.argv[1]))}
    cfgs = [allcfg[c] for c in MARKER_COMPARISONS]
    age = {c["comparison_id"]: c["age"] for c in cfgs}
    studies = defaultdict(list)
    for c in cfgs:
        studies[c["study"]].append(c["comparison_id"])
    EXPDIR.mkdir(parents=True, exist_ok=True)
    workdir = EXPDIR / ".work"
    workdir.mkdir(exist_ok=True)

    # same CRE universe, calls and tiers as build_inflammation_marker_cres.py
    da = {c["comparison_id"]: {peak_key(r["peak_id"]): {"log2FC": float(r["log2FC"]), "pvalue": fnum(r["pvalue"]),
                                                       "padj": fnum(r["padj"]), "baseMean": float(r["baseMean"])}
                               for r in read_tsv(da_dir(c) / "peak_differential_accessibility.tsv")} for c in cfgs}
    cres = {f"{ch}:{s}-{e}": (ch, s, e, m) for ch, s, e, m in merge_cres({p for res in da.values() for p in res})}
    cre_of_peak = {p: cid for cid, (_, _, _, members) in cres.items() for p in members}
    rows = []
    for cid, (_, _, _, members) in cres.items():
        row, means = {"cre": cid}, []
        for comp in MARKER_COMPARISONS:
            hits = [da[comp][p] for p in members if p in da[comp]]
            res = min(hits, key=lambda h: h["pvalue"] if h["pvalue"] is not None else 2) if hits else None
            row[f"{comp}__log2FC"] = res["log2FC"] if res else ""
            row[f"{comp}__padj"] = res["padj"] if res and res["padj"] is not None else ""
            row[f"{comp}__call"] = call(res)
            if res:
                means.append(res["baseMean"])
        row["n_tested"] = sum(row[f"{c}__call"] != "NA" for c in MARKER_COMPARISONS)
        row["n_sig_up"] = sum(row[f"{c}__call"] == "up" for c in MARKER_COMPARISONS)
        row["n_sig_down"] = sum(row[f"{c}__call"] == "down" for c in MARKER_COMPARISONS)
        row["mean_baseMean"] = sum(means) / len(means) if means else 0
        row["tier"] = tier(row, "up", studies)[0]
        rows.append(row)
    print(f"{len(rows)} CREs; tier1 up = {sum(r['tier'] == 'tier1' for r in rows)}", flush=True)

    gc, promoter = cre_features(cres, cfgs[0]["genome"], workdir)
    tested_all = [r for r in rows if r["n_tested"] == len(MARKER_COMPARISONS)]
    gcs = sorted(gc[r["cre"]] for r in tested_all)
    gc_cuts = [gcs[int(len(gcs) * q / 5)] for q in (1, 2, 3, 4)]
    bms = sorted(r["mean_baseMean"] for r in tested_all)
    bm_cuts = [bms[int(len(bms) * q / 5)] for q in (1, 2, 3, 4)]
    for r in rows:
        r["stratum"] = (bisect.bisect_right(gc_cuts, gc.get(r["cre"], 0)), r["cre"] in promoter,
                        bisect.bisect_right(bm_cuts, r["mean_baseMean"]))
    stable = [r for r in tested_all if r["n_sig_up"] + r["n_sig_down"] == 0 and all(
        float(r[f"{c}__padj"] if r[f"{c}__padj"] != "" else 1) > BG_PADJ and abs(r[f"{c}__log2FC"]) < BG_LFC
        for c in MARKER_COMPARISONS)]

    sets = {f"DAR_opened {c} [{age[c]}]": [r for r in rows if r[f"{c}__call"] == "up"] for c in CORE_COMPARISONS}
    sets["tier1_opened (core)"] = [r for r in rows if r["tier"] == "tier1"]
    backgrounds = {}
    for set_name, members in sets.items():
        for bg_name, key in BACKGROUNDS.items():
            pool = defaultdict(list)
            for r in stable:
                pool[key(r["stratum"])].append(r)
            rng = random.Random(SEED)
            bg = []
            for stratum, n in sorted(Counter(key(r["stratum"]) for r in members).items(), key=str):
                bg += rng.sample(pool[stratum], min(len(pool[stratum]), n * BG_PER_MARKER))
            backgrounds[set_name, bg_name] = bg
            print(f"{set_name} n={len(members)} | {bg_name} background n={len(bg)}", flush=True)

    keep = {r["cre"] for m in sets.values() for r in m} | {r["cre"] for b in backgrounds.values() for r in b}
    sites = motif_sites(cfgs, {p: c for p, c in cre_of_peak.items() if c in keep})
    tests = []
    for (set_name, bg_name), bg in backgrounds.items():
        members = sets[set_name]
        for kind in ("repressor", "activator"):
            for name in sorted({n for r in members + bg for n in sites[kind][r["cre"]]}, key=str.upper):
                a = sum(name in sites[kind][r["cre"]] for r in members)
                c = sum(name in sites[kind][r["cre"]] for r in bg)
                b, d = len(members) - a, len(bg) - c
                tests.append({"set": set_name, "background": bg_name, "motif_kind": kind, "motif": name,
                              "set_n": len(members), "set_with_motif": a, "set_fraction": round(a / len(members), 3),
                              "background_n": len(bg), "background_with_motif": c,
                              "background_fraction": round(c / len(bg), 3),
                              "median_baseMean_set": sorted(r["mean_baseMean"] for r in members)[len(members) // 2],
                              "median_baseMean_background": sorted(r["mean_baseMean"] for r in bg)[len(bg) // 2],
                              "odds_ratio": round(a * d / (b * c), 3) if b and c else "inf",
                              "fisher_p": fisher_two_sided(a, b, c, d)})
    for t, q in zip(tests, bh([t["fisher_p"] for t in tests])):
        t["padj_bh"] = f"{q:.3g}"
        t["fisher_p"] = f"{t['fisher_p']:.3g}"
        t["median_baseMean_set"] = round(t["median_baseMean_set"], 1)
        t["median_baseMean_background"] = round(t["median_baseMean_background"], 1)
    header = [
        "Exploratory 2 x 2 (set x background) motif test. Made by scripts/explore_motif_set_background_2x2.py.",
        f"CRE universe, calls and tier1 as in build_inflammation_marker_cres.py ({', '.join(f'{c} ({age[c]} old)' for c in MARKER_COMPARISONS)}).",
        "Sets: opened DARs per core LPS comparison (padj < 0.05, log2FC > 0); tier1 opened CREs.",
        f"Backgrounds: stable CREs (tested in all 5, padj > {BG_PADJ} and |log2FC| < {BG_LFC} in each), {BG_PER_MARKER} per set CRE, "
        "matched on gc_prom = GC quintile x promoter (TSS +/- 2 kb) or gc_prom_bm = also mean-baseMean quintile.",
        "Motif sites: TOBIAS BINDetect *_all.bed (sequence match) of GSE201815 and GSE208346. Two-sided Fisher; BH over the table.",
        "Not identical to the 19 Oct DAR ranking (that used Mantel-Haenszel over all stable peaks of one comparison).",
    ]
    write_with_criteria(EXPDIR / "motif_set_x_background_mouse.tsv", tests, list(tests[0].keys()), header,
                        "one row per set x background x motif.")
    focus = {"Nr1h3", "Nr1H2", "NR4A1", "GFI1", "NR3C1", "Atf3", "Nfe2l2", "KLF4", "NFIL3", "FOSL1", "CEBPB"}
    for t in tests:
        if t["motif"] in focus:
            print(f"{t['set'][:38]:<38} {t['background']:<10} {t['motif']:<7} OR {t['odds_ratio']:<6} padj {t['padj_bh']}")


if __name__ == "__main__":
    main()
