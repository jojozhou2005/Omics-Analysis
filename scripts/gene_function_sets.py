#!/usr/bin/env python3
"""Inflammation and aging gene sets used to annotate genes near repressor CREs.

Sources (refs/gene_sets/, downloaded 2026-10-21):
  MSigDB 2025.1  mh.all / m5.go.bp (mouse), h.all / c5.go.bp (human)
      https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.{Mm,Hs}/
  GenAge build 21  human_genes.zip (genage_human.csv), models_genes.zip (genage_models.csv)
      https://genomics.senescence.info/genes/

GO made "aging" (GO:0007568) obsolete, so MSigDB 2025.1 has no GOBP_AGING. Aging is covered by
cellular senescence / lifespan GO terms and GenAge. For mouse, GenAge human genes are matched by
symbol ignoring case (an approximate ortholog mapping).
"""

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SETS_DIR = ROOT / "refs/gene_sets"
GMT = {
    "mouse": ["mh.all.v2025.1.Mm.symbols.gmt", "m5.go.bp.v2025.1.Mm.symbols.gmt"],
    "human": ["h.all.v2025.1.Hs.symbols.gmt", "c5.go.bp.v2025.1.Hs.symbols.gmt"],
}
INFLAMMATION_SETS = [
    "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_IL6_JAK_STAT3_SIGNALING",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_COMPLEMENT",
    "GOBP_INFLAMMATORY_RESPONSE", "GOBP_REGULATION_OF_INFLAMMATORY_RESPONSE", "GOBP_NEUROINFLAMMATORY_RESPONSE",
    "GOBP_RESPONSE_TO_MOLECULE_OF_BACTERIAL_ORIGIN",  # includes response to LPS
]
AGING_SETS = [
    "GOBP_CELLULAR_SENESCENCE", "GOBP_REGULATION_OF_CELLULAR_SENESCENCE", "GOBP_DETERMINATION_OF_ADULT_LIFESPAN",
    "GENAGE_HUMAN", "GENAGE_MOUSE_MODELS",
]
CATEGORIES = {"inflammation": INFLAMMATION_SETS, "aging": AGING_SETS}


def _short(name):
    return name.replace("HALLMARK_", "H:").replace("GOBP_", "GO:").replace("GENAGE_", "GenAge:")


def load_gene_functions(species):
    """Return ({SYMBOL_UPPER: {"inflammation": [set,...], "aging": [set,...]}}, {category: set of genes}).

    Keys are upper-cased so mouse GenAge-human matching ignores case; look genes up with .upper().
    """
    wanted = set(INFLAMMATION_SETS) | set(AGING_SETS)
    members = {}
    for fname in GMT[species]:
        with open(SETS_DIR / fname) as handle:
            for line in handle:
                f = line.rstrip("\n").split("\t")
                if f[0] in wanted:
                    members[f[0]] = {g.upper() for g in f[2:] if g}
    with open(SETS_DIR / "human_genes/genage_human.csv", newline="") as handle:
        members["GENAGE_HUMAN"] = {r["symbol"].upper() for r in csv.DictReader(handle)}
    if species == "mouse":
        with open(SETS_DIR / "models_genes/genage_models.csv", newline="") as handle:
            members["GENAGE_MOUSE_MODELS"] = {r["symbol"].upper() for r in csv.DictReader(handle)
                                              if r["organism"] == "Mus musculus"}
    missing = [s for s in wanted if s not in members and not (s == "GENAGE_MOUSE_MODELS" and species == "human")]
    if missing:
        print(f"  warning: gene sets not found for {species}: {missing}")

    by_gene, by_category = {}, {}
    for category, names in CATEGORIES.items():
        by_category[category] = set()
        for name in names:
            for gene in members.get(name, ()):
                by_gene.setdefault(gene, {c: [] for c in CATEGORIES})[category].append(_short(name))
                by_category[category].add(gene)
    return by_gene, by_category


def annotate(gene, by_gene):
    hits = by_gene.get(gene.upper(), {})
    return {f"{c}_sets": ",".join(hits.get(c, [])) for c in CATEGORIES}
