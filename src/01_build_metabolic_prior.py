"""
Step 1 - Build the prior-knowledge layer.

Human-GEM is a genome-scale metabolic network: reactions, the genes that
encode their enzymes, and the metabolic subsystem each reaction belongs to.
Here it is collapsed into gene sets - one set of gene symbols per subsystem -
so that expression changes can later be read on the network instead of on an
unstructured gene list.

Input : Human-GEM.yml, genes.tsv  (SysBioChalmers/Human-GEM)
Output: data/metabolic_subsystems.tsv
"""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

GEM_DIR = Path(sys.argv[1] if len(sys.argv) > 1 else "../human-gem/model")
OUT = Path("data/metabolic_subsystems.tsv")
MIN_GENES = 5   # subsystems smaller than this are too noisy to score

# --- ENSG -> gene symbol -------------------------------------------------
symbol = {}
with open(GEM_DIR / "genes.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        syms = (row.get("geneSymbols") or "").split(";")
        if syms and syms[0]:
            symbol[row["genes"]] = syms[0]
print(f"genes.tsv          : {len(symbol):,} ENSG -> symbol")

# --- walk the model, pair each reaction's genes with its subsystem --------
ENSG = re.compile(r"ENSG\d+")
subsystems = defaultdict(set)
genes_here, in_subsystem, n_rxn = [], False, 0

with open(GEM_DIR / "Human-GEM.yml") as fh:
    for line in fh:
        s = line.strip()
        if s.startswith("- id: MAR"):
            genes_here, in_subsystem, n_rxn = [], False, n_rxn + 1
        elif s.startswith("- gene_reaction_rule:"):
            genes_here = ENSG.findall(s)
            in_subsystem = False
        elif s == "- subsystem:":
            in_subsystem = True
        elif in_subsystem and s.startswith("- "):
            # the list item that follows the "subsystem:" key
            name = s[2:].strip().strip('"').strip("'")
            if name:
                for g in genes_here:
                    if g in symbol:
                        subsystems[name].add(symbol[g])
            in_subsystem = False
        elif s.startswith("- "):
            in_subsystem = False

kept = {k: v for k, v in subsystems.items() if len(v) >= MIN_GENES}
print(f"Human-GEM.yml      : {n_rxn:,} reactions")
print(f"subsystems         : {len(subsystems)} total, {len(kept)} with >= {MIN_GENES} genes")
print(f"genes in those sets: {len(set().union(*kept.values())):,}")

OUT.parent.mkdir(exist_ok=True)
with open(OUT, "w") as fh:
    fh.write("subsystem\tn_genes\tgenes\n")
    for name in sorted(kept):
        g = sorted(kept[name])
        fh.write(f"{name}\t{len(g)}\t{','.join(g)}\n")
print(f"written            : {OUT}")
