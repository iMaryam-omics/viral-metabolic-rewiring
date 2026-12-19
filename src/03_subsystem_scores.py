"""
Step 3 - Read the expression changes on the metabolic network.

For every contrast and every Human-GEM subsystem, the log2 fold changes of the
subsystem's genes are compared with those of all other tested genes
(two-sided Mann-Whitney U, Benjamini-Hochberg across subsystems). The score is
therefore a shift of a whole metabolic subsystem relative to the rest of the
transcriptome, not the behaviour of a single gene - which is what makes it
readable: every hit points at a named part of metabolism.

Input : results/de/*.tsv, data/metabolic_subsystems.tsv
Output: results/subsystem_scores.tsv, results/subsystem_matrix.tsv
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

DE_DIR = Path("results/de")
PRIOR = Path("data/metabolic_subsystems.tsv")
MIN_IN_SET = 8     # genes of the subsystem that must survive expression filtering

# container categories of the model, not real metabolic subsystems
EXCLUDE = {"Isolated", "Transport reactions", "Exchange/demand reactions",
           "Miscellaneous", "Artificial reactions", "Pool reactions"}

prior = {}
for line in PRIOR.read_text().splitlines()[1:]:
    name, _, genes = line.split("\t")
    if name in EXCLUDE:
        continue
    prior[name] = set(genes.split(","))
print(f"prior: {len(prior)} metabolic subsystems")

rows = []
for path in sorted(DE_DIR.glob("*.tsv")):
    contrast = path.stem
    de = pd.read_csv(path, sep="\t", index_col=0)
    de = de.dropna(subset=["log2FoldChange"])
    lfc = de["log2FoldChange"]

    recs = []
    for name, genes in prior.items():
        inside = lfc.index.intersection(genes)
        if len(inside) < MIN_IN_SET:
            continue
        a = lfc.loc[inside].to_numpy()
        b = lfc.drop(index=inside).to_numpy()
        stat, p = mannwhitneyu(a, b, alternative="two-sided")
        recs.append({
            "contrast": contrast,
            "subsystem": name,
            "n_genes": len(inside),
            "median_lfc": float(np.median(a)),
            "median_lfc_background": float(np.median(b)),
            "p": p,
        })

    d = pd.DataFrame(recs)
    d["padj"] = multipletests(d["p"], method="fdr_bh")[1]
    # direction and size of the shift, used for the figure
    d["shift"] = d["median_lfc"] - d["median_lfc_background"]
    rows.append(d)
    n = int((d.padj < 0.05).sum())
    print(f"  {contrast:24s} {len(d)} subsystems scored, {n} at FDR 5%")

scores = pd.concat(rows, ignore_index=True).sort_values(["contrast", "padj"])
scores.to_csv("results/subsystem_scores.tsv", sep="\t", index=False)

matrix = scores.pivot(index="subsystem", columns="contrast", values="shift")
sig = scores.pivot(index="subsystem", columns="contrast", values="padj") < 0.05
# keep subsystems that move significantly in at least two contrasts
matrix = matrix.loc[sig.sum(axis=1) >= 2]
matrix.to_csv("results/subsystem_matrix.tsv", sep="\t")
print(f"\nwritten: results/subsystem_scores.tsv "
      f"and results/subsystem_matrix.tsv ({matrix.shape[0]} subsystems)")
