"""
Step 2 - Differential expression, one contrast per infection.

Every virus is compared only with the mock samples processed alongside it in
the same GEO series and the same cell line, so cell line and batch cannot be
confounded with infection. Interferon-beta treatment is included as a
non-viral control: it shows what the host does when the antiviral programme
alone is switched on.

Input : data/GSE147507_RawReadCounts_Human.tsv.gz
Output: results/de/<contrast>.tsv
"""
import gzip
import warnings
from pathlib import Path

import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

warnings.filterwarnings("ignore")

COUNTS = Path("data/GSE147507_RawReadCounts_Human.tsv.gz")
OUTDIR = Path("results/de")
MIN_COUNT = 10        # a gene must reach this in at least MIN_SAMPLES samples
MIN_SAMPLES = 2

# contrast -> (series, cell line, treatment label in the column names)
CONTRASTS = {
    "NHBE_SARS-CoV-2":      ("Series1", "NHBE",      "SARS-CoV-2"),
    "A549_SARS-CoV-2":      ("Series2", "A549",      "SARS-CoV-2"),
    "A549_RSV":             ("Series3", "A549",      "RSV"),
    "A549_IAV":             ("Series4", "A549",      "IAV"),
    "A549_SARS-CoV-2_hiMOI":("Series5", "A549",      "SARS-CoV-2"),
    "A549-ACE2_SARS-CoV-2": ("Series6", "A549-ACE2", "SARS-CoV-2"),
    "Calu3_SARS-CoV-2":     ("Series7", "Calu3",     "SARS-CoV-2"),
    "A549_RSV_rep":         ("Series8", "A549",      "RSV"),
    "A549_HPIV3":           ("Series8", "A549",      "HPIV3"),
    "NHBE_IAV":             ("Series9", "NHBE",      "IAV"),
    "NHBE_IAV-dNS1":        ("Series9", "NHBE",      "IAVdNS1"),
    "NHBE_IFNB_12h":        ("Series9", "NHBE",      "IFNB_12h"),   # non-viral control
}


def main():
    with gzip.open(COUNTS, "rt") as fh:
        counts = pd.read_csv(fh, sep="\t", index_col=0)
    counts = counts.loc[~counts.index.duplicated()]
    print(f"counts: {counts.shape[0]:,} genes x {counts.shape[1]} samples")

    OUTDIR.mkdir(parents=True, exist_ok=True)
    summary = []

    for name, (series, cell, treat) in CONTRASTS.items():
        prefix = f"{series}_{cell}_"
        treated = [c for c in counts.columns if c.startswith(prefix + treat + "_")]
        mock = [c for c in counts.columns if c.startswith(prefix + "Mock_")]
        if len(treated) < 2 or len(mock) < 2:
            print(f"  skip {name}: {len(treated)} treated / {len(mock)} mock")
            continue

        sub = counts[mock + treated]
        keep = (sub >= MIN_COUNT).sum(axis=1) >= MIN_SAMPLES
        sub = sub.loc[keep]

        meta = pd.DataFrame(
            {"condition": ["mock"] * len(mock) + ["infected"] * len(treated)},
            index=mock + treated,
        )
        dds = DeseqDataSet(counts=sub.T, metadata=meta, design="~condition",
                           refit_cooks=True, quiet=True)
        dds.deseq2()
        res = DeseqStats(dds, contrast=["condition", "infected", "mock"], quiet=True)
        res.summary()
        df = res.results_df.sort_values("padj")
        df.index.name = "gene"
        df.to_csv(OUTDIR / f"{name}.tsv", sep="\t")

        sig = int((df.padj < 0.05).sum())
        summary.append((name, len(mock), len(treated), sub.shape[0], sig))
        print(f"  {name:24s} {len(mock)}v{len(treated)}  "
              f"{sub.shape[0]:,} genes tested  {sig:,} at FDR 5%")

    pd.DataFrame(summary, columns=["contrast", "n_mock", "n_infected",
                                   "n_genes_tested", "n_sig_fdr05"]
                 ).to_csv("results/de_summary.tsv", sep="\t", index=False)
    print("\nwritten: results/de/ and results/de_summary.tsv")


if __name__ == "__main__":
    main()
