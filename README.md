# Do unrelated viruses rewire host metabolism in the same way?

A small, reproducible analysis of public lung-cell RNA sequencing, read on a
genome-scale metabolic network rather than on a flat gene list.

![metabolic subsystems across viruses](results/figures/fig1_subsystem_heatmap.png)

## Question

Four unrelated respiratory viruses — SARS-CoV-2, RSV, HPIV3 and influenza A —
were grown in the same panel of human lung cells, each with its own mock
control. That makes one question answerable directly: **is there a metabolic
programme that all of them impose on the host, or does each virus do something
of its own?**

And a second question that decides how the first one should be read: a virus
switches on the interferon response, and the interferon response alone changes
a cell's physiology. **So is any metabolic shift simply the antiviral
programme, rather than something the virus does to metabolism?** The dataset
contains interferon-beta-treated cells with no virus, used here as a non-viral
control column. It is a partial proxy only: one cytokine stands in for a response
that also runs through other interferon types and NF-kB.

## Approach

1. **Prior knowledge first.** Human-GEM, a genome-scale metabolic
   reconstruction, supplies the gene–reaction associations and the subsystem
   each reaction belongs to. These are collapsed into 114 metabolic gene sets (container categories such as transport removed).
   Expression changes are read on this structure, so every result names a part
   of metabolism rather than a gene nobody can place.
2. **Twelve matched contrasts.** Each infection is compared with the mock
   samples run beside it in the same GEO series and cell line (DESeq2 via
   pydeseq2), so cell line and batch cannot stand in for infection.
3. **Competitive subsystem scores.** For each contrast, the log2 fold changes
   of a subsystem's genes are compared with those of all other tested genes
   (Mann-Whitney U, Benjamini-Hochberg across subsystems). The score is a shift
   of a subsystem *relative to the rest of the transcriptome*, which is what
   keeps a global change in library composition from being read as metabolism.

## What came out

**A shared core of catabolism goes down.** Oxidative phosphorylation,
fatty-acid oxidation, the TCA cycle, pyruvate metabolism, and glycine/serine/
threonine metabolism fall significantly in six of the eleven infections, across
three virus families. Cholesterol biosynthesis is the sharpest single effect in
SARS-CoV-2 (median log2FC 1.4 below background in Calu-3).

**Interferon-beta alone does not reproduce it.** Interferon-beta alone moves
1,883 genes at FDR 5% — a real response — but **not one** of the 86 metabolic
subsystems shifts significantly. The rightmost column of the heatmap is flat.
Interferon-beta is one cytokine, not the whole antiviral programme, so this does
not rule out an interferon-driven mechanism in general. What it does show is that
the metabolic shift is not explained by interferon-beta exposure on its own.

**The effect tracks how productive the infection is.** The contrasts with
little transcriptional response (A549 at low MOI, which lacks ACE2) show
nothing; Calu-3 and ACE2-expressing A549 show the most. This is the expected
dose behaviour and is a point in favour of the signal being real.

![shared core](results/figures/fig2_shared_core.png)

## Limits

- Bulk RNA from cell lines. Transcript level is not flux; a metabolic model
  can be constrained by these data but was not solved here.
- Two of the contrasts have only two replicates per group.
- Subsystem membership in Human-GEM is coarse, and genes belong to several
  subsystems, so neighbouring sets are not independent.
- The interferon control is one cytokine, in a single cell type, at one time
  point. It cannot speak for the antiviral response as a whole.

## Next steps

- Add a protein layer. Published proteomics of infected cells would show
  whether the transcript shift reaches enzyme abundance.
- Move from gene sets to the network itself: constrain the Human-GEM model with
  the expression data and compare predicted flux distributions between viruses.
- Ask whether the shift is in transcript level alone or also in isoform and
  3'UTR usage of the metabolic genes, which the raw reads would support.

## Reproducing

```bash
pip install -r requirements.txt
make            # downloads both inputs, then runs all four steps
```

| step | script | output |
|---|---|---|
| 1 | `src/01_build_metabolic_prior.py` | `data/metabolic_subsystems.tsv` |
| 2 | `src/02_differential_expression.py` | `results/de/`, `results/de_summary.tsv` |
| 3 | `src/03_subsystem_scores.py` | `results/subsystem_scores.tsv` |
| 4 | `src/04_figures.py` | `results/figures/` |

## Sources

- Blanco-Melo et al., *Cell* 2020. Counts: NCBI GEO, GSE147507.
- Robinson et al., *Science Signaling* 2020. Human-GEM:
  github.com/SysBioChalmers/Human-GEM.
