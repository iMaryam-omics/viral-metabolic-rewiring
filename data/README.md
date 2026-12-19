# Data

Nothing in this folder is tracked, because both inputs are public and are
downloaded by `make data`.

1. **Counts** - GSE147507 (Blanco-Melo et al., *Cell* 2020), raw read counts
   for the human samples.
   `GSE147507_RawReadCounts_Human.tsv.gz`, 21,797 genes x 78 samples.

2. **Metabolic network** - Human-GEM (SysBioChalmers/Human-GEM), used for the
   gene-reaction associations and the subsystem each reaction belongs to.
   `src/01_build_metabolic_prior.py` turns it into
   `metabolic_subsystems.tsv`.
