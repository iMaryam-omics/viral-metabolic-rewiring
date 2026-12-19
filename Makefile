GEO = https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147507/suppl/GSE147507_RawReadCounts_Human.tsv.gz
GEM = https://github.com/SysBioChalmers/Human-GEM

all: data prior de scores figures

data:
	mkdir -p data
	test -f data/GSE147507_RawReadCounts_Human.tsv.gz || curl -L -o data/GSE147507_RawReadCounts_Human.tsv.gz $(GEO)
	test -d human-gem || git clone --depth 1 $(GEM) human-gem

prior:   ; python3 src/01_build_metabolic_prior.py human-gem/model
de:      ; python3 src/02_differential_expression.py
scores:  ; python3 src/03_subsystem_scores.py
figures: ; python3 src/04_figures.py

.PHONY: all data prior de scores figures
