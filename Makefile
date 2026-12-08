SHELL := /bin/bash
PY    ?= python3
PROCS ?= 8

RMSK   ?= refs/rmsk.txt
GENOME ?= refs/genome/GRCh38.primary_assembly.genome.fa

# Canonical result: 100-copy locus scan.  results/locus_scan is the legacy
# 50-copy run and must not be used for derived tables.
SCAN_DIR   ?= results/locus_scan_v4
MAX_COPIES ?= 100
BOOT       ?= 1000
SEED       ?= 20261207

.PHONY: all refs refs-genome motifs scan specificity merge derive control validate clean

all: motifs scan derive

# download the two motif libraries and hg38 rmsk (~500 MB)
refs:
	bash scripts/fetch_refs.sh

# additionally download GRCh38 primary assembly and index it (~950 MB)
refs-genome:
	bash scripts/fetch_refs.sh --with-genome

# merge JASPAR + HOCOMOCO into one MEME file and an index
motifs:
	$(PY) scripts/prepare_motifs.py

# main result: subfamily x TF motif table (canonical 100-copy v4)
scan:
	$(PY) scripts/scan_motifs_locus.py \
	  --rmsk $(RMSK) --genome $(GENOME) --procs $(PROCS) \
	  --outdir $(SCAN_DIR) --max-copies $(MAX_COPIES)

# recompute specificity from existing raw tables only; never reruns FIMO
specificity:
	$(PY) scripts/specificity_bootstrap.py \
	  --scan-dir $(SCAN_DIR) --out $(SCAN_DIR)/tf_specificity.tsv \
	  --boot $(BOOT) --seed $(SEED)

# join corrected specificity to the scan evidence and write CSV
merge: specificity
	$(PY) scripts/merge_specificity.py \
	  --scan-dir $(SCAN_DIR) --specificity $(SCAN_DIR)/tf_specificity.tsv \
	  --out $(SCAN_DIR)/erv_subfamily_tf_motifs_merged.csv

# lightweight reproducibility target when v4 raw tables already exist
derive: merge

# negative control: same pipeline on order-1 Markov copies of each locus
control:
	$(PY) scripts/scan_motifs_locus.py \
	  --rmsk $(RMSK) --genome $(GENOME) --procs $(PROCS) \
	  --max-copies $(MAX_COPIES) --pseudo-observed \
	  --outdir results/locus_control_v4

# literature check: LTR7/LTR7B/HERVH-int/MER41 against known TFs
validate:
	$(PY) scripts/validate_locus_level.py \
	  --rmsk $(RMSK) --genome $(GENOME)

clean:
	rm -rf work $(SCAN_DIR) results/locus_control_v4 \
	  results/locus_scan results/locus_control results/locus_check
