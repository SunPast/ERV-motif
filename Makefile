SHELL := /bin/bash
PY    ?= python3
PROCS ?= 8

RMSK   ?= refs/rmsk.txt
GENOME ?= refs/genome/GRCh38.primary_assembly.genome.fa

.PHONY: all refs refs-genome motifs scan control validate clean

all: motifs scan

# download the two motif libraries and hg38 rmsk (~500 MB)
refs:
	bash scripts/fetch_refs.sh

# additionally download GRCh38 primary assembly and index it (~950 MB)
refs-genome:
	bash scripts/fetch_refs.sh --with-genome

# merge JASPAR + HOCOMOCO into one MEME file and an index
motifs:
	$(PY) scripts/prepare_motifs.py

# main result: subfamily x TF motif table
scan:
	$(PY) scripts/scan_motifs_locus.py \
	  --rmsk $(RMSK) --genome $(GENOME) --procs $(PROCS)

# negative control: same pipeline on order-1 Markov copies of each locus
control:
	$(PY) scripts/scan_motifs_locus.py \
	  --rmsk $(RMSK) --genome $(GENOME) --procs $(PROCS) \
	  --pseudo-observed --outdir results/locus_control

# literature check: LTR7/LTR7B/HERVH-int/MER41 against known TFs
validate:
	$(PY) scripts/validate_locus_level.py \
	  --rmsk $(RMSK) --genome $(GENOME)

clean:
	rm -rf work results/locus_scan results/locus_control results/locus_check
