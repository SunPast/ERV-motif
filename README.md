# ERV-motif

Which transcription factors could bind the LTRs of each human endogenous
retrovirus (ERV) subfamily?

This repository answers that with a reproducible motif scan. It takes the 693,078
ERV loci annotated by RepeatMasker in hg38, reconstructs one consensus sequence
per subfamily, and then scans up to 50 real genomic copies per subfamily against
JASPAR 2024 and HOCOMOCO v14. Every copy is paired with a length-matched order-1
Markov control, so a motif only survives if it is more common on real copies than
on shuffled sequence with the same dinucleotide composition.

The output is a static annotation table, independent of any sample or cohort:

| | |
|---|---|
| rows | 87,867 (subfamily × motif) |
| subfamilies covered | 516 of 550 |
| motifs tested | 2,386 |
| transcription factors | 1,509 |
| supported by both libraries | 14,441 |
| high-confidence subset (both libraries, q < 0.01) | 13,093 |

## Quick start

```bash
git clone https://github.com/SunPast/ERV-motif.git
cd ERV-motif

make refs          # JASPAR + HOCOMOCO + hg38 rmsk, ~500 MB
make refs-genome   # GENCODE v34 primary assembly + faidx, ~950 MB
make motifs        # merge the two libraries into one MEME file
make scan          # per-subfamily scan; needs MEME Suite (see below)
```

`make scan` also needs `fimo` and `fasta-get-markov` from MEME Suite; install it
before running the last step. A single subfamily takes a couple of minutes:

```bash
python3 scripts/scan_motifs_locus.py --rmsk refs/rmsk.txt \
  --genome refs/genome/GRCh38.primary_assembly.genome.fa \
  --names THE1B --outdir results/the1b
```

## Install

`fimo` and `fasta-get-markov` from MEME Suite >= 5.4 are required; the scripts
look for them on `PATH`, then in `tools/meme/bin/`, and also accept `$FIMO` and
`$FASTA_GET_MARKOV`.

```bash
# easiest
conda install -c bioconda meme samtools

# or build from source (needed on hosts without conda)
curl -LO https://meme-suite.org/meme/meme-software/5.5.9/meme-5.5.9.tar.gz
tar xzf meme-5.5.9.tar.gz && cd meme-5.5.9
./configure --prefix=$PWD/../tools/meme --enable-build-libxml2 --enable-build-libxslt
make && make install
```

Python 3.8+ with the standard library only. No third-party packages.

## Reference data

Nothing biological is committed to this repository except the 550 consensus
sequences and two small lookup tables. Downloads are pinned by sha256 in
`scripts/fetch_refs.sh`, and `bash scripts/fetch_refs.sh --check` verifies them.

| file | source | size |
|---|---|---|
| `refs/archives/jaspar.meme.zip` | JASPAR 2024 CORE vertebrates non-redundant | 0.4 MB |
| `refs/archives/hocomoco14_core_pwm.tar.gz` | HOCOMOCO v14 CORE | 0.8 MB |
| `refs/archives/rmsk.txt.gz` | UCSC hg38 `rmsk` table | 140 MB |
| `refs/genome/*.fa.gz` | GENCODE v34 primary assembly | 950 MB |

Committed instead:

| file | content |
|---|---|
| `refs/consensus/consensus.fa` | 550 subfamily consensus sequences |
| `refs/consensus/consensus_summary.tsv` | copies, length, coverage, N/IUPAC fraction |
| `refs/subfamilies.csv` | `subfamily,family` for all 550 ERV subfamilies |
| `refs/gene_motif_map.tsv` | `motif_id,source,gene,accession` for the 2,474 motifs |

## Method

**1. Consensus per subfamily.** RepeatMasker's `repStart` anchors only the start of
each copy and ignores indels, so projecting genomic copies onto it drifts by a few
bases per hundred and mixes reading frames (measured agreement with a held-out set:
50-60%, i.e. noise). Instead the consensus is rebuilt by alignment and per-column
voting, the same principle as RepeatModeler: take the longest copy among the 10%
least-diverged as a seed, align every copy to it (800 bp windows, 600 bp step for
long elements), call each column, iterate three times. A column becomes `N` below
`max(10, 5%)` coverage, an IUPAC code when the minor allele reaches 25%, otherwise
the majority base.

Repbase itself is not used: hg38 was masked with library 20140131, which is no
longer redistributable, and Dfam 3.x has drifted more than a decade from it. The
consensus is therefore reconstructed from this project's own rmsk coordinates so
that the motif layer and the expression layer share one reference. Dfam is used
only as an external check: THE1B agrees at 0.906 and LTR10A at 0.870 over the
aligned region.

**2. Scan real copies, not the consensus.** A consensus is a single sequence, so
after correcting for ~2,500 motifs a 400-500 bp element has almost no power, and
majority voting erases motifs that only some copies carry. Measured: the
consensus-level scan kept 3,746 rows, but 49% of them reappeared on order-1
controls. Scanning up to 50 real copies per subfamily, each with its own control,
drops the control false-positive rate to 0.3% and recovers the known biology
(LTR7B carries KLF4 in 76% of copies versus 34% in controls).

**3. Statistics.** FIMO (`p < 1e-4`) on observed and control copies; for each motif
count copies with at least one hit, test `k_obs` against `p0 = (k_ctrl + 0.5)/(n+1)`,
then Benjamini-Hochberg across all motifs within the subfamily. Keep rows with
`q < 0.05`, carriage >= 20%, and >= 3 copies. Pairs that also survive on the
control run are blacklisted.

## Output

`results/locus_scan/erv_subfamily_tf_motifs.tsv`:

| column | meaning |
|---|---|
| `subfamily`, `family` | ERV subfamily and family (rmsk nomenclature) |
| `motif_id` | `JASPAR_MA0039.5` or `HOCOMOCO_KLF4.H14MO.0` |
| `source` | model library; a TF present in both appears twice, which is not a duplicate |
| `tf_gene` | transcription factor symbol |
| `n_copies_with_hit`, `n_copies` | copies carrying the motif, copies tested (<= 50) |
| `frac_copies_with_hit` | carriage rate; the quantity to compare across subfamilies |
| `frac_control_copies_with_hit` | same rate on matched order-1 controls |
| `p_binomial`, `q_bh` | per-motif test, BH-corrected within the subfamily |
| `n_sources_support` | 1 or 2 libraries; single-library rows are systematically weaker |

`frac_copies_with_hit` describes the subfamily's conserved sequence. It is not
ChIP evidence and does not mean every genomic copy, or every sample, carries a
bound factor.

## Limits

- Consensus length follows the seed copy; subfamilies without a full-length copy
  can be 10-30 bp short at either end (LTR motifs are mostly internal).
- Low-copy subfamilies (LTR10A has 313 loci) sit close to the coverage threshold
  in terminal columns.
- The 50 copies per subfamily are 90-95% identical to each other, so carriage
  rates are not independent observations.
- 34 subfamilies are absent from the output: too few copies, too short, or nothing
  passed correction.
- `ratio` is undefined (stored as `NULL` in the companion database) when the
  control rate is zero.

## Layout

```
scripts/fetch_refs.sh        download + checksum reference data
scripts/prepare_motifs.py    JASPAR + HOCOMOCO -> combined_pwm.meme + motif_index.tsv
scripts/build_consensus.py   rebuild refs/consensus from rmsk + genome
scripts/scan_motifs_locus.py main analysis
scripts/scan_motifs.py       deprecated consensus-level scan (kept for the comparison above)
scripts/validate_consensus.py     Dfam cross-check
scripts/validate_locus_level.py   literature cross-check (LTR7/LTR7B/HERVH-int/MER41)
refs/                        small committed references; downloads land here too
results/                     output (git-ignored)
work/                        intermediates (git-ignored)
```

## Related

- [ERV-pipeline](https://github.com/SunPast/ERV-pipeline) - sample-level
  quantification of ERV expression with TEtranscripts, Telescope, SQuIRE and
  ERVmap. Join this table to it on `subfamily`.

## Citation

If you use this table, cite the motif databases it is built from (JASPAR 2024,
HOCOMOCO v14), RepeatMasker/UCSC rmsk for the loci, and MEME Suite for FIMO.

## License

MIT. See [LICENSE](LICENSE). Reference data keep their own licenses: JASPAR is
CC BY 4.0, HOCOMOCO is available for academic use, UCSC and GENCODE data are
freely redistributable under their own terms.
