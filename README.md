# ERV-motif

Which transcription factors could bind the LTRs of each human endogenous
retrovirus (ERV) subfamily?

This repository answers that with a reproducible motif scan. It takes the 693,078
ERV loci annotated by RepeatMasker in hg38, reconstructs one consensus sequence
per subfamily, and then scans up to 100 real genomic copies per subfamily against
JASPAR 2024 and HOCOMOCO v14. Every copy is paired with five length-matched
order-1 Markov controls, so a motif only survives if it is more common on real
copies than on shuffled sequence with the same dinucleotide composition.

The canonical result is `results/locus_scan_v4` (100-copy scan). The older
`results/locus_scan` (50-copy scan) is legacy, is not used by any reproducibility
command, and is ignored by Git together with the other result directories.

The output is a static annotation table, independent of any sample or cohort:

| | |
|---|---|
| canonical scan rows | 159,658 (subfamily × motif) |
| subfamilies covered | 542 of 550 have passing motifs (546 have raw scans) |
| motifs tested | 2,474 |
| TF hypotheses tested | 1,552 |
| supported by both libraries | 27,840 |
| high-confidence subset (both libraries, q < 0.01) | 25,709 |

## Quick start

```bash
git clone https://github.com/SunPast/ERV-motif.git
cd ERV-motif

make refs          # JASPAR + HOCOMOCO + hg38 rmsk, ~500 MB
make refs-genome   # GENCODE v34 primary assembly + faidx, ~950 MB
make motifs        # merge the two libraries into one MEME file
make scan          # canonical 100-copy scan into results/locus_scan_v4
make derive        # specificity + merged CSV from existing v4 raw tables only
```

`make derive` does not run FIMO or genome alignment. It is the lightweight
reproduction command when `results/locus_scan_v4/raw/` already exists. The
equivalent explicit commands are:

```bash
python3 scripts/specificity_bootstrap.py \
  --scan-dir results/locus_scan_v4 \
  --out results/locus_scan_v4/tf_specificity.tsv --boot 1000 --seed 20261207
python3 scripts/merge_specificity.py \
  --scan-dir results/locus_scan_v4 \
  --specificity results/locus_scan_v4/tf_specificity.tsv \
  --out results/locus_scan_v4/erv_subfamily_tf_motifs_merged.csv
```

`make scan` also needs `fimo` and `fasta-get-markov` from MEME Suite; install the
suite before running `make scan`. A single subfamily takes a couple of minutes:

```bash
python3 scripts/scan_motifs_locus.py --rmsk refs/rmsk.txt \
  --genome refs/genome/GRCh38.primary_assembly.genome.fa \
  --names THE1B --outdir results/the1b --max-copies 100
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

Python 3.8+ is required. The scan uses the standard library; the derived
specificity table requires NumPy, and the CSV merge additionally requires
pandas.

## Reference data

Nothing biological is committed to this repository except the consensus
sequences and two small lookup tables. Downloads are pinned by sha256 in
`scripts/fetch_refs.sh`, and `bash scripts/fetch_refs.sh --check` verifies them.

| file | source | size |
|---|---|---|
| `refs/archives/jaspar.meme.zip` | JASPAR 2024 CORE vertebrates non-redundant | 0.4 MB |
| `refs/archives/hocomoco14_core_pwm.tar.gz` | HOCOMOCO v14 CORE | 0.8 MB |
| `refs/archives/rmsk.txt.gz` | UCSC hg38 `rmsk` table | 140 MB |
| `refs/genome/*.fa.gz` | GENCODE v34 primary assembly | 950 MB |

`refs/rmsk.txt` is not downloaded as-is: `scripts/subset_rmsk.py` keeps the
primary contigs (chr1-22, X, Y) and the `repFamily` values starting with `ERV`
(ERV1, ERV1?, ERVK, ERVL, ERVL?, ERVL-MaLR), producing 693,078 loci over 550
subfamilies. The script asserts both counts, and `fetch_refs.sh` pins the output
by sha256, so a fresh clone rebuilds the same file the canonical scan read.
Nine columns (bin, swScore, milliDel, milliIns, genoLeft, repStart, repEnd,
repLeft, id) are written as 0 in that step — see [Limits](#limits).

Committed instead:

| file | content |
|---|---|
| `refs/consensus/consensus.fa` | consensus sequences for the 527 subfamilies with enough copies to rebuild one |
| `refs/consensus/consensus_summary.tsv` | one row per subfamily (550): copies, length, coverage, N/IUPAC fraction; 23 rows have `cons_len=0` |
| `refs/subfamilies.csv` | `subfamily,family` for all 550 ERV subfamilies; this, not `consensus.fa`, is the scan's name list |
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
controls. Scanning real copies per subfamily, each with its own control,
drops the control false-positive rate to 0.22% (measured in
`results/locus_control_v2`, see Statistics) and recovers the known biology
(LTR7B carries KLF4 in 76% of copies versus 34% in controls).

Copy selection is length-aware: a copy must be at least
`max(150 bp, 0.5 x the subfamily's median copy length)`, then copies are ranked
by divergence and up to `--max-copies` (default 100) are kept. Ranking by
divergence alone picks short perfect-match fragments: in the pilot, MER41B's 50
least-diverged copies averaged 65 bp and hit zero of 2,386 motifs, while its 50
longest copies carried STAT1 in 46/50. Use `--max-copies 0` to scan every
eligible copy.

**3. Statistics.** FIMO (`p < 1e-4`) on observed copies and on 5 order-1
Markov controls per copy; for each motif count copies with at least one hit and
estimate the null rate from all `5 x n` control sequences,
`p0 = (k_ctrl + 0.5)/(n_ctrl + 1)`, test `k_obs` against `p0`, then
Benjamini-Hochberg across all motifs within the subfamily. Keep rows with
`q < 0.05`, carriage >= 20%, and >= 3 copies. The RNG seed is `crc32(subfamily)`.
A single control per copy estimates `p0` with SD ~0.03, and because the binomial
tail is exponential in `p0` that is enough to flip ~20% of the passing set
between two runs; five controls cut the SD to ~0.013 and a fixed seed makes a
rerun reproducible.

The negative control is a *rate*, not a filter: the scan is repeated on the
control sequences and the pairs that would still pass are reported. In
`results/locus_control_v2` (the same 100-copy design, same thresholds) 3,006 of
546 x 2,474 = 1,350,804 pairs survive, i.e. 0.22%; 907 of them (0.07%) also
reach `q_bh < 0.01`. Earlier notes quoted 0.098% for this quantity; that figure
is not reproducible from any artifact in this repository, so it is not used
here. No automatic blacklist of control-passing pairs is applied — the canonical
table is the real-copy scan, and control overlap is handled by the per-copy
matched controls, BH correction and the carriage thresholds above.

**4. Cross-subfamily specificity.** The test above asks whether a motif beats
its own composition-matched control. A different question is whether a TF binds
one subfamily more than other ERV subfamilies. For subfamily S,
`scripts/specificity_bootstrap.py` uses the true leave-one-subfamily-out
background `G_-S = (K-k_S)/(N-n_S)`, not the inclusive all-copy rate. The point
estimate is `specificity_log2fc = log2(F_S / G_-S)`; inclusive totals are still
written as `n_all_*`/`frac_all_copies_with_hit` for auditing, while
`n_background_*`/`frac_background_copies_with_hit` are the quantities used in
the test.

Inference is a one-sided cluster bootstrap of the difference `F_S - G_-S`.
For each TF, B=1,000 replicates (seed 20261207) draw subfamilies with replacement,
remove every drawn occurrence of S from the background, and draw copy counts
inside S as `Binomial(n_S, F_S)`. The 95% percentile interval is for the log2
ratio and uses +0.5 Jeffreys smoothing only to keep boundary replicates finite.
The z statistic is `(F_S-G_-S)/max(SE_boot, SE_cluster)`, where `SE_boot` is the
bootstrap SD of the difference and `SE_cluster` adds within-copy and
between-subfamily variance. Taking the maximum is deliberately conservative.
Because S is absent from `G_-S`, `Cov(F_S,G_-S)=0` by construction; the bootstrap
also forms each difference directly rather than dropping a covariance term.

BH is applied within each subfamily to all 1,552 mapped TF hypotheses,
including zero-hit rows with `p=1`. If there is no background, fewer than two
background subfamilies, `k=K`, or zero variance, the row is marked in
`specificity_status` and conservatively receives `p=q=1`; a finite smoothed
log2 ratio is used when `k=K`. When `p` is astronomically small its value is
dominated by the Monte Carlo error of the scan's control rate, so rank rows by
`frac_copies_with_hit`, not by `q`.

## Output

Canonical v4 outputs:

- `results/locus_scan_v4/erv_subfamily_tf_motifs.tsv`: scan evidence table.
- `results/locus_scan_v4/tf_specificity.tsv`: all 847,392 (subfamily, TF)
  hypotheses, including zero-hit rows.
- `results/locus_scan_v4/erv_subfamily_tf_motifs_merged.csv`: scan evidence plus
  corrected specificity metrics, with every source/evidence column preserved.

| column | meaning |
|---|---|
| `subfamily`, `family` | ERV subfamily and family (rmsk nomenclature) |
| `motif_id` | `JASPAR_MA0039.5` or `HOCOMOCO_KLF4.H14MO.0` |
| `source` | model library; a TF present in both appears twice, which is not a duplicate |
| `tf_gene` | transcription factor symbol |
| `n_copies_with_hit`, `n_copies` | motif-model-level copies carrying this specific model, and copies tested (up to the 100 least-diverged copies per subfamily) |
| `frac_copies_with_hit` | motif-model-level carriage rate among scanned copies; compare across subfamilies within this conserved-core sampling design |
| `frac_control_copies_with_hit` | same rate on matched order-1 controls |
| `p_binomial`, `q_bh` | per-motif test, BH-corrected within the subfamily |
| `n_sources_support` | 1 or 2 libraries; single-library rows are systematically weaker |
| `region` | `LTR` or `int`, derived from the rmsk subfamily name suffix |
| `n_tf_copies_with_hit`, `frac_tf_copies_with_hit` | TF-gene-level target counts/rates pooled across that TF's motif models; these are the `k` and `F_S` used in specificity, not the motif-model-level columns above |
| `n_all_copies`, `n_all_copies_with_hit`, `frac_all_copies_with_hit` | inclusive totals over all copies scanned in this run (audit only; not all genomic ERV copies) |
| `n_background_copies`, `n_background_copies_with_hit`, `frac_background_copies_with_hit` | leave-one-subfamily-out background `G_-S` used for specificity |
| `specificity_log2fc`, `boot_ci_low/high` | log2 fold change versus `G_-S` and its 95% cluster-bootstrap interval |
| `specificity_se_boot`, `specificity_se_cluster`, `specificity_se`, `specificity_z` | bootstrap SE, cluster-robust SE, conservative maximum SE, and one-sided z statistic |
| `p_specificity`, `q_specificity`, `specificity_status` | one-sided enrichment p, BH within each subfamily over all 1,552 TF hypotheses (including zero-hit), and boundary-case status |

`frac_copies_with_hit` describes the subfamily's scanned, length-filtered,
least-diverged core. It is not ChIP evidence and does not directly estimate
motif carriage in every genomic copy, or in every sample.

## Limits

- Consensus length follows the seed copy; subfamilies without a full-length copy
  can be 10-30 bp short at either end (LTR motifs are mostly internal).
- Low-copy subfamilies (LTR10A has 313 loci) sit close to the coverage threshold
  in terminal columns.
- The shipped table scans up to the 100 least-diverged, length-eligible copies
  per subfamily, so carriage rates estimate a conserved-core subset rather than
  all genomic copies. Copies within a subfamily are highly similar, so carriage
  rates are not independent observations.
- 8 of 550 subfamilies are absent from the final table: 546 have raw scans and
  542 have at least one motif passing correction.
- `refs/rmsk.txt` keeps only `milliDiv`; `milliDel` and `milliIns` are zeroed by
  `scripts/subset_rmsk.py`, so the "divergence" that ranks copies is substitution
  divergence alone. The file is pinned in that form so a reproduction matches the
  canonical v4 tables; re-ranking with the indel columns would select a slightly
  different set of copies.
- No control-passing pair is blacklisted from the canonical table (the rate is
  reported instead, see Statistics), so a row can in principle also be explained
  by dinucleotide composition; `frac_control_copies_with_hit` is the column to
  check for that.
- Seven subfamilies are represented by fewer than 10 scanned copies (minimum 5);
  their p/q values are not comparable with the rest and should be read through
  `frac_copies_with_hit`, per the ordering rule above.
- The binomial test mixes granularities: `k_obs` counts **copies** with at least
  one hit, while `p0` is estimated per **control sequence** over `5 x n` of them.
  Under the null a copy is hit with probability `1-(1-p0)^5`, so testing against
  `p0` is anti-conservative by up to about 5x in the tail. The carriage (>= 20%)
  and >= 3 copy thresholds, not the p-value, are what keep the control rate at
  0.22%.
- `ratio` is undefined when the control rate is zero. The TSV/CSV stores
  `inf`, and the companion PostgreSQL column is `double precision` so the
  79 legitimate infinite ratios are preserved rather than silently converted to
  `NULL`.

## Layout

```
scripts/fetch_refs.sh        download + checksum reference data
scripts/subset_rmsk.py       UCSC rmsk -> the 693,078-locus ERV subset
scripts/prepare_motifs.py    JASPAR + HOCOMOCO -> combined_pwm.meme + motif_index.tsv
scripts/build_consensus.py   rebuild refs/consensus from rmsk + genome
scripts/scan_motifs_locus.py main 100-copy analysis (canonical v4)
scripts/specificity_bootstrap.py  leave-one-subfamily-out specificity from raw tables
scripts/merge_specificity.py      evidence + specificity -> canonical merged CSV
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

MIT. See [LICENSE](LICENSE). Reference data keep their own licenses. The
versioned motif data used here, JASPAR 2024 CORE vertebrates non-redundant and
HOCOMOCO v14 CORE, are licensed under CC BY 4.0; retain the database/version
attribution when redistributing derived motif tables. Versioned source pages:
[JASPAR 2024](https://jaspar.elixir.no/download/data/2024/) and
[HOCOMOCO v14](https://hocomoco14.autosome.org/final_bundle/hocomoco14/).
UCSC and GENCODE data remain subject to their own terms.
