#!/usr/bin/env python3
"""Build a per-subfamily consensus sequence from this project's RepeatMasker
annotation (hg38 rmsk, library 20140131) and the reference genome.

Why not download Repbase/Dfam
-----------------------------
hg38 was annotated with RepeatMasker 4.0.5 + library 20140131. That library is
Repbase RepeatMasker Edition and is no longer freely distributable; the open
successor (Dfam 3.x) has drifted for more than a decade. rmsk already stores
every hit in consensus coordinates (repStart/repEnd), so the copies can be
projected onto the library's coordinate system and collapsed into a consensus
without introducing a second reference source.

Why alignment is required
-------------------------
Projection alone anchors each copy at repStart and ignores indels. Copies of
one subfamily differ by ~10% substitutions and by several indels, so a pure
offset projection drifts and mixes frames: measured against held-out copies, a
copy agrees with the projected consensus at only ~50-60%, close to random.
The script therefore works in two stages (same principle as RepeatModeler /
Earl Grey: align copies, then majority-vote each column):

  1. seed    : the longest copy among the least-diverged 10% becomes the
               initial reference (a real sequence, so the coordinate frame is
               coherent; a projection draft was tried first and its indel
               drift produced a mosaic)
  2. refine  : globally align every copy to the reference (windowed for long
               elements), tally each aligned base into a reference column,
               re-call the consensus; repeat `--iterations` times.

Calling rules per column
------------------------
  coverage < max(min-cov, min-cov-frac * n_copies)   -> N
  second allele frequency >= --iupac-minor           -> IUPAC code (R/Y/S/W/K/M)
  otherwise                                          -> majority base
Then leading/trailing N is trimmed.

Outputs
  consensus.fa                FASTA, one record per subfamily
  consensus_summary.tsv       loci used, length, coverage, N%, IUPAC%
  consensus_columns.tsv.gz    per column: base, coverage, major/second allele
  run_info.txt                inputs and parameters
"""
import argparse
import gzip
import os
from collections import defaultdict

import numpy as np
from Bio import Align

MAIN = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
COMP = str.maketrans("ACGTN", "TGCAN")
IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("GC"): "S",
         frozenset("AT"): "W", frozenset("GT"): "K", frozenset("AC"): "M"}
BASES = np.array(list("ACGT"))
LUT = np.full(256, -1, dtype=np.int8)
for _i, _b in enumerate(b"ACGT"):
    LUT[_b] = _i
    LUT[_b + 32] = _i


class FastaIndex:
    """Minimal random-access reader for an indexed FASTA (.fai must exist).

    Avoids a pysam dependency so the script runs in the environment that also
    provides Biopython.
    """

    def __init__(self, path):
        self.path = path
        self.fh = open(path, "rb")
        self.index = {}
        with open(path + ".fai") as fh:
            for line in fh:
                name, length, offset, lb, lw = line.split("\t")[:5]
                self.index[name] = (int(length), int(offset), int(lb), int(lw))

    def fetch(self, chrom, start, end):
        if chrom not in self.index:
            return ""
        length, offset, lb, lw = self.index[chrom]
        start = max(0, start)
        end = min(length, end)
        if end <= start:
            return ""
        n = end - start
        byte0 = offset + (start // lb) * lw + start % lb
        self.fh.seek(byte0)
        raw = self.fh.read(n + (n // lb + 2) * (lw - lb) + 8)
        return raw.replace(b"\n", b"").replace(b"\r", b"")[:n].decode()

    def close(self):
        self.fh.close()


def read_subfamilies(path):
    if "," in path and not os.path.exists(path):
        return [x.strip() for x in path.split(",") if x.strip()]
    names = []
    with open(path) as fh:
        first = fh.readline().strip()
        if "subfamily" in first.split(","):
            idx = first.split(",").index("subfamily")
            for line in fh:
                parts = line.rstrip("\n").split(",")
                if len(parts) > idx and parts[idx]:
                    names.append(parts[idx])
        else:
            if first:
                names.append(first)
            for line in fh:
                line = line.strip()
                if line:
                    names.append(line)
    return names


def scan_rmsk(path, wanted):
    loci = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 17 or f[10] not in wanted or f[5] not in MAIN:
                continue
            start, end = int(f[6]), int(f[7])
            if end <= start:
                continue
            loci[f[10]].append((f[5], start, end, int(f[13]), int(f[14]),
                                f[9], float(f[2]) + float(f[3]) + float(f[4])))
    return loci


def get_sequence(fa, chrom, start, end, strand):
    seq = fa.fetch(chrom, start, end).upper()
    if strand == "-":
        seq = seq.translate(COMP)[::-1]
    return seq


def project_counts(hits, lo, hi, fa):
    """Single-pass projection tally (no indel handling).

    Kept as a diagnostic: measured against held-out copies it only reaches
    ~50-60% agreement, which is why the real build aligns instead."""
    span = hi - lo + 1
    counts = np.zeros((span, 4), dtype=np.int32)
    for chrom, start, end, rs, re_, strand, _q in hits:
        seq = get_sequence(fa, chrom, start, end, strand)
        if not seq:
            continue
        arr = np.frombuffer(seq.encode(), dtype=np.uint8)
        idx = rs + np.arange(arr.size) - lo
        b = LUT[arr]
        ok = (idx >= 0) & (idx < span) & (b >= 0)
        if ok.any():
            counts += np.bincount(idx[ok] * 4 + b[ok],
                                  minlength=span * 4).reshape(span, 4).astype(np.int32)
    return counts


def call_consensus(counts, n_copies, min_cov, min_cov_frac, iupac_minor):
    span = counts.shape[0]
    cov = counts.sum(axis=1)
    order = np.argsort(-counts, axis=1)
    b1, b2 = order[:, 0], order[:, 1]
    rows = np.arange(span)
    c1, c2 = counts[rows, b1], counts[rows, b2]
    with np.errstate(invalid="ignore", divide="ignore"):
        f2 = np.where(cov > 0, c2 / cov, 0.0)
    need = max(min_cov, int(np.ceil(min_cov_frac * n_copies)))
    letters, cols = [], []
    for i in range(span):
        if cov[i] < need:
            letters.append("N")
            continue
        a, b = BASES[b1[i]], BASES[b2[i]]
        if c2[i] > 0 and f2[i] >= iupac_minor:
            code = IUPAC.get(frozenset((a, b)))
            letters.append(code if code else "N")
        else:
            letters.append(a)
        cols.append((i, letters[-1], int(cov[i]), a, c1[i] / cov[i], b, f2[i]))
    return "".join(letters), cols


def tally_alignment(idx_pairs, counts, offset=0):
    if not idx_pairs:
        return
    t = np.concatenate([p[0] for p in idx_pairs]) + offset
    b = np.concatenate([p[1] for p in idx_pairs])
    span = counts.shape[0]
    ok = (t >= 0) & (t < span) & (b >= 0)
    if ok.any():
        counts += np.bincount(t[ok] * 4 + b[ok],
                              minlength=span * 4).reshape(span, 4).astype(np.int32)


def aligned_pairs(aln, q_arr, t_from, t_to):
    """Per aligned block: (target indices, base codes), restricted to [t_from,t_to)."""
    out = []
    tblocks, qblocks = aln.aligned
    for (t0, t1), (q0, q1) in zip(tblocks, qblocks):
        t0, t1, q0, q1 = int(t0), int(t1), int(q0), int(q1)
        if t1 > t0 and t1 - t0 == q1 - q0:
            t = np.arange(t0, t1)
            keep = (t >= t_from) & (t < t_to)
            if keep.any():
                out.append((t[keep], q_arr[q0:q1][keep]))
    return out


def align_tally(draft, lo, hits, fa, aligner, window, step):
    counts = np.zeros((len(draft), 4), dtype=np.int32)
    span = len(draft)
    windows = [(0, min(window, span))]
    s = step
    while windows[-1][1] < span:
        windows.append((s, min(s + window, span)))
        s += step
    for chrom, start, end, rs, re_, strand, _q in hits:
        seq = get_sequence(fa, chrom, start, end, strand)
        if len(seq) < 30:
            continue
        q_arr = LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
        d = rs - lo  # copy position 0 sits at draft position d
        for k, (ws, we) in enumerate(windows):
            last = k == len(windows) - 1
            take_to = span if last else min(ws + step, span)
            if take_to <= ws:
                continue
            margin = 150
            qs = max(0, ws - d - margin)
            qe = min(len(seq), we - d + margin)
            if qe - qs < 30:
                continue
            aln = aligner.align(draft[ws:we], seq[qs:qe])[0]
            pairs = aligned_pairs(aln, q_arr[qs:qe], 0, take_to - ws)
            tally_alignment(pairs, counts, offset=ws)
    return counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rmsk", required=True)
    ap.add_argument("--genome", required=True)
    ap.add_argument("--subfamilies", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-cov", type=int, default=10)
    ap.add_argument("--min-cov-frac", type=float, default=0.05)
    ap.add_argument("--iupac-minor", type=float, default=0.25)
    ap.add_argument("--min-len", type=int, default=20)
    ap.add_argument("--best-frac", type=float, default=0.30,
                    help="use only the least-diverged fraction of copies")
    ap.add_argument("--min-copies", type=int, default=30)
    ap.add_argument("--iterations", type=int, default=3,
                    help="1 = seed copy only, 3 = seed + two align/refine rounds")
    ap.add_argument("--draft-frac", type=float, default=0.10)
    ap.add_argument("--window", type=int, default=800)
    ap.add_argument("--step", type=int, default=600)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    names = read_subfamilies(args.subfamilies)
    print(f"[consensus] {len(names)} subfamilies requested", flush=True)
    loci = scan_rmsk(args.rmsk, set(names))

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -3
    aligner.open_gap_score = -6
    aligner.extend_gap_score = -1

    fa = FastaIndex(args.genome)
    fa_path = os.path.join(args.outdir, "consensus.fa")
    sum_path = os.path.join(args.outdir, "consensus_summary.tsv")
    col_path = os.path.join(args.outdir, "consensus_columns.tsv.gz")

    missing = failed = 0
    with open(fa_path, "w") as fa_out, open(sum_path, "w") as sum_out, \
            gzip.open(col_path, "wt") as col_out:
        sum_out.write("subfamily\tn_loci_total\tn_loci_used\tcons_len\t"
                      "mean_col_cov\tN_frac\tiupac_frac\tn_cols_called\tspan\n")
        col_out.write("subfamily\tpos\tbase\tcoverage\tmajor\tmajor_frac\t"
                      "second\tsecond_frac\n")
        for name in names:
            hits = loci.get(name, [])
            if not hits:
                missing += 1
                sum_out.write(f"{name}\t0\t0\t0\t0\t1\t0\t0\t0\n")
                continue
            n_total = len(hits)
            keep = max(args.min_copies, int(round(args.best_frac * n_total)))
            hits = sorted(hits, key=lambda h: h[6])[:keep]
            lo = min(h[3] for h in hits)
            hi = max(h[4] for h in hits)

            draft_hits = hits[:max(10, int(round(args.draft_frac * n_total)))]
            seed = max(draft_hits, key=lambda h: (h[2] - h[1], -h[6]))
            seq = get_sequence(fa, seed[0], seed[1], seed[2], seed[5])
            lo = seed[3]

            cols = []
            for _it in range(args.iterations - 1):
                counts = align_tally(seq, lo, hits, fa, aligner,
                                     args.window, args.step)
                called, cols = call_consensus(counts, len(hits), args.min_cov,
                                              args.min_cov_frac, args.iupac_minor)
                lead = len(called) - len(called.lstrip("N"))
                lo += lead
                seq = called.strip("N")

            if len(seq) < args.min_len:
                failed += 1
                sum_out.write(f"{name}\t{n_total}\t{len(hits)}\t0\t0\t1\t0\t0\t"
                              f"{hi - lo + 1}\n")
                continue
            cov_vals = [c[2] for c in cols] if cols else [0]
            mean_cov = float(np.mean(cov_vals))
            iupac_frac = sum(1 for ch in seq if ch in "RYSWKM") / len(seq)
            n_frac = seq.count("N") / len(seq)
            fa_out.write(f">{name} n_loci={len(hits)}/{n_total} len={len(seq)} "
                         f"mean_cov={mean_cov:.1f} iupac={iupac_frac:.3f}\n")
            for i in range(0, len(seq), 60):
                fa_out.write(seq[i:i + 60] + "\n")
            sum_out.write(f"{name}\t{n_total}\t{len(hits)}\t{len(seq)}\t"
                          f"{mean_cov:.2f}\t{n_frac:.4f}\t{iupac_frac:.4f}\t"
                          f"{len(cols)}\t{hi - lo + 1}\n")
            for i, base, cov, maj, mf, sec, sf in cols:
                col_out.write(f"{name}\t{lo + i}\t{base}\t{cov}\t{maj}\t{mf:.3f}\t"
                              f"{sec}\t{sf:.3f}\n")
            print(f"[consensus] {name}\tloci={len(hits)}/{n_total}\tlen={len(seq)}\t"
                  f"cov={mean_cov:.1f}\tiupac={iupac_frac:.3f}", flush=True)
    fa.close()

    with open(os.path.join(args.outdir, "run_info.txt"), "w") as fh:
        fh.write("inputs\n")
        for k, v in [("rmsk", args.rmsk), ("genome", args.genome),
                     ("subfamilies", args.subfamilies)]:
            fh.write(f"{k}\t{v}\n")
        fh.write("\nparameters\n")
        for k in ["min_cov", "min_cov_frac", "iupac_minor", "min_len",
                  "best_frac", "min_copies", "iterations", "draft_frac",
                  "window", "step"]:
            fh.write(f"{k}\t{getattr(args, k)}\n")
        fh.write("\ntotals\n")
        fh.write(f"requested\t{len(names)}\n")
        fh.write(f"no_loci\t{missing}\n")
        fh.write(f"too_short\t{failed}\n")
    print(f"[consensus] done: no_loci={missing} too_short={failed}", flush=True)


if __name__ == "__main__":
    main()
