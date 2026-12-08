#!/usr/bin/env python3
"""Locus-level motif scan: what fraction of a subfamily's copies carry a motif.

Why not the consensus: one consensus sequence is a single sample, so after
correcting for 2,474 motifs a 400-500 bp sequence has almost no power. Measured
on five families with known biology, the consensus scan kept 7 rows in total and
missed LTR7/LTR7B entirely, while the same families at locus level show 55-88%
of copies carrying NANOG/KLF4/SOX2 against 8-11% in controls.

Design
  * per subfamily: up to --max-copies least-diverged genomic copies (default 100)
  * control: --n-control order-1 Markov sequences per copy (default 5)
  * FIMO on both with the full motif library, p < 1e-4
  * per motif: k1 copies with >=1 hit, k2 control sequences with >=1 hit
  * binomial test of k1 against p0 = (k2 + 0.5) / (5*n + 1), then BH across all
    motifs of that subfamily

Outputs
  <outdir>/erv_subfamily_tf_motifs.tsv   passing (subfamily, motif) rows
  <outdir>/scan_summary.tsv              per subfamily counts
  <outdir>/raw/<subfamily>.tsv.gz        per-copy hit table (copy -> motif ids)
"""
import argparse
import glob
import gzip
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
import zlib
from collections import defaultdict
from multiprocessing import get_context

def find_tool(env_var, exe, candidates=()):
    """Locate a MEME Suite binary: $VAR, then PATH, then a local tools/ install."""
    for cand in (os.environ.get(env_var), shutil.which(exe), *candidates):
        if cand and os.path.exists(cand):
            return cand
    # `make install` puts helper binaries under libexec/meme-<version>/
    hits = sorted(glob.glob(f"tools/meme/libexec/*/{exe}"))
    return hits[0] if hits else None


FIMO = find_tool("FIMO", "fimo", ["tools/meme/bin/fimo"])
GETMARKOV = find_tool("FASTA_GET_MARKOV", "fasta-get-markov",
                      ["tools/meme/bin/fasta-get-markov"])
MAIN = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
COMP = str.maketrans("ACGTN", "TGCAN")
ALL_MOTIFS = []
OUTDIR_TMP = "/tmp"


class FastaIndex:
    def __init__(self, path):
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
        start, end = max(0, start), min(length, end)
        if end <= start:
            return ""
        n = end - start
        self.fh.seek(offset + (start // lb) * lw + start % lb)
        raw = self.fh.read(n + (n // lb + 2) * (lw - lb) + 8)
        return raw.replace(b"\n", b"").replace(b"\r", b"")[:n].decode().upper()


def markov(seq, rng):
    counts = defaultdict(lambda: defaultdict(int))
    for a, b in zip(seq, seq[1:]):
        counts[a][b] += 1
    letters = [l for l in "ACGT" if l in counts]
    out = [rng.choice(seq)]
    for _ in range(len(seq) - 1):
        row = counts.get(out[-1])
        if not row:
            out.append(rng.choice(letters or "ACGT"))
            continue
        total = sum(row.values())
        rv = rng.random() * total
        acc = 0
        for b, c in row.items():
            acc += c
            if rv <= acc:
                out.append(b)
                break
        else:
            out.append(max(row, key=row.get))
    return "".join(out)


def binom_sf(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p)."""
    if k <= 0:
        return 1.0
    if p <= 0:
        return 0.0
    if p >= 1:
        return 1.0
    total = 0.0
    for i in range(k, n + 1):
        total += math.comb(n, i) * p ** i * (1 - p) ** (n - i)
    return min(1.0, total)


def bh(pvals):
    items = list(pvals.items())
    m = len(items)
    order = sorted(range(m), key=lambda i: items[i][1])
    q = [0.0] * m
    prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        prev = min(prev, items[i][1] * m / rank)
        q[i] = min(1.0, prev)
    return {items[i][0]: q[i] for i in range(m)}


def run_fimo(motifs, seqs, bg, workdir, tag):
    fa = os.path.join(workdir, f"{tag}.fa")
    with open(fa, "w") as fh:
        for name, s in seqs.items():
            fh.write(f">{name}\n{s}\n")
    oc = os.path.join(workdir, f"{tag}_out")
    subprocess.run([FIMO, "--thresh", "1e-4", "--bgfile", bg, "--oc", oc,
                    "--verbosity", "1", motifs, fa],
                   check=True, stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL)
    hits = defaultdict(set)
    tsv = os.path.join(oc, "fimo.tsv")
    if os.path.exists(tsv):
        with open(tsv) as fh:
            for line in fh:
                if line.startswith("motif_id") or line.startswith("#"):
                    continue
                f = line.split("\t")
                if len(f) > 2:
                    hits[f[0]].add(f[2])
    shutil.rmtree(oc, ignore_errors=True)
    os.remove(fa)
    return hits


def scan_one(job):
    name, loci, pwm, bg, max_copies, qval, min_frac, min_copies_hit, outdir, seed, pseudo, n_ctrl = job
    rng = random.Random(seed)
    chosen = loci if max_copies <= 0 else loci[:max_copies]
    # Several Markov draws per copy: the null hit rate is estimated from
    # n_copies * n_control sequences instead of n_copies, which removes most of
    # the run-to-run churn in q (a single draw gives a null rate with SD ~0.03,
    # enough to flip ~20% of the passing set between two runs).
    if pseudo:
        # negative control: the "copies" are themselves Markov draws, so any
        # enrichment can only be noise
        obs = {f"S{i}": markov(s, rng) for i, s in enumerate(chosen)}
    else:
        obs = {f"S{i}": s for i, s in enumerate(chosen)}
    ctrl = {}
    for j in range(n_ctrl):
        for i, s in enumerate(chosen):
            src = obs[f"S{i}"] if pseudo else s
            ctrl[f"S{i}_c{j}"] = markov(src, rng)

    workdir = tempfile.mkdtemp(prefix=f"locus_{name}_", dir=OUTDIR_TMP)
    try:
        bg_local = os.path.join(workdir, "bg.txt")
        tmp_fa = os.path.join(workdir, "obs.fa")
        with open(tmp_fa, "w") as fh:
            for n, s in obs.items():
                fh.write(f">{n}\n{s}\n")
        subprocess.run([GETMARKOV, "-m", "1", tmp_fa, bg_local], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        obs_hits = run_fimo(pwm, obs, bg_local, workdir, "obs")
        ctrl_hits = run_fimo(pwm, ctrl, bg_local, workdir, "ctrl")
    finally:
        shutil.rmtree(workdir, ignore_errors=True)

    n = len(obs)
    # run_fimo() indexes hits by motif -> copies; invert it so the audit file is
    # per copy. (Writing obs_hits[cname] directly always returned an empty set.)
    obs_by_copy = defaultdict(set)
    for m, copies in obs_hits.items():
        for c in copies:
            obs_by_copy[c].add(m)
    raw_path = os.path.join(outdir, "raw", f"{name}.tsv.gz")
    with gzip.open(raw_path, "wt") as fh:
        fh.write("copy\tn_motifs_hit\tmotifs\n")
        for cname in obs:
            ms = sorted(obs_by_copy.get(cname, set()))
            fh.write(f"{cname}\t{len(ms)}\t{','.join(ms)}\n")

    k1 = {m: 0 for m in ALL_MOTIFS}
    for m, copies in obs_hits.items():
        if m in k1:
            k1[m] = len(copies)
    k2 = {m: 0 for m in ALL_MOTIFS}
    for m, copies in ctrl_hits.items():
        if m in k2:
            k2[m] = len(copies)

    n_ctrl_seq = len(ctrl)
    pvals = {}
    for m in ALL_MOTIFS:
        p0 = (k2[m] + 0.5) / (n_ctrl_seq + 1)
        pvals[m] = binom_sf(k1[m], n, p0)
    qvals = bh(pvals)

    passed = []
    for m in ALL_MOTIFS:
        if k1[m] < max(min_copies_hit, 2):
            continue
        frac = k1[m] / n
        cfrac = k2[m] / n_ctrl_seq
        if frac < min_frac or qvals[m] >= qval:
            continue
        passed.append((m, k1[m], n, frac, cfrac, frac / cfrac if cfrac else float("inf"),
                       pvals[m], qvals[m]))
    return name, n, sum(1 for c in obs if obs_by_copy.get(c)), passed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rmsk", required=True,
                    help="UCSC hg38 rmsk.txt")
    ap.add_argument("--genome", required=True,
                    help="GRCh38 FASTA with a .fai index")
    ap.add_argument("--consensus", default="refs/consensus/consensus.fa",
                    help="only used for the list of subfamilies")
    ap.add_argument("--pwm", default="refs/pwm/combined_pwm.meme")
    ap.add_argument("--bg", default="", help="unused: each family builds its own")
    ap.add_argument("--index", default="refs/pwm/motif_index.tsv")
    ap.add_argument("--dictionary", default="refs/subfamilies.csv",
                    help="CSV with subfamily,family columns")
    ap.add_argument("--gene-map", default="refs/gene_motif_map.tsv",
                    help="TSV with motif_id,source,gene,accession; adds tf_gene")
    ap.add_argument("--outdir", default="results/locus_scan_v4")
    ap.add_argument("--names", default="", help="comma list; default all")
    ap.add_argument("--max-copies", type=int, default=100,
                    help="copies per subfamily; 0 = use every eligible copy")
    ap.add_argument("--min-len", type=int, default=50)
    ap.add_argument("--length-floor", type=int, default=150,
                    help="never sample copies shorter than this (default 150)")
    ap.add_argument("--min-len-frac", type=float, default=0.5,
                    help="also require length >= this fraction of the "
                         "subfamily's median copy length (default 0.5)")
    ap.add_argument("--qvalue", type=float, default=0.05)
    ap.add_argument("--min-frac", type=float, default=0.2)
    ap.add_argument("--min-copies-hit", type=int, default=3)
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--n-control", type=int, default=5,
                    help="Markov control sequences drawn per copy (default 5); "
                         "the null hit rate is estimated from n_copies * this")
    ap.add_argument("--pseudo-observed", action="store_true",
                    help="negative control: copies are Markov draws too")
    args = ap.parse_args()

    if not FIMO or not GETMARKOV:
        sys.exit("error: MEME Suite binaries not found. Put fimo and fasta-get-markov "
                 "on PATH, or set FIMO and FASTA_GET_MARKOV. See README > Install.")
    for path in (args.rmsk, args.genome, args.pwm, args.index, args.dictionary):
        if not os.path.exists(path):
            sys.exit(f"error: missing input: {path}")
    if not os.path.exists(args.genome + ".fai"):
        sys.exit(f"error: {args.genome}.fai not found; run 'samtools faidx {args.genome}'")

    global OUTDIR_TMP, ALL_MOTIFS
    OUTDIR_TMP = tempfile.mkdtemp(prefix="locus_scan_")
    os.makedirs(os.path.join(args.outdir, "raw"), exist_ok=True)

    source, alt = {}, {}
    with open(args.index) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            source[f[0]] = f[1]
            alt[f[0]] = f[2]
    ALL_MOTIFS = list(source.keys())

    family = {}
    if os.path.exists(args.dictionary):
        with open(args.dictionary) as fh:
            head = fh.readline().rstrip("\n").split(",")
            si, fi = head.index("subfamily"), head.index("family")
            for line in fh:
                p = line.rstrip("\n").split(",")
                if len(p) > max(si, fi):
                    family[p[si]] = p[fi]

    # The family list comes from the dictionary (all ERV subfamilies), not from
    # consensus.fa: the consensus build drops families it cannot reconstruct,
    # and locus-level scanning does not need a consensus at all.
    if args.names:
        subs = {x.strip() for x in args.names.split(",") if x.strip()}
    else:
        subs = set()
        with open(args.dictionary) as fh:
            head = fh.readline().rstrip("\n").split(",")
            si = head.index("subfamily")
            for line in fh:
                p = line.rstrip("\n").split(",")
                if len(p) > si and p[si]:
                    subs.add(p[si])

    fa = FastaIndex(args.genome)
    loci = defaultdict(list)
    with open(args.rmsk) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 17 or f[10] not in subs or f[5] not in MAIN:
                continue
            start, end = int(f[6]), int(f[7])
            if end - start < args.min_len:
                continue
            loci[f[10]].append((f[5], start, end, f[9],
                                float(f[2]) + float(f[3]) + float(f[4])))

    jobs = []
    for name in sorted(subs):
        pool = loci.get(name, [])
        if len(pool) < 5:
            continue
        # Length-aware sampling. Sorting by divergence alone selects short
        # perfect-match fragments (milliDiv=0), and a 50-100 bp fragment has
        # ~45 windows: MER41B's 50 "least-diverged" copies averaged 65 bp and
        # hit zero motifs out of 2,386, while its 50 longest copies carried
        # STAT1 in 46/50. Keep copies that are at least half the subfamily's
        # median length (and never shorter than --length-floor), then rank by
        # divergence.
        lengths = sorted(r[2] - r[1] for r in pool)
        med = lengths[len(lengths) // 2]
        floor = max(args.length_floor, args.min_len_frac * med)
        eligible = [r for r in pool if (r[2] - r[1]) >= floor]
        rows = sorted(eligible, key=lambda r: r[4])
        if args.max_copies > 0:
            rows = rows[:args.max_copies]
        seqs = []
        for chrom, start, end, strand, _q in rows:
            s = fa.fetch(chrom, start, end)
            if strand == "-":
                s = s.translate(COMP)[::-1]
            if s and set(s) - {"N"}:
                seqs.append(s)
        if len(seqs) >= 5:
            jobs.append((name, seqs, args.pwm, args.bg if hasattr(args, "bg") else "",
                         args.max_copies, args.qvalue, args.min_frac,
                         args.min_copies_hit, args.outdir,
                         zlib.crc32(name.encode()) % 100000,
                         args.pseudo_observed, args.n_control))
    print(f"[locus] {len(jobs)} subfamilies with >=5 copies", flush=True)

    results = []
    with get_context("fork").Pool(args.procs) as pool:
        for i, res in enumerate(pool.imap_unordered(scan_one, jobs), 1):
            results.append(res)
            if i % 10 == 0 or i == len(jobs):
                print(f"[locus] {i}/{len(jobs)}", flush=True)

    gene_map = {}
    if args.gene_map and os.path.exists(args.gene_map):
        with open(args.gene_map) as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 3 and f[2]:
                    gene_map[f[0]] = f[2]

    out_rows, summary = [], []
    for name, n, n_hit, passed in sorted(results):
        summary.append((name, n, n_hit, len(passed)))
        for m, k1, nn, frac, cfrac, ratio, pv, qv in passed:
            out_rows.append((name, family.get(name, ""), m, source.get(m, ""),
                             gene_map.get(m, ""), alt.get(m, ""), k1, nn,
                             f"{frac:.3f}", f"{cfrac:.3f}",
                             f"{ratio:.2f}", f"{pv:.3g}", f"{qv:.3g}"))

    # How many independent libraries support the same (subfamily, TF). A TF that
    # only one library calls is systematically weaker; two is the default filter.
    support = defaultdict(set)
    for r in out_rows:
        if r[4]:
            support[(r[0], r[4])].add(r[3])

    table = os.path.join(args.outdir, "erv_subfamily_tf_motifs.tsv")
    with open(table, "w") as fh:
        fh.write("subfamily\tfamily\tmotif_id\tsource\ttf_gene\tmotif_name\t"
                 "n_copies_with_hit\tn_copies\tfrac_copies_with_hit\t"
                 "frac_control_copies_with_hit\tratio\tp_binomial\tq_bh\t"
                 "n_sources_support\n")
        for r in out_rows:
            n_src = len(support[(r[0], r[4])]) if r[4] else ""
            fh.write("\t".join(str(x) for x in r) + f"\t{n_src}\n")

    with open(os.path.join(args.outdir, "scan_summary.tsv"), "w") as fh:
        fh.write("subfamily\tn_copies\tn_copies_with_any_hit\tpassing_motifs\n")
        for r in summary:
            fh.write("\t".join(str(x) for x in r) + "\n")

    shutil.rmtree(OUTDIR_TMP, ignore_errors=True)
    nf = sum(1 for r in summary if r[3])
    print(f"[locus] {len(results)} subfamilies; {nf} with passing motifs; "
          f"{len(out_rows)} rows -> {table}", flush=True)


if __name__ == "__main__":
    main()
