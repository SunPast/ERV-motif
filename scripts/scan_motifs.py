#!/usr/bin/env python3
"""Scan every subfamily consensus with FIMO and keep only hits that survive
both a multiple-testing correction and an empirical background control.

Why two conditions
------------------
2,474 motifs x 2 strands = 4,948 tests per sequence. At p<1e-4 the expected
number of hits per base under the null is ~0.49, which is the same order as
what real LTRs show, so a raw p-value threshold reports mostly noise
(measured: THE1B 0.74x and HERVH-int 1.04x of the control density).

  condition 1  FIMO q < --qvalue            (Benjamini-Hochberg over the hits)
  condition 2  observed density / control density >= --min-enrich
               where controls are order-1 Markov sequences simulated from the
               subfamily's own consensus, same length, --n-ctrl of them

Outputs
  <outdir>/erv_subfamily_tf_motifs.tsv
      one row per (subfamily, motif) that passes both conditions:
      subfamily, family, motif_id, source, motif_name, n_hits, best_p, best_q,
      hits_per_kb, ctrl_hits_per_kb, enrichment, n_ctrl
  <outdir>/scan_summary.tsv
      per subfamily: length, raw hits, passing motifs, control density
  <outdir>/raw/<subfamily>.tsv.gz
      unfiltered FIMO hits for that subfamily (obs sequences only)
"""
import argparse
import gzip
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from multiprocessing import get_context

FIMO = (os.environ.get("FIMO") or shutil.which("fimo")
        or ("tools/meme/bin/fimo" if os.path.exists("tools/meme/bin/fimo") else None))
ALL_MOTIFS = []          # filled in main(), inherited by the worker processes


def poisson_sf(k, lam):
    """P(X >= k) for X ~ Poisson(lam), computed in log space."""
    if k <= 0:
        return 1.0
    if lam <= 0:
        return 0.0
    if lam > 500:        # exp(-lam) underflows; normal tail is accurate there
        z = (k - lam) / math.sqrt(lam)
        return 0.5 * math.erfc(z / math.sqrt(2))
    term = math.exp(-lam + k * math.log(lam) - math.lgamma(k + 1))
    total = 0.0
    i = k
    while term > 1e-15:
        total += term
        i += 1
        term *= lam / i
    return min(1.0, total)


def bh(pvals):
    """Benjamini-Hochberg q-values for a dict motif_id -> p."""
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


def read_fasta(path):
    seqs, cur = {}, None
    for line in open(path):
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        elif cur:
            seqs[cur].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def markov_controls(seq, n, seed):
    """Simulate order-1 Markov sequences with the same length and dinucleotide
    composition as `seq`."""
    rng = random.Random(seed)
    counts = defaultdict(lambda: defaultdict(int))
    for a, b in zip(seq, seq[1:]):
        counts[a][b] += 1
    letters = [l for l in "ACGT" if l in counts]
    if not letters:
        return []
    out = []
    for _ in range(n):
        s = [rng.choice(seq)]
        for _ in range(len(seq) - 1):
            row = counts.get(s[-1])
            if not row:
                s.append(rng.choice(letters))
                continue
            total = sum(row.values())
            rv = rng.random() * total
            acc = 0
            for b, c in row.items():
                acc += c
                if rv <= acc:
                    s.append(b)
                    break
            else:
                s.append(max(row, key=row.get))
        out.append("".join(s))
    return out


def run_fimo(seqs, pwm, bg, workdir, tag):
    fa = os.path.join(workdir, f"{tag}.fa")
    with open(fa, "w") as fh:
        for name, s in seqs.items():
            fh.write(f">{name}\n{s}\n")
    oc = os.path.join(workdir, f"{tag}_out")
    cmd = [FIMO, "--thresh", "1e-4", "--bgfile", bg, "--oc", oc,
           "--verbosity", "1", pwm, fa]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL)
    rows = []
    tsv = os.path.join(oc, "fimo.tsv")
    if os.path.exists(tsv):
        with open(tsv) as fh:
            header = None
            for line in fh:
                if line.startswith("motif_id"):
                    header = line.rstrip("\n").split("\t")
                    continue
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if header:
                    rows.append(dict(zip(header, f)))
    shutil.rmtree(oc, ignore_errors=True)
    os.remove(fa)
    return rows


def scan_one(job):
    name, seq, pwm, bg, n_ctrl, qval, min_enrich, min_hits, outdir, seed, pseudo = job
    workdir = tempfile.mkdtemp(prefix=f"fimo_{name}_", dir=OUTDIR_TMP)
    try:
        if pseudo:
            # negative control: the "observed" sequence is itself an order-1
            # Markov draw, so nothing can be genuinely enriched
            obs_seq = markov_controls(seq, 1, seed + 1)[0]
            ctrl_seqs = markov_controls(seq, n_ctrl, seed + 2)
        else:
            obs_seq = seq
            ctrl_seqs = markov_controls(seq, n_ctrl, seed)
        obs_rows = run_fimo({name: obs_seq}, pwm, bg, workdir, "obs")
        ctrl_rows = run_fimo({f"{name}_c{i}": s for i, s in enumerate(ctrl_seqs)},
                             pwm, bg, workdir, "ctrl")
    finally:
        shutil.rmtree(workdir, ignore_errors=True)

    L_kb = len(obs_seq) / 1000.0
    ctrl_kb = sum(len(s) for s in ctrl_seqs) / 1000.0 if ctrl_seqs else 0.0

    per_motif = defaultdict(int)
    for r in obs_rows:
        per_motif[r["motif_id"]] += 1

    ctrl_counts = defaultdict(int)
    for r in ctrl_rows:
        ctrl_counts[r["motif_id"]] += 1

    # Per-motif test against the empirical null.
    # The null rate is the control hit rate per base (both strands, so 2x the
    # sequence length is the number of trials). p-values are corrected across
    # every motif in the library, not just the ones with hits: taking the best
    # hit's q-value is a selection bias that lets noise through (measured: the
    # negative control produced ~1,800 surviving rows under that rule).
    n_trials = 2.0 * len(obs_seq)
    pvals = {}
    stats = {}
    for mid in ALL_MOTIFS:
        k = per_motif.get(mid, 0)
        p0 = (ctrl_counts.get(mid, 0) + 0.5) / (2.0 * sum(len(s) for s in ctrl_seqs) + 1e-9)
        lam = p0 * n_trials
        pvals[mid] = poisson_sf(k, lam) if k else 1.0
        stats[mid] = (k, lam, pvals[mid])
    qvals = bh(pvals)

    passed = []
    for mid in ALL_MOTIFS:
        k, lam, pv = stats[mid]
        if k == 0:
            continue
        ctrl_rate = (ctrl_counts.get(mid, 0) + 0.5) / (ctrl_kb + 1e-9)
        obs_rate = (k + 0.5) / L_kb
        enrich = obs_rate / ctrl_rate if ctrl_rate > 0 else 0.0
        if qvals[mid] < qval and enrich >= min_enrich and k >= min_hits:
            passed.append((mid, k, pv, qvals[mid], obs_rate, ctrl_rate, enrich))

    # raw hits for this subfamily (pseudo mode prefixes with ctrl_)
    label = ("ctrl_" + name) if pseudo else name
    raw_path = os.path.join(outdir, "raw", f"{label}.tsv.gz")
    with gzip.open(raw_path, "wt") as fh:
        fh.write("motif_id\tmotif_alt_id\tstart\tstop\tstrand\tscore\tp_value\tq_value\n")
        for r in obs_rows:
            fh.write("\t".join([r["motif_id"], r.get("motif_alt_id", ""),
                                r["start"], r["stop"], r["strand"],
                                r["score"], r["p-value"], r.get("q-value", "")]) + "\n")

    return name, len(seq), len(obs_rows), passed, len(ctrl_rows), ctrl_kb


OUTDIR_TMP = "/tmp"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--consensus", default="refs/consensus/consensus.fa")
    ap.add_argument("--pwm", default="refs/pwm/combined_pwm.meme")
    ap.add_argument("--bg", default="work/bg/consensus_bg.txt")
    ap.add_argument("--index", default="refs/pwm/motif_index.tsv")
    ap.add_argument("--dictionary", default="refs/subfamilies.csv",
                    help="CSV with subfamily,family columns")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--names", default="", help="comma list; default all")
    ap.add_argument("--n-ctrl", type=int, default=10)
    ap.add_argument("--qvalue", type=float, default=0.05)
    ap.add_argument("--min-enrich", type=float, default=2.0)
    ap.add_argument("--min-hits", type=int, default=3)
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--pseudo-observed", action="store_true",
                    help="negative control: replace each consensus by an order-1 "
                         "Markov draw, then apply the same filters")
    args = ap.parse_args()

    if not FIMO:
        sys.exit("error: fimo not found. Put MEME Suite on PATH or set $FIMO. "
                 "See README > Install.")

    global OUTDIR_TMP, ALL_MOTIFS
    OUTDIR_TMP = tempfile.mkdtemp(prefix="motif_scan_")
    os.makedirs(os.path.join(args.outdir, "raw"), exist_ok=True)

    seqs = read_fasta(args.consensus)
    if args.names:
        keep = [x.strip() for x in args.names.split(",") if x.strip()]
        seqs = {k: v for k, v in seqs.items() if k in keep}

    source, alt, width = {}, {}, {}
    with open(args.index) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            source[f[0]] = f[1]
            alt[f[0]] = f[2]
            width[f[0]] = f[3]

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

    jobs = [(name, seqs[name], args.pwm, args.bg, args.n_ctrl, args.qvalue,
             args.min_enrich, args.min_hits, args.outdir,
             abs(hash(name)) % 10000, args.pseudo_observed)
            for name in sorted(seqs)]

    results = []
    # fork (not the Python 3.14 default forkserver): the motif list is a module
    # global that workers inherit, and re-pickling 2,474 ids per job is waste
    with get_context("fork").Pool(args.procs) as pool:
        for i, res in enumerate(pool.imap_unordered(scan_one, jobs), 1):
            results.append(res)
            if i % 20 == 0 or i == len(jobs):
                print(f"[scan] {i}/{len(jobs)}", flush=True)

    out_rows = []
    summary = []
    for name, length, raw_n, passed, ctrl_n, ctrl_kb in sorted(results):
        summary.append((name, length, raw_n, len(passed),
                        f"{ctrl_n / ctrl_kb:.1f}" if ctrl_kb else "0"))
        for mid, n, bp, bq, orate, crate, enrich in passed:
            out_rows.append((name, family.get(name, ""), mid, source.get(mid, ""),
                             alt.get(mid, ""), n, f"{bp:.3g}", f"{bq:.3g}",
                             f"{orate:.3f}", f"{crate:.3f}", f"{enrich:.2f}",
                             args.n_ctrl))

    table = os.path.join(args.outdir, "erv_subfamily_tf_motifs.tsv")
    with open(table, "w") as fh:
        fh.write("subfamily\tfamily\tmotif_id\tsource\tmotif_name\tn_hits\t"
                 "p_poisson\tq_bh\thits_per_kb\tctrl_hits_per_kb\tenrichment\t"
                 "n_ctrl\n")
        for r in out_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    sum_path = os.path.join(args.outdir, "scan_summary.tsv")
    with open(sum_path, "w") as fh:
        fh.write("subfamily\tlength\traw_hits\tpassing_motifs\tctrl_hits_per_kb\n")
        for r in summary:
            fh.write("\t".join(str(x) for x in r) + "\n")

    shutil.rmtree(OUTDIR_TMP, ignore_errors=True)
    nf = sum(1 for r in summary if r[3] > 0)
    print(f"[scan] {len(results)} subfamilies scanned; {nf} have passing motifs; "
          f"{len(out_rows)} rows -> {table}")


if __name__ == "__main__":
    main()
