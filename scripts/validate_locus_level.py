#!/usr/bin/env python3
"""Locus-level check of the classic ERV/TF pairs.

The consensus scan answers "does the family prototype carry this motif". That
is the wrong question for sites that exist in only a subset of copies: a
majority vote over thousands of copies removes them (Chuong et al. 2016 report
STAT1 sites on roughly 1,000 of ~6,000 MER41B copies).

This script extracts every genomic copy of the requested subfamilies, scans all
of them with a small TF motif set, and reports the fraction of copies carrying
at least one hit, next to the same fraction in order-1 Markov controls
simulated per copy.

Statistics: two-proportion z-test between observed and control hit rates.

Usage
  python validate_locus_level.py --subfamilies LTR7,LTR7B,HERVH-int,MER41B
                                 --tfs POU5F1,SOX2,KLF4,NANOG,STAT1,IRF1
                                 --outdir results/locus_check
"""
import argparse
import glob
import math
import os
import random
import re
import shutil
import subprocess
import sys
from collections import defaultdict

def find_tool(env_var, exe, candidates=()):
    for cand in (os.environ.get(env_var), shutil.which(exe), *candidates):
        if cand and os.path.exists(cand):
            return cand
    hits = sorted(glob.glob(f"tools/meme/libexec/*/{exe}"))
    return hits[0] if hits else None


FIMO = find_tool("FIMO", "fimo", ["tools/meme/bin/fimo"])
GETMARKOV = find_tool("FASTA_GET_MARKOV", "fasta-get-markov",
                      ["tools/meme/bin/fasta-get-markov"])
MAIN = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
COMP = str.maketrans("ACGTN", "TGCAN")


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


def write_motif_subset(pwm, genes, gene_map, out_path):
    keep, cur, buf = {}, None, []
    with open(pwm) as fh:
        header = []
        blocks = []
        for line in fh:
            if line.startswith("MOTIF"):
                if cur:
                    blocks.append((cur, buf))
                cur = line.split()[1]
                buf = [line]
            elif cur is not None:
                buf.append(line)
            else:
                header.append(line)
    if cur:
        blocks.append((cur, buf))
    with open(out_path, "w") as out:
        out.writelines(header)
        for mid, buf in blocks:
            if gene_map.get(mid, "").upper() in genes:
                out.writelines(buf)
                keep[mid] = gene_map[mid].upper()
    return keep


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
                    hits[f[2]].add(f[0])
    return hits


def ztest(k1, n1, k2, n2):
    if n1 == 0 or n2 == 0:
        return 0.0
    p1, p2 = k1 / n1, k2 / n2
    p = (k1 + k2) / (n1 + n2)
    se = math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    return (p1 - p2) / se if se > 0 else 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rmsk", required=True, help="UCSC hg38 rmsk.txt")
    ap.add_argument("--genome", required=True,
                    help="GRCh38 FASTA with a .fai index")
    ap.add_argument("--pwm", default="refs/pwm/combined_pwm.meme")
    ap.add_argument("--gene-map", default="refs/gene_motif_map.tsv")
    ap.add_argument("--subfamilies", default="LTR7,LTR7B,LTR7C,LTR7Y,HERVH-int,MER41A,MER41B,MER41-int")
    ap.add_argument("--tfs", default="POU5F1,SOX2,KLF4,NANOG,STAT1,STAT2,IRF1,IRF3")
    ap.add_argument("--outdir", default="results/locus_check")
    ap.add_argument("--seed", type=int, default=11)
    args = ap.parse_args()

    if not FIMO or not GETMARKOV:
        sys.exit("error: MEME Suite binaries not found. Put them on PATH or set "
                 "FIMO and FASTA_GET_MARKOV. See README > Install.")

    subs = {s.strip() for s in args.subfamilies.split(",") if s.strip()}
    tfs = {t.strip().upper() for t in args.tfs.split(",") if t.strip()}

    gene_map = {}
    with open(args.gene_map) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            gene_map[f[0]] = f[2]

    os.makedirs(args.outdir, exist_ok=True)
    work = os.path.join(args.outdir, "work")
    os.makedirs(work, exist_ok=True)

    motifs = os.path.join(work, "tf_motifs.meme")
    kept = write_motif_subset(args.pwm, tfs, gene_map, motifs)
    print(f"[locus] {len(kept)} motifs for: {sorted(set(kept.values()))}", flush=True)

    fa = FastaIndex(args.genome)
    obs, ctrl, meta = {}, {}, {}
    rng = random.Random(args.seed)
    with open(args.rmsk) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 17 or f[10] not in subs or f[5] not in MAIN:
                continue
            start, end = int(f[6]), int(f[7])
            if end - start < 50:
                continue
            seq = fa.fetch(f[5], start, end)
            if f[9] == "-":
                seq = seq.translate(COMP)[::-1]
            if not seq or set(seq) <= {"N"}:
                continue
            name = f"S{len(meta)}"
            meta[name] = f[10]
            obs[name] = seq
            ctrl[name] = markov(seq, rng)

    print(f"[locus] {len(obs)} copies of {len(subs)} subfamilies", flush=True)
    bg = os.path.join(work, "loci_bg.txt")
    tmpfa = os.path.join(work, "obs.fa")
    with open(tmpfa, "w") as fh:
        for n, s in obs.items():
            fh.write(f">{n}\n{s}\n")
    subprocess.run([GETMARKOV, "-m", "1", tmpfa, bg], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    obs_hits = run_fimo(motifs, obs, bg, work, "obs")
    ctrl_hits = run_fimo(motifs, ctrl, bg, work, "ctrl")

    rows = []
    for mid, tf in sorted(kept.items(), key=lambda x: x[1]):
        for sub in sorted(subs):
            names = [n for n, s in meta.items() if s == sub]
            if not names:
                continue
            k1 = sum(1 for n in names if mid in obs_hits.get(n, set()))
            k2 = sum(1 for n in names if mid in ctrl_hits.get(n, set()))
            rows.append((sub, tf, mid, len(names), k1, k1 / len(names),
                         k2, k2 / len(names),
                         (k1 / len(names)) / (k2 / len(names)) if k2 else float("inf"),
                         ztest(k1, len(names), k2, len(names))))

    out = os.path.join(args.outdir, "locus_level_validation.tsv")
    with open(out, "w") as fh:
        fh.write("subfamily\ttf\tmotif_id\tn_copies\tn_with_hit\trate\t"
                 "n_ctrl_with_hit\tctrl_rate\tratio\tz\n")
        for r in rows:
            fh.write("\t".join([r[0], r[1], r[2], str(r[3]), str(r[4]),
                                f"{r[5]:.4f}", str(r[6]), f"{r[7]:.4f}",
                                f"{r[8]:.2f}", f"{r[9]:.2f}"]) + "\n")

    print(f"\n{'subfamily':12s} {'tf':8s} {'n':>6s} {'hit':>6s} {'rate':>7s} "
          f"{'ctrl':>7s} {'ratio':>6s} {'z':>7s}")
    for r in sorted(rows, key=lambda x: -x[9])[:25]:
        print(f"{r[0]:12s} {r[1]:8s} {r[3]:6d} {r[4]:6d} {r[5]:7.3f} "
              f"{r[7]:7.3f} {r[8]:6.1f} {r[9]:7.1f}")
    print(f"\n[locus] written {out}")


if __name__ == "__main__":
    main()
