#!/usr/bin/env python3
"""Cross-subfamily specificity of TF binding.

For each scanned subfamily S and every mapped TF gene T (including TFs with no
hits), F_S is the carrier fraction inside S and the background is the true
leave-one-subfamily-out rate

    G_-S = (K - k_S) / (N - n_S).

The point estimate is log2(F_S / G_-S).  Inclusive all-copy totals are retained
in the output for auditing, but they are not used as the specificity background.

Inference uses a cluster bootstrap of the difference F_S - G_-S.  For each TF,
B multisets of subfamilies are drawn with replacement; every drawn occurrence of
S is then removed to form the background, and copy counts inside S are drawn
binomial(n_S, F_S).  The bootstrap standard error is combined with a
covariance-aware cluster-robust standard error by taking their maximum, and the
one-sided enrichment p value is the normal upper tail of
(F_S - G_-S) / max(SE_boot, SE_cluster).  Because S is excluded from G_-S,
Cov(F_S, G_-S) is zero by construction; forming each bootstrap difference
directly also avoids dropping a covariance term if the background is changed.
The 95% percentile interval is for log2(F_S / G_-S); +0.5 Jeffreys smoothing is
used only in that interval to keep boundary replicates finite.

BH is applied within each subfamily to the full family of mapped TF hypotheses,
including zero-hit rows with p=1.  Boundary cases are conservative: no
background, fewer than two background subfamilies, k=K, or zero variance all
receive p=q=1 rather than an infinite or anti-conservative statistic.  A
smoothed finite log2 ratio is reported when k=K.

Inputs   <scan_dir>/raw/<subfamily>.tsv.gz   (copy, n_motifs_hit, motif ids)
         refs/gene_motif_map.tsv             (motif_id -> gene)
Output   <scan_dir>/tf_specificity.tsv
"""
import argparse
import glob
import gzip
import math
import os
from collections import Counter

import numpy as np


OUTPUT_COLUMNS = [
    "subfamily", "tf_gene", "region", "n_copies", "n_copies_with_hit",
    "frac_copies_with_hit", "n_all_copies", "n_all_copies_with_hit",
    "frac_all_copies_with_hit", "n_background_copies",
    "n_background_copies_with_hit", "frac_background_copies_with_hit",
    "specificity_log2fc", "boot_ci_low", "boot_ci_high",
    "specificity_se_boot", "specificity_se_cluster", "specificity_se",
    "specificity_z", "p_specificity", "q_specificity",
    "specificity_status",
]


def bh(pvals):
    """Benjamini-Hochberg adjusted p values, monotone in sorted p order."""
    p = np.asarray(pvals, dtype=float)
    if p.ndim != 1 or not np.all(np.isfinite(p)) or np.any((p < 0) | (p > 1)):
        raise ValueError("BH requires a finite one-dimensional p-value vector in [0, 1]")
    n = len(p)
    if n == 0:
        return p.copy()
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n, dtype=float)
    q[order] = np.minimum(ranked, 1.0)
    return q


def cluster_robust_se(k, n, counts_col, ns, si):
    """Conservative SE for F_S - G_-S from independent subfamily clusters.

    The background variance is the sum of within-copy binomial variance and a
    CR1-style between-subfamily component.  Summing both is deliberately
    conservative when cluster rates happen to be similar.  The target and
    background are disjoint, so their covariance is zero.
    """
    mask = np.arange(len(ns)) != si
    m = int(mask.sum())
    if m < 2:
        return 0.0
    nb = ns[mask].astype(float)
    kb = counts_col[mask].astype(float)
    n_bg = float(nb.sum())
    if n_bg <= 0:
        return 0.0
    fb = kb / nb
    g_bg = float(kb.sum() / n_bg)
    weights = nb / n_bg
    within = np.sum(weights ** 2 * fb * (1.0 - fb) / nb)
    between = m / (m - 1.0) * np.sum(weights ** 2 * (fb - g_bg) ** 2)
    f = k / n
    return math.sqrt(max(f * (1.0 - f) / n + within + between, 0.0))


def bootstrap_gene(counts_col, ns, rng, boot):
    """Return bootstrap log-ratio intervals and difference SEs for one TF."""
    n_sub = len(ns)
    lo = np.zeros(n_sub, dtype=float)
    hi = np.zeros(n_sub, dtype=float)
    se_boot = np.zeros(n_sub, dtype=float)
    if n_sub < 2 or int(counts_col.sum()) == 0:
        return lo, hi, se_boot

    idx = rng.integers(0, n_sub, size=(boot, n_sub))
    picked_k = counts_col[idx]
    picked_n = ns[idx]
    total_k = picked_k.sum(axis=1)
    total_n = picked_n.sum(axis=1)
    multiplicity = np.zeros((boot, n_sub), dtype=np.int16)
    np.add.at(multiplicity, (np.repeat(np.arange(boot), n_sub), idx.ravel()), 1)

    for si in range(n_sub):
        n = int(ns[si])
        k = int(counts_col[si])
        bg_k = total_k - k * multiplicity[:, si]
        bg_n = total_n - n * multiplicity[:, si]
        valid = bg_n > 0
        if int(valid.sum()) < 2:
            continue
        ks = rng.binomial(n, k / n, size=boot)
        diff = ks[valid] / n - bg_k[valid] / bg_n[valid]
        se_boot[si] = float(np.std(diff, ddof=1))
        f_smooth = (ks[valid] + 0.5) / (n + 1.0)
        g_smooth = (bg_k[valid] + 0.5) / (bg_n[valid] + 1.0)
        lo[si], hi[si] = np.percentile(np.log2(f_smooth / g_smooth), [2.5, 97.5])
    return lo, hi, se_boot


def specificity_log2fc(k, n, k_bg, n_bg):
    """Finite log2 ratio; smooth only when an unsmoothed ratio is undefined."""
    if n_bg <= 0 or (k == 0 and k_bg == 0):
        return 0.0
    f = k / n
    g = k_bg / n_bg
    if f > 0 and g > 0:
        return math.log2(f / g)
    return math.log2(((k + 0.5) / (n + 1.0)) /
                     ((k_bg + 0.5) / (n_bg + 1.0)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan-dir", default="results/locus_scan_v4")
    ap.add_argument("--gene-map", default="refs/gene_motif_map.tsv")
    ap.add_argument("--out", default="")
    ap.add_argument("--boot", type=int, default=1000,
                    help="cluster/copy bootstrap replicates (default 1000; minimum 2)")
    ap.add_argument("--seed", type=int, default=20261207)
    ap.add_argument("--min-copies", type=int, default=5,
                    help="skip subfamilies with fewer copies")
    args = ap.parse_args()
    if args.boot < 2:
        ap.error("--boot must be at least 2")

    out = args.out or os.path.join(args.scan_dir, "tf_specificity.tsv")
    rng = np.random.default_rng(args.seed)

    motif_gene = {}
    with open(args.gene_map) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3 and f[2]:
                motif_gene[f[0]] = f[2]
    genes_all = sorted(set(motif_gene.values()))
    if not genes_all:
        ap.error("no mapped TF genes in --gene-map")
    gene_idx = {g: i for i, g in enumerate(genes_all)}

    hits, n_copies = {}, {}
    for path in sorted(glob.glob(os.path.join(args.scan_dir, "raw", "*.tsv.gz"))):
        sub = os.path.basename(path)[:-len(".tsv.gz")]
        genes = []
        with gzip.open(path, "rt") as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 3:
                    continue
                genes.append({motif_gene[m] for m in f[2].split(",") if m in motif_gene})
        if len(genes) < args.min_copies:
            continue
        hits[sub] = genes
        n_copies[sub] = len(genes)

    subs = sorted(hits)
    if not subs:
        ap.error("no raw subfamily tables passed --min-copies")
    n_sub = len(subs)
    n_genes = len(genes_all)

    counts = np.zeros((n_sub, n_genes), dtype=np.int32)
    for si, sub in enumerate(subs):
        for copy_genes in hits[sub]:
            for g in copy_genes:
                counts[si, gene_idx[g]] += 1
    ns = np.array([n_copies[s] for s in subs], dtype=np.int32)
    del hits, n_copies

    K = counts.sum(axis=0)
    N = int(ns.sum())
    G_all = K / N

    lo = np.zeros((n_sub, n_genes), dtype=float)
    hi = np.zeros((n_sub, n_genes), dtype=float)
    se_boot = np.zeros((n_sub, n_genes), dtype=float)
    for gi in range(n_genes):
        lo[:, gi], hi[:, gi], se_boot[:, gi] = bootstrap_gene(
            counts[:, gi], ns, rng, args.boot)

    se_cluster = np.zeros((n_sub, n_genes), dtype=float)
    for si in range(n_sub):
        if n_sub < 3:
            continue
        mask = np.arange(n_sub) != si
        nb = ns[mask].astype(float)
        kb = counts[mask].astype(float)
        n_bg = float(nb.sum())
        if n_bg <= 0:
            continue
        fb = kb / nb[:, None]
        g_bg = kb.sum(axis=0) / n_bg
        weights = nb / n_bg
        m = len(nb)
        within = np.sum(weights[:, None] ** 2 * fb * (1.0 - fb) / nb[:, None], axis=0)
        between = m / (m - 1.0) * np.sum(
            weights[:, None] ** 2 * (fb - g_bg[None, :]) ** 2, axis=0)
        f = counts[si] / ns[si]
        se_cluster[si] = np.sqrt(np.maximum(
            f * (1.0 - f) / ns[si] + within + between, 0.0))

    se = np.maximum(se_boot, se_cluster)
    z = np.zeros((n_sub, n_genes), dtype=float)
    pvals = np.ones((n_sub, n_genes), dtype=float)
    status = np.full((n_sub, n_genes), "ok", dtype=object)
    l2fc = np.zeros((n_sub, n_genes), dtype=float)

    for si in range(n_sub):
        n = int(ns[si])
        k = counts[si]
        n_bg = N - n
        k_bg = K - k
        f = k / n
        g_bg = k_bg / n_bg if n_bg > 0 else np.zeros(n_genes)
        diff = f - g_bg

        regular = (f > 0) & (g_bg > 0)
        l2fc[si, regular] = np.log2(f[regular] / g_bg[regular])
        boundary = (~regular) & ~((k == 0) & (k_bg == 0)) & (n_bg > 0)
        if boundary.any():
            l2fc[si, boundary] = np.log2(
                ((k[boundary] + 0.5) / (n + 1.0)) /
                ((k_bg[boundary] + 0.5) / (n_bg + 1.0)))

        status[si, k == 0] = "zero_hit"
        zero_background = (k > 0) & (k_bg == 0)
        status[si, zero_background] = "zero_background"
        if n_bg <= 0:
            status[si, :] = "no_background"
        elif n_sub - 1 < 2:
            status[si, :] = "insufficient_background"

        usable = ((status[si] == "ok") | (status[si] == "zero_hit")) & (se[si] > 0)
        z[si, usable] = diff[usable] / se[si, usable]
        zero_variance = (status[si] == "ok") & (se[si] <= 0)
        status[si, zero_variance] = "zero_variance"
        positive = usable & (z[si] > 0)
        pvals[si, positive] = 0.5 * np.vectorize(math.erfc, otypes=[float])(
            z[si, positive] / math.sqrt(2.0))
        pvals[si, k == 0] = 1.0

    for name, arr in (("bootstrap CI low", lo), ("bootstrap CI high", hi),
                      ("bootstrap SE", se_boot), ("cluster SE", se_cluster),
                      ("SE", se), ("z", z), ("p", pvals), ("log2FC", l2fc)):
        if not np.all(np.isfinite(arr)):
            raise RuntimeError(f"non-finite {name}")

    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    with open(out, "w") as fh:
        fh.write("\t".join(OUTPUT_COLUMNS) + "\n")
        for si, sub in enumerate(subs):
            q = bh(pvals[si])
            n = int(ns[si])
            n_bg = N - n
            k_bg = K - counts[si]
            g_bg = k_bg / n_bg if n_bg > 0 else np.zeros(n_genes)
            region = "int" if sub.endswith("-int") else "LTR"
            for gi, gene in enumerate(genes_all):
                k = int(counts[si, gi])
                values = [
                    sub, gene, region, n, k, f"{counts[si, gi] / n:.6g}",
                    N, int(K[gi]), f"{G_all[gi]:.6g}", n_bg, int(k_bg[gi]),
                    f"{g_bg[gi]:.6g}", f"{l2fc[si, gi]:.6g}",
                    f"{lo[si, gi]:.6g}", f"{hi[si, gi]:.6g}",
                    f"{se_boot[si, gi]:.6g}", f"{se_cluster[si, gi]:.6g}",
                    f"{se[si, gi]:.6g}", f"{z[si, gi]:.6g}",
                    f"{pvals[si, gi]:.6g}", f"{q[gi]:.6g}", status[si, gi],
                ]
                fh.write("\t".join(map(str, values)) + "\n")

    sig = int(sum(((bh(pvals[si]) < 0.05) & (l2fc[si] > 0)).sum()
                  for si in range(n_sub)))
    status_counts = Counter(status.ravel())
    zero_hits = int((counts == 0).sum())
    print(f"{n_sub * n_genes} (subfamily, TF) pairs; {zero_hits} zero-hit rows; "
          f"{sig} specific at q<0.05 and log2FC>0")
    print(f"{n_sub} subfamilies, {n_genes} TF hypotheses, N={N}, B={args.boot}, "
          f"seed={args.seed}")
    print("status: " + ", ".join(f"{k}={v}" for k, v in sorted(status_counts.items())))
    print("->", out)


if __name__ == "__main__":
    main()
