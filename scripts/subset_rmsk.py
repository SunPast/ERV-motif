#!/usr/bin/env python3
"""Reduce the UCSC hg38 rmsk table to the ERV loci this pipeline scans.

Keeps rows on the primary contigs (chr1-22, chrX, chrY) whose `repFamily`
starts with `ERV` — the six values ERV1, ERV1?, ERVK, ERVL, ERVL?, ERVL-MaLR —
and drops everything else (SINE/LINE/DNA/Simple_repeat/...).  Output: 693,078
rows over 550 repNames.

Nine columns are written as 0 (bin, swScore, milliDel, milliIns, genoLeft,
repStart, repEnd, repLeft, id).  That is the layout the shipped scan ran on:
`scan_motifs_locus.py` reads milliDiv + milliDel + milliIns as "divergence", so
on this file divergence equals milliDiv alone.  The zeros are kept rather than
filled in so that a fresh reproduction matches the canonical v4 tables instead
of quietly re-ranking copies; see README "Limits".

Rows are sorted by (genoName, genoStart, genoEnd) with genoName compared as a
plain string, which is how the shipped refs/rmsk.txt is ordered (chr1, chr10,
chr11, ..., chr19, chr2, chr20, ...).  Sorting is stable, so rows that share all
three fields keep their UCSC order.

Usage: subset_rmsk.py FULL_RMSK OUT
"""
import sys

CONTIGS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
ZERO = {0, 1, 3, 4, 8, 13, 14, 15, 16}


def main():
    src, out = sys.argv[1:3]
    rows = []
    names = set()
    with open(src) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 17 or f[5] not in CONTIGS or not f[12].startswith("ERV"):
                continue
            for i in ZERO:
                f[i] = "0"
            rows.append(f)
            names.add(f[10])
    rows.sort(key=lambda f: (f[5], int(f[6]), int(f[7])))
    with open(out, "w") as fo:
        for f in rows:
            fo.write("\t".join(f) + "\n")
    print(f"kept {len(rows)} rows, {len(names)} repNames -> {out}", file=sys.stderr)
    if len(rows) != 693078:
        sys.exit(f"unexpected row count: {len(rows)} (expected 693078)")
    if len(names) != 550:
        sys.exit(f"unexpected repName count: {len(names)} (expected 550)")


if __name__ == "__main__":
    main()
