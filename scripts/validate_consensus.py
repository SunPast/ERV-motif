#!/usr/bin/env python3
"""External check of the reconstructed consensus against Dfam.

Dfam is NOT an input of build_consensus.py: the build uses only this project's
rmsk annotation and the GRCh38 FASTA. This script pulls the Dfam consensus for
the same subfamily name and reports how well the two independent
reconstructions agree, which is the only way to show that the rmsk-derived
consensus is a real family sequence and not an artefact of the projection.

Usage
  python validate_consensus.py --consensus refs/consensus/consensus.fa \
      --names THE1B,LTR10A,HERVH-int --out refs/consensus/validation_vs_dfam.tsv

Fetches are small (one JSON per family); the API is
  https://dfam.org/api/families?name=<name>      -> best accession
  https://dfam.org/api/families/<accession>      -> consensus_sequence
"""
import argparse
import json
import os
import urllib.parse
import urllib.request

from Bio import Align

API = "https://dfam.org/api/families"


def get_json(url, timeout=60):
    with urllib.request.urlopen(url, timeout=timeout) as fh:
        return json.load(fh)


def dfam_consensus(name):
    hits = get_json(f"{API}?name={urllib.parse.quote(name)}").get("results", [])
    if not hits:
        return None, None, None
    acc = hits[0]["accession"]
    fam = get_json(f"{API}/{acc}")
    return acc, fam.get("length"), fam.get("consensus_sequence", "")


def read_fasta(path):
    seqs, cur = {}, None
    for line in open(path):
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        elif cur:
            seqs[cur].append(line.strip())
    return {k: "".join(v).upper() for k, v in seqs.items()}


def identity(a, b):
    al = Align.PairwiseAligner()
    al.mode = "global"
    al.match_score = 2
    al.mismatch_score = -3
    al.open_gap_score = -6
    al.extend_gap_score = -1
    aln = al.align(a, b)[0]
    tb, qb = aln.aligned
    same = diff = 0
    for (t0, t1), (q0, q1) in zip(tb, qb):
        for i in range(int(t1) - int(t0)):
            if a[int(t0) + i] == b[int(q0) + i]:
                same += 1
            else:
                diff += 1
    return same, diff


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--consensus", required=True)
    ap.add_argument("--names", required=True,
                    help="comma-separated subfamily names, or a file with one per line")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    if os.path.exists(args.names):
        names = [x.strip() for x in open(args.names) if x.strip()]
    else:
        names = [x.strip() for x in args.names.split(",") if x.strip()]

    ours = read_fasta(args.consensus)
    rows = []
    for name in names:
        if name not in ours:
            rows.append((name, "missing_in_consensus", 0, 0, 0, 0))
            continue
        try:
            acc, dlen, dseq = dfam_consensus(name)
        except Exception as exc:  # network is flaky on this host
            rows.append((name, f"fetch_failed:{type(exc).__name__}", 0, 0, 0, 0))
            continue
        if not dseq:
            rows.append((name, "not_in_dfam", 0, 0, 0, 0))
            continue
        same, diff = identity(ours[name], dseq.replace("N", "A"))
        rows.append((name, acc, len(ours[name]), dlen, same + diff,
                     round(same / (same + diff), 3)))

    with open(args.out, "w") as fh:
        fh.write("subfamily\tdfam_accession\tour_len\tdfam_len\taligned_bp\tidentity\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    for r in rows:
        print("\t".join(str(x) for x in r))


if __name__ == "__main__":
    main()
