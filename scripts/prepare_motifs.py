#!/usr/bin/env python3
"""Merge JASPAR 2024 CORE and HOCOMOCO v14 CORE into one MEME-format motif file
that FIMO can read, plus an index of motif ids.

Two input formats:
  JASPAR   refs/pwm/jaspar2024_core_vertebrates/*.meme
           one MEME file per motif, letter-probability matrices
  HOCOMOCO refs/pwm/hocomoco14_core/H14CORE/pwm/*.pwm
           one file per motif, 4 columns A C G T, values are log2-odds
           against a uniform 0.25 background -> converted to probabilities

Motif ids are prefixed by source (JASPAR_/HOCOMOCO_) so the two libraries can
never collide, and the original accession is kept in the alt id / index.

Outputs
  <outdir>/combined_pwm.meme   single MEME file, one header, N MOTIF blocks
  <outdir>/motif_index.tsv     motif_id, source, original_name, width
"""
import argparse
import glob
import os

HEADER = """MEME version 4

ALPHABET= ACGT

strands: + -

Background letter frequencies
A 0.25 C 0.25 G 0.25 T 0.25
"""


def parse_jaspar(path):
    """Return (motif_id, name, width, [ [pA,pC,pG,pT], ... ])."""
    name, width, rows = None, None, []
    in_matrix = False
    with open(path) as fh:
        for line in fh:
            if line.startswith("MOTIF"):
                parts = line.split()
                name = parts[1]
            elif line.startswith("letter-probability matrix"):
                width = int(line.split("w=")[1].split()[0])
                in_matrix = True
            elif in_matrix:
                parts = line.split()
                if len(parts) != 4:
                    break
                rows.append([float(x) for x in parts])
    if not rows or width is None:
        return None
    return name, name, width, rows


def parse_hocomoco(path):
    """Log-odds (uniform background) -> probabilities, row-normalised."""
    name, rows = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                continue
            parts = line.split()
            if len(parts) != 4:
                continue
            probs = [0.25 * (2.0 ** float(x)) for x in parts]
            total = sum(probs)
            if total <= 0:
                continue
            rows.append([p / total for p in probs])
    if not rows or name is None:
        return None
    return name, name, len(rows), rows


def fmt_matrix(rows):
    return "".join(" " + " ".join(f"{p:.6f}" for p in r) + "\n" for r in rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jaspar", default="refs/pwm/jaspar2024_core_vertebrates")
    ap.add_argument("--hocomoco", default="refs/pwm/hocomoco14_core/H14CORE/pwm")
    ap.add_argument("--outdir", default="refs/pwm")
    ap.add_argument("--min-ic", type=float, default=0.0,
                    help="drop motifs whose information content is below this "
                         "(bits); 0 keeps everything")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    meme_path = os.path.join(args.outdir, "combined_pwm.meme")
    idx_path = os.path.join(args.outdir, "motif_index.tsv")

    import math
    def ic(rows):
        total = 0.0
        for r in rows:
            h = -sum(p * math.log2(p) for p in r if p > 0)
            total += 2.0 - h
        return total

    n = 0
    kept = 0
    with open(meme_path, "w") as out, open(idx_path, "w") as idx:
        out.write(HEADER)
        idx.write("motif_id\tsource\toriginal_name\twidth\tinformation_content\n")
        for src, pattern, parser, prefix in [
            ("JASPAR", os.path.join(args.jaspar, "*.meme"), parse_jaspar, "JASPAR_"),
            ("HOCOMOCO", os.path.join(args.hocomoco, "*.pwm"), parse_hocomoco, "HOCOMOCO_"),
        ]:
            for path in sorted(glob.glob(pattern)):
                n += 1
                parsed = parser(path)
                if not parsed:
                    continue
                name, _alt, width, rows = parsed
                if len(rows) < 4:
                    continue
                score = ic(rows)
                if score < args.min_ic:
                    continue
                mid = prefix + name
                out.write(f"\nMOTIF {mid} {name}\n")
                out.write(f"letter-probability matrix: alength= 4 w= {width} "
                          f"nsites= 0 E= 0\n")
                out.write(fmt_matrix(rows))
                idx.write(f"{mid}\t{src}\t{name}\t{width}\t{score:.2f}\n")
                kept += 1
    print(f"[motifs] read {n} files, wrote {kept} motifs -> {meme_path}")


if __name__ == "__main__":
    main()
