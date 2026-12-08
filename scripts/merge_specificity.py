#!/usr/bin/env python3
"""Join the scan table with the corrected cross-subfamily specificity table.

The specificity file is keyed by (subfamily, tf_gene); the scan table is keyed by
(subfamily, motif_id).  Every motif row therefore inherits the value of its TF.
All base scan columns (including source, motif, control and evidence columns)
are preserved verbatim and in their original order; specificity columns are
appended.  Output is CSV.
"""
import argparse
import os

import numpy as np
import pandas as pd


KEYS = ["subfamily", "tf_gene"]
NEW = [
    "region", "n_tf_copies_with_hit", "frac_tf_copies_with_hit",
    "n_all_copies", "n_all_copies_with_hit",
    "frac_all_copies_with_hit", "n_background_copies",
    "n_background_copies_with_hit", "frac_background_copies_with_hit",
    "specificity_log2fc", "boot_ci_low", "boot_ci_high",
    "specificity_se_boot", "specificity_se_cluster", "specificity_se",
    "specificity_z", "p_specificity", "q_specificity",
    "specificity_status",
]
INFERENCE = [
    "frac_background_copies_with_hit", "specificity_log2fc", "boot_ci_low",
    "boot_ci_high", "specificity_se_boot", "specificity_se_cluster",
    "specificity_se", "specificity_z", "p_specificity", "q_specificity",
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan-dir", default="results/locus_scan_v4")
    ap.add_argument("--specificity", default="")
    ap.add_argument("--out", default="")
    args = ap.parse_args()

    specificity = args.specificity or os.path.join(args.scan_dir, "tf_specificity.tsv")
    out = args.out or os.path.join(args.scan_dir, "erv_subfamily_tf_motifs_merged.csv")
    table_path = os.path.join(args.scan_dir, "erv_subfamily_tf_motifs.tsv")

    # Read the base table as strings so source/evidence fields are not reformatted.
    t = pd.read_csv(table_path, sep="\t", dtype=str, keep_default_na=False)
    s = pd.read_csv(specificity, sep="\t", dtype=str, keep_default_na=False)
    s = s.rename(columns={
        "n_copies_with_hit": "n_tf_copies_with_hit",
        "frac_copies_with_hit": "frac_tf_copies_with_hit",
    })
    missing_columns = [c for c in KEYS + NEW if c not in s.columns]
    if missing_columns:
        ap.error("specificity table is missing columns: " + ", ".join(missing_columns))
    if s.duplicated(KEYS).any():
        ap.error("specificity table has duplicate (subfamily, tf_gene) keys")

    numeric = s[INFERENCE].apply(pd.to_numeric, errors="raise")
    if not np.all(np.isfinite(numeric.to_numpy(dtype=float))):
        ap.error("specificity table contains NaN/Inf inference values")
    if ((numeric["p_specificity"] < 0) | (numeric["p_specificity"] > 1) |
            (numeric["q_specificity"] < 0) | (numeric["q_specificity"] > 1)).any():
        ap.error("specificity p/q values must be in [0, 1]")

    m = t.merge(s[KEYS + NEW], on=KEYS, how="left", validate="m:1")
    missing = int(m["specificity_status"].eq("").sum())
    if missing:
        ap.error(f"{missing} scan rows have no specificity match")
    new_columns = [c for c in NEW if c not in t.columns]
    m[list(t.columns) + new_columns].to_csv(out, index=False)
    print(f"rows {len(m)}; rows without specificity: {missing}; CSV columns "
          f"{len(t.columns) + len(new_columns)}")
    print("->", out)


if __name__ == "__main__":
    main()
