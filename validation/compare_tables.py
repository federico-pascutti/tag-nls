"""Compare two runs that write <id>_features.csv, <id>_tag_table.csv and
<id>_fa_profile.csv (tagnls and R/tag_nls.R use the same layout).

    python validation/compare_tables.py DIR_A ID_A DIR_B ID_B [--tol 1e-9]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def _cmp(a: pd.DataFrame, b: pd.DataFrame, keys, cols, label, tol) -> bool:
    m = a.merge(b, on=keys, how="outer", suffixes=("_a", "_b"), indicator=True)
    only = m[m._merge != "both"]
    ok = only.empty
    print(f"{label}: {len(a)} vs {len(b)} rows, in only one: {len(only)}")
    if len(only):
        print(only[keys + ["_merge"]].to_string(index=False))
    for c in cols:
        x, y = m[c + "_a"], m[c + "_b"]
        if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
            xa, ya = x.fillna(0).to_numpy(float), y.fillna(0).to_numpy(float)
            d = float(np.max(np.abs(xa - ya) / np.maximum(1.0, np.abs(xa)))) if len(xa) else 0.0
            good = d <= tol
            print(f"  {c:12s} max rel. diff {d:.1e}  {'OK' if good else 'FAIL'}")
        else:
            norm = lambda s: s.astype(str).str.upper().replace({"NAN": "NA", "NONE": "NA", "": "NA"})
            good = bool((norm(x.fillna("NA")) == norm(y.fillna("NA"))).all())
            print(f"  {c:12s} identical: {good}")
        ok &= good
    return ok


def compare(dir_a, id_a, dir_b, id_b, tol=1e-9) -> bool:
    A, B = Path(dir_a), Path(dir_b)
    rd = lambda d, i, k: pd.read_csv(d / f"{i}_{k}.csv")
    ok = _cmp(rd(A, id_a, "features"), rd(B, id_b, "features"), ["tag", "fa"],
              ["adj_int", "abundance"], "features", tol)
    ok &= _cmp(rd(A, id_a, "tag_table"), rd(B, id_b, "tag_table"), ["tag", "species"],
               ["amount_rf", "profile_pct", "status", "quantified"], "tag_table", tol)
    ok &= _cmp(rd(A, id_a, "fa_profile"), rd(B, id_b, "fa_profile"), ["fa"],
               ["total", "profile_pct"], "fa_profile", tol)
    return ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("dir_a"); ap.add_argument("id_a"); ap.add_argument("dir_b"); ap.add_argument("id_b")
    ap.add_argument("--tol", type=float, default=1e-9)
    a = ap.parse_args()
    sys.exit(0 if compare(a.dir_a, a.id_a, a.dir_b, a.id_b, a.tol) else 1)
