"""Command-line interface: `tagnls run config.toml -o results/`."""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import pandas as pd

from . import __version__
from .config import load_config
from .db import make_tag_db
from .pipeline import combine, load_db, run_sample


def _write(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, index=False)


def cmd_run(args) -> int:
    cfg = load_config(args.config)
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    db = load_db(cfg)
    results = []
    for s in cfg.samples:
        r = run_sample(s, cfg, db)
        results.append(r)
        _write(r.features, out / f"{s.name}_features.csv")
        _write(r.tags, out / f"{s.name}_tag_table.csv")
        _write(r.fa_profile, out / f"{s.name}_fa_profile.csv")
        un = int((~r.tags.quantified).sum())
        print(f"{s.name}: {len(r.tags)} candidate species, {un} not quantified individually; "
              + ", ".join(f"IS {x['name']} m/z {x['mz']:.2f}" for x in r.standards))
    wide = combine(results)
    _write(wide, out / "all_tags.csv")
    # Excel copy: FA labels stay text (CSV opened in Excel turns '12:0' into a time)
    with pd.ExcelWriter(out / "results.xlsx") as xw:
        wide.to_excel(xw, sheet_name="all_tags", index=False)
        for r in results:
            r.tags.drop(columns=["unique_fas"], errors="ignore").to_excel(
                xw, sheet_name=f"{r.name}_tags"[:31], index=False)
            r.fa_profile.to_excel(xw, sheet_name=f"{r.name}_fa"[:31], index=False)
    if cfg.plots and not args.no_plots:
        from .plots import make_all
        figs = make_all(results, out, cfg.plot_formats, cfg.plot_min_pct, cfg.plot_reference)
        print(f"{len(figs)} figure files written")
    print(f"Results written to {out}/")
    return 0


def cmd_make_db(args) -> int:
    db = make_tag_db(args.min_acyl, args.max_acyl, args.max_unsat)
    if args.r_format:  # columns expected by the R script (TAGs.csv layout)
        db = pd.DataFrame({"Abbreviation": "TAG", "Alyl_length": db.acyl_carbons,
                           "Unsaturation": db.unsaturation, "C": db.C, "H": db.H, "O": db.O,
                           "M_NH4": db.mz_nh4.round(5)})
    db.to_csv(args.output, index=False)
    print(f"{len(db)} TAG entries -> {args.output}")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="tagnls", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    p.add_argument("-v", "--verbose", action="store_true")
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="process the samples in a TOML config")
    r.add_argument("config")
    r.add_argument("-o", "--output", default="results")
    r.add_argument("--no-plots", action="store_true", help="skip the figures")
    r.set_defaults(func=cmd_run)
    d = sub.add_parser("make-db", help="write a TAG [M+NH4]+ table")
    d.add_argument("-o", "--output", default="tag_db.csv")
    d.add_argument("--min-acyl", type=int, default=30)
    d.add_argument("--max-acyl", type=int, default=66)
    d.add_argument("--max-unsat", type=int, default=12)
    d.add_argument("--r-format", action="store_true",
                   help="write the column layout read by R/tag_nls.R (TAGs.csv)")
    d.set_defaults(func=cmd_make_db)
    args = p.parse_args(argv)
    logging.basicConfig(level=logging.INFO if args.verbose else logging.WARNING,
                        format="%(levelname)s: %(message)s")
    try:
        return args.func(args)
    except (ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
