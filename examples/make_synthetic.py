"""Generate a synthetic neutral-loss dataset with a known TAG composition.

No real data are distributed with this repository. This script builds peak
lists in the same text format exported from MassLynx (`m/z,int,r.int.,`) so
the pipeline can be run and tested end-to-end against a known answer.

    python examples/make_synthetic.py examples/synthetic
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from tagnls.db import mz_nh4, parse_fa, tag_formula  # noqa: E402
from tagnls.isotopes import envelope, m2_ratio  # noqa: E402
from tagnls.pipeline import neutral_formula  # noqa: E402

# True composition (arbitrary units). Chosen to include ambiguous TAGs where
# more than one FA combination is possible: 46:1 and 48:2 (with 14:0, 14:1 and
# 16:1), and 50:1, where 16:0/16:0/18:1 shares every FA with another species
# and therefore has no "unique" FA, and 44:0, where two candidates share all
# their FAs with others (reported as a group by the li2014 method).
TRUTH = {
    "12:0/14:0/18:0": 1.5,
    "12:0/16:0/16:0": 3.0,
    "14:0/14:0/16:0": 2.0,
    "12:0/12:0/12:0": 2.0,
    "12:0/12:0/18:1": 5.0,
    "12:0/16:0/18:1": 8.0,
    "14:0/16:0/16:1": 7.0,
    "14:0/18:0/18:1": 2.5,
    "16:0/16:1/18:0": 2.0,
    "14:0/16:0/16:0": 6.0,
    "14:0/16:1/18:1": 3.0,
    "14:1/16:0/18:1": 4.0,
    "16:0/16:0/18:0": 3.0,
    "16:0/16:0/18:1": 9.0,
    "16:0/16:1/18:1": 10.0,
    "16:0/18:1/18:1": 15.0,
    "18:0/18:1/18:1": 6.0,
    "18:1/18:1/18:1": 12.0,
}
# Per-chain NL response of each FA (inverse of the af correction factors)
AF = {"10:0": 0.39, "12:0": 0.39, "14:0": 1.86, "14:1": 1.86, "16:0": 4.31,
      "16:1": 1.36, "17:1": 1.0, "18:0": 8.29, "18:1": 4.89}
SCANS = ["10:0", "12:0", "14:0", "14:1", "16:0", "16:1", "17:1", "18:0", "18:1"]
K = 4.0e4             # instrument gain
# internal standards: (acyl C, double bonds, amount). Tripalmitin and tricaprin
# are used by config_unique_fa.toml; tri17:1 (read in the NL 285 scan) is the
# non-endogenous standard used by Li et al. 2014.
IS = {"16:0": (48, 0, 15.0), "10:0": (30, 0, 15.0), "17:1": (51, 3, 5.0)}
# background present in every run (sample and blank): removed by blank subtraction
BACKGROUND = {"16:0/18:1/18:1": 0.6, "16:0/16:0/18:0": 0.3}


def product_envelope(ac, du, fa):
    """Isotope envelope seen in a NL scan: only the charged fragment can be labelled."""
    f = tag_formula(ac, du)
    c, d = parse_fa(fa)
    return envelope({"C": f["C"] - c, "H": f["H"] + 1 - (2 * c - 2 * d), "O": 4}, 3)


def write_run(outdir: Path, composition: dict, rng) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    for fa in SCANS:
        peaks: dict[float, float] = {}

        def add(mz, inten):
            key = round(mz, 1)  # unit resolution: M+2 of C:D+1 and M of C:D merge
            peaks[key] = peaks.get(key, 0.0) + inten

        for sp, amount in composition.items():
            chains = sp.split("/")
            n = chains.count(fa)
            if not n:
                continue
            ac = sum(parse_fa(x)[0] for x in chains)
            du = sum(parse_fa(x)[1] for x in chains)
            base = K * amount * n / AF[fa] * rng.lognormal(0, 0.03)
            env = product_envelope(ac, du, fa)
            for k in range(3):
                add(mz_nh4(ac, du) + k * 1.00336, base * env[k] / env[0])
        # the FA with one more double bond, lost with two heavy atoms in the neutral,
        # has the same neutral loss as this FA (seen 2 Da above its own precursor)
        c_j, d_j = parse_fa(fa)
        heavy = f"{c_j}:{d_j + 1}"
        if heavy in SCANS:
            r2 = m2_ratio(neutral_formula(heavy))
            for sp, amount in composition.items():
                chains = sp.split("/")
                n = chains.count(heavy)
                if n:
                    ac = sum(parse_fa(x)[0] for x in chains)
                    du = sum(parse_fa(x)[1] for x in chains)
                    add(mz_nh4(ac, du) + 2.00671, K * amount * n / AF[heavy] * r2)
        if fa in IS:
            ac, du, conc = IS[fa]
            base = K * conc * 3 / AF[fa]
            env = product_envelope(ac, du, fa)
            for k in range(3):
                add(mz_nh4(ac, du) + k * 1.00336, base * env[k] / env[0])
        for mz in rng.uniform(500, 1000, 350):  # chemical noise
            add(mz, rng.lognormal(5.5, 1.0))
        df = pd.DataFrame({"m/z": list(peaks), "int": list(peaks.values())})
        df["m/z"] += rng.normal(-0.05, 0.12, len(df))          # unit-resolution calibration error
        df = df.sort_values("m/z")
        df["r.int."] = df["int"] / df["int"].max() * 100
        path = outdir / f"{fa.replace(':', '_')}.txt"
        with open(path, "w") as fh:
            fh.write("m/z,int,r.int.,\n")
            for r in df.itertuples(index=False):
                fh.write(f"{r[0]:.6f},{r[1]:.6f},{r[2]:.6f},\n")


def make(outdir: Path, seed: int = 1) -> None:
    rng = np.random.default_rng(seed)
    sample = dict(TRUTH)
    for sp, a in BACKGROUND.items():
        sample[sp] = sample.get(sp, 0.0) + a
    write_run(outdir, sample, rng)
    write_run(outdir / "blank", BACKGROUND, rng)
    # a second sample ("treated"): species with 12:0 x3, so the plots compare two runs
    treated = {sp: a * (3.0 if "12:0" in sp else 1.0) for sp, a in TRUTH.items()}
    for sp, a in BACKGROUND.items():
        treated[sp] = treated.get(sp, 0.0) + a
    write_run(outdir / "treated", treated, rng)
    tb = pd.DataFrame({"species": list(TRUTH),
                       "amount": [a * (3.0 if "12:0" in sp else 1.0) for sp, a in TRUTH.items()]})
    tb["profile_pct"] = tb.amount / tb.amount.sum() * 100
    tb.to_csv(outdir / "treated" / "truth.csv", index=False)
    truth = pd.DataFrame({"species": list(TRUTH), "amount": list(TRUTH.values())})
    truth["profile_pct"] = truth.amount / truth.amount.sum() * 100
    truth.to_csv(outdir / "truth.csv", index=False)


if __name__ == "__main__":
    make(Path(sys.argv[1] if len(sys.argv) > 1 else "examples/synthetic"))
