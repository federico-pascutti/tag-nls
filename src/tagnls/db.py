"""TAG database: formulas, [M+NH4]+ masses and fatty-acid helpers."""
from __future__ import annotations

from pathlib import Path

import pandas as pd

# Monoisotopic masses (IUPAC / NIST)
MASS = {
    "C": 12.0,
    "H": 1.00782503207,
    "N": 14.0030740048,
    "O": 15.99491461956,
}
ELECTRON = 0.00054857990946
# NH4+ adduct: + N + 4H - e
NH4_ADDUCT = MASS["N"] + 4 * MASS["H"] - ELECTRON


def parse_fa(fa: str) -> tuple[int, int]:
    """'18:1' -> (18, 1). Raises ValueError on malformed labels."""
    try:
        c, d = fa.strip().split(":")
        return int(c), int(d)
    except Exception as exc:  # noqa: BLE001
        raise ValueError(f"Fatty-acid label must look like '18:1', got {fa!r}") from exc


def fa_label(c: int, d: int) -> str:
    return f"{c}:{d}"


def tag_formula(acyl_carbons: int, unsaturation: int) -> dict[str, int]:
    """Neutral TAG formula. Glycerol backbone adds 3 C; CnH(2n-4-2d)O6."""
    c = acyl_carbons + 3
    return {"C": c, "H": 2 * c - 4 - 2 * unsaturation, "O": 6}


def fa_formula(c: int, d: int) -> dict[str, int]:
    """Free fatty acid RCOOH: CcH(2c-2d)O2."""
    return {"C": c, "H": 2 * c - 2 * d, "O": 2}


def mono_mass(formula: dict[str, int]) -> float:
    return sum(MASS[el] * n for el, n in formula.items())


def mz_nh4(acyl_carbons: int, unsaturation: int) -> float:
    return mono_mass(tag_formula(acyl_carbons, unsaturation)) + NH4_ADDUCT


def make_tag_db(min_acyl_carbons: int = 30, max_acyl_carbons: int = 66,
                max_unsaturation: int = 12) -> pd.DataFrame:
    """Generate a TAG table (total acyl carbons : total double bonds)."""
    rows = []
    for ac in range(min_acyl_carbons, max_acyl_carbons + 1):
        for du in range(0, max_unsaturation + 1):
            f = tag_formula(ac, du)
            if f["H"] <= 0:
                continue
            rows.append({
                "tag": fa_label(ac, du),
                "acyl_carbons": ac,
                "unsaturation": du,
                "C": f["C"], "H": f["H"], "O": f["O"],
                "mz_nh4": mono_mass(f) + NH4_ADDUCT,
            })
    return pd.DataFrame(rows)


def load_tag_db_csv(path: str | Path) -> pd.DataFrame:
    """Load a TAG table exported from LIPID MAPS (e.g. `TAGs.csv`).

    Required columns: Alyl_length (sic), Unsaturation, C, H, O, M_NH4.
    """
    raw = pd.read_csv(path)
    rename = {"Alyl_length": "acyl_carbons", "Acyl_length": "acyl_carbons",
              "Unsaturation": "unsaturation", "M_NH4": "mz_nh4"}
    raw = raw.rename(columns=rename)
    need = ["acyl_carbons", "unsaturation", "C", "H", "O", "mz_nh4"]
    missing = [c for c in need if c not in raw.columns]
    if missing:
        raise ValueError(f"{path}: missing columns {missing}")
    db = raw[need].dropna().copy()
    for c in ["acyl_carbons", "unsaturation", "C", "H", "O"]:
        db[c] = db[c].astype(int)
    db.insert(0, "tag", db.acyl_carbons.astype(str) + ":" + db.unsaturation.astype(str))
    return db.reset_index(drop=True)
