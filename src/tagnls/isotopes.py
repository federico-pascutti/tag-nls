"""Nominal-mass isotope envelopes, used for the M+2 overlap correction."""
from __future__ import annotations

import numpy as np

# Natural abundances by nominal mass shift (IUPAC 2013 representative values)
ISO = {
    "C": [0.9893, 0.0107],
    "H": [0.999885, 0.000115],
    "N": [0.99636, 0.00364],
    "O": [0.99757, 0.00038, 0.00205],
}


def envelope(formula: dict[str, int], n_peaks: int = 4) -> np.ndarray:
    """Relative abundances of M, M+1, M+2, ... (unit-resolution) for a formula."""
    dist = np.array([1.0])
    for el, n in formula.items():
        if n <= 0:
            continue
        p = np.array(ISO[el])
        el_dist = np.array([1.0])
        # exponentiation by squaring, truncated
        base, k = p, n
        while k:
            if k & 1:
                el_dist = np.convolve(el_dist, base)[:n_peaks]
            base = np.convolve(base, base)[:n_peaks]
            k >>= 1
        dist = np.convolve(dist, el_dist)[:n_peaks]
    out = np.zeros(n_peaks)
    out[: len(dist)] = dist
    return out


def m2_ratio(formula: dict[str, int]) -> float:
    """Abundance of M+2 relative to the monoisotopic peak."""
    e = envelope(formula, 3)
    return float(e[2] / e[0])
