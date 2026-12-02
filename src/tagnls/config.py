"""Run configuration (TOML) with validation.

Every scan is mapped *explicitly* FA -> file, and the checks below stop the run
if one file is mapped to two FAs or a file is missing: inferring labels from
file order makes a silent mislabelling of a whole scan far too easy.
"""
from __future__ import annotations

import tomllib
from dataclasses import dataclass, field
from pathlib import Path

from .db import mz_nh4, parse_fa

METHODS = {"unique_fa", "li2014", "nnls"}
ISOTOPE_MODELS = {"fixed", "product_ion", "none"}
BLANK_MODES = {"normalized", "intensity"}


@dataclass
class InternalStandard:
    name: str
    fa: str                      # neutral-loss scan where the IS is read
    concentration: float         # amount added (e.g. 0.5 nmol); results come out in this unit
    unit: str = ""               # label for that unit, e.g. "nmol"
    n_chains: int = 3            # chains of `fa` in the IS (tripalmitin: 3)
    tag: str | None = None       # IS as TAG C:D (e.g. "51:3"); gives mz if mz is not set
    mz: float | None = None      # expected [M+NH4]+
    window: float = 0.6
    applies_to: list[str] = field(default_factory=lambda: ["*"])

    def __post_init__(self):
        if self.mz is None and self.tag:
            self.mz = mz_nh4(*parse_fa(self.tag))


@dataclass
class Exclusion:
    fa: str
    mz_min: float
    mz_max: float


@dataclass
class Sample:
    name: str
    input_dir: Path
    scans: dict[str, str]                 # FA label -> file (used to build TAG species)
    standard_scans: dict[str, str] = field(default_factory=dict)  # FA -> file, IS only
    mass_mg: float | None = None          # sample mass, for amount per mg


@dataclass
class Config:
    samples: list[Sample]
    # database
    db_path: Path | None = None
    db_min_acyl: int = 30
    db_max_acyl: int = 66
    db_max_unsat: int = 12
    # matching
    tolerance_da: float = 0.6
    min_intensity: float = 1000.0
    min_rel_intensity: float = 0.01
    # isotope correction
    isotope_model: str = "fixed"          # "fixed" | "product_ion" | "none"
    m2_factor: float = 0.13
    cross_scan: bool = False              # neutral-fragment M+2 across scans (Li et al. 2014)
    # internal standards / exclusions
    internal_standards: list[InternalStandard] = field(default_factory=list)
    exclusions: list[Exclusion] = field(default_factory=list)
    exclude_tags: list[str] = field(default_factory=list)
    # blank (internal-standard-only or solvent run)
    blank: Sample | None = None
    blank_mode: str = "normalized"        # "normalized" (blank has the IS) | "intensity"
    # quantification
    method: str = "unique_fa"             # "unique_fa" | "li2014" | "nnls"
    preference: list[str] = field(default_factory=list)
    response_factors: dict[str, float] = field(default_factory=dict)      # AF_FA
    tag_response_factors: dict[str, float] = field(default_factory=dict)  # AF_TAG (optional)
    # plots
    plots: bool = True
    plot_formats: list[str] = field(default_factory=lambda: ["png", "svg"])
    plot_min_pct: float = 1.0              # species below this (in every sample) -> "Other"
    plot_reference: str | None = None      # sample name for the log2-change heatmap

    # ------------------------------------------------------------------
    def _check_sample(self, s: Sample) -> None:
        for fa in list(s.scans) + list(s.standard_scans):
            parse_fa(fa)
        files = list(s.scans.values()) + list(s.standard_scans.values())
        dup = {f for f in files if files.count(f) > 1}
        if dup:
            raise ValueError(
                f"Sample {s.name}: the same file is mapped to more than one FA: {sorted(dup)}. "
                "Each neutral-loss scan must come from its own file.")
        for fa, f in {**s.scans, **s.standard_scans}.items():
            if not (s.input_dir / f).is_file():
                raise FileNotFoundError(f"Sample {s.name}: scan {fa} -> {s.input_dir / f} not found")

    def validate(self) -> None:
        if not self.samples:
            raise ValueError("No [[samples]] defined")
        if self.isotope_model not in ISOTOPE_MODELS:
            raise ValueError(f"isotope.model must be one of {sorted(ISOTOPE_MODELS)}, got {self.isotope_model}")
        if self.method not in METHODS:
            raise ValueError(f"quantification.method must be one of {sorted(METHODS)}, got {self.method}")
        if self.method == "unique_fa" and not self.preference:
            raise ValueError("quantification.method = 'unique_fa' needs a preference list")
        if self.blank_mode not in BLANK_MODES:
            raise ValueError(f"blank.mode must be one of {sorted(BLANK_MODES)}")
        for s in self.samples + ([self.blank] if self.blank else []):
            self._check_sample(s)
        for fa in self.preference + list(self.response_factors):
            parse_fa(fa)
        for t in self.tag_response_factors:
            parse_fa(t)
        for is_ in self.internal_standards:
            if is_.mz is None:
                raise ValueError(f"IS {is_.name}: give its tag (e.g. '51:3') or mz")
        if self.blank and self.blank_mode == "normalized" and not self.internal_standards:
            raise ValueError("blank.mode = 'normalized' needs an internal standard")


def _sample(s: dict, base: Path, default_scans: dict) -> Sample:
    d = Path(s["input_dir"])
    return Sample(name=s["name"], input_dir=d if d.is_absolute() else base / d,
                  scans=dict(s.get("scans", default_scans)),
                  standard_scans=dict(s.get("standard_scans", {})),
                  mass_mg=s.get("mass_mg"))


def _standard(x: dict) -> InternalStandard:
    x = dict(x)
    if "amount" in x:                     # friendlier alias
        x["concentration"] = x.pop("amount")
    return InternalStandard(**x)


def load_config(path: str | Path) -> Config:
    path = Path(path)
    with open(path, "rb") as fh:
        raw = tomllib.load(fh)
    base = path.parent
    default_scans = raw.get("scans", {})
    samples = [_sample(s, base, default_scans) for s in raw.get("samples", [])]

    db = raw.get("database", {})
    m = raw.get("matching", {})
    iso = raw.get("isotope", {})
    q = raw.get("quantification", {})
    bl = raw.get("blank")
    cfg = Config(
        samples=samples,
        db_path=(base / db["path"]) if db.get("path") else None,
        db_min_acyl=db.get("min_acyl_carbons", 30),
        db_max_acyl=db.get("max_acyl_carbons", 66),
        db_max_unsat=db.get("max_unsaturation", 12),
        tolerance_da=m.get("tolerance_da", 0.6),
        min_intensity=m.get("min_intensity", 1000.0),
        min_rel_intensity=m.get("min_rel_intensity", 0.01),
        isotope_model=iso.get("model", "fixed"),
        m2_factor=iso.get("m2_factor", 0.13),
        cross_scan=iso.get("cross_scan", False),
        internal_standards=[_standard(x) for x in raw.get("internal_standards", [])],
        exclusions=[Exclusion(**x) for x in raw.get("exclusions", [])],
        exclude_tags=q.get("exclude_tags", []),
        # the blank uses the scan files of the first sample unless it lists its own
        blank=_sample({"name": "blank", "scans": samples[0].scans if samples else {},
                       "standard_scans": samples[0].standard_scans if samples else {}, **bl},
                      base, default_scans) if bl else None,
        blank_mode=(bl or {}).get("mode", "normalized"),
        method=q.get("method", "unique_fa"),
        preference=q.get("preference", []),
        response_factors=dict(raw.get("response_factors", {})),
        tag_response_factors=dict(raw.get("tag_response_factors", {})),
        plots=raw.get("plots", {}).get("enabled", True),
        plot_formats=raw.get("plots", {}).get("formats", ["png", "svg"]),
        plot_min_pct=raw.get("plots", {}).get("min_pct", 1.0),
        plot_reference=raw.get("plots", {}).get("reference"),
    )
    cfg.validate()
    return cfg
