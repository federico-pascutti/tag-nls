"""TAG species identification and quantification from neutral-loss scans.

Method of Li et al. 2014 (Plant J 77:160; Sci Rep 4:6581), with a simpler
quantification mode and an NNLS alternative. Step numbers match docs/.
"""
from __future__ import annotations

import logging
from dataclasses import dataclass
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
import pandas as pd

from .config import Config, InternalStandard, Sample
from .db import load_tag_db_csv, make_tag_db, parse_fa
from .isotopes import m2_ratio

log = logging.getLogger(__name__)


# ---------------------------------------------------------------- I/O ---
def read_peaklist(path: str | Path) -> pd.DataFrame:
    """Read a centroided peak list exported as `m/z,int,r.int.,` (trailing comma ok)."""
    df = pd.read_csv(path)
    df = df.loc[:, ~df.columns.str.startswith("Unnamed")]
    cols = list(df.columns)
    mz_col = next((c for c in cols if c.strip().lower() in {"m/z", "m.z", "mz"}), cols[0])
    int_col = next((c for c in cols if c.strip().lower() in {"int", "intensity"}), cols[1])
    out = pd.DataFrame({"mz": pd.to_numeric(df[mz_col], errors="coerce"),
                        "int": pd.to_numeric(df[int_col], errors="coerce")}).dropna()
    rint = next((c for c in cols if c.strip().lower() in {"r.int.", "r.int", "rel_int"}), None)
    out["rint"] = pd.to_numeric(df[rint], errors="coerce") if rint else out["int"] / out["int"].max()
    return out.reset_index(drop=True)


def load_db(cfg: Config) -> pd.DataFrame:
    if cfg.db_path:
        return load_tag_db_csv(cfg.db_path)
    return make_tag_db(cfg.db_min_acyl, cfg.db_max_acyl, cfg.db_max_unsat)


# ------------------------------------------------- isotope formulas ---
def product_ion_formula(c_tag: int, h_tag: int, fa: str) -> dict[str, int]:
    """[M+NH4]+ - NH3 - RCOOH: the diacylglycerol-like ion a NL scan transmits."""
    c, d = parse_fa(fa)
    return {"C": c_tag - c, "H": h_tag + 1 - (2 * c - 2 * d), "O": 4}


def neutral_formula(fa: str) -> dict[str, int]:
    """RCOOH + NH3: the neutral that defines the NL scan."""
    c, d = parse_fa(fa)
    return {"C": c, "H": 2 * c - 2 * d + 3, "N": 1, "O": 2}


# ------------------------------------------------- internal standards ---
def read_internal_standard(scan: pd.DataFrame, is_: InternalStandard) -> dict:
    """Step 3. The most intense peak within the window around the IS m/z;
    its intensity per acyl chain."""
    win = scan[(scan.mz - is_.mz).abs() <= is_.window]
    if win.empty:
        raise ValueError(f"IS {is_.name}: no peak within ±{is_.window} of m/z {is_.mz:.2f} "
                         f"in the {is_.fa} scan")
    row = win.loc[win["int"].idxmax()]
    top = scan.loc[scan["int"].idxmax()]
    if abs(top.mz - row.mz) > is_.window:
        log.warning("IS %s is not the base peak of the %s scan (base peak at m/z %.2f)",
                    is_.name, is_.fa, top.mz)
    return {"name": is_.name, "fa": is_.fa, "mz": float(row.mz), "int": float(row["int"]),
            "per_chain": float(row["int"]) / is_.n_chains, "conc": is_.concentration,
            "unit": is_.unit, "applies_to": is_.applies_to}


def is_for_fa(fa: str, standards: list[dict]) -> dict | None:
    for s in standards:
        if fa in s["applies_to"]:
            return s
    for s in standards:
        if "*" in s["applies_to"]:
            return s
    return None


# ----------------------------------------------------- scan matching ---
def match_scan(peaks: pd.DataFrame, db: pd.DataFrame, fa: str, cfg: Config) -> pd.DataFrame:
    """Steps 4-7: match peaks to TAG [M+NH4]+, isotope-correct, filter."""
    # 4. cross join + tolerance (equivalent to fuzzyjoin::fuzzy_join; keeps peak order)
    diff = peaks.mz.to_numpy()[:, None] - db.mz_nh4.to_numpy()[None, :]
    pi, di = np.nonzero(np.abs(diff) <= cfg.tolerance_da)
    m = pd.concat([peaks.iloc[pi].reset_index(drop=True),
                   db.iloc[di].reset_index(drop=True)], axis=1)
    m.insert(0, "fa", fa)
    m["dif_mz"] = m.mz - m.mz_nh4
    # 5. absolute intensity threshold
    m = m[m["int"] > cfg.min_intensity].reset_index(drop=True)
    if m.empty:
        return m.assign(iso_adj=[], adj_int=[], rel_int=[])
    # 5b. one peak per TAG in this scan (the most intense), so that a noise peak
    #     inside the window is never used as the M+2 neighbour below
    m = (m.assign(_k=-m["int"]).sort_values("_k", kind="stable").drop(columns="_k")
           .drop_duplicates("tag", keep="first"))
    # 6. M+2 overlap: the species with one more double bond (H-2) has its M+2
    #    isotope at the m/z of this species.
    m = m.sort_values(["C", "H"], kind="stable").reset_index(drop=True)
    c_arr, h_arr, i_arr = m.C.to_numpy(), m.H.to_numpy(), m["int"].to_numpy(float)
    neighbour = np.r_[False, (c_arr[1:] == c_arr[:-1]) & (h_arr[:-1] == h_arr[1:] - 2)]
    adj = i_arr.copy()
    if cfg.isotope_model == "fixed":
        # simple mode: fixed fraction of the uncorrected neighbour
        adj[1:] = np.where(neighbour[1:], i_arr[1:] - i_arr[:-1] * cfg.m2_factor, i_arr[1:])
    elif cfg.isotope_model == "product_ion":
        # Li et al. 2014: Z from the product ion of the lighter species, applied in
        # cascade to its *corrected* signal (CI_M+2 = I_M+2 - CI_M * Z_M)
        for i in range(1, len(m)):
            if neighbour[i]:
                z = m2_ratio(product_ion_formula(int(c_arr[i - 1]), int(h_arr[i - 1]), fa))
                adj[i] = i_arr[i] - adj[i - 1] * z
    m["iso_adj"] = i_arr - adj
    m["adj_int"] = adj
    # 7. relative threshold within the scan
    m["rel_int"] = m.adj_int / m.adj_int.max()
    m = m[m.rel_int > cfg.min_rel_intensity].reset_index(drop=True)
    return m


def cross_scan_correct(ft: pd.DataFrame) -> pd.DataFrame:
    """Step 8b (Li et al. 2014): a FA with one more double bond lost with two heavy
    atoms in the neutral (NL + 2 Da) shows up in the scan of the more saturated FA,
    at the precursor m/z of the TAG with one double bond less. Subtract it."""
    ft = ft.copy()
    src = {(t, f): v for t, f, v in zip(ft.tag, ft.fa, ft.adj_int)}
    corr = []
    for t, f in zip(ft.tag, ft.fa):
        tc, td = parse_fa(t)
        fc, fd = parse_fa(f)
        key = (f"{tc}:{td + 1}", f"{fc}:{fd + 1}")
        corr.append(src[key] * m2_ratio(neutral_formula(key[1])) if key in src else 0.0)
    ft["iso_cross"] = corr
    ft["adj_int"] = ft.adj_int - ft.iso_cross
    return ft


def build_feature_table(sample: Sample, db: pd.DataFrame, cfg: Config):
    """Steps 1-8 for one sample. Returns (features, internal standards)."""
    scans = {fa: read_peaklist(sample.input_dir / f) for fa, f in sample.scans.items()}
    std_scans = {fa: read_peaklist(sample.input_dir / f) for fa, f in sample.standard_scans.items()}
    standards = []
    for is_ in cfg.internal_standards:
        src = std_scans.get(is_.fa, scans.get(is_.fa))
        if src is None:
            raise ValueError(f"IS {is_.name} is read from the {is_.fa} scan, which is not mapped")
        standards.append(read_internal_standard(src, is_))
    for ex in cfg.exclusions:
        if ex.fa in scans:
            s = scans[ex.fa]
            scans[ex.fa] = s[~((s.mz >= ex.mz_min) & (s.mz <= ex.mz_max))].reset_index(drop=True)
    feats = [match_scan(p, db, fa, cfg) for fa, p in scans.items()]
    ft = pd.concat([f for f in feats if not f.empty], ignore_index=True)
    # 8. one peak per TAG x FA: keep the most intense (relative) match
    ft = (ft.assign(_k=-ft.rel_int).sort_values("_k", kind="stable").drop(columns="_k")
            .drop_duplicates(["tag", "fa"], keep="first").reset_index(drop=True))
    if cfg.cross_scan:
        ft = cross_scan_correct(ft)
    return ft, standards


def add_abundance(ft: pd.DataFrame, standards: list[dict], cfg: Config) -> pd.DataFrame:
    """Step 9: FA abundance at each TAG mass, in IS units:
    adj_int / (IS intensity per chain) * IS amount * AF_TAG * AF_FA."""
    ft = ft.copy()
    if standards:
        s = [is_for_fa(f, standards) for f in ft.fa]
        scale = np.array([x["conc"] / x["per_chain"] if x else np.nan for x in s])
    else:
        scale = np.ones(len(ft))
    ft["af_tag"] = ft.tag.map(lambda t: cfg.tag_response_factors.get(t, 1.0))
    ft["af_fa"] = ft.fa.map(lambda f: cfg.response_factors.get(f, 1.0))
    ft["abundance"] = ft.adj_int * scale * ft.af_tag * ft.af_fa
    return ft


def subtract_blank(ft: pd.DataFrame, blank: pd.DataFrame, column: str) -> pd.DataFrame:
    """Step 10: subtract the blank run TAG x FA by TAG x FA (floored at 0)."""
    b = blank[["tag", "fa", column]].rename(columns={column: "blank"})
    ft = ft.merge(b, on=["tag", "fa"], how="left")
    ft["blank"] = ft["blank"].fillna(0.0)
    ft[column] = (ft[column] - ft["blank"]).clip(lower=0.0)
    return ft


# ---------------------------------------------------- reconstruction ---
def enumerate_species(features: pd.DataFrame, exclude_tags=()) -> pd.DataFrame:
    """Step 11: all FA triplets (unordered, with repetition) whose C:D sum matches the TAG,
    using only FAs observed for that TAG. Positional isomers are not distinguished."""
    rows = []
    for tag, g in features.groupby("tag", sort=True):
        if tag in exclude_tags:
            continue
        tc, td = parse_fa(tag)
        fas = sorted(set(g.fa), key=parse_fa)
        for trip in combinations_with_replacement(fas, 3):
            cd = [parse_fa(x) for x in trip]
            if sum(c for c, _ in cd) == tc and sum(d for _, d in cd) == td:
                t = sorted(trip)  # R sorts the triplet as character
                rows.append({"tag": tag, "species": "/".join(t), "fa1": t[0], "fa2": t[1], "fa3": t[2]})
    return pd.DataFrame(rows, columns=["tag", "species", "fa1", "fa2", "fa3"])


def unique_fas(species: pd.DataFrame) -> pd.Series:
    """Step 12: FAs (with multiplicity) that occur in only one candidate species of the TAG."""
    long = species.melt(id_vars=["tag", "species"], value_vars=["fa1", "fa2", "fa3"],
                        var_name="pos", value_name="fa")
    n = long.groupby(["tag", "species", "fa"]).fa.transform("size")
    m_ = long.groupby(["tag", "fa"]).fa.transform("size")
    u = long[n == m_].sort_values(["tag", "species", "pos"])
    return u.groupby(["tag", "species"]).fa.agg(list)


def _with_unique(species: pd.DataFrame) -> pd.DataFrame:
    sp = species.copy()
    uq = unique_fas(sp)
    sp["unique_fas"] = [uq.get((t, s), []) for t, s in zip(sp.tag, sp.species)]
    return sp


def quantify_unique_fa(species, features, cfg) -> pd.DataFrame:
    """Step 13, simple method: one unique FA per species, chosen by a preference
    list. Candidates without a unique FA are left unquantified (flagged)."""
    sp = _with_unique(species)

    def pick(fas):
        for p in cfg.preference:
            if p in fas:
                return p
        return None
    sp["q_fa"] = sp.unique_fas.apply(pick)
    sp["n_q_fa"] = [s.split("/").count(q) if q else np.nan for s, q in zip(sp.species, sp.q_fa)]
    f = features[["tag", "fa", "adj_int", "abundance", "af_fa", "mz_nh4", "mz", "dif_mz"]]
    sp = sp.merge(f.rename(columns={"fa": "q_fa"}), on=["tag", "q_fa"], how="left")
    sp["amount_rf"] = sp.abundance / sp.n_q_fa
    sp["amount"] = sp.amount_rf / sp.af_fa          # before the AF_FA correction
    sp["quantified"] = sp.amount_rf.notna()
    sp["status"] = np.where(sp.quantified, "resolved", "unresolved")
    return sp.drop(columns=["abundance", "af_fa"])


def quantify_li2014(species, features, cfg) -> pd.DataFrame:
    """Step 13, Li et al. 2014: mean over the species' unique FAs of
    abundance / copies. Candidates without a unique FA are not set to 0: the
    part of the TAG mass not explained by resolved species (sum of FA abundance
    / 3 - resolved) is assigned to the one unresolved candidate ('by_difference')
    or reported as a group of the unresolved candidates."""
    sp = _with_unique(species)
    ab = {(t, f): a for t, f, a in zip(features.tag, features.fa, features.abundance)}
    amounts = []
    for t, s, uq in zip(sp.tag, sp.species, sp.unique_fas):
        chains = s.split("/")
        vals = [ab[(t, u)] / chains.count(u) for u in dict.fromkeys(uq)]
        amounts.append(float(np.mean(vals)) if vals else np.nan)
    sp["amount_rf"] = amounts
    sp["status"] = np.where(sp.amount_rf.notna(), "resolved", "unresolved")
    groups = []
    for tag, g in sp.groupby("tag", sort=True):
        unres = g[g.status == "unresolved"]
        if unres.empty:
            continue
        total = features.loc[features.tag == tag, "abundance"].sum() / 3
        rest = max(total - g.amount_rf.sum(skipna=True), 0.0)
        if len(unres) == 1:
            sp.loc[unres.index, ["amount_rf", "status"]] = [rest, "by_difference"]
        else:
            groups.append({"tag": tag, "species": f"{tag} group ({'; '.join(sorted(unres.species))})",
                           "amount_rf": rest, "status": "group", "unique_fas": []})
    if groups:
        sp = pd.concat([sp, pd.DataFrame(groups)], ignore_index=True)
    sp["quantified"] = sp.status != "unresolved"
    return sp


def quantify_nnls(species, features, cfg) -> pd.DataFrame:
    """Alternative (opt-in): for each TAG, deconvolve all FA channels at once.

    y_j = sum_i n_ij * x_i,  x >= 0, where y_j is the FA abundance (IS- and
    response-corrected) and n_ij the copies of FA j in species i. When there
    are more candidate species than independent FA channels the solution is
    not unique; those TAGs are flagged (identifiable = False).
    """
    from scipy.optimize import nnls

    out = []
    for tag, sp in species.groupby("tag", sort=True):
        f = features[features.tag == tag].set_index("fa")
        fas = list(f.index)
        y = f.loc[fas, "abundance"].to_numpy(float)
        a = np.array([[sp_.split("/").count(fa) for sp_ in sp.species] for fa in fas], float)
        x, resid = nnls(a, y)
        d = sp.copy()
        d["amount_rf"] = x
        d["identifiable"] = np.linalg.matrix_rank(a) == a.shape[1]
        d["rel_residual"] = resid / np.linalg.norm(y) if np.linalg.norm(y) else 0.0
        d["quantified"] = True
        d["status"] = "nnls"
        out.append(d)
    return pd.concat(out, ignore_index=True) if out else species.assign(amount_rf=[])


def fa_profile(tags: pd.DataFrame) -> pd.DataFrame:
    """Step 15: FA composition implied by the TAG table (each chain counted;
    unresolved groups have no assigned chains and are left out)."""
    long = tags.melt(id_vars=["amount_rf"], value_vars=["fa1", "fa2", "fa3"], value_name="fa")
    t = long.groupby("fa", as_index=False).amount_rf.sum().rename(columns={"amount_rf": "total"})
    t["profile_pct"] = t.total / t.total.sum() * 100
    t["_k"] = t.fa.map(parse_fa)
    return t.sort_values("_k").drop(columns="_k").reset_index(drop=True)


# ------------------------------------------------------------ driver ---
@dataclass
class SampleResult:
    name: str
    features: pd.DataFrame
    tags: pd.DataFrame
    fa_profile: pd.DataFrame
    standards: list[dict]


def process_features(sample: Sample, db: pd.DataFrame, cfg: Config):
    """Steps 1-10: peaks -> FA abundance per TAG mass, blank-subtracted."""
    ft, standards = build_feature_table(sample, db, cfg)
    if cfg.blank is not None:
        bft, bstd = build_feature_table(cfg.blank, db, cfg)
        if cfg.blank_mode == "intensity":
            ft = subtract_blank(ft, bft, "adj_int")
            ft = add_abundance(ft, standards, cfg)
        else:
            ft = add_abundance(ft, standards, cfg)
            ft = subtract_blank(ft, add_abundance(bft, bstd, cfg), "abundance")
    else:
        ft = add_abundance(ft, standards, cfg)
    return ft, standards


def run_sample(sample: Sample, cfg: Config, db: pd.DataFrame | None = None) -> SampleResult:
    db = load_db(cfg) if db is None else db
    features, standards = process_features(sample, db, cfg)
    species = enumerate_species(features, cfg.exclude_tags)
    quant = {"nnls": quantify_nnls, "li2014": quantify_li2014}.get(cfg.method, quantify_unique_fa)
    tags = quant(species, features, cfg)
    # 14. totals and relative profile (mol % when the IS amount is in moles)
    total = tags.amount_rf.sum(skipna=True)
    tags["amount_rf"] = tags.amount_rf.fillna(0.0)
    tags["profile_pct"] = tags.amount_rf / total * 100 if total else 0.0
    if sample.mass_mg:
        tags["amount_per_mg"] = tags.amount_rf / sample.mass_mg
    if standards and standards[0]["unit"]:
        tags["unit"] = standards[0]["unit"]
    n_un = int((~tags.quantified).sum())
    if n_un:
        log.warning("%s: %d candidate species could not be quantified individually (%s)",
                    sample.name, n_un, ", ".join(tags.loc[~tags.quantified, "species"]))
    return SampleResult(sample.name, features, tags, fa_profile(tags), standards)


def combine(results: list[SampleResult]) -> pd.DataFrame:
    """Replacement for `combine tags.R`: one wide table, one column pair per sample."""
    wide = None
    for r in results:
        t = r.tags[["species", "tag", "amount_rf", "profile_pct"]].rename(
            columns={"amount_rf": f"{r.name}_amount", "profile_pct": f"{r.name}_profile_pct"})
        wide = t if wide is None else wide.merge(t, on=["species", "tag"], how="outer")
    return wide
