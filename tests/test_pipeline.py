import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from tagnls.config import load_config
from tagnls.db import make_tag_db, mz_nh4
from tagnls.isotopes import m2_ratio
from tagnls.pipeline import (enumerate_species, neutral_formula, product_ion_formula,
                             run_sample, unique_fas)

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples" / "synthetic"


@pytest.fixture(scope="module")
def synthetic(tmp_path_factory):
    d = tmp_path_factory.mktemp("synthetic")
    subprocess.run([sys.executable, str(ROOT / "examples" / "make_synthetic.py"), str(d)], check=True)
    for name in ["config.toml", "config_nnls.toml", "config_unique_fa.toml"]:
        shutil.copy(EX / name, d / name)
    return d


def run(d, name, **override):
    cfg = load_config(d / name)
    for k, v in override.items():
        setattr(cfg, k, v)
    return run_sample(cfg.samples[0], cfg)


def merged(d, r):
    truth = pd.read_csv(d / "truth.csv")
    return truth.merge(r.tags[["species", "amount_rf", "profile_pct", "status"]], on="species",
                       how="left", suffixes=("_true", "_est")).fillna({"amount_rf": 0, "profile_pct_est": 0})


# ------------------------------------------------------------- chemistry ---
def test_masses():
    # tripalmitin C51H98O6 [M+NH4]+ 824.7702; tricaprin 572.4885; tri17:1 860.77
    assert mz_nh4(48, 0) == pytest.approx(824.7702, abs=1e-3)
    assert mz_nh4(30, 0) == pytest.approx(572.4885, abs=1e-3)
    assert mz_nh4(51, 3) == pytest.approx(860.7702, abs=1e-3)
    assert {"54:6", "52:2"} <= set(make_tag_db(30, 60, 6).tag)


def test_isotope_ratio_carbon_only():
    p = 0.0107
    assert m2_ratio({"C": 10}) == pytest.approx(45 * p**2 / (1 - p) ** 2, rel=1e-6)


def test_product_ion_and_neutral_formulas():
    # Li et al. 2014: C54:8 [M+NH4]+ (C57H98O6N) losing 18:3+NH3 -> C39H65O4 (m/z 597.5)
    assert product_ion_formula(57, 94, "18:3") == {"C": 39, "H": 65, "O": 4}
    assert neutral_formula("18:3") == {"C": 18, "H": 33, "N": 1, "O": 2}
    # their approximation Z = [(Nc*1.12)^2/200 + No*0.204]/100 gives 0.104 for Nc=39, No=4
    # (1.12 % 13C); the exact binomial with today's 1.07 % gives a slightly lower value
    assert m2_ratio(product_ion_formula(57, 94, "18:3")) == pytest.approx(0.104, abs=0.012)


# ----------------------------------------------------------- reconstruction ---
def test_species_enumeration_and_unique_fas():
    feats = pd.DataFrame({"tag": ["50:1"] * 5, "fa": ["14:0", "16:0", "16:1", "18:0", "18:1"]})
    sp = enumerate_species(feats)
    assert set(sp.species) == {"16:0/16:0/18:1", "16:0/16:1/18:0", "14:0/18:0/18:1"}
    uq = unique_fas(sp)
    assert ("50:1", "16:0/16:0/18:1") not in uq.index
    assert uq[("50:1", "16:0/16:1/18:0")] == ["16:1"]


# ------------------------------------------------------------ configuration ---
def test_same_file_for_two_fas_is_rejected(synthetic):
    txt = (synthetic / "config.toml").read_text().replace('"14:1" = "14_1.txt"', '"14:1" = "16_1.txt"')
    (synthetic / "bad.toml").write_text(txt)
    with pytest.raises(ValueError, match="same file"):
        load_config(synthetic / "bad.toml")


def test_internal_standard_located_from_tag(synthetic):
    r = run(synthetic, "config.toml")
    assert r.standards[0]["mz"] == pytest.approx(mz_nh4(51, 3), abs=0.6)


# ------------------------------------------------------------------ methods ---
def test_unique_fa_method_flags_species_without_unique_fa(synthetic):
    r = run(synthetic, "config_unique_fa.toml")
    unres = set(r.tags.loc[~r.tags.quantified, "species"])
    assert "16:0/16:0/18:1" in unres


def test_li2014_recovers_known_amounts(synthetic):
    r = run(synthetic, "config.toml")
    m = merged(synthetic, r).set_index("species")
    # 50:1: the one candidate without a unique FA is obtained by difference
    assert m.loc["16:0/16:0/18:1", "status"] == "by_difference"
    # 44:0: two candidates without a unique FA -> one group row
    grp = r.tags[r.tags.status == "group"]
    assert list(grp.tag) == ["44:0"]
    truth_44 = m.loc[["12:0/16:0/16:0", "14:0/14:0/16:0"], "amount"].sum()
    assert grp.amount_rf.iloc[0] == pytest.approx(truth_44, rel=0.1)
    # absolute amounts (nmol) of the resolved species within 10 %
    res = m[m.status.isin(["resolved", "by_difference"]) & (m.amount > 1)]
    assert ((res.amount_rf - res.amount).abs() / res.amount).max() < 0.10


def test_blank_subtraction_removes_background(synthetic):
    with_blank = merged(synthetic, run(synthetic, "config.toml")).set_index("species")
    no_blank = merged(synthetic, run(synthetic, "config.toml", blank=None)).set_index("species")
    sp = "16:0/18:1/18:1"                     # 0.6 nmol of background in every run
    truth = with_blank.loc[sp, "amount"]
    assert abs(with_blank.loc[sp, "amount_rf"] - truth) < abs(no_blank.loc[sp, "amount_rf"] - truth)


def test_tag_response_factor_scales_that_tag(synthetic):
    base = run(synthetic, "config.toml").tags.set_index("species")
    cfg = load_config(synthetic / "config.toml")
    cfg.tag_response_factors = {"52:2": 2.0}
    scaled = run_sample(cfg.samples[0], cfg).tags.set_index("species")
    assert scaled.loc["16:0/18:1/18:1", "amount_rf"] == pytest.approx(
        2 * base.loc["16:0/18:1/18:1", "amount_rf"], rel=1e-9)
    assert scaled.loc["18:1/18:1/18:1", "amount_rf"] == pytest.approx(
        base.loc["18:1/18:1/18:1", "amount_rf"], rel=1e-9)


def test_nnls_recovers_known_profile(synthetic):
    m = merged(synthetic, run(synthetic, "config_nnls.toml"))
    assert (m.profile_pct_true - m.profile_pct_est).abs().max() < 1.0
    assert m.set_index("species").loc["16:0/16:0/18:1", "profile_pct_est"] > 7


def test_plots_are_written(synthetic, tmp_path):
    from tagnls.plots import make_all
    cfg = load_config(synthetic / "config.toml")
    results = [run_sample(s, cfg) for s in cfg.samples]
    files = make_all(results, tmp_path, ["png"], 1.0, "synthetic")
    names = {f.name for f in files}
    assert {"species_profile.png", "composition.png", "fa_profile.png", "log2_change.png",
            "synthetic_tag_fa.png", "treated_tag_fa.png"} <= names
    assert all(f.stat().st_size > 5000 for f in files)


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="R not installed")
def test_parity_with_r():
    subprocess.run(["bash", str(ROOT / "validation" / "run_parity.sh")], check=True)
