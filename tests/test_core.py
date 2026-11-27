"""Checks that can fail. Run: python -m pytest tests -q"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from analyze import holm, ols_intercept, sign_test  # noqa: E402
from traits import side_value  # noqa: E402

D = ROOT / "data/derived"


def test_sign_test_known_answers():
    assert sign_test([1] * 10, "greater")["p"] == pytest.approx(0.5 ** 10)
    r = sign_test([1, -1, 0, np.nan, 2], "greater")
    assert r["n"] == 3 and r["pacific_larger"] == 2  # tie and NaN dropped


def test_holm_matches_hand():
    adj = holm(np.array([0.01, 0.04, 0.03, 0.5]))
    assert list(np.round(adj, 3)) == [0.04, 0.09, 0.09, 0.5]


def test_ols_recovers_intercept():
    rng = np.random.default_rng(0)
    x = rng.normal(size=400)
    y = 0.3 + 0.5 * x + rng.normal(scale=0.1, size=400)
    r = ols_intercept(y, x)
    assert r["intercept"] == pytest.approx(0.3, abs=0.03)
    assert r["slope"] == pytest.approx(0.5, abs=0.03)


def test_clade_mean_is_geometric():
    sub = pd.DataFrame({"lmax": [10.0, 40.0]})
    assert side_value(sub, "lmax") == pytest.approx(20.0)


@pytest.mark.skipif(not (D / "pairs_sided.csv").exists(), reason="run pipeline first")
def test_every_usable_pair_has_one_pacific_and_one_atlantic_side():
    mem = pd.read_csv(D / "members.csv")
    sides = mem.groupby("pair_id")["ocean"].nunique()
    assert (sides == 2).all()


@pytest.mark.skipif(not (D / "members.csv").exists(), reason="run pipeline first")
def test_no_pacific_member_is_atlantic_only_by_fao():
    """A Pacific-side species whose FAO areas are Atlantic-only would mean a flipped
    pair. Such members are allowed only if excluded from the trait means."""
    mem = pd.read_csv(D / "members.csv").fillna({"fao": ""})
    pac = mem[(mem["ocean"] == "Pacific") & (mem["fao"] != "") & mem["use"]]
    bad = pac[~pac["fao"].str.contains("EP|IWP")]
    assert bad.empty, bad[["pair_id", "accepted", "fao"]]


@pytest.mark.skipif(not (D / "pair_traits.csv").exists(), reason="run pipeline first")
def test_log_ratio_sign_matches_raw_values():
    pt = pd.read_csv(D / "pair_traits.csv").dropna(subset=["lmax_lr"])
    assert ((pt["lmax_lr"] > 0) == (pt["lmax_P"] > pt["lmax_A"])).all()
