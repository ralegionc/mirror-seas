"""Round-2 checks that can fail. Run: python -m pytest tests -q"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
D = ROOT / "data/derived"

from round2 import clustered_share, to_mm  # noqa: E402


def test_unit_conversion():
    assert to_mm("20", "cm") == 200
    assert to_mm("5", "mm") == 5
    assert np.isnan(to_mm("x", "mm"))


def test_clustered_share_known_answer():
    df = pd.DataFrame({"genus": ["A"] * 10 + ["B"] * 10, "v": [1.0] * 10 + [-1.0] * 10})
    r = clustered_share(df, "v", n_boot=500)
    assert r["share_pacific"] == 0.5 and r["genera"] == 2
    # with only two genera the bootstrap can draw both from one genus
    assert r["ci95"][0] == 0.0 and r["ci95"][1] == 1.0


@pytest.mark.skipif(not (D / "round2_eggs.csv").exists(), reason="run pipeline first")
def test_egg_pairs_use_one_measure_per_pair_and_known_values():
    e = pd.read_csv(D / "round2_eggs.csv").dropna(subset=["egg_lr"])
    assert e["egg_source"].notna().all()
    # Robertson & Collin supplementary table 1: A. troschelii (Pacific) dry weight
    # 0.035/0.038 mg vs A. saxatilis 0.045/0.046 mg
    r = e.set_index("pair_id").loc["F27"]
    assert r["egg_source"] == "1_rc_dryweight"
    assert r["egg_P"] == pytest.approx(np.exp(np.log(0.0365)), rel=1e-3)
    assert r["egg_A"] == pytest.approx(0.0455, rel=1e-3)


@pytest.mark.skipif(not (D / "round2_congeners.csv").exists(), reason="run pipeline first")
def test_congener_null_excludes_twins_and_indo_pacific():
    c = pd.read_csv(D / "round2_congeners.csv")
    mem = pd.read_csv(D / "members.csv")
    fish = mem[(mem["db"] == "fb") & mem["use"]]
    twins = set()
    for _, s in fish.groupby("pair_id"):
        for a in s[s["ocean"] == "Pacific"]["accepted"]:
            for b in s[s["ocean"] == "Atlantic"]["accepted"]:
                twins.add((a, b))
    assert not any((p, a) in twins for p, a in zip(c["pacific"], c["atlantic"]))
    for bad in ["Lutjanus kasmira", "Chaetodon fremblii", "Scorpaena pascuensis", "Halichoeres hortulanus"]:
        assert bad not in set(c["pacific"])


@pytest.mark.skipif(not (D / "round2_invert_schultz.csv").exists(), reason="run pipeline first")
def test_same_reference_urchins_drop_the_spine_record():
    s = pd.read_csv(D / "round2_invert_schultz.csv").set_index("pair_id")
    # Hendler 1995 lists 500 mm for Diadema antillarum (spines); Schultz 2006 gives 110
    assert s.loc["E04", "size_A"] == pytest.approx(110)


@pytest.mark.skipif(not (D / "round2_eggs_with_shrimp.csv").exists(), reason="run pipeline first")
def test_shrimp_pair_reads_hultgren_volumes_and_keeps_preregistered_set_apart():
    e2 = pd.read_csv(D / "round2_eggs_with_shrimp.csv").set_index("pair_id")
    r = e2.loc["C20"]  # A. panamensis (Pacific) 0.546 vs A. formosus (Caribbean) 0.373
    assert r["egg_source"] == "5_hultgren_vol"
    assert r["egg_P"] == pytest.approx(0.5465, rel=1e-3) and r["egg_A"] == pytest.approx(0.3730, rel=1e-3)
    c30 = e2.loc["C30"]  # A. saxidomus 2.68 vs A. simus 5.34 (second Hultgren table)
    assert c30["egg_P"] == pytest.approx(2.6787, rel=1e-3) and c30["egg_A"] == pytest.approx(5.3388, rel=1e-3)
    e1 = pd.read_csv(D / "round2_eggs.csv").set_index("pair_id")
    assert "5_hultgren_vol" not in set(e1["egg_source"].dropna())
