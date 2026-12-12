"""Upstream a_w scaling for fermentation / hydrolysis on closed-batch decks."""

import re
import sys
from pathlib import Path

import pandas as pd
import pytest

from pflotran_py.comparison.decks import (
    _apply_aw_upstream_inhibition,
    generate_deck_for_batch,
    main,
    one_minus_aw_factor,
)
from pflotran_py.generator.constants import (
    AW_CRIT_ACETOCLASTIC,
    AW_CRIT_HYDROGENOTROPHIC,
    AW_CRIT_METHYLOTROPHIC,
)
from pflotran_py.generator.pflotran_generator import (
    DEFAULT_CELLULOSE_HYDROLYSIS,
    DEFAULT_RATE_CONSTANTS,
)

COMPOSITION = (
    Path(__file__).resolve().parents[1] / "data/incubation_batch_composition.csv"
)


def _hydrolysis_rate():
    return float(DEFAULT_CELLULOSE_HYDROLYSIS["rate_constant"].replace("d", "e"))


def test_one_minus_aw_factor_matches_sandbox_shape():
    assert one_minus_aw_factor(1.0, 0.85) == 1.0
    assert one_minus_aw_factor(0.85, 0.85) == 0.0
    assert one_minus_aw_factor(0.80, 0.85) == 0.0
    assert one_minus_aw_factor(0.925, 0.85) == pytest.approx(0.5)


def test_upstream_inhibition_scales_fermentation_and_hydrolysis():
    kwargs = _apply_aw_upstream_inhibition(
        {
            "fixed_water_activity": 0.91,
            "aw_threshold_fermentation": 0.85,
            "aw_threshold_hydrolysis": 0.85,
            "cellulose_hydrolysis": {},
        }
    )
    expected = one_minus_aw_factor(0.91, 0.85)
    assert kwargs["rate_constants"]["fermentation"] == pytest.approx(
        DEFAULT_RATE_CONSTANTS["fermentation"] * expected
    )
    hydro_rate = float(
        kwargs["cellulose_hydrolysis"]["rate_constant"].lower().replace("d", "e")
    )
    assert hydro_rate == pytest.approx(_hydrolysis_rate() * expected)


def test_control_aw_leaves_upstream_rates_unchanged():
    kwargs = _apply_aw_upstream_inhibition(
        {
            "fixed_water_activity": 1.0,
            "cellulose_hydrolysis": {},
        }
    )
    assert (
        kwargs["rate_constants"]["fermentation"]
        == DEFAULT_RATE_CONSTANTS["fermentation"]
    )
    hydro_rate = float(
        kwargs["cellulose_hydrolysis"]["rate_constant"].lower().replace("d", "e")
    )
    assert hydro_rate == pytest.approx(_hydrolysis_rate())


def test_upstream_inhibition_requires_fixed_water_activity():
    with pytest.raises(ValueError, match="requires fixed water activity"):
        generate_deck_for_batch(
            pd.read_csv(COMPOSITION).iloc[0],
            fixed_water_activity=None,
            aw_upstream_inhibition=True,
        )


def test_batch_cli_upstream_inhibition_is_opt_in(tmp_path, monkeypatch):
    composition = tmp_path / "composition.csv"
    batch = pd.read_csv(COMPOSITION).iloc[[0]].copy()
    batch["Measured Water Activity"] = 0.925
    batch.to_csv(composition, index=False)

    def run(name, *flags):
        output = tmp_path / name
        monkeypatch.setattr(
            sys,
            "argv",
            [
                "decks",
                "--composition",
                str(composition),
                "--output-dir",
                str(output),
                "--cellulose-hydrolysis",
                *flags,
            ],
        )
        main()
        return next(output.glob("*.in")).read_text()

    default = run("default")
    enabled = run("upstream", "--aw-upstream-inhibition")
    thresholds = [
        AW_CRIT_HYDROGENOTROPHIC,
        AW_CRIT_ACETOCLASTIC,
        AW_CRIT_METHYLOTROPHIC,
    ]
    for deck in (default, enabled):
        found = re.findall(
            r"^    WATER_ACTIVITY_THRESHOLD ([0-9.]+)", deck, re.MULTILINE
        )
        assert list(map(float, found)) == thresholds

    def rates(deck):
        fermentation = re.search(
            r"# fermentation\n.*\n.*\n +RATE_CONSTANT +([0-9.e+-]+)", deck
        )
        hydrolysis = re.search(r"Cellulose_min\n +RATE_CONSTANT +([^ ]+)", deck)
        assert fermentation and hydrolysis
        return float(fermentation[1]), float(hydrolysis[1].replace("d", "e"))

    fermentation, hydrolysis = rates(default)
    assert fermentation == pytest.approx(DEFAULT_RATE_CONSTANTS["fermentation"])
    assert hydrolysis == pytest.approx(_hydrolysis_rate())
    assert rates(enabled) == pytest.approx((fermentation * 0.25, hydrolysis * 0.5))
