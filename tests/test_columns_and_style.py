"""Unit tests for analysis column helpers and viz style guards."""

import pandas as pd
import pytest

from pflotran_py.analysis.columns import TIME_UNIT_TO_DAYS, time_to_days
from pflotran_py.visualization import bokeh_plotting
from pflotran_py.visualization.style import (
    has_resolvable_magnitude,
    has_resolvable_span,
    colormap_high,
)


def test_time_unit_table_matches_astropy_subday_units():
    assert TIME_UNIT_TO_DAYS["s"] == pytest.approx(1.0 / 86400.0)
    assert TIME_UNIT_TO_DAYS["h"] == pytest.approx(1.0 / 24.0)
    assert TIME_UNIT_TO_DAYS["d"] == 1.0


def test_time_unit_year_matches_pflotran_365_day_year():
    # PFLOTRAN units.F90: y/yr/year -> 365 * 24 * 3600 seconds (not Julian 365.25).
    assert TIME_UNIT_TO_DAYS["y"] == 365.0
    assert time_to_days(1.0, "y") == pytest.approx(365.0)
    assert time_to_days(2.0, "yr") == pytest.approx(730.0)


def test_has_resolvable_span_rejects_flat_fields():
    assert not has_resolvable_span(1.0, 1.0)
    assert has_resolvable_span(0.0, 1.0)


def test_has_resolvable_magnitude_only_skips_zero_or_nonfinite_values():
    assert has_resolvable_magnitude(3.8e-11)
    assert has_resolvable_magnitude(1e-25)
    assert not has_resolvable_magnitude(0.0)
    assert not has_resolvable_magnitude(float("nan"))
    assert not has_resolvable_magnitude(float("inf"))


def test_colormap_high_avoids_zero_width():
    assert colormap_high(1.0, 2.0) == 2.0
    assert colormap_high(5.0, 5.0) > 5.0


@pytest.mark.parametrize("magnitudes", [(1e-25, 2e-25), (1e-25, 1e-25)])
def test_surface_maps_render_small_nonzero_timesteps(tmp_path, monkeypatch, magnitudes):
    species = "CH4"
    magnitude_column = bokeh_plotting._magnitude_col(species, use_flux=True)
    df = pd.DataFrame(
        {
            "Time Index": [0, 0, 1, 1],
            "X [m]": [0, 1, 0, 1],
            "Y [m]": [0, 0, 0, 0],
            magnitude_column: [0, 0, *magnitudes],
        }
    )

    def check_layout(layout, output_dir, output_filename):
        assert len(layout.children) == 1
        (panel,) = layout.children[0].children
        assert panel.title.text.endswith("t=1")
        (renderer,) = panel.renderers
        assert renderer.data_source.data[magnitude_column].tolist() == list(magnitudes)
        mapper = renderer.glyph.fill_color.transform
        assert mapper.low == magnitudes[0]
        assert mapper.high > mapper.low
        if magnitudes[0] != magnitudes[1]:
            assert mapper.high == magnitudes[1]
        return str(tmp_path / output_filename)

    monkeypatch.setattr(bokeh_plotting, "save_layout_html", check_layout)
    bokeh_plotting.render_surface_maps(
        df, {species: "Free CH4(aq) [M]"}, 2, tmp_path, "surface.html", use_flux=True
    )
