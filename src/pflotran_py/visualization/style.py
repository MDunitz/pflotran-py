"""Presentation constants for Bokeh visualizations.

Colors, marker sizes, and range checks for plotting.
"""

from math import inf, isfinite, nextafter

SURFACE_MARKER_SIZE = 15
SPECIES_LINE_COLORS = {"CO2": "blue", "CH4": "green", "SO4": "orange", "O2": "red"}
COMPONENT_COLORS = {
    "CO2": {"x": "red", "y": "orange", "z": "purple"},
    "CH4": {"x": "darkgreen", "y": "lightgreen", "z": "olive"},
}
DEFAULT_COMPONENT_COLORS = {"x": "gray", "y": "silver", "z": "black"}


def has_resolvable_span(vmin, vmax):
    """Return whether the field has two distinct finite color limits."""
    return isfinite(vmin) and isfinite(vmax) and vmax > vmin


def has_resolvable_magnitude(magnitude):
    """Return whether a finite nonzero magnitude is present."""
    return isfinite(magnitude) and magnitude != 0


def colormap_high(vmin, vmax):
    """Keep the field's range, padding a flat field to give it a color."""
    if has_resolvable_span(vmin, vmax):
        return vmax
    if vmin == 0:
        return 1.0
    # Keep the padding proportional to the field and representable even
    # for a subnormal value.
    return max(vmin + abs(vmin) * 1e-12, nextafter(vmin, inf))
