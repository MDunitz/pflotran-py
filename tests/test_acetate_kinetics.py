import re

import pytest

from pflotran_py.generator import PFLOTRANGenerator


@pytest.mark.parametrize("enable_aw_sandbox", [False, True])
@pytest.mark.parametrize(
    ("half_saturation", "shared", "acetoclastic"),
    [
        ({"acetate_acetoclastic": 2e-3}, "4.00e-02", "2.00e-03"),
        ({"acetate": 3e-2}, "3.00e-02", "3.00e-02"),
    ],
)
def test_acetoclastic_half_saturation_is_independent(
    tmp_path, enable_aw_sandbox, half_saturation, shared, acetoclastic
):
    output = tmp_path / "acetate.in"
    PFLOTRANGenerator(
        half_saturation=half_saturation, enable_aw_sandbox=enable_aw_sandbox
    ).generate(output)
    deck = output.read_text()

    for reaction in (
        "acetate aerobic respiration",
        "Fe(III) reduction",
        "sulfate reduction",
    ):
        block = deck.split(f"  # {reaction}\n", 1)[1].split("\n  #", 1)[0]
        assert re.search(
            rf"SPECIES_NAME +Acetate-\n +HALF_SATURATION_CONSTANT {shared}\b", block
        )

    if enable_aw_sandbox:
        assert f"HALF_SATURATION_ACETATE {acetoclastic}" in deck
    else:
        block = deck.split("  # acetoclastic methanogenesis\n", 1)[1].split("\n  #", 1)[
            0
        ]
        assert re.search(
            rf"SPECIES_NAME +Acetate-\n +HALF_SATURATION_CONSTANT {acetoclastic}\b",
            block,
        )
