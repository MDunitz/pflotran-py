#!/usr/bin/env python3
"""Generate the TempBioHill module and batch decks from stock PFLOTRAN v6 files."""

import argparse
import shutil
from pathlib import Path


def replace_once(text, old, new):
    """Fail explicitly if the upstream source no longer matches the example."""
    if text.count(old) != 1:
        raise ValueError(f"Expected one occurrence of {old!r} in stock PFLOTRAN")
    return text.replace(old, new, 1)


def temperature_module(stock):
    source = stock.replace("FlexBioHill", "TempBioHill").replace(
        "flexbiohill", "tempbiohill"
    )
    source = source.replace(
        "Reaction_Sand_TempBioHill_class", "Reaction_Sandbox_TempBioHill_class"
    )
    source = source.replace("FLEXIBLE_BIODEGRADATION", "TEMPBIOHILL")
    for old, new in (
        (
            "    PetscReal :: k_max\n",
            "    PetscReal :: k_max\n    PetscReal :: q10, reference_temp_c\n",
        ),
        (
            "  TempBioHillCreate%k_max = UNINITIALIZED_DOUBLE\n",
            "  TempBioHillCreate%k_max = UNINITIALIZED_DOUBLE\n"
            "  TempBioHillCreate%q10 = 1.d0\n"
            "  TempBioHillCreate%reference_temp_c = 25.d0\n",
        ),
        (
            "      case('HILL_EXPONENT')",
            """      case('Q10')
        call InputReadDouble(input,option,this%q10)
        call InputErrorMsg(input,option,word,error_string)
        if (.not. (this%q10 > 0.d0)) then
          option%io_buffer = 'TEMPBIOHILL Q10 must be positive'
          call PrintErrMsg(option)
        endif
      case('Q10_REFERENCE_TEMPERATURE_C')
        call InputReadDouble(input,option,this%reference_temp_c)
        call InputErrorMsg(input,option,word,error_string)
      case('HILL_EXPONENT')""",
        ),
        (
            "  PetscReal :: dIdx(reaction%ncomp)",
            "  PetscReal :: k_at_temperature\n  PetscReal :: dIdx(reaction%ncomp)",
        ),
        (
            "  I_r = this%k_max * Xim",
            "  k_at_temperature = this%k_max * this%q10 ** &\n"
            "    ((global_auxvar%temp - this%reference_temp_c) / 10.d0)\n"
            "  I_r = k_at_temperature * Xim",
        ),
    ):
        source = replace_once(source, old, new)
    return source


def temperature_deck(stock, q10, temperature_c):
    deck = replace_once(
        stock,
        "    FLEXIBLE_BIODEGRADATION_HILL\n",
        f"    TEMPBIOHILL\n      Q10 {q10}.d0\n"
        "      Q10_REFERENCE_TEMPERATURE_C 25.d0\n",
    )
    return replace_once(
        deck,
        "REFERENCE_LIQUID_DENSITY 1000.d0\n",
        f"REFERENCE_LIQUID_DENSITY 1000.d0\nREFERENCE_TEMPERATURE {temperature_c}.d0\n",
    )


def prepare(pflotran_root, output):
    regression = pflotran_root / "regression_tests/default/reaction_sandbox"
    basename = "flexible_biodegradation_hill"
    stock_deck = (regression / f"{basename}.in").read_text()
    stock_source = (
        pflotran_root / "src/pflotran/reaction_sandbox_flexbiohill.F90"
    ).read_text()
    module = temperature_module(stock_source)
    decks = {
        "01_batch_flexbiohill_reference": stock_deck,
        "02_batch_tempbiohill_Q10_1": temperature_deck(stock_deck, 1, 25),
        "03_batch_tempbiohill_warm": temperature_deck(stock_deck, 2, 35),
    }
    (output / "decks").mkdir(parents=True, exist_ok=True)
    (output / "gold").mkdir(exist_ok=True)
    (output / "reaction_sandbox_tempbiohill.F90").write_text(module)
    for name, deck in decks.items():
        (output / "decks" / f"{name}.in").write_text(deck)
    gold = f"{basename}.regression.gold"
    shutil.copyfile(regression / gold, output / "gold" / gold)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pflotran_root", type=Path, help="PFLOTRAN v6 source checkout")
    parser.add_argument(
        "output", type=Path, help="Directory for generated example files"
    )
    args = parser.parse_args()
    try:
        prepare(args.pflotran_root, args.output)
    except (OSError, ValueError) as error:
        parser.exit(1, f"Could not prepare TempBioHill example: {error}\n")


if __name__ == "__main__":
    main()
