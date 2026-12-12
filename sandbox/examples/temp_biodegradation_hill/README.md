# Temperature-dependent Biodegradation Hill

TempBioHill extends the stock PFLOTRAN FlexBioHill reaction described in
[Hammond (2022), *The PFLOTRAN Reaction Sandbox*](https://doi.org/10.5194/gmd-15-1659-2022).
It scales the specific utilization rate by
`Q10 ** ((temperature_C - Q10_REFERENCE_TEMPERATURE_C) / 10)` in each cell.
The stock biomass decay term is unchanged. `Q10 1.d0` recovers the stock
utilization rate.

## Prepare and build

Use a PFLOTRAN v6 source checkout with PETSc configured for its normal build.
The preparation script derives the Fortran module and three batch input decks
from that checkout's FlexBioHill source and regression case. It also copies
the stock regression gold file for the control comparison.

Run these commands from the root of a clean `pflotran-py` checkout. Set
`PFLOTRAN_ROOT` to the absolute path to your PFLOTRAN source checkout.

```sh
repo_root="$PWD"
example_dir="$repo_root/sandbox/examples/temp_biodegradation_hill"
example_run="$(mktemp -d)"
python3 "$example_dir/scripts/prepare_example.py" "$PFLOTRAN_ROOT" "$example_run"

python3 scripts/patch_pflotran_sandboxes.py \
  --pflotran-src "$PFLOTRAN_ROOT/src/pflotran" \
  --sandbox-dir "$repo_root/sandbox" \
  --extra-sandbox-dir "$example_run"

cd "$PFLOTRAN_ROOT/src/pflotran"
make pflotran
```

## Run and verify

```sh
cd "$example_run/decks"
for deck in ./*.in; do
  "$PFLOTRAN_ROOT/src/pflotran/pflotran" -input_prefix "${deck%.in}"
done

python3 "$example_dir/scripts/compare_mass_balance.py" . \
  --gold ../gold/flexible_biodegradation_hill.regression.gold
```

The stoichiometric checks should pass for all three batches. The stock
control and the `Q10=1` batch should also match the stock regression gold.
The warm batch uses `Q10=2` at 35 °C with a 25 °C reference temperature,
so it should deplete `Aaq` faster. A gold mismatch for the warm batch is expected.
