# Grid production with the original flux calculator

The grid bundle snapshots the current files directly from `flux_studies`:
`compute_flux.py`, `FluxCalculatorLoop.cxx`, `FluxCalculatorLoop.h`, `Makefile`
and `LinkDef.h`. It includes the PlotUtils Python package, installed opt runtime,
selected filelists and selected calibration assets, not the whole checkout.
No dependency on `pot_correlation_fix` or a separate calculator is retained.
New source edits are picked up when preparing a NEW bundle. Existing bundles
and their hashes are immutable records and are not changed by this migration.

Each worker compiles its private snapshot into `libFluxLoop.so` before running
the original driver. It overrides the old Makefile's site-specific include path
with the worker's `MINERVA_PREFIX`. Compiled calculator objects/libraries from
the submitting working area are not packed. The existing installed opt library,
CVMFS calibration symlink and Python setup handling are retained.

The existing matched baseline/fixed workflow is preserved: each task processes
the selected filelist twice, first with unit POT replacement factors, then with
the correction. The validator imports POT mathematics from the original driver
and compares CV/statistics, unchanged PPFX, and corrected BeamFocus/Flux across
all bins, including flows. ROOT outputs, task provenance and validation JSONs
keep the previous naming convention.

## One-file pilot

Run in the configured analysis shell. Reuse the exact reviewed pull tables from
the completed production bundle, avoiding mutable defaults in another user's
working area. The following command prepares TWO jobs and submits nothing:

```bash
cd "$CCNUEROOT"
FLUX_GRID_TAG=flux_main_grid_pilot_$(date +%Y%m%d_%H%M%S)
BUNDLE="$CCNUEROOT/grid_wrappers/potflux_full_20261205_141525/POTflux"

python flux_studies/grid/prepare_grid.py \
  --repo "$CCNUEROOT" \
  --prefix /exp/minerva/app/users/qvuong/MAT_AL9/opt \
  --le-pulls "$BUNDLE/assets/LE_pulls.csv" \
  --me-pulls "$BUNDLE/assets/ME_pulls.csv" \
  --work-dir "$CCNUEROOT/grid_wrappers/$FLUX_GRID_TAG" \
  --stage-dir /pnfs/minerva/resilient/tarballs \
  --output-dir "/pnfs/minerva/persistent/users/qvuong/${FLUX_GRID_TAG}_hists" \
  --log-dir "/pnfs/minerva/persistent/users/qvuong/${FLUX_GRID_TAG}_logs" \
  --files 1 --hours 3 \
  --sample LE1:nue --sample ME5A:nue
```

LE1 nue checks the regenerated response on the new worker compilation path.
ME5A nue checks the native ME RHC branch. Defaults: 4000 MB, 3 hours; override
`--hours` for full-playlist runs. A lifetime is a resource request, not an
expected duration. `--files all` retains one task per playlist/species using
the full list; `--files 1` retains one selected file per requested sample.
This tool does not split every input file into a separate task or merge outputs.
It continues to reject BigGENIE input lists pending their normalization review.

After reviewing the printed plan and wrapper, submit separately if desired:

```bash
bash "$CCNUEROOT/grid_wrappers/$FLUX_GRID_TAG/submit.sh"
```

The full-stat fluxes already completed do not need to be remade merely because
the source code was consolidated. The new pilot validates packaging and worker
compilation; it has not been run by the local tests.

## Configuration

Offsets are unchanged: LE FHC 509, LE RHC 811, ME FHC 0, ME RHC 677.
All ME species use native tuple BeamFocus; LE wrong-sign species use flat weights
derived from ME and remove the ME `POTcounting` factor. Native/regenerated LE
sources remove the LE `POT` factor. All sources receive the common unshifted
ME target factor at output universe index u. PPFX stays unshifted.

Both pull-table paths are required explicitly. Existing options for the LE
electron response and FHC/RHC flat CSVs are retained; pass those paths explicitly
to change their inputs. ROOT metadata records the source and target hashes.
There are no automatic Git operations or submissions.

## Tests

```bash
python flux_studies/grid/test_grid_preparation.py
```

Tests cover offsets/source selection, input selection, PlotUtils packaging,
portable symlinks, manifest hashes, worker shell syntax, and preparation without
submission. They inspect a fixture tarball to require the ORIGINAL calculator
source/Makefile and exclude the old calculator and prebuilt calculator library.
They do not substitute for an actual grid pilot.
