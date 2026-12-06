# POT-fixed flux grid pilot

Uses our tested calculator from `flux_studies/pot_correlation_fix` and Ryan's
EL9/Spack/jobsub staging method. No production script is replaced and the
preparer NEVER calls jobsub_submit. It creates a reviewable manifest,
wrapper, shared runtime tarball and submit.sh.

References read on GitHub:

* https://github.com/rhowell42/CC-NuE-XSec/blob/main/flux_studies/gridFlux.py
  (reviewed SHA df4dfda2c8caeab325c704f6ab9a56b7fe235905)
* https://github.com/rhowell42/CC-NuE-XSec/blob/main/flux_studies/run_compute_flux.sh
  (reviewed SHA 0cec46f9760df9513da75e2f6fecd5e38c19fd3d)
* https://github.com/qhvuong/MINERvA_sterile/blob/main/setup.sh
  (reviewed SHA 59a7d6d02f724be3021bd826d5a3b68c435b0b8d)

## Task layout

Each Condor process handles ONE playlist/species pair. Within that task it
runs a matched baseline, POT-fixed flux, then the existing full validation.
The tasks run independently in parallel. Any setup, producer or validation
failure makes that task fail; a later species cannot hide an earlier failure.
Each task uses its selected complete file list and Meta POT. There is no
splitting of one flux calculation into separately normalized chunks.

Use `--files 1` for the pilot, then `--files all` for a fresh full-statistics
preparation after pilot validation. The default is 1. All 1000 universes are
retained. Offsets are LE FHC=509, LE RHC=811, ME FHC=0, ME RHC=677. In
particular the ME FHC offset is deliberately zero, even though Quinn's older
run_compute_flux.sh on GitHub has 137; the new user-specified choice wins.

The launcher uses standard p8 input lists for all species, matching the
existing algorithm. It does not silently select BigGENIE inputs. BigGENIE POT
normalization remains a separate check. All four LE and ME species are now
supported for pilot testing. LE wrong-sign species use their existing flat
ME-derived CSV, and the source POT table is ME, not LE. This requires the
updated calculator containing the FLAT_SOURCE_NATIVE_ME marker. The shared LE electron response
file stays unchanged.

The default pilot examples omit LE1:numu so an already-running interactive
LE1 job can continue without duplicate full production.

## Prepare a four-job, one-file pilot on GPVM

Unpack this kit under `$CCNUEROOT/studies`; keep the latest tested
`flux_studies/pot_correlation_fix` alongside it. Source your normal analysis setup.

```bash
cd "$CCNUEROOT"
python -m unittest discover -s flux_studies/pot_correlation_grid -p 'test_*.py' -v

POT_GRID_TAG=potflux_pilot_$(date +%Y%m%d_%H%M%S)
python flux_studies/pot_correlation_grid/prepare_grid.py \
  --repo "$CCNUEROOT" \
  --prefix /exp/minerva/app/users/qvuong/MAT_AL9/opt \
  --work-dir "$CCNUEROOT/grid_wrappers/$POT_GRID_TAG" \
  --stage-dir /pnfs/minerva/resilient/tarballs \
  --output-dir "/pnfs/minerva/persistent/users/qvuong/${POT_GRID_TAG}_hists" \
  --log-dir "/pnfs/minerva/persistent/users/qvuong/${POT_GRID_TAG}_logs" \
  --files 1 \
  --sample LE1:nue \
  --sample LE5:numubar \
  --sample ME1D:numu \
  --sample ME5A:numubar
```

Preparing the shared tarball can take time: it includes the installed opt
runtime (libraries, headers, setup scripts and calibration files), the selected
input lists, two pull CSVs and the shared LE electron response if needed. It
does not tar the entire analysis checkout or its studies/results. Runtime
symlinks inside opt are rewritten to relative links. External CVMFS links are
retained. Other external runtime symlinks cause preparation to stop so a
worker cannot silently depend on an inaccessible user working area.

The asset defaults are your verified LE pull CSV/response in FluxAna and
Ryan's ME_BeamFocus_dial_pulls_1000.csv. Calculator files, task inputs and assets are hashed. Source
and target response coefficients remain explicitly .02, as in the tested
candidate. Native ME response-model verification and cross-sample covariance
validation are not established merely by the algebraic closure test.

After preparation, review:

```bash
cat "$CCNUEROOT/grid_wrappers/$POT_GRID_TAG/POTflux/manifest.json"
cat "$CCNUEROOT/grid_wrappers/$POT_GRID_TAG/worker.sh"
cat "$CCNUEROOT/grid_wrappers/$POT_GRID_TAG/submit.sh"
```

To submit the prepared four tasks yourself:

```bash
bash "$CCNUEROOT/grid_wrappers/$POT_GRID_TAG/submit.sh"
```

This uses the same EL9 container, Spack stack, forwarded jobsub credentials,
PNFS tarball staging, HISTS and LOGS output destinations as Ryan's method.
No interactive htgettoken request is added to the worker.
Actual packaging of your installed runtime and worker execution have to be
verified on GPVM/grid. The local tests use a small fixture runtime and do not
claim that the grid pilot has run.

## Outputs

For each PLAYLIST_SPECIES in the HISTS destination:

* PLAYLIST_SPECIES_baseline.root
* PLAYLIST_SPECIES.root (corrected)
* PLAYLIST_SPECIES_validation.json
* PLAYLIST_SPECIES_task.json (portable task/bundle provenance)

LOGS contains bootstrap_PROCESS.log and per-task baseline/fixed/validation
logs. The existing ROOT metadata records worker-local CSV paths; the
validation runs on the worker while those paths exist. To rerun validation
later on GPVM, rebase those paths to the staged bundle assets rather than
assuming the worker paths still exist.

The preparation manifest lists every task's file count, input-list hash,
offset, source model, resource choices and assets. submit.sh is never run
automatically. Check the first grid pilot before preparing all playlists.

## Installed runtime layout checked on GPVM

The supplied opt inventory contains about 7 MB of installed files after the
30 MB buildMAT-MINERvA directory is excluded. etc/MParamFiles and lib/data
are absolute CVMFS links, so calibration datasets are accessed through CVMFS
and are not compressed into the bundle. Dictionary .so links are relative
within lib and the actual libraries, rootmap files and PCM files are retained.
The worker explicitly prepends opt/lib/python to PYTHONPATH and sets
MATFLUXANDWEIGHTFILES to opt/lib/data, matching the supplied installation.
These paths and tar layout are locally tested; grid execution is still a pilot.

## Python-package packaging fix (revision 3)

The first grid pilot failed before reading any events because the installed
opt runtime did not supply an importable PlotUtils.LoadPlotUtilsLib. Pointing
PYTHONPATH at opt/lib/python alone was insufficient.

The preparer now locates the complete PlotUtils Python package in the
configured GPVM Python search path (with MAT/python as a fallback), requires
both __init__.py and LoadPlotUtilsLib.py, and copies the package into
POTflux/python/PlotUtils. It copies the package only, not the whole MAT source
checkout. --plotutils-python-dir can explicitly select its containing
PlotUtils directory if automatic lookup fails. All copied Python files are
included in the payload hash manifest.

Workers prepend BOTH POTflux/python and POTflux/python/PlotUtils, supporting
the historical loader's absolute import as well as package imports. They set
PLOTUTILSVERSION=ROOT6 and perform a ROOT/PlotUtils import/dictionary preflight
before starting either flux calculation. Import paths are printed in the
bootstrap log. Rebuild the tarball with a fresh preparation tag; changing only
the old submit.sh cannot add the missing package to the old tarball.

Before submitting, the staged package can also be checked in your GPVM shell:

```bash
POT_BUNDLE="$CCNUEROOT/grid_wrappers/$POT_GRID_TAG/POTflux"
PYTHONPATH="$POT_BUNDLE/python:$POT_BUNDLE/python/PlotUtils:${PYTHONPATH:-}" \
  python -c 'import PlotUtils.LoadPlotUtilsLib as m; print(m.__file__)'
```

The printed path should be inside POT_BUNDLE/python/PlotUtils, demonstrating
that this dependency comes from the payload rather than your original source
working area. This still does not replace the actual worker runtime test.

Tar member timestamps are normalized to the Unix epoch, avoiding future-timestamp extraction warnings from source ZIP/worker clock differences. This does not change file contents or their hashes.

## Flat LE pilots (revision 4)

The reviewed flat-weight generator averages unshifted native ME universe u;
the merger sums raw accumulators before normalization and keeps that index.
The grid task therefore packages the appropriate existing FHC/RHC flat CSV
and selects ME_pulls.csv for both source and target POT factors. The LE
lookup offset remains 509 or 811. No flat CSV values are changed.

New optional asset overrides are --fhc-flat and --rhc-flat; their defaults
are the existing flat_beamfocus_outputs_FV/FHC and RHC CSVs in Quinn's data
area. Only CSVs needed by the requested tasks enter the tarball.

After unpacking BOTH updated calculator and grid kits, prepare new one-file
tasks with --sample LE1:nuebar and --sample LE5:nue (or LE1:numubar and
LE5:numu). Use --hours 3. These newly enabled paths still need a grid pilot.

Generator/merger references and their SHAs are in reference_sources.json.
The existing passing native-ME and right-sign LE tests remain applicable;
preparing new tasks does not modify already staged bundles or running jobs.
