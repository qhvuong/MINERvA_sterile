# Ryan / Quinn flux comparison

These scripts read existing flux files without changing them. They do not run flux generation or alter git/configuration files.

## Start with LE1 numu and LE13C numu

Extract this ZIP under `$CCNUEROOT/studies`, then run in the ROOT/PlotUtils analysis environment:

```bash
cd "$CCNUEROOT"
OPENBLAS_NUM_THREADS=1 python -u flux_studies/independent_studies/ryan_flux_comparison/compare_ryan_le_fluxes.py \
  --ours-dir /exp/minerva/data/users/qvuong/flux_studies/producedFluxes_p8_LE_newElectronResponse \
  --output /exp/minerva/data/users/qvuong/flux_studies/ryan_comparison_v1
```

The launcher defaults to LE1_numu and LE13C_numu, and requires exactly one matching Ryan file per sample. It records skips/failures and exits nonzero if any requested sample fails. Use `--dry-run` to check file discovery first.

Add `--samples LE1_numu LE13C_numu LE1_nue LE13C_nue` for the available FHC electron flavors. LE5_numubar and LE5_nuebar are supported if corresponding Quinn files are present in the chosen directory. Review the BigGENIE input differences separately.

## Any explicit pair, including ME

```bash
OPENBLAS_NUM_THREADS=1 python -u compare_flux_outputs.py \
  --ours /path/to/our_flux.root \
  --ryan /path/to/ryan_flux.root \
  --label LE1_numu \
  --output /path/to/comparison_output
```

The default histogram is `flux_E_cvweighted`, the band is `Flux`, and flux contents are assumed to be densities per unit energy. Check the production convention. Use `--flux-kind integrated` only if the contents already integrate over each energy bin. No POT rescaling is applied: verify both inputs already represent the same flux units, area and exposure convention.

Energy edges must match by default. If they differ, inspect them before using `--common-bins`. This option aggregates whole bins to shared edges and restricts to their common energy coverage. It never interpolates or splits bins. The summary records retained integral fractions. Underflow/overflow contents are recorded, but do not enter the comparison integrals or covariance. Default plots zoom to 0-20 GeV; reports and correlation matrices use the entire common range. `--plot-max` changes only the spectrum display range.

## Outputs per pair

- `flux_comparison.pdf`: CV spectra, Ryan/ours ratio, stored statistical errors, Flux fractional uncertainties, shape-only uncertainty diagnostic and correlation matrices.
- `cv_and_statistics.png`, `flux_uncertainties.png`, `correlation_matrices.png`.
- `comparison_summary.json`: source paths, band counts, metadata, integral ratios, integrated Flux uncertainty, normalization and shape diagnostics.
- `bins.csv`: per-bin values and uncertainties.
- `comparison_arrays.npz`: CV and covariance arrays for later investigation.

The official vertical-band covariance comes from PlotUtils `GetCovMatrix()`. Statistical errors come from `GetCVHistoWithStatError()` when available. They are reported separately. The script does not assume a particular same-index pairing across productions. It does not compute an independent-sample ratio error or chi-square because the inputs may share events and underlying universes.

The shape diagnostic linearly propagates the band covariance through division by the flux integral. It does not modify the original spectrum or covariance. Null/zero CV bins are masked in fractional quantities. Signed universe flux variations are preserved.

## What this can and cannot establish

A change only to uncertainty propagation should leave the CV calculation unchanged. A changed exposure definition or file accounting can also change the CV; investigate rather than normalize away that difference. Reintroducing correlations need not change every uncertainty in one direction.

The comparison shows the output differences. It cannot establish that POT-counting correlations were implemented correctly. That requires reviewing the generated source/production snapshot, how numerator and denominator share events/POT, and the actual propagated covariance. In particular, a stored TH1 statistical error may not encode those correlations. Input sample coverage, fiducial geometry, cross-section inputs, PPFX and BeamFocus settings must also match before attributing a difference to POT accounting.

For the first review, send `batch_inputs.json` and each sample's `comparison_summary.json`, `bins.csv`, and `flux_comparison.pdf`.

## Checks

`python test_comparison_math.py` checks aggregation, integral preservation and removal of a pure normalization covariance in the shape diagnostic. Syntax and these numerical checks passed here. Reading real ROOT/PlotUtils files must be checked on the GPVM.
