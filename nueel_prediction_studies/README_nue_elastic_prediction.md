# Shared LE/ME neutrino-electron predictions

Use `make_nue_elastic_prediction.py` for both eras. Physics and numerical
integration are independent options:

| Option | Choices | Meaning |
| --- | --- | --- |
| `--xsec` | `tomalak` (default), `lo` | Existing effective Tomalak couplings/radiative corrections, or tree level |
| `--integration` | `gauss` (default), `bin-center` | Existing threshold-split ME Gaussian rule, or exact old LE midpoint prescription |
| `--era` | `LE`, `ME` | Optional; otherwise inferred from playlists |

Both numerical choices build a matrix once per flavor/flux binning and apply it
to the CV and all paired Flux universes. A matrix is a cache of integration
weights, not an additional physics approximation. `bin-center` uses each flux
bin's neutrino-energy midpoint and the old electron-energy midpoint sums;
`gauss` integrates over neutrino energy within each constant-density flux bin,
splitting at electron-energy thresholds. Neither equates neutrino-energy bin i
with electron-energy bin i.

LO uses the existing ME tree-level formula with default sin^2(theta_W)=0.23129,
without effective Tomalak couplings, radiative corrections or temporary scale
factors. Tomalak retains the current temporary total-cross-section scales:
nu_mu x1.018, antinu_mu x0.982, electron flavors x1. This is the existing model,
not a new calculation of higher-order corrections. Older Valencia-style
implementations are preserved in the external archive.

## Files

- `make_nue_elastic_prediction.py`: shared CLI, exposures, flux propagation and ROOT outputs.
- `nueel_cross_sections.py`: one implementation of LO and existing Tomalak cross sections.
- `nueel_prediction_math.py`: shared integration matrices, with no ROOT dependency.
- `prepare_nueel_flux_templates.py`: uses recorded model/integration for all eras.
- `nueel_flux_model.py`: unchanged oscillation evaluation of prepared arrays.
- `test_nueel_prediction.py`: numerical/CLI regressions without ROOT.
- `compare_nueel_predictions.py`: GPVM comparison of CV and all Flux universes.

The tiny `make_me_nue_elastic_prediction.py` entry point delegates to the shared
driver for older commands; it preserves old ME defaults. New commands should
use the shared filename. It contains no independent prediction algorithm.
The general playlist-combination utility and diagnostic plotting tools remain.
New combined LE predictions no longer need separate LE1/LE13 prediction files.

## Inputs and normalization

The shared driver defaults to `$CCNUEROOT/custom_plotutils/data/flux` as resolved
from its checkout. MAT filenames are selected by era: `flux-gen2thin-pdg{pdg}-minerva{tag}.root`
for LE, `flux-gen2thin-pdg{pdg}-minervame{tag}.root` for ME. LE13C maps to tag 13.
Use an explicit `--filename-pattern '{playlist}_{flavor}.root'` for raw produced
files. Flux histograms are differential per GeV and per m^2 by default.

Repeat `--playlist-pot PLAYLIST=DATA_POT` for distinct represented sources. Each
source is multiplied by its own DATA exposure once. Do not multiply their sum
by POT fractions afterward. Default electron counts: LE 1.98e30, ME 1.99e30;
override with `--target-electrons` when appropriate. MC POT is never substituted.
Universe ordering and signed universe flux values are preserved.

## Current three-sample production

In a configured ROOT/PlotUtils shell:

```bash
cd "$CCNUEROOT/nueel_prediction_studies"
export OPENBLAS_NUM_THREADS=1
FLUX="$CCNUEROOT/custom_plotutils/data/flux"
OUT="/exp/minerva/data/users/qvuong/nueel_prediction_studies/unified_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$OUT"

python -u make_nue_elastic_prediction.py \
  --era LE --beam FHC --xsec tomalak --integration gauss --check-quadrature \
  --playlist-pot LE1=1.0567093989194547e20 \
  --playlist-pot LE13C=2.2752735927572203e20 \
  --flux-dir "$FLUX" --output "$OUT/LE_FHC_reference.root"

python -u make_nue_elastic_prediction.py \
  --era ME --beam FHC --xsec tomalak --integration gauss --check-quadrature \
  --playlist-pot ME1D=5.653644227222834e20 \
  --playlist-pot ME1M=3.090602715103147e20 \
  --playlist-pot ME1N=1.833171383055374e20 \
  --flux-dir "$FLUX" --output "$OUT/ME_FHC_reference.root"

python -u make_nue_elastic_prediction.py \
  --era ME --beam RHC --xsec tomalak --integration gauss --check-quadrature \
  --playlist-pot ME5A=5.435070341912072e19 \
  --playlist-pot ME6A=1.06439231035543e21 \
  --flux-dir "$FLUX" --output "$OUT/ME_RHC_reference.root"
```

Change `--xsec tomalak` to `--xsec lo` to choose LO, independently of the method.
Change `--integration gauss` to `--integration bin-center` to retain the old LE
midpoint quadrature; omit `--check-quadrature` in that mode. Use different output
stems for each combination. Existing ROOT/JSON/CSV/plot products are never
overwritten. `--check-quadrature` records differences against doubled Gaussian
orders; it does not automatically certify an accuracy tolerance.

Default output bins are true TOTAL electron energy [.8,2,3,5,7,9,100] GeV.
Use `--electron-edges` for explicit alternative edges. There is no detector
migration without `--response-json`. The last bin is numerically 9-100 GeV;
100 GeV is a flux-support bound, not the published infinite-bin upper edge.
Prediction MC statistical errors are explicitly zero; Flux uncertainties are
stored in the 1000 universes. Old LE stored bin errors are not a propagated
input-MC statistical uncertainty and are not reproduced by the unified driver.
ME measurement covariance products remain ME-only. LE files contain no copied
ME measurement or covariance. The RHC exposure/target precision caveat remains.

## Build oscillation templates using the chosen prediction

The new LE and ME references both save complete source provenance, so no separate
LE sources JSON is needed for these new references:

```bash
for sample in LE_FHC ME_FHC ME_RHC; do
  python -u prepare_nueel_flux_templates.py \
    --sample "$sample" --reference "$OUT/${sample}_reference.root" \
    --empty-policy nearest --output "$OUT/${sample}_templates.npz" \
    || break
done
```

The builder infers `xsec_model`, `sin2thetaW`, `integration_method`, Gaussian
orders, flux paths, exposures and targets from the reference. Optional `--xsec`
and `--integration` act as assertions, not overrides. Rebuild the reference to
change either choice; mismatched references must not be renormalized to close.
Every reference flavor and all Flux universes must pass null closure before the
NPZ is written. Historical metadata-less LE references remain supported using
their explicit source JSON and the historical bin-center/Tomalak defaults.
The existing conditional L/E coverage assumptions and experimental nearest-row
fallback are unchanged. Tau scattering remains approximated by the muon kernel.

## Validate before replacing references used elsewhere

```bash
python test_nueel_prediction.py
python test_nueel_flux_templates.py
python make_nue_elastic_prediction.py --self-test
```

For the new ME gauss/Tomalak outputs, compare with the completed pre-refactor
files. Set `OLD` to the previously recorded directory:

```bash
OLD=/exp/minerva/data/users/qvuong/nueel_prediction_studies/POTcorrelated_20261207_084122
for sample in ME_FHC ME_RHC; do
  python compare_nueel_predictions.py \
    --reference "$OLD/${sample}_reference.root" \
    --prediction "$OUT/${sample}_reference.root" \
    --report "$OUT/${sample}_old_vs_unified.json" || break
done
```

LE old-vs-new parity requires a new bin-center/Tomalak reference; changing LE to
gauss intentionally changes the numerical prescription. Use `--report-only` to
quantify the gauss-vs-bin-center difference without requiring equality. Compare
CV and every paired universe, not just totals. The comparator reports stored
error differences separately. Local tests use actual math but ROOT I/O doubles;
real ROOT output and template null closure require GPVM validation.
