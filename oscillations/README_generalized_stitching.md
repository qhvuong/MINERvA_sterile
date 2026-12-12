# JSON-driven LE/ME stitching

Preserves the old driver as `oscillations/stitch_legacy.py` and updates the
normal `oscillations/stitch.py`. The shared histogram reader is extended so
`fitData.py` can load the additional sample blocks without a new fit driver.
The installer does not change the input JSON, jobs, grid bundles or Git state.

## Inferred samples

| JSON name | Inference | Required fields |
|---|---|---|
| `fhc_ccnue`, `rhc_ccnuebar` | LE CC electron | data, mc, bkgfit, swap_mc |
| `fhc_ccnumu`, `rhc_ccnumubar` | LE CC muon | data, mc |
| Above names with `_me` suffix | Same channels, ME | Same fields |
| `fhc_elastic` | LE FHC ν+e | prediction plus flux_oscillation_model or prediction_template_2d |
| `fhc_elastic_me`, `rhc_elastic_me` | ME ν+e | Same fields |

Explicit `_le` suffixes and an `era` field are also accepted. Historical
`elastic_era: "ME"` maps unsuffixed elastic entries to ME. `BOTH` means
unsuffixed elastic is LE and `_me` entries are ME. Only listed, enabled
entries are loaded; the driver never invents an absent sample. There is no
current LE RHC elastic measurement loader.

Your current block gives **nine samples**. When the two ME electron selections
and background fits finish, adding `fhc_ccnue_me` and `rhc_ccnuebar_me` gives
**eleven** without driver changes. While pending, either omit their entries or
use `"enabled": false`. Unknown keys and missing enabled inputs cause an error.
The input-set label can stay unchanged; it does not decide which samples load.

## Preserved scientific treatment

- CC muon histograms and L/E templates use the original MAT POT counter and
  MC/data exposure scaling. Tuned electron data/MC are already normalized;
  nominal and swapped templates each use their own MC POT. No extra swapped
  yield normalization is introduced.
- Electron background-fit joint statistical diagnostics are required. A
  missing diagnostic means rerunning the background fit, not event selection.
- Existing ν+e prediction/model checks, identity electron-resolution
  requirement, LE published measurement and joint ME FHC/RHC covariance remain.
- Flux universe indices stay paired. P8 input sets default to 1,000 universes.
- Energy binning is retained separately for every sample. Ratios require
  matching energy edges for their sources; no implicit rebinning is performed.
  All L/E template axes must match, as in the current fit backend.
- `--ratio` pairs muon/electron only within the same beam **and era**, retaining
  the standalone muon sample and its shared statistical covariance. An
  unmatched channel remains direct. `--direct-cc` retains all direct channels.
- Existing `minBinCont = 1` selection and systematic handling remain. A
  one-sample setup now synchronizes its own data and component bands as well.
- ROOT output embeds the sample list, order, titles, universe count and input
  paths. The fit reader restores them instead of using its default sample list.
  Files lacking this metadata retain the old loading path.

Optional input-set controls:

```json
"_stitch": {
  "n_flux_universes": 1000,
  "remove_error_bands": ["LowQ2Pi", "elETracker"]
}
```

An optional `_stitch.order` must list every resulting output sample exactly
once, using canonical names (`fhc_numu_selection_me`, `fhc_ratio_me`, etc.).
The default preserves the previous seven-sample order and appends ME CC blocks.
`--plan` is ROOT-free and defaults to direct CC; specify `--ratio` explicitly
for a ratio plan. Actual runs inherit AnalysisConfig.ratio unless overridden.
`--elastic-era` supplies the unsuffixed elastic naming hint; explicit `_me`
entries are still controlled by the JSON, not filtered by that option.

## Install and check

```bash
cd "$CCNUEROOT"
unzip generalized_stitch_v2.zip -d /tmp/generalized_stitch_v2
KIT=/tmp/generalized_stitch_v2/generalized_stitch

python "$KIT/install.py" --repo "$CCNUEROOT"
python "$KIT/install.py" --repo "$CCNUEROOT" \
  --archive-dir /exp/minerva/data/users/qvuong/workspace_archives/20261208 \
  --apply
```

The source guard accepts the reviewed originals or this kit's installed files;
it refuses to replace other edits. The original driver is copied verbatim,
including its previous hardcoded loading behavior. It shares the extended,
backward-compatible backend; no separate legacy backend is installed.

From the usual **FeldmanCousins/oscillation environment**, not a swapped
selection environment:

```bash
cd "$CCNUEROOT/oscillations"
python stitch.py --plan --direct-cc \
  --stitch-input-set p8_v4p3p1_LECC_LEME_Nueel

OPENBLAS_NUM_THREADS=1 python -u stitch.py --check-only --direct-cc \
  --hist-config-tag p8_LEME_generalized_direct_v1 \
  --stitch-input-set p8_v4p3p1_LECC_LEME_Nueel
```

`--check-only` loads and validates all enabled inputs and assembles sample
components and any requested ratios. It does not write files or run the final
combined covariance calculation. A successful full stitch is still required.

```bash
OPENBLAS_NUM_THREADS=1 python -u stitch.py --direct-cc \
  --hist-config-tag p8_LEME_generalized_direct_v1 \
  --stitch-input-set p8_v4p3p1_LECC_LEME_Nueel

OPENBLAS_NUM_THREADS=1 python -u ../studies/check_generalized_stitch.py \
  --root rootfiles/NuE_stitched_hists_p8_LEME_generalized_direct_v1.root \
  --hist-config HIST_CONFIG_p8_LEME_generalized_direct_v1.json \
  --report /exp/minerva/data/users/qvuong/studies/generalized_stitch_direct_v1.json
```

Outputs are the ROOT file, tagged `HIST_CONFIG_*.json`, and a `.manifest.json`
beside the ROOT file. New outputs refuse overwrite. As before, stitching also
updates the untagged `HIST_CONFIG.json` in the current directory; don't run two
stitches concurrently there. Keep ROOT and its matching tagged config together.
For ratios repeat with `--ratio` and a distinct tag. The check accepts
`--legacy-root <existing-old-stitched.root>` to compare common MC samples,
including errors and every Flux universe, against an earlier output.

## Validation status

25 local ROOT-free tests pass, executing production discovery, loading,
statistical propagation and metadata-reading code with a controlled ROOT
boundary. They cover nine/current and eleven/future samples, disabled jobs,
same-era ratio pairing, separate LE/ME statistics, original POT/tuned/swapped
normalization, single-sample bands, dynamic fit loading and malformed inputs.
The GPVM checker performs actual ROOT I/O, a second write/read round trip,
Flux preservation, source-to-stitched bin mapping, statistical covariance
symmetry/positivity and no-mixing closure. **It has not been run here: ROOT is
unavailable locally.** Fit convergence and independent physics validation are
not established by these checks.

The main fit uses the complete saved vector and restored sample list. Some
optional older diagnostics still name LE samples explicitly in
`PlotHistogram.py`, and `--profile-only ratio` in `Fitters.py` currently selects
LE ratios only. Those specialized plot/profile modes are not generalized by
this stitching update; do not use them to assess all ME samples. Ordinary
all-bin fitting is separate from that optional restriction.

## v2 packaging correction

Staged tests and the ROOT-free plan load StitchSamples.py directly by path.
This avoids an existing regular tools package on PYTHONPATH hiding the staged
helper. The v1 GPVM failure was reproduced locally, and the corrected install
and all 25 installed tests pass with that same package layout. Tests still run
before repository changes. The physics loaders and StitchedHistogram backend
are unchanged from v1.
