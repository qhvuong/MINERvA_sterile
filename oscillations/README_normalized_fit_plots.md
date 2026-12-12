# Stitched ME/LE plot borders, bin axes and readable headers

Plot-only update over normalized_stitched_rows_v3.

- Explicit frame borders are drawn after the white masks, so missing ME CC
  electron and LE RHC elastic slots do not erase horizontal box boundaries.
- Unlabeled inward bin-edge ticks are drawn across the top of each spectrum:
  the top ME edge and the shared ME/LE boundary. Tick positions come from the
  actual retained bins in that era. Empty slots receive borders only.
- Title, fit statistics, physics parameters and legend are larger and bold.
  Channel headings are larger. The header is arranged to give the legend its
  own line. The ME/LE rows remain contiguous.
- Bin contents, errors, prior, fit results and saved result files are unchanged.
- The existing plot test moves to oscillations/studies, matching the requested
  fit-study organization. The installer backs up and removes the exact old
  test location; it refuses to remove a locally modified copy.

## Install

```bash
cd "$CCNUEROOT"
unzip normalized_stitched_rows_v4.zip -d /tmp/normalized_stitched_rows_v4
python /tmp/normalized_stitched_rows_v4/normalized_stitched_rows_update/install.py \
  --repo "$CCNUEROOT" \
  --archive-dir /exp/minerva/data/users/qvuong/workspace_archives/20261209 \
  --apply
```

No Git or job operations occur. The normalized fit driver is included unchanged.
This can be installed while fits run: it changes rendering, not their objective.
Already-created plots can be redrawn from their saved fit summaries.

## Replot the existing ratio result

```bash
cd "$CCNUEROOT/oscillations"
OPENBLAS_NUM_THREADS=1 python -u fitData_normalizedFluxPrior.py \
  --hist-config-tag p8_LEME_generalized_ratio_v1 \
  --replot plots/p8_LEME_generalized_ratio_v1_all_bins_K116_s1_residual_fit.json \
  --plots-dir plots/stitched_rows_v4
```

Use the actual saved JSON path for another K/scale run. No optimization or pull
solve is repeated. The prior's K/scale and the fitted curves are recovered from
that summary rather than inferred from the directory name.

## Validation

16 tests: 15 pass locally; one native ROOT render check is skipped because ROOT
is unavailable. Native ROOT rendering runs during installation on GPVM. Checks
cover retained-bin geometry, full-width frame edges despite missing slots,
actual bin ticks on both spectrum tops, bold/larger headers, one energy title,
contiguous rows, exact plotted counts/errors and saved-JSON replot dispatch.
The fit driver is byte-identical to the prior supplied version.
