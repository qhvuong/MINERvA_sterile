# DIS Eavail shape and weight investigation

This check implements Kevin's suggested comparison: keep **every signal cut except Eavail**, including the final lepton-Pt cut. It never modifies production cuts or the tune. The original full selection is independently checked against the classifier on each DIS event.

Run from the analysis repository root with the ordinary RHC configuration active:

```bash
python -u fsi_eavail_study_v1/run_eavail_study.py \
  --shape-expected-pdg -14 \
  --shape-output /exp/minerva/data/users/qvuong/fsi_studies/me5A_DIS_Eavail_v1 \
  --playlist me5A_p8 --ntuple_tag MAD --mc_only \
  --exclude-universes all --count 0 1
```

Use a new output directory. The default source path is the existing Quinn MAT-MINERvA standard calculator. Override `--shape-source` and optionally `--shape-header` if needed. A renamed, access-open diagnostic clone preserves calculation bodies and is checked against the installed wrapper for every DIS event. For exported hadron details, the independently reconstructed event combination must also match. A mismatch stops the run and records a failed audit.

Keep the current V4.3 configuration and tune-component flags unchanged. Both before/after predictions explicitly use exact `GetStandardWeightV4p3p0`, followed by elastic configuration 1 for the after prediction. Absorption is not multiplied. Both unit and production baselines are exported for the all-other-cuts sample; the production baseline retains its configured flux, interaction and detector factors.

For FHC, first activate the actual FHC analysis configuration and then use expected PDG +14, the FHC playlist, and a different output name. Do not change only the playlist. Start with one RHC file; decide on larger statistics and FHC replication after reviewing it.

## Outputs

Zip the entire output directory and send it back. No histogram ROOT file is needed.

- `audit.json`: completion status, input file, cuts, source hashes, cut-object settings and calculator agreement.
- `summary.json`: before/after yields and gains/losses by sample, weight group and baseline.
- `events.csv.gz`: all DIS entries, elastic factor, reconstructed Eavail/lepton kinematics, true energy, target, species, charm, contributor counts and cut-stage membership. Production baseline is evaluated only for all-other-cuts events. Nonfinite kinematics outside that sample are explicitly blank.
- `hadrons.jsonl.gz`: individual raw factors, inferred fates, KE, eligibility, slot retention, diagnostic combination variants and additive budgets for every all-other-cuts DIS event.
- `top_events.json`: largest event factors among all reco DIS entries, plus largest positive and negative production-weight changes among all-other-cuts entries. Includes original generator particle arrays for lineage/kinematics inspection. Rankings have at most 30 examples each by default (`--shape-top`). A zero score in a change ranking is not evidence of a positive/negative change.
- `calculator_clone.C`: the exact diagnostic C++ used.

Samples are separated into all DIS, right-sign CC DIS, and right-sign CC DIS satisfying the existing truth-fiducial definition. No truth requirement is imposed on the all-DIS sample. Groups are increased, zero, decreased nonzero, and unchanged (within 1e-12 of unity). Thus zero-weight events remain visible before weighting even though their after contribution vanishes.

## Plots

The exporter needs the existing ROOT/MAT environment and standard-library Python only. Plotting can be done after uploading the output here, or on a machine with NumPy and Matplotlib:

```bash
python fsi_eavail_study_v1/plot_eavail.py \
  /exp/minerva/data/users/qvuong/fsi_studies/me5A_DIS_Eavail_v1
```

It creates absolute before/after Eavail spectra, after/before ratios, before/after spectra by weight group, event-factor distributions and cumulative positive-gain contributions. Cut-failing baseline content is shaded without assuming a numerical cut boundary. The default Eavail view is 0--10 GeV in 100 bins; `--max-eavail` and `--bins` adjust it. Under/overflow contributions are reported separately so a plotting range cannot silently change the total normalization. Figures are exploratory and do not include statistical error bars. `eavail_bins.csv` retains the bin values.

## Interpretation and remaining work

Review Eavail-dependent changes in both unit and production weighting, especially around the selection boundary. Compare increased/zero/unchanged groups in lepton kinematics, true energy, target, species and multiplicity. Inspect the raw hadron factors and event combination for the events driving the gain, including whether a large raw factor actually contributes after the tracking threshold and slot caps. Do not multiply all raw factors naively or interpret the combination variants as validated corrections.

Fates are inferred from tuple topology/kinematics, not stored true RescatterCode. The reco denominator includes upstream tuple restrictions. No change in a reconstructed shape alone establishes which physics model is correct. Keep inclusive truth results distinct from selected reco results and from full-production-weighted histogram results.

After inspecting these outputs, prepare a joint factual update for Rik and Kevin: exact selection, no explicit TKI imbalance cut, inclusive target and multiplicity dependence, Eavail shape with its cut removed, and the contribution of large event/hadron factors. Hold the response until that analysis is complete. No email is sent by any script.

Local validation: four tests cover the exact cut omission, retained Pt and inverse requirements, grouping, and individual-factor recombination. Syntax checks pass. The plotting pipeline is checked on a synthetic export. A real ROOT/MAT execution on the GPVM remains necessary; synthetic checks are not physics results.
