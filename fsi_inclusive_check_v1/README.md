# Inclusive DIS elastic-FSI check

Run from the CC-NuE-XSec repository root in the normal ROOT/MAT environment. Extract this directory there; no production files are edited. This is an installed-calculator diagnostic, not a replacement correction. Keep the ordinary RHC configuration active. It calls elastic configuration 1 only; absorption is not multiplied.

First run the Truth tree on the same first ME5A file:

```bash
python -u fsi_inclusive_check_v1/run_inclusive_dis.py \
  --inclusive-tree truth \
  --inclusive-expected-pdg -14 \
  --inclusive-output /exp/minerva/data/users/qvuong/fsi_studies/me5A_inclusive_DIS_truth_v1 \
  --playlist me5A_p8 --ntuple_tag MAD --mc_only \
  --exclude-universes all --count 0 1
```

Then run the reco tree for progressive acceptance accounting:

```bash
python -u fsi_inclusive_check_v1/run_inclusive_dis.py \
  --inclusive-tree reco \
  --inclusive-expected-pdg -14 \
  --inclusive-output /exp/minerva/data/users/qvuong/fsi_studies/me5A_inclusive_DIS_reco_v1 \
  --playlist me5A_p8 --ntuple_tag MAD --mc_only \
  --exclude-universes all --count 0 1
```

Output paths must be new. `--inclusive-max-entries` is available for a smoke test; do not use limited runs as full-file results. The script rejects the wrong active analysis PDG. For FHC, first change the actual analysis configuration, then use +14 and the FHC playlist/output names.

## What it measures

All DIS entries (`mc_intType == 3`), including CC/NC, all neutrino species, all targets and charm, are counted before any analysis restrictions. Every event gets a unit baseline. Both threshold-on and threshold-off standard elastic factors are measured, with the current production wrapper checked against the threshold-on direct calculator on every DIS entry.

Nested stages then require CC, the configured right-sign species, and the existing `SignalDef.IsFiducial`. The reco pass additionally applies the configured signal cuts in order, validating the final pass decision against the existing classifier. Truth and reco trees are **separate denominators**, not matched event cohorts. The truth fiducial cohort and reco cuts are not used to filter the initial inclusive row.

For each stage and policy the output reports event count, sum and mean elastic factor, positive gain `sum(max(w-1,0))`, negative loss `sum(min(w-1,0))`, zero-weight count, and the finite-sample standard error of the mean. Gain plus loss must equal the net rate change. It also splits by A/Z, incoming PDG, current, charm, contributing-hadron count, and joint strata. Splits are alternative views and must not be added together. Multiplicity is the calculator's retained contributor count, not a full final-state particle count.

No flux, other tune weights, detector weights or POT factors are applied. This first check isolates the elastic factor. A unit-weight result is not a cross-section-normalized comparison across independently generated files. The input file must be representative before extrapolating its result; increase statistics after checking the first file.

The initial denominator is inclusive **within the saved tuple**. Upstream generator and tuple-production restrictions remain possible. If the inclusive mean differs from one, inspect the target/species/current/charm strata and their statistical precision before concluding the prescription violates its intended validation conditions. Rate neutrality is an approximate validation expectation, not an enforced normalization.

## Outputs to send back

Zip both output directories. Each contains:

- `audit.json`: completion status, file list, source hash, tree size, processed count and wrapper/direct agreement.
- `summary.json`: compact stage totals.
- `balance.csv`: totals and multiplicity/target/species splits.
- `events.csv.gz`: all DIS event factors and stage membership for follow-up analysis.

No new histogram ROOT file is needed for this check. A failed audit/log should be sent before rerunning blindly. The script writes partial audit status on failure. It does not yet compute TKI or hadronic transverse-momentum observables.

## Local validation

Four accounting tests pass and both scripts compile. ROOT/MAT is unavailable in the local analysis environment, so end-to-end GPVM validation is still required. The existing study's file-chain, universe, calculator and classifier interfaces are reused.

## Reply to Rik after the result

Prepare a reply after inspecting these outputs. Include: the exact cuts (no explicit TKI imbalance cut, but lepton-pT/angle/available-energy cuts); distinguish the earlier restricted truth +28% from fully inclusive-in-tuple results; quote the selected +35% only as a one-file result; state whether gain/loss fails before selection or changes with acceptance; include multiplicity evidence. Ask whether the observed pattern falls outside the prescription's intended validation. Do not describe the old restricted truth sample as unselected inclusive DIS, or QE-only as a validated physical fix. Draft for Quinn to review; do not automatically send.
