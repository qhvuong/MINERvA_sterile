# Dan / Tejin / Quinn: full FSI implementation comparison

This is an implementation audit in progress, not a recommendation to change the nominal tune. Complete remote source files are still required. The collector replaces repeated grep exchanges with one targeted source archive.

## What has actually been established

| Layer | Quinn current analysis | Tejin older Dan-linked v21 checkout | Later Tejin/Dan v22 snippets |
|---|---|---|---|
| CV elastic scope | V431 calls V430 then multiplies GetFSIWeight(1) for all interaction types | Standard CV call restricted to mc_intType==1; separate Cai call also returns unity for non-QE inside getWeightPoly | QE/non-QE controlled separately through environment-variable presence |
| Standard calculator configuration | GetElasticWeight(1) | fsi_config=1 | fsi_config=1 |
| Cai configuration | Not used by current V431 method | Must read actual header/constructor and complete dispatcher | Not shown active |
| Submission option | Python tune flags in SystematicsUniverse | CVElastic option maps --elasticfsi to DOELASTICFSIQE | Inspected submit snippets also map --elasticfsi to DOELASTICFSIQE |
| Non-QE enablement in published production | Enabled by the shown current V431 implementation | Not established for publication; inspected standard and polynomial-Cai routes leave DIS unchanged | Requires DOELASTICFSINOTQE in the relevant runtime environment |
| Tracking threshold | GetFSIWeight wrapper explicitly calls UseTrackingThreshold | Must inspect complete constructor and all setters; absence from a snippet is insufficient | Must inspect complete source |
| Cache entry key | Wrapper uses m_entry | Inspected standard analysis wrapper passes eventID | Inspected wrappers pass eventID |
| Which source/binary produced paper | User's diagnostic source clone was numerically checked against installed calculator | Unknown | Unknown |

Environment switches in the inspected legacy code check getenv()!=NULL. Setting a variable to the string "0" still enables it. Only the actual process environment or reliable production configuration/log establishes the switch state. A named configuration dictionary entry does not prove that it was executed.

## Numerical comparison already possible

The complete Cai header pasted from Tejin's HydrogenAnalysisMAT was compared to the user's supplied current weight_fsi.cxx. The carbon low/mid/high coefficient arrays are numerically identical for both the proton and the neutron/antineutrino tables: 6 of 6 arrays match. Of 42 corresponding arrays across seven nuclei, 30 match exactly. Twelve proton arrays for oxygen/argon/iron/lead differ; some differences may be precision or later retuning. Coefficient differences alone do not quantify their evaluated weight effects.

The known header is from Tejin's MAT area, not yet the old Dan-linked Cai header. The archive must establish those versions too. This comparison does not prove equality of the functions that select, evaluate or combine the arrays.

The supplied old Dan-linked Cai source shows a low-energy guard at binding energy +10 MeV. The user's current source uses +5 MeV. On carbon, with its 25 MeV binding offset, those guards correspond to 35 and 30 MeV. Exact boundary inequalities and other topology/tracking selections still require a full paired comparison.

The numeric configuration namespaces differ. The user's revised calculator documents config1 as elastic-to-no-FSI and config2 as elastic-to-other-FSI. The supplied Cai header labels config2 as elastic-to-no-FSI and config4 as elastic-to-other-FSI. Thus comparing bare configuration numbers across classes is not meaningful.

## Complete review required after source collection

1. Provenance and active analysis: identify source checkout, includes, launch configuration and loaded binary; distinguish old/backup code from production. Read build dependency evidence and check whether header paths point to another release. Source checkout identity alone does not prove the loaded library.
2. Initialization: all constructor defaults, beam-mode and particle choices, QE/RES flags, setters, target/charm eligibility and tracking threshold.
3. Fate reconstruction: which statuses/species enter, FD/LD/mother handling, nuclear binding offsets, energy tolerance, any momentum/direction tests, multiple daughters and malformed records. Compare helpers such as genie_particle in full.
4. Scalar weights: units, nucleus selection, proton/neutron dispatch, all coefficient arrays, polynomial order and evaluation, low/high breakpoints, clipping/extrapolation and sentinel values. Numerically evaluate both versions at boundaries and on a dense KE grid, including carbon protons/neutrons and pions where supported.
5. Event combination: sorting, slot allocation, whether unusable weights occupy slots, zero/one/two/three/four-plus contributors, products, 0.70 damping, 1.03 boost and resonance modifiers. A single-hadron calculator and a multi-hadron calculator cannot be equated from one common polynomial.
6. State/caching: Reset, last-entry keys, entry reuse across files/universes, truth vs reco calls and repeated elastic/absorption calls in the same event.
7. Integration: elasticity versus absorption flags, multiplicative application, scope restrictions, duplicate weighting, any systematic universes, and the actual constants/flags used in production.
8. Numerical replay: once callable full implementations and necessary dependencies are available, evaluate the same saved generator records through each, first without changing the analysis-level interaction restriction and then with the restriction held common. Separate calculator differences from scope differences. If historical code cannot process a topology or depends on missing histogram files, report that unsupported case explicitly.

The automated comparator produces complete unified diffs, exact file hashes and corresponding same-name array differences. Those outputs support this review; they are not a substitute for the numerical replay or manual control-flow comparison. Older and newer array names may need an explicit documented mapping.

## Does QE-only make sense?

It is a defensible comparison prescription. The older inspected implementation explicitly uses it. Independently, Harewood–Gran Section II.H says the elastic-to-no-FSI workaround can be applied to CCQE, motivates the one-primary-nucleon case, and calls for energy-dependent weights for softer nucleons. This is evidence for the scope of that approximation, not a claim that non-QE interactions have no elastic-FSI bug or a validation of every modern tune's settings.

Sources: https://arxiv.org/pdf/1906.10576 (Section II.H, printed page20 / PDF page20); current user's header/source and pasted legacy snippets. The paper discusses examples and approximations; it does not establish that a selected DIS rate must integrate to unity.

## Selection test, after implementation comparison

Keep the existing cuts, flux, detector corrections, other generator weights, event sample, binning and POT treatment fixed. Use the exact same selected events to evaluate these three prescriptions:

- B: current GetStandardWeightV4p3p0().
- B times elastic for mc_intType==1, otherwise B: QE-only scope using the current installed calculator.
- B times elastic for all types: current V431 scope.

This first isolates scope. A second comparison can use the historical calculator if the full comparison finds relevant differences. Restricting the current calculator to QE is not automatically an exact reproduction of Tejin's older prescription.

Check full selected MC including backgrounds, truth-class/genie-type breakdowns, cutflow and under/overflow; preserve event identity. Plot EN4, lepton energy, available energy, lepton angle and transverse momentum, plus truth denominators/selected efficiencies if used downstream. Expected invariants: non-QE events equal B under QE-only; QE events equal all-type correction; DIS changes disappear under QE-only by construction. Those identities are software checks, not physical validation. Data/MC agreement can quantify analysis impact but cannot by itself choose the correct scope. Background tuning or oscillation fits should not be used to select the prescription.

No production files have been changed and no GPVM selection run is claimed in this package. The implementation comparison should be completed before launching the requested fresh selection test.

## Collect the missing full source once

From the user's CC-NuE-XSec directory after extracting this package:

```bash
python fsi_implementation_review/collect_fsi_sources.py \
  --analysis-dir "$PWD" \
  --output fsi_source_snapshot_v1
```

Return fsi_source_snapshot_v1.zip. This contains only targeted source/configuration/dependency evidence, with resolved paths, SHA-256 hashes and a manifest of unavailable files. It does not copy event data, ROOT files, credentials or binaries, and it does not source other users' environments.

Optionally generate full diffs on the GPVM:

```bash
python fsi_implementation_review/compare_fsi_sources.py \
  fsi_source_snapshot_v1 --output fsi_source_comparison_v1
```
