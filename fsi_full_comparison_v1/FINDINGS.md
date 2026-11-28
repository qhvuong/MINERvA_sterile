# Full FSI implementation comparison and selection test

Review date: 27 November 2026. Based on the uploaded `fsi_source_snapshot_v1.zip` (100 collected files, 64 unavailable explicit paths). Findings describe the collected working areas, not verified publication production binaries or submission environments.

## Main result

The complete standard `weight_fsi` calculation is the same in Quinn's MAT-MINERvA, Dan's V22 area, Tejin's Dan V21 area, and Tejin's MAT area. The material differences are the caller's interaction scope and tracking-threshold setting. QE-only is therefore a useful historical implementation comparison; it is not a newly validated DIS correction or proof of the official tune definition.

| Collected caller | Interaction scope | Proton tracking threshold | Evidence limit |
|---|---|---|---|
| Quinn V4.3.1 | All types, standard elastic configuration 1 | Enabled: skip protons with KE below 125 MeV | Current Python method and installed wrapper |
| Tejin/Dan V21 standard path | QE only when `DOELASTICFSIQE` exists | Off: directly constructed calculator, no enabling call in collected paths | Script defines an elastic option; actual historical execution not established |
| Dan V22 standard path | QE and non-QE controlled by separate environment flags | Off on the direct CCQENuUtils path | Which flags were set for the paper is unknown |
| Tejin V22 analysis paths | Separate QE/non-QE flags | Direct construction shown; corresponding calculator directories missing | Cannot prove their complete linked implementation |
| Cai polynomial path | Hard QE-only guard | Separate classifier/energy rules | Not interchangeable with standard configuration 1 |

The collected later scripts map `--elasticfsi` to `DOELASTICFSIQE`. No script setting `DOELASTICFSINOTQE` was found in the collected files. This does not exclude an externally inherited setting. These flags test environment-variable existence, so setting a flag to the string `0` still enables it.

## Complete-file comparison

The standard C++ source from `PlotUtils::fate_code::fate_code()` to the end is byte-identical across all four complete versions. Remaining differences are include paths and a deprecated C++ comparator base class; the comparator operation is unchanged. This includes fate reconstruction, binding energies, kinetic-energy parameterizations, daughter checks, event combination, 0.70 and 1.03 factors, slot caps, absorption calculation, and entry cache.

The full comparison contains 47 file pairs, 29 byte differences, and zero differences in corresponding numeric coefficient arrays. See `full_file_comparison.json`, `coefficient_differences.json`, and the complete unified diffs. Header duplicates are included in those counts. `source_landmarks.json` records call-site evidence.

The standard calculator constructor disables the tracking threshold. Quinn's `GetFSIWeight` wrapper explicitly enables it; the collected direct legacy construction/weight paths do not. Do not confuse a threshold-enabled CVUniverse wrapper installed in a legacy area with the direct calculator actually called by CCQENuUtils.

Standard configuration 2 is not a usable alternative in these files: `fElasticWeight2` is reset to unity and never assigned an event result. Separately, wrapper `GetFSIWeight(2)` means absorption; these two interfaces have different meanings.

The cache keys only on entry, not the particle inputs. Legacy calls use event ID, while Quinn's wrapper uses entry. This merits runtime care across chains, but no stale-cache event has been demonstrated here.

## Numerical checks

The four complete standard calculators were compiled locally with minimal ROOT scalar/TMath/unused ChainWrapper shims, preserving the calculation bodies. This checks numerical algorithms, not the GPVM ROOT binary, loaded-library provenance, or runtime cache use. A fresh calculator was used for each replayed event.

- 5,251,050 scalar scan points: maximum difference between versions exactly zero.
- 12,905 saved carbon QE/DIS events containing a pre-FSI neutron: maximum event-weight difference exactly zero when settings match.
- Replayed Quinn threshold-enabled weights match the uploaded installed weights exactly.
- Turning the threshold off changes one DIS event in this restricted RHC export. This is not a result for inclusive FHC, where QE protons can be affected directly.

The restricted replay contains 7,302 DIS and 5,603 QE events; it is not the full truth cohort or the reconstructed selection. DIS unit-weight mean elastic factor is 1.330819 with threshold enabled, and QE is 1.009343. These must not replace the earlier inclusive truth numbers (16,466 DIS events; unit mean 1.276456 and generator/flux mean 1.281733).

A synthetic single-proton carbon QE example makes the threshold distinction explicit: a 50 MeV no-scattering proton receives 4.115670 with the threshold disabled and unity with it enabled. An elastic proton at that energy receives zero versus unity. At 125.001 MeV the two settings agree. Thus limiting Quinn's current wrapper to QE does not exactly reproduce the shown legacy settings.

Files: `replay/replay_summary.json`, `replay/event_replay.csv`, `replay/threshold_synthetic.csv`, and `replay_standard.py`.

## Cai implementation: separate prescription and control-flow concerns

The complete collected Cai calculation is also shared across the available versions, apart from includes/header compatibility. The available Dan/Tejin V21 `genie_particle` helpers agree. It should not be used as an independent standard-calculator cross-check without accounting for these differences:

1. `getWeightPoly` returns unity outside QE and for hydrogen. Its defaults request final-state protons and neutrino mode, with configuration 2. Collected callers construct it with an empty filename and no observed setters; RHC adaptation is not established.
2. Its classifier uses energy and angle consistency and a 5 MeV elastic energy window. The standard classifier does not have the same complete rules. It selects the last matching particles, and a count check uses `&&` rather than `||`.
3. The default particle helper leaves kinetic energy uninitialized; a read occurs before validating that the requested particle was found. Missing-particle cases were not executed in numerical tests.
4. Configuration 4 is nested inside an outer configuration-1-or-2 branch and returns unity. Configuration 1 removes elastic events above threshold but leaves the no-scattering branch at unity. These control flows were confirmed by scalar replay.
5. Configuration 2 selects the `w2` tables and assigns the returned weight to its no-scattering mode; it is not standard configuration 1.
6. Missing braces make some antineutrino coefficient-pointer assignments unconditional in the relevant branch.
7. Its polynomial-switch helper clamps a by-value energy argument, while evaluation uses the caller's original energy; the standard calculation clamps the evaluation energy itself.

For carbon/proton/no-scattering at KE 0.05 GeV, default Cai configuration 2 gives 1.788619 versus standard configuration 1 at 4.115670; at 0.5 GeV, 1.455299 versus 1.372265. These are scalar comparisons, not full Cai event-classifier validation. `replay_cai_scalar.py` extracts the exact scalar bodies with minimal stubs; it does not run ROOT histogram interfaces or particle classification. See `cai_scalar/summary.json` and `cai_scalar/cai_scalar_grid.csv`.

These observations do not establish that Dan's paper used the Cai route. We should ask for the exact production executable/commit and environment flags before attributing any effect to the publication.

## Is QE-only physically defensible?

As a diagnostic alternative, yes. Section II.H of https://arxiv.org/abs/1906.10576 motivates the approximate elastic-to-no-FSI weighting in the single-initial-nucleon CCQE setting. Together with the explicit QE guard in the historical caller, this supplies a reason to test QE-only.

It does not establish that DIS is free from the underlying generator problem, that leaving DIS untouched is the physically correct final prediction, or that an inclusive FSI change must conserve a selected yield. The DIS enhancement is real for the current prescription; a validated DIS target still requires a suitable corrected-generator reference or additional guidance. We should not tune a replacement weight solely to force a total back to one.

## Controlled runs through the actual selection

`run_scope_selection.py` runs the repository's real `selection/eventSelection.py`. It temporarily replaces only the V4.3.1 method in memory and restores it on exit. Production source files and libraries are not edited. All variants start from the exact current V4.3.0 baseline, preserving its other tune components and detector corrections.

| Scope | Weight |
|---|---|
| `none` | V4.3.0 baseline |
| `all` | Baseline times current wrapper elastic factor, all types |
| `qe_only` | Baseline times current wrapper elastic factor for QE only |
| `qe_only_legacy_threshold` | QE only, direct standard calculator with threshold disabled |

The last scope reproduces the shown legacy FSI settings, not the entire historical tune or publication production. Absorption is not added by any scope.

Six local tests pass, including scope invariants and a fake-ROOT integration test that executes a temporary selection and verifies source files are unchanged. A real ROOT selection run has not been performed here and must be checked on the GPVM.

From the analysis repository root, after extracting this archive, keep the current RHC configuration and exactly V4.3.1 active, then run:

```bash
mkdir -p /exp/minerva/data/users/qvuong/fsi_studies
for scope in none all qe_only qe_only_legacy_threshold; do
  python -u fsi_full_comparison_v1/run_scope_selection.py \
    --fsi-scope "$scope" \
    --fsi-audit "/exp/minerva/data/users/qvuong/fsi_studies/me5A_scope_${scope}_v1.json" \
    --fsi-expected-pdg -14 \
    --playlist me5A_p8 --ntuple_tag MAD --mc_only \
    --exclude-universes all --count 0 1 \
    --selection_tag "fsiScope_${scope}_v1" || break
done
```

The launcher requires a new audit path and an explicit output tag, verifies the original V4.3.1 method before patching, and rejects the wrong active analysis PDG. The `all` output should reproduce the ordinary current selection on the same input file. Run CV only initially. Audit counters count weight evaluations, not unique selected events.

For FHC, first activate the actual FHC analysis configuration; then change the expected PDG to +14, playlist to me1A_p8, and use distinct audit/output names. Changing only the playlist is insufficient.

Compare selected per-interaction yields and shapes with identical input, cuts, POT and plotting normalization. Verify event counts are identical across policies; weighting cannot change deterministic selection membership. Non-QE bins/events must agree between `none` and both QE-only alternatives. QE must agree between `all` and `qe_only`. Any difference between the two QE-only policies then isolates the proton-threshold setting. Keep the full MC selection, including its backgrounds; the saved right-sign neutron cohort is not a substitute.

## Reproducibility and remaining limits

The archive includes complete diffs, replay results, test scripts, the selection launcher, and the original collection manifest/provenance. Compiled replay libraries are omitted; the scripts rebuild them. The original source snapshot is retained separately by the user. Replay input JSON exports are separate earlier study inputs; see script arguments for regeneration paths. No production area was changed.

Still needed for publication-level attribution: Dan's exact production flags and binary/library versions, the missing Tejin V22 calculator sources, and a validated DIS reference. None of those gaps prevents the four controlled selection tests above.
