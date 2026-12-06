# Isolated POT-correlation test candidate

This kit does not install over production files, change Git branches, submit
grid jobs, or write to Ryan's area. Unpack under `$CCNUEROOT/studies`.

It starts from Quinn's three reviewed files in
`ryan_flux_source_review_20261203.zip`, rather than inheriting Ryan's unrelated
BigGENIE POT-counting changes. Source hashes and a complete diff are included.

## Correction

For output universe `u`, source universe `s=(u+offset)%N`, source pulls `z`,
and the common ME pulls `t`:

```
source_POT[s] = 1 + source_response * z[s]
target_POT[u] = 1 + target_response * t[u]
new_BeamFocus[u,E] = original_BeamFocus[s,E] * target_POT[u]/source_POT[s]
new_Flux[u,E] = original_PPFX[u,E] * new_BeamFocus[u,E]
```

The correction is not a ratio of Gaussian pulls. The target column is always
the exact `POTcounting` column from the specified ME CSV. The source column
is `POT` for native LE and regenerated LE right-sign electron sources, and
`POTcounting` for native ME and ME-derived flat LE wrong-sign sources.
All universes must be present exactly once and all factors must be finite
and positive. Signed preexisting PPFX variations are preserved.

Offsets are unchanged: LE FHC=509, LE RHC=811, ME FHC=0, ME RHC=677.
Identical ME source/target tables with offset zero give exactly unit correction.

The test launcher explicitly supplies source_response=target_response=0.02.
The LE coefficient is verified from saved responses/POT and the supplied LE
generator uses the linear product above. The ME coefficient is supported by
the supplied FluxAna 2% uncertainty code. **The original native ME calculator's
precise factor convention is not independently established by the available
source snapshot.** This is a test candidate; do not treat algebraic closure as
that independent verification. Coefficients are explicit CLI inputs, not
silently inferred from CSV column values.

## Scope

The candidate supports native LE/ME tuple BeamFocus and the existing shared
LE right-sign electron response file. In response mode it requires the saved
responses/POT histogram to agree with the requested constant coefficient.
The flat LE wrong-sign mode uses the ME POT table as its source. The reviewed
make_flat_beamfocus_weights.py averages native ME tuple universe u without
permuting it, and merge_flat_beamfocus_accumulators.py sums raw accumulators
before dividing. Thus flat CSV index u retains native ME POT index u. The
existing LE offset is applied at lookup, followed by target_ME[u]/source_ME[s].
The exact flat CSV path/hash/column is retained in the ROOT audit metadata.

The C++ class/library has a separate name, `POTFixedFluxCalculatorLoop`.
PyROOT compiles it locally with ACLiC into `build_pot_fixed` on each process start (forced recompilation), using
your existing configured ROOT/PlotUtils environment. The installed
`libFluxLoop.so` is not loaded by this candidate. ROOT compilation must be
tested on GPVM; ROOT is unavailable in the authoring environment.

## First test: one LE1 numu file

Run in a normal configured analysis shell:

```bash
python -m unittest discover -s flux_studies/pot_correlation_fix -p 'test_*.py' -v
bash flux_studies/pot_correlation_fix/run_le_numu_test.sh \
  /exp/minerva/data/users/qvuong/flux_studies/pot_correlation_1file_v1 LE1 1
```

The launcher selects the first non-comment entry from
`file_option/playlist_mcle1p8.txt` and writes an explicit subset file list in
OUTPUT_DIRECTORY. BOTH runs use that same one-file list and its Meta POT:

1. Baseline: original shifted BeamFocus with unit replacement factors.
2. Fixed: common ME POT factor replacing the original shifted source factor.

Both retain 1000 universes and offset 509. They use the same isolated event
loop, input order, cuts, geometry, and exposure. This is a matched test of the
POT change; it is not an independent reproduction of the installed old binary.
There is no comparison to an unmatched full-statistics reference.
The validator also checks matching input-file-list hashes and settings.

Output files are LE1_numu_baseline.root, LE1_numu_POTfixed.root and
LE1_validation.json. Existing output files are refused. Use a fresh directory
for each test. The third launcher argument is the number of input files;
it defaults to 1. After the small test passes, pass `all` with a fresh directory
to run the complete playlist. LE13C is also supported.

The validator checks all bins including under/overflow, all 1000 universes,
and all six eventcount/rate/flux histograms:

* Identical CV contents and CV statistical errors.
* Identical energy binning and error-band CV contents.
* Unchanged PPFX universes.
* BeamFocus and combined Flux universe contents AND statistical errors equal
  to their original values times the independently reconstructed correction.
* Saved correction provenance matches the CSV hashes and recomputed factors.

It reports the old/new integrated Flux uncertainty using
`CalcCovMx(False,False)` and the count of negative-integral universes.
Some negative tail bins from preexisting variations are not automatically a
failure; this code does not clip them.

If CV/PPFX closure fails, first establish matched file lists, original offsets,
geometry and code versions. Do not rescale the result to force closure.

Once the one-file LE1 test passes, the same launcher supports `LE13C` or more files.
Cross-sample covariance validation and verifying the native ME
POT factor convention remain necessary before production rollout.

## Files

* compute_flux_pot_fixed.py: isolated producer based on Quinn's snapshot.
* POTFixedFluxCalculatorLoop.cxx/.h: isolated C++ class applying the correction
  to BeamFocus and combined Flux only.
* pot_correlation.py: strict CSV loading and factor construction.
* test_pot_correlation.py: ROOT-independent factor/ordering validation.
* validate_fixed_output.py: actual original-vs-new ROOT closure checks.
* run_le_numu_test.sh: LE1/LE13C test commands, no grid submission.
* candidate_changes.diff and source_manifest.json: review/provenance.

## Branch-read correction (revision 3)

The first GPVM one-file comparison failed in unchanged PPFX. The reviewed
snapshot disabled all tuple branches in Python and did not explicitly
re-enable mc_wgt_ppfx1_Total or mc_wgt_Flux_BeamFocus in the C++ reader.
Its new weight arrays were uninitialized, and branch addresses remained
attached to temporary/deleted buffers after EventLoop returned.

The candidate now explicitly enables and checks binding for every branch
it reads, initializes buffers, rejects missing mandatory branches and binding
failures, checks GetEntry, and resets branch addresses before and after each
pass (including exceptions). BranchIOGuard.h implements the binding/reset
logic; a compiled C++ test exercises disabled branches, stale addresses,
missing branches and type/binding failures using a stand-in chain. Actual
ROOT behavior still requires the matched GPVM test. This finding alone
does not establish which historical production outputs were affected.

The separate ACLiC library is forcibly rebuilt in each test process so that
an older compiled test library cannot be reused. Rerun BOTH baseline and
fixed in a fresh directory, such as pot_correlation_1file_v2. Keep the old
failed outputs for diagnosis; do not compare new output against those files.

## Histogram ownership (revision 4)

The revised one-file GPVM run completed both loops and closed both output
files, then crashed during interpreter shutdown inside MnvH1D destruction
and input TFile cleanup. This points to histogram ownership, not a completed
validation result. The candidate now calls TH1.AddDirectory(False) before
creating histograms, so generated histograms are not registered with the
open input cross-section file. The borrowed input cross-section graph is
explicitly left owned by that input file. Runtime cleanup remains to be
verified on GPVM. Do not ignore nonzero producer exit status in production.

Since the revision-3 files were closed before that crash, try the standalone
validator on those existing files first; no regeneration is needed simply
to test their persisted contents.

## Flat LE support (revision 5)

Code references read from qhvuong/MINERvA_sterile main:

* flux_studies/independent_studies/make_flat_beamfocus_weights.py,
  SHA 34d15057cfc09ec5efa622ade2215aa7a7de3274.
  W_species[u] = sum_event(CV * decoded_BeamFocus[u]/beam_CV) / sum_event(CV).
  There is no source-index permutation or beam-universe-offset option.
* flux_studies/independent_studies/merge_flat_beamfocus_accumulators.py,
  SHA 923e47edea50343e6e8359fd437094df9335fa6c.
  It sums cv_sums and universe_sums, preserving the same universe index, then
  divides. It does not average normalized per-file CSVs.

A common positive POT factor can be taken outside this weighted average.
The correct divisor is therefore the native ME factor at the shifted LE
lookup index, not the LE pull table. Neither flat CSV nor its non-POT average
is regenerated or modified. Grid pilots must validate this newly enabled
path before rollout. The evidence establishes the reviewed generator's
index convention; archived generator/input provenance and precise native ME
response-model verification remain separate from algebraic closure.
