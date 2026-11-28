# FSI validation studies

Keep the reusable source here; keep generated results outside the analysis
checkout (for example, /exp/minerva/data/users/qvuong/fsi_studies) or in the
ignored studies/fsi/results directory.

The production grid tarball excludes the entire studies/ directory and legacy top-level
fsi_* bundles. Do not move these helpers back into production tools/.
Production tune and event-weight logic are unchanged by this cleanup.

## Layout

- selection/: original event, weight-pair, probability, position and lineage studies.
- tools/: shared diagnostic accounting and source instrumentation.
- inclusive/: inclusive-in-tuple DIS balance exporter.
- eavail/: all-other-cuts Eavail shape exporter and plotting.
- comparison/: process-local FSI scope launcher and numerical calculator replays.
- source_review/: collect fresh external sources and compare them.
- tests/: shared diagnostic unit tests.
- audit_me_fsi.py: standalone ME audit.

Run commands from the analysis repository root with the intended beam/selection
configuration active. Direct scripts resolve the repository root; production
imports still use the existing tools/ and config/ packages.

## Current studies

```bash
python -u studies/fsi/inclusive/run_inclusive_dis.py \
  --inclusive-tree truth --inclusive-expected-pdg -14 \
  --inclusive-output /exp/minerva/data/users/qvuong/fsi_studies/me5A_inclusive_truth_v2 \
  --playlist me5A_p8 --ntuple_tag MAD --mc_only \
  --exclude-universes all --count 0 1

python -u studies/fsi/eavail/run_eavail_study.py \
  --shape-expected-pdg -14 \
  --shape-output /exp/minerva/data/users/qvuong/fsi_studies/me5A_eavail_v2 \
  --playlist me5A_p8 --ntuple_tag MAD --mc_only \
  --exclude-universes all --count 0 1

python studies/fsi/eavail/plot_eavail.py /path/to/exported/results
```

The Eavail study drops only Eavail and retains every other signal cut, including
Pt. It exports event groups and individual hadron factors. The inclusive study
counts every DIS entry in the chosen saved tree before analysis restrictions.
Neither script removes upstream tuple filters. Output directories must be new.
Activate the actual FHC configuration before using +14 and an FHC playlist.

The scope launcher is diagnostic: it verifies the original all-types V431
method before applying an in-memory policy override. If the production method
has since changed to QE-only, review/update that diagnostic guard first;
do not alter production merely to run the old comparison.

## Source review and replays

Old copied source snapshots, coefficient tables, comparison results and archive
bundles are removed from the current tree. Previous committed copies remain in
Git history. Collect a fresh snapshot before running a source comparison:

```bash
python studies/fsi/source_review/collect_fsi_sources.py --analysis-dir "$PWD"
python studies/fsi/source_review/compare_fsi_sources.py studies/fsi/results/source_snapshot
python studies/fsi/comparison/replay_standard.py --records /path/to/generator_records.jsonl.gz
python studies/fsi/comparison/replay_cai_scalar.py
```

Scalar replays need a C++ compiler; they use ROOT shims and are not end-to-end
ROOT/MAT validation. Only rerun collected external sources you intend to inspect.

## Tests and grid packaging

```bash
python -m unittest discover -s studies/fsi -p 'test_*.py' -v
```

Numerical helpers and launcher tests can run without ROOT. The optional original
source fixture check skips if its source fixture is absent. ROOT/MAT event loops
must be checked on the GPVM.

selection/gridSelection.py excludes the whole studies/ directory using a path-scoped tar rule, rather than excluding
all *.root or *.json files; production resource files elsewhere in the release
are preserved. Already-created shared tarballs are reused, so use a new tarball
path/tag to get the cleaned payload.

This Git cleanup removes tracked study outputs and copied snapshots. Untracked
GPVM files are not deleted by a pull; old top-level fsi_* directories left by
previous extractions are nevertheless excluded from future grid archives.
