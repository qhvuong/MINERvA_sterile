# FSI validation studies

Run scripts from the analysis repository root with the intended config active.

- selection/: original event, balance, position and lineage diagnostics
- tools/: shared diagnostic helpers
- tests/: shared helper tests
- eavail/: Eavail-cut removal and weight-group study
- inclusive/: inclusive-in-tuple DIS balance
- comparison/: FSI scope and calculator replay studies
- source_review/: collect and compare external implementations

Keep results outside the checkout or in studies/fsi/results/.
The entire studies/ directory is excluded from new production grid tarballs.
Existing tarballs are unchanged; use a new tarball path/tag.

Example:
python studies/fsi/eavail/run_eavail_study.py [existing study arguments]

Tests:
python -m unittest discover -s studies/fsi -p 'test_*.py' -v

Old copied snapshots/results were removed; regenerate them when needed.
Explicit input/output paths are recommended for source replay scripts.
