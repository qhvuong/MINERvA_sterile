#!/usr/bin/env python3
"""Archive unmodified, unreferenced legacy copies; preserve analysis/runtime data.

Default: report only. Use --apply to move the listed files and Python caches to
a new archive outside the checkout. No Git staging, commits, or submissions.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


# Explicit inventory-based candidates. Author suffixes alone are not evidence
# that a script is obsolete: *_ryan.py and *_quinn.py are deliberately retained.
CANDIDATES = (
    'cleanup_workdir.sh',
    'make_combine_cmds_OLD.py', 'submitFHC_OLD.sh', 'submitRHC_OLD.sh',
    'background_fit/backgroundFit_CCnue_legacy.py',
    'oscillations/fitData_legacy.py',
    'oscillations/fitData_normalizedFluxPrior_legacy.py',
    'oscillations/stitch_legacy.py',
    'oscillations/studies/audit_cv_fine_binning.py.bak',
    'oscillations/studies/lambda_scan_asimov_OLD.py',
    'oscillations/studies/plot_lambda_nprof_scan_OLD.py',
    'oscillations/studies/plot_lambda_nprof_scan_legacy.py',
    'selection/eventSelection_cp.py', 'selection/gridSelection_cp.py',
    'tools/Fitters_OLD.py', 'xsec/Backup_getXSection.py',
    'selection/remove.sh', 'studies/log',
    'flux_studies/check_historical_beamfocus_cv.py',
)
PROTECTED = {
    '.git', 'py3env', 'grid_wrappers', 'custom_plotutils',
    'custom_mhrwKineRenorm', 'file_option', 'opt',
    'CVUniversePythonBinding', 'build',
}
SOURCE_SUFFIXES = {'.py','.sh','.json','.c','.cc','.cpp','.cxx','.h','.hpp','.C'}


def git(repo, *args):
    return subprocess.check_output(['git', '-C', str(repo), *args])


def changed_paths(repo):
    records = git(repo, 'status', '--porcelain=v1', '-z', '--untracked-files=all').split(b'\0')
    result = set()
    i = 0
    while i < len(records):
        record = records[i]
        i += 1
        if not record:
            continue
        status = record[:2].decode()
        result.add(os.fsdecode(record[3:]))
        if 'R' in status or 'C' in status:
            if i < len(records) and records[i]:
                result.add(os.fsdecode(records[i]))
            i += 1
    return result


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reference_patterns(rel):
    p = Path(rel)
    tokens = {rel, p.name}
    if p.suffix == '.py':
        tokens.add(p.stem)
    return re.compile(r'(?<![A-Za-z0-9_])(?:' + '|'.join(
        re.escape(s) for s in sorted(tokens, key=len, reverse=True)) + r')(?![A-Za-z0-9_])')


def inventory(repo):
    changed = changed_paths(repo)
    tracked = set(os.fsdecode(x) for x in git(repo, 'ls-files', '-z').split(b'\0') if x)
    candidates = set()
    skipped = {}
    for rel in CANDIDATES:
        p = repo/rel
        if not p.is_file() or p.is_symlink():
            continue
        if rel not in tracked:
            skipped[rel] = 'Not tracked; retain for review'
        elif rel in changed:
            skipped[rel] = 'Has staged or unstaged changes'
        elif rel == 'flux_studies/check_historical_beamfocus_cv.py' and p.stat().st_size:
            skipped[rel] = 'Placeholder now contains code'
        else:
            candidates.add(rel)
    patterns = {rel:reference_patterns(rel) for rel in candidates}
    references = {rel:[] for rel in candidates}
    caches = []
    self_path = Path(__file__).resolve()
    for current, dirs, files in os.walk(repo, followlinks=False):
        current = Path(current)
        kept = []
        for name in sorted(dirs):
            p = current/name
            if name in PROTECTED or p.is_symlink():
                continue
            if name == '__pycache__':
                # Even generated caches are preserved, not deleted. Leave any
                # tracked cache file alone for separate Git review.
                rel = p.relative_to(repo).as_posix()
                if not any(t.startswith(rel+'/') for t in tracked):
                    caches.append(rel)
            else:
                kept.append(name)
        dirs[:] = kept
        for name in sorted(files):
            p = current/name
            if p.is_symlink() or p.resolve() == self_path:
                continue
            if p.suffix not in SOURCE_SUFFIXES and name not in ('Makefile','CMakeLists.txt'):
                continue
            try:
                text = p.read_text()
            except UnicodeDecodeError:
                continue
            caller = p.relative_to(repo).as_posix()
            for target, pattern in patterns.items():
                if caller == target:
                    continue
                for line, value in enumerate(text.splitlines(), 1):
                    if pattern.search(value):
                        references[target].append(dict(path=caller, line=line))
    # A retained caller protects its target; propagate through legacy chains.
    retained = set()
    while True:
        new = {target for target in candidates if any(
            r['path'] not in candidates or r['path'] in retained
            for r in references[target])}
        if new <= retained:
            break
        retained |= new
    for rel in retained:
        skipped[rel] = 'Referenced by retained source/configuration'
    archive = sorted(candidates-retained)
    return dict(archive_files=[dict(path=rel, sha256=digest(repo/rel),
                                    bytes=(repo/rel).stat().st_size) for rel in archive],
                archive_caches=sorted(caches), retained=skipped,
                references={rel:references[rel] for rel in sorted(retained)},
                limitation='Literal references and Git status are checked. External/manual workflows and dynamically constructed paths are not proven unused; all moved files remain recoverable in the archive and Git history.')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--repo', type=Path, required=True)
    ap.add_argument('--archive-dir', type=Path, required=True)
    ap.add_argument('--apply', action='store_true')
    a = ap.parse_args()
    repo = a.repo.resolve()
    top = Path(os.fsdecode(git(repo, 'rev-parse', '--show-toplevel')).strip()).resolve()
    if top != repo:
        raise ValueError('--repo must be the repository root')
    archive_root = a.archive_dir.resolve()
    if archive_root == repo or repo in archive_root.parents:
        raise ValueError('Archive must be outside the checkout')
    plan = inventory(repo)
    for row in plan['archive_files']:
        print('ARCHIVE', row['path'])
    for rel in plan['archive_caches']:
        print('CACHE  ', rel)
    for rel, reason in sorted(plan['retained'].items()):
        print('KEEP   ', rel, '-', reason)
        for ref in plan['references'].get(rel, [])[:5]:
            print('         ', ref['path']+':'+str(ref['line']))
    print('Archives:', len(plan['archive_files']), 'files;',len(plan['archive_caches']),'cache directories')
    if not a.apply:
        print('Report only. Repeat with --apply to archive the listed items.')
        return
    if not plan['archive_files'] and not plan['archive_caches']:
        print('Nothing to archive.')
        return
    # Validate all source hashes before starting moves. Existing pending changes
    # are never staged, reset, or overwritten by this helper.
    now_changed = changed_paths(repo)
    for row in plan['archive_files']:
        if row['path'] in now_changed or digest(repo/row['path']) != row['sha256']:
            raise RuntimeError('Candidate changed during inventory: '+row['path'])
    archive_root.mkdir(parents=True, exist_ok=True)
    archive = Path(tempfile.mkdtemp(prefix='analysis-workdir-', dir=archive_root))
    plan.update(repository=str(repo), head=git(repo, 'rev-parse', 'HEAD').decode().strip(),
                archive=str(archive))
    (archive/'cleanup_plan.json').write_text(json.dumps(plan,indent=2)+'\n')
    (archive/'git_status_before.txt').write_bytes(git(repo,'status','--short'))
    moved = []
    try:
        for rel in [r['path'] for r in plan['archive_files']] + plan['archive_caches']:
            target = archive/'files'/rel
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(repo/rel), str(target))
            moved.append(rel)
            (archive/'moved.json').write_text(json.dumps(moved,indent=2)+'\n')
    except Exception:
        print('Partial archive preserved at:', archive)
        raise
    print('Archived to:',archive)
    print('Runtime/calibration trees, environments, grid bundles, scientific studies,')
    print('author-suffixed variants and existing pending changes were retained.')
    print('No Git staging, commits, pushes or job operations were performed.')


if __name__ == '__main__':
    main()
