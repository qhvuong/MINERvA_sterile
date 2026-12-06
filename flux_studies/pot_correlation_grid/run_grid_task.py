"""One matched baseline/fixed pair per grid process, failing on any error."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


def run(command, log):
    print('Running:', ' '.join(str(x) for x in command), flush=True)
    print('Log:', log, flush=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1')
    with log.open('x') as stream:
        result = subprocess.run([str(x) for x in command], stdout=stream,
                                stderr=subprocess.STDOUT, env=env)
    if result.returncode:
        print(log.read_text()[-12000:], file=sys.stderr, flush=True)
        raise RuntimeError(f'Process failed with status {result.returncode}; see {log}')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--manifest', type=Path, required=True)
    ap.add_argument('--task-index', type=int, required=True)
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--logs', type=Path, required=True)
    a = ap.parse_args()
    manifest = json.loads(a.manifest.read_text())
    root = a.manifest.resolve().parent
    task = manifest['tasks'][a.task_index]
    for rel, expected in manifest['sha256'].items():
        if hashlib.sha256((root/rel).read_bytes()).hexdigest() != expected:
            raise RuntimeError('Bundle file hash mismatch: ' + rel)
    tag = task['playlist'] + '_' + task['species']
    a.output.mkdir(parents=True, exist_ok=True)
    a.logs.mkdir(parents=True, exist_ok=True)
    common = [sys.executable, '-u', root/'code/compute_flux_pot_fixed.py',
              '--'+task['beam'], '--nu_flavor', task['flavor'],
              '--nu_helicity', str(task['helicity']),
              '--filelist', root/task['filelist'], '--use_meta_tree',
              '--calc_errors', '--n_universes', '1000',
              '--beam_universe_offset', str(task['offset']),
              '--source-pot-csv', root/task['source_csv'],
              '--common-me-pot-csv', root/task['target_csv'],
              '--source-pot-response', str(task['source_response']),
              '--target-pot-response', str(task['target_response'])]
    if task['response_file']:
        common += ['--beamfocus_response_file', root/task['response_file']]
    if task.get('flat_file'):
        common += ['--flat_beamfocus_csv', root/task['flat_file']]
    baseline = a.output/(tag+'_baseline.root')
    fixed = a.output/(tag+'.root')
    run(common+['--pot-test-baseline', '--output_file', baseline],
        a.logs/(tag+'_baseline.log'))
    run(common+['--output_file', fixed], a.logs/(tag+'_fixed.log'))
    run([sys.executable, '-u', root/'code/validate_fixed_output.py',
         '--original', baseline, '--fixed', fixed,
         '--report', a.output/(tag+'_validation.json')],
        a.logs/(tag+'_validation.log'))
    # Stage the portable plan/hash provenance alongside the ROOT outputs.
    with (a.output/(tag+'_task.json')).open('x') as stream:
        json.dump(dict(task=task, bundle_sha256=manifest['sha256']), stream, indent=2)
        stream.write('\n')
    print('PASS:', tag, flush=True)


if __name__ == '__main__':
    main()
