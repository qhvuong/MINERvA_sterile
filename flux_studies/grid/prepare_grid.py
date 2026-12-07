"""Build a self-contained grid bundle and submission command. Never submits."""
import argparse
import ast
import getpass
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tarfile

from grid_plan import sample_config
from stage_plotutils_python import locate_plotutils


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def choose_files(path, count):
    files = [s.strip() for s in path.read_text().splitlines()
             if s.strip() and not s.lstrip().startswith('#')]
    if not files:
        raise ValueError('Empty file list: ' + str(path))
    if count != 'all':
        n = int(count)
        if not 1 <= n <= len(files):
            raise ValueError(f'Cannot select {n} files from {path} ({len(files)} available)')
        files = files[:n]
    # This kit intentionally does not inherit the unverified BigGENIE POT rule.
    if any('biggenie' in s.lower() for s in files):
        raise ValueError('BigGENIE inputs need a separate POT normalization review')
    return files


def tar_filter(info):
    if any(part in ('.git', '__pycache__', 'py3env') or part.startswith('build')
           for part in Path(info.name).parts):
        return None
    # Source ZIP timestamps may be ahead of worker clocks.
    info.mtime = 0
    return info


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--repo', type=Path, required=True)
    ap.add_argument('--prefix', type=Path, required=True, help='Installed opt prefix')
    ap.add_argument('--plotutils-python-dir', type=Path,
                    help='PlotUtils directory containing __init__.py and LoadPlotUtilsLib.py; auto-detected by default')
    ap.add_argument('--work-dir', type=Path, required=True, help='New local preparation directory')
    ap.add_argument('--stage-dir', type=Path, required=True, help='Jobsub-readable resilient tarball directory')
    ap.add_argument('--output-dir', type=Path, required=True, help='PNFS destination for ROOT/JSON outputs')
    ap.add_argument('--log-dir', type=Path, required=True, help='PNFS destination for logs')
    ap.add_argument('--sample', action='append', required=True, help='Repeat PLAYLIST:species')
    ap.add_argument('--files', default='1', help='Files per task; default 1, or all')
    ap.add_argument('--le-pulls', type=Path, required=True, help='Reviewed LE pull table; can use the saved full-production bundle')
    ap.add_argument('--me-pulls', type=Path, required=True, help='Reviewed common ME pull table; no dependency on another working area')
    ap.add_argument('--le-response', type=Path, default=Path('/exp/minerva/app/users/qvuong/FluxAna/LE_BeamFocus_universes_nue.root'))
    ap.add_argument('--fhc-flat', type=Path, default=Path('/exp/minerva/data/users/qvuong/flux_studies/flat_beamfocus_outputs_FV/FHC/flat_beamfocus_FHC.csv'))
    ap.add_argument('--rhc-flat', type=Path, default=Path('/exp/minerva/data/users/qvuong/flux_studies/flat_beamfocus_outputs_FV/RHC/flat_beamfocus_RHC.csv'))
    ap.add_argument('--memory-mb', type=int, default=4000)
    ap.add_argument('--hours', type=int, default=3, help='Requested lifetime; override for full-playlist tasks')
    a = ap.parse_args()
    if a.memory_mb < 1 or a.hours < 1:
        ap.error('Memory and lifetime must be positive')
    repo, prefix = a.repo.resolve(), a.prefix.resolve()
    calculator_dir = repo/'flux_studies'
    plotutils_python = locate_plotutils(a.plotutils_python_dir,
        [repo.parent/'MAT/python', prefix/'lib/python', prefix/'python'])
    print('PlotUtils Python package:', plotutils_python, flush=True)
    tasks = [sample_config(x) for x in a.sample]
    labels = [t['playlist']+'_'+t['species'] for t in tasks]
    if len(labels) != len(set(labels)):
        raise ValueError('Duplicate tasks would produce colliding output names')
    required = ['compute_flux.py', 'FluxCalculatorLoop.cxx', 'FluxCalculatorLoop.h',
                'Makefile', 'LinkDef.h']
    for name in required:
        if not (calculator_dir/name).is_file():
            raise FileNotFoundError(calculator_dir/name)
    calculator = (calculator_dir/'compute_flux.py').read_text()
    ast.parse(calculator)
    for marker in ('def replacement_factors(', 'FLAT_SOURCE_NATIVE_ME',
                   'ROOT.TH1.AddDirectory(False)', 'POTCorrectionVersion'):
        if marker not in calculator:
            raise ValueError('Original compute_flux.py lacks the validated integration: '+marker)
    header = (calculator_dir/'FluxCalculatorLoop.h').read_text()
    if 'POTCorrectionVersion' not in header or 'potCorrections' not in header:
        raise ValueError('Original FluxCalculatorLoop.h lacks the POT correction API')
    for p in [repo/'setup.sh', prefix/'lib', prefix/'include', prefix/'bin/setup_MAT.sh',
              prefix/'bin/setup_MAT-MINERvA.sh', prefix/'bin/setup_UnfoldUtils.sh',
              a.le_pulls, a.me_pulls]:
        if not p.exists(): raise FileNotFoundError(p)
    for era in {t['era'] for t in tasks}:
        suffix = 'v284' if era == 'LE' else 'v2126'
        xsec = prefix/'etc/MParamFiles/data/GENIE/spline_files'/('gxspl-nuclear-MINERVA_Full_'+suffix+'.root')
        if not xsec.is_file(): raise FileNotFoundError(xsec)
    if any(t['response_file'] for t in tasks) and not a.le_response.is_file():
        raise FileNotFoundError(a.le_response)
    flat_sources = {'FHC': a.fhc_flat, 'RHC': a.rhc_flat}
    for task in tasks:
        if task['flat_file'] and not flat_sources[task['beam']].is_file():
            raise FileNotFoundError(flat_sources[task['beam']])
    for task in tasks:
        name = 'playlist_mc'+task['playlist'].lower()+'p8.txt'
        matches = [p for p in (repo/'file_option').iterdir() if p.name.lower()==name]
        if len(matches) != 1: raise ValueError('Require one standard file list for '+name)
        task['_files'] = choose_files(matches[0], a.files)
        task['original_filelist'] = str(matches[0])
        task['original_filelist_sha256'] = sha(matches[0])
    a.work_dir.mkdir(parents=True, exist_ok=False)
    work = a.work_dir.resolve()
    payload = work/'POTflux'
    for part in ('code', 'assets', 'filelists'): (payload/part).mkdir(parents=True)
    (payload/'python').mkdir()
    shutil.copytree(plotutils_python, payload/'python/PlotUtils',
                    ignore=shutil.ignore_patterns('__pycache__', '*.pyc', '.git', 'CVS'))
    for name in required:
        shutil.copy2(calculator_dir/name, payload/'code'/name)
    shutil.copy2(Path(__file__).with_name('validate_fixed_output.py'), payload/'code/validate_fixed_output.py')
    shutil.copy2(repo/'setup.sh', payload/'setup_analysis.sh')
    shutil.copy2(Path(__file__).with_name('run_grid_task.py'), payload/'run_grid_task.py')
    shutil.copy2(a.le_pulls, payload/'assets/LE_pulls.csv')
    shutil.copy2(a.me_pulls, payload/'assets/ME_pulls.csv')
    if any(t['response_file'] for t in tasks):
        shutil.copy2(a.le_response, payload/'assets/LE_BeamFocus_universes_nue.root')
    for beam, path in flat_sources.items():
        if any(t['flat_file'] and t['beam'] == beam for t in tasks):
            shutil.copy2(path, payload/('assets/flat_beamfocus_'+beam+'.csv'))
    for task in tasks:
        files = task.pop('_files')
        task['filelist'] = 'filelists/playlist_mc'+task['playlist'].lower()+'p8_'+task['species']+'.txt'
        (payload/task['filelist']).write_text('\n'.join(files)+'\n')
        task['input_files'] = len(files)
    manifest = dict(version=3, tasks=tasks, files_per_task=a.files,
                    plotutils_python_source=str(plotutils_python),
                    resources=dict(memory_mb=a.memory_mb, hours=a.hours, processes=len(tasks)),
                    output_dir=str(a.output_dir.resolve()), log_dir=str(a.log_dir.resolve()),
                    source_prefix=str(prefix), calculator_source=str(calculator_dir),
                    calculator='original compute_flux.py and FluxCalculatorLoop; built on worker',
                    reference='Ryan gridFlux.py EL9/Spack/jobsub method; separate task per playlist/species',
                    qualification='Original-driver grid preparation; validate one pilot before new full production',
                    sha256={str(p.relative_to(payload)): sha(p)
                            for p in payload.rglob('*') if p.is_file()})
    (payload/'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    a.stage_dir.mkdir(parents=True, exist_ok=True)
    tarball = a.stage_dir.resolve()/(getpass.getuser()+'_potflux_'+work.name+'.tar.gz')
    if tarball.exists(): raise FileExistsError(tarball)
    # Packaging the installed prefix retains its calibration ROOT files; no
    # whole analysis checkout, studies, plots, fits or virtualenv is included.
    temporary = tarball.with_suffix('.tar.gz.partial')
    def prefix_filter(info):
        info = tar_filter(info)
        if info is None: return None
        if info.issym():
            original = prefix/Path(info.name).relative_to('opt')
            target = original.resolve()
            try:
                relative_target = target.relative_to(prefix)
            except ValueError:
                if not str(target).startswith('/cvmfs/'):
                    raise ValueError('Runtime symlink points outside bundle/CVMFS: '+str(original)+' -> '+str(target))
            else:
                info.linkname = os.path.relpath(str(Path('opt')/relative_target), str(Path(info.name).parent))
        return info
    try:
        with tarfile.open(temporary, 'w:gz') as tar:
            tar.add(payload, arcname='POTflux', filter=tar_filter)
            tar.add(prefix, arcname='opt', filter=prefix_filter)
        # PNFS does not reliably support hard links. The preparation directory
        # is exclusive and the tarball path was checked above.
        if tarball.exists(): raise FileExistsError(tarball)
        temporary.rename(tarball)
    finally:
        if temporary.exists(): temporary.unlink()
    a.output_dir.mkdir(parents=True, exist_ok=True)
    a.log_dir.mkdir(parents=True, exist_ok=True)
    wrapper = work/'worker.sh'
    wrapper.write_text('''#!/bin/bash
set -eo pipefail
: "${CONDOR_DIR_INPUT:?}" "${CONDOR_DIR_HISTS:?}" "${CONDOR_DIR_LOGS:?}" "${PROCESS:?}"
exec > "$CONDOR_DIR_LOGS/bootstrap_${PROCESS}.log" 2>&1
cd "$CONDOR_DIR_INPUT"
source /cvmfs/larsoft.opensciencegrid.org/spack-v0.22.0-fermi/setup-env.sh
spack load root@6.28.12 arch=linux-almalinux9-x86_64_v3
spack load cmake@3.27.9%gcc@11.4.1 arch=linux-almalinux9-x86_64_v3
spack load gcc
spack load python@3.9.15
spack load ifdhc-config@2.6.20%gcc@11.4.1 arch=linux-almalinux9-x86_64_v3
spack load py-numpy@1.24.3%gcc@12.2.0
tar -xzf '''+shlex.quote(tarball.name)+'''
export MINERVA_PREFIX="$CONDOR_DIR_INPUT/opt"
source "$CONDOR_DIR_INPUT/POTflux/setup_analysis.sh"
export PLOTUTILSROOT="$MINERVA_PREFIX/"
export PLOTUTILSVERSION=ROOT6
export MATFLUXANDWEIGHTFILES="$MINERVA_PREFIX/lib/data"
export LD_LIBRARY_PATH="$MINERVA_PREFIX/lib:${ROOTSYS}/lib/root:${LD_LIBRARY_PATH:-}"
export PYTHONPATH="$CONDOR_DIR_INPUT/POTflux/python:$CONDOR_DIR_INPUT/POTflux/python/PlotUtils:$MINERVA_PREFIX/lib/python:$MINERVA_PREFIX/lib:$MINERVA_PREFIX/python:${PYTHONPATH:-}"
export ROOT_INCLUDE_PATH="$MINERVA_PREFIX/include:${ROOT_INCLUDE_PATH:-}"
export OPENBLAS_NUM_THREADS=1
# Compile the snapshotted ORIGINAL sources inside this worker's private scratch.
# Override the old Makefile's site-specific include path without modifying it.
make -C "$CONDOR_DIR_INPUT/POTflux/code" -B \
  CXXFLAGS="-O2 -Wall -fPIC $(root-config --cflags) -I. -I$MINERVA_PREFIX/include" \
  libFluxLoop.so
python - <<'POT_PY_CHECK'
import ROOT
import PlotUtils
import PlotUtils.LoadPlotUtilsLib as loader
print("PlotUtils package:", PlotUtils.__file__, flush=True)
print("PlotUtils loader:", loader.__file__, flush=True)
if not hasattr(PlotUtils, "MnvH1D") or not hasattr(ROOT.PlotUtils, "MnvH1D"):
    raise RuntimeError("PlotUtils dictionary failed to expose MnvH1D")
print("PASS ROOT/PlotUtils import preflight", flush=True)
POT_PY_CHECK
python -u "$CONDOR_DIR_INPUT/POTflux/run_grid_task.py" \\
  --manifest "$CONDOR_DIR_INPUT/POTflux/manifest.json" \\
  --task-index "$PROCESS" --output "$CONDOR_DIR_HISTS" --logs "$CONDOR_DIR_LOGS"
''')
    wrapper.chmod(0o755)
    subprocess.run(['bash', '-n', str(wrapper)], check=True)
    cmd = ['jobsub_submit', '--group=minerva', '--role=Analysis',
           '-l', '+SingularityImage="/cvmfs/singularity.opensciencegrid.org/fermilab/fnal-wn-el9:latest"',
           '-c', 'has_avx2==True', '--resource-provides=usage_model=DEDICATED,OPPORTUNISTIC',
           '--memory', str(a.memory_mb)+'MB', '--expected-lifetime='+str(a.hours)+'h',
           '-f', str(tarball), '-d', 'HISTS', str(a.output_dir.resolve()),
           '-d', 'LOGS', str(a.log_dir.resolve()), '-N', str(len(tasks)),
           'file://'+str(wrapper)]
    (work/'submit.sh').write_text('#!/bin/bash\nset -euo pipefail\n'+shlex.join(cmd)+'\n')
    print('Prepared',len(tasks),'independent jobs; files per job:', a.files)
    for i,t in enumerate(tasks): print(i,t['playlist'],t['species'],'offset',t['offset'],'files',t['input_files'])
    print('Tarball:',tarball, 'bytes:', tarball.stat().st_size)
    print('Plan:',payload/'manifest.json')
    print('Wrapper:',wrapper)
    print('Submission command:',work/'submit.sh')
    print('Nothing was submitted. Review the plan/wrapper, then run submit.sh explicitly.')


if __name__ == '__main__':
    main()
