#!/usr/bin/env python3
"""Read-only, targeted source snapshot for the Dan/Tejin/Quinn FSI comparison.

Run on a MINERvA GPVM from the user's analysis repository. Does not source any
setup, import ROOT, execute other users' code, change their files, or scan data.
Copies only explicitly named FSI/analysis source files and selected launch scripts.
"""

# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import argparse,datetime,hashlib,json,os,subprocess,zipfile
from pathlib import Path

p=argparse.ArgumentParser();p.add_argument('--analysis-dir',type=Path,default=Path.cwd());p.add_argument('--output',type=Path,default=Path('studies/fsi/results/source_snapshot'));args=p.parse_args()
out=args.output.resolve();out.mkdir(parents=True,exist_ok=False)
repo=args.analysis_dir.resolve();app=Path('/exp/minerva/app/users')
areas={
 'quinn':repo.parent,
 'dan_v22':app/'drut1186/cmtuser/Minerva_v22r1p1_CCQENu',
 'tejin_dan_v21':app/'tejinc/cmtuser/Minerva_v21r1p1_Dan_CCQENu',
 'tejin_drut_v22':app/'tejinc/cmtuser/Minerva_v22r1p1_drut1186',
 'tejin_ccqenu_v22':app/'tejinc/cmtuser/Minerva_v22r1p1_CCQENu',
 'tejin_mat':app/'tejinc/HydrogenAnalysisMAT',
}
manifest=[];provenance=[]
def collect(area,root,relative):
 source=root/relative;dest=out/area/relative
 record=dict(area=area,relative_path=str(relative),requested_path=str(source))
 try:
  record['resolved_path']=str(source.resolve());record['is_symlink']=source.is_symlink()
  info=source.stat()
  if not source.is_file():raise OSError('Not a regular file')
  if info.st_size>5*1024*1024:raise OSError('File exceeds targeted source size limit (5 MiB)')
  data=source.read_bytes();data.decode('utf-8')
  record.update(status='copied',size_bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),mtime_ns=info.st_mtime_ns)
  dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(data)
 except (OSError,UnicodeError) as e:record.update(status='unavailable',error=str(e))
 manifest.append(record)

calculator_names=['weight_fsi.h','weight_fsi.cxx','weight_fsi_cai.h','weight_fsi_cai.cxx','weight_fsi_absorption.h','weight_fsi_absorption.cxx','genie_particle.h','genie_particle.cxx']
for label,root in areas.items():
 if label in ('quinn','tejin_mat'):
  for name in calculator_names:collect(label,root,Path('MAT-MINERvA/weighters')/name)
  for relative in ['MAT-MINERvA/calculators/WeightFunctions.h','MAT-MINERvA/weighters/FSIReweighter.h','MAT-MINERvA/universes/MinervaUniverse.h','MAT-MINERvA/CMakeLists.txt','opt/include/PlotUtils/WeightFunctions.h','opt/include/PlotUtils/weight_fsi.h','opt/include/PlotUtils/FSIReweighter.h']:
   collect(label,root,Path(relative))
 else:
  for name in calculator_names:collect(label,root,Path('Ana/PlotUtils/PlotUtils')/name)
  for relative in ['Ana/PlotUtils/PlotUtils/SystCalcs/WeightFunctions.h','Ana/PlotUtils/PlotUtils/reweighters/FSIReweighter.h','Ana/PlotUtils/PlotUtils/DefaultCVUniverse.h','Ana/PlotUtils/PlotUtils/DefaultCVUniverse.cxx','Ana/PlotUtils/cmt/requirements']:
   collect(label,root,Path(relative))
  for folder in ['Ana/CCQENu','Ana/CCQENu3DME']:
   base=Path(folder)/'ana_common'
   for relative in ['include/GlobalIncludes.h','include/GlobalParameters.h','include/CVUniverse.h','include/CCQENuUtils.h','src/GlobalParameters.cxx','src/CVUniverse.cxx','src/CCQENuUtils.cxx']:
    collect(label,root,base/relative)
   scripts=root/base/'scripts'
   if scripts.is_dir():
    for source in sorted(scripts.iterdir()):
     if source.is_file() and source.suffix in ('.py','.sh','.opts','.cfg') and source.name.startswith(('RunAllME','RunAllLE','SubmitPlaylistToGrid')):
      collect(label,root,source.relative_to(root))
 # Record source provenance without assuming source == installed binary.
 for work in [root/'MAT-MINERvA',root/'Ana/PlotUtils',root/'Ana/CCQENu']:
  if not work.is_dir():continue
  r=dict(area=label,path=str(work),resolved_path=str(work.resolve()))
  try:
   proc=subprocess.run(['git','-C',str(work),'rev-parse','HEAD'],capture_output=True,text=True,timeout=10)
   r['git_head']=proc.stdout.strip() if proc.returncode==0 else None
  except (OSError,subprocess.TimeoutExpired):r['git_head']=None
  provenance.append(r)
for relative in ['tools/SystematicsUniverse.py','config/SystematicsConfig.py','config/CutConfig.py','config/SignalDef.py','configs/CCNuMu/config/SystematicsConfig.py','configs/CCNuMu/config/CutConfig.py','configs/CCAntiNuMu/config/SystematicsConfig.py','configs/CCAntiNuMu/config/CutConfig.py']:
 collect('quinn_analysis',repo,Path(relative))

# Dependency evidence identifies headers used by a historical build, not the
# library actually loaded in a published run. Retain only relevant dep lines.
deps=[]
for label,root in areas.items():
 for package in [root/'Ana/CCQENu',root/'Ana/PlotUtils']:
  if not package.is_dir():continue
  for directory in package.glob('x86_64-*'):
   for name in ['CCQENuUtils.d','weight_fsi.d','weight_fsi_cai.d']:
    source=directory/name
    if source.is_file():
     try:
      lines=[l for l in source.read_text(errors='replace').splitlines() if any(x in l for x in ['weight_fsi','WeightFunctions','GlobalIncludes','GlobalParameters','CCQENuUtils','genie_particle'])]
      deps.append(dict(area=label,path=str(source),lines=lines))
     except OSError as e:deps.append(dict(area=label,path=str(source),error=str(e)))
(out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
(out/'build_dependency_evidence.json').write_text(json.dumps(deps,indent=2)+'\n')
(out/'provenance.json').write_text(json.dumps(dict(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),analysis_repository=str(repo),areas={k:str(v) for k,v in areas.items()},git=provenance,user_plotutilsroot=os.environ.get('PLOTUTILSROOT'),limitation='A source snapshot and dependency files do not prove which configuration or binary was used for publication. No other users setups or binaries were executed.'),indent=2)+'\n')
archive=out.with_suffix('.zip')
if archive.exists():raise FileExistsError(archive)
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
 for source in sorted(out.rglob('*')):
  if source.is_file():z.write(source,str(source.relative_to(out)))
print('Copied {} source files; {} explicit paths unavailable.'.format(sum(r['status']=='copied' for r in manifest),sum(r['status']!='copied' for r in manifest)))
print('Archive:',archive)
print('Unavailable paths are listed in manifest.json; no files in the original working areas were changed.')
