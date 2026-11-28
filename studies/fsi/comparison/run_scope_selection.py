#!/usr/bin/env python3
"""Run the repository's actual selection with a process-local FSI scope override.

Run from the analysis repository root; implementation studies live in studies/fsi/.
This modifies one Python method in memory for this process only. It never edits
SystematicsUniverse.py or a compiled library. All scopes start from exact V430.
Requires the user's configured ROOT/MAT environment; runs MC CV only.
"""

# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import argparse,ast,hashlib,inspect,json,math,runpy,sys,textwrap
from pathlib import Path
from studies.fsi.comparison.FSIScopeStudy import SCOPES,scope_weight

parser=argparse.ArgumentParser(add_help=False)
parser.add_argument('--fsi-scope',choices=SCOPES,required=True)
parser.add_argument('--fsi-audit',type=Path,required=True)
parser.add_argument('--fsi-expected-pdg',type=int,choices=(-14,14))
opts,remaining=parser.parse_known_args()
repo=Path.cwd().resolve()
if not (repo/'selection/eventSelection.py').is_file():raise RuntimeError('Run from the analysis repository root')
if opts.fsi_audit.exists():raise FileExistsError('Use a new audit path: '+str(opts.fsi_audit))
if '--selection_tag' not in remaining and not any(a.startswith('--selection_tag=') for a in remaining):raise RuntimeError('Supply a unique --selection_tag to isolate outputs')
sys.path.insert(0,str(repo));sys.argv=[str(repo/'selection/eventSelection.py')]+remaining
import ROOT
from config.AnalysisConfig import AnalysisConfig as AC
from config import SystematicsConfig as SC
from config.CutConfig import SAMPLE_CUTS,KINEMATICS_CUTS
from tools import SystematicsUniverse as SU
if not AC.mc_only or AC.data_only:raise RuntimeError('Require --mc_only')
if list(AC.exclude_universes)!=['all']:raise RuntimeError('Require --exclude-universes all for a CV-only scope test')
if AC.is_pc or SC.USE_SWAPPED or abs(int(SC.AnaNuPDG))!=14:raise RuntimeError('Use the ordinary CCnumu/CCnumubar configuration')
if opts.fsi_expected_pdg is not None and int(SC.AnaNuPDG)!=opts.fsi_expected_pdg:raise RuntimeError('Active analysis PDG does not match the requested beam-mode check')
if AC.skip_2p2h:raise RuntimeError('Keep 2p2h events for this comparison')
flags=[SU.USE_MNVTUNE_V1,SU.USE_MNVTUNE_V4P3P0,SU.USE_MNVTUNE_V4P3P1,SU.USE_MNVTUNE_V4P4P1]
if flags != [False,False,True,False]:raise RuntimeError('Keep exactly the current V431 tune active; the override supplies the test scope')
original=SU.CVPythonUniverse.GetStandardWeightV4p3p1
body=ast.parse(textwrap.dedent(inspect.getsource(original))).body[0].body
if body and isinstance(body[0],ast.Expr) and isinstance(body[0].value,ast.Constant) and isinstance(body[0].value.value,str):body=body[1:]
expected=ast.parse('weight = self.GetStandardWeightV4p3p0()\nweight *= self.GetFSIWeight(1)\nreturn weight').body
if [ast.dump(x,include_attributes=False) for x in body]!=[ast.dump(x,include_attributes=False) for x in expected]:
    raise RuntimeError('Original V431 method changed; review it before using the scope override')
if opts.fsi_scope=='qe_only_legacy_threshold':
    if not ROOT.gInterpreter.Declare('#include "PlotUtils/weight_fsi.h"'):raise RuntimeError('Cannot expose installed FSI calculator')

counts=dict(weight_calls=0,qe_weight_calls=0,nonqe_weight_calls=0)
audit=dict(status='running',scope=opts.fsi_scope,playlist=AC.playlist,count=list(AC.count),analysis_pdg=int(SC.AnaNuPDG),selection_tag=str(AC.selection_tag),argv=remaining,signal_cuts=list(SAMPLE_CUTS['Signal']),kinematics_cuts=list(KINEMATICS_CUTS),truth_requested=bool(AC.truth),baseline='Exact production GetStandardWeightV4p3p0; other weights and detector corrections unchanged',source_sha256=hashlib.sha256(Path(SU.__file__).read_bytes()).hexdigest(),original_v431_method_sha256=hashlib.sha256(inspect.getsource(original).encode()).hexdigest(),root_version=str(ROOT.gROOT.GetVersion()),loaded_libraries=str(ROOT.gSystem.GetLibraries()),counters=counts,warning='Diagnostic scope/threshold alternatives, not an official tune or validation of published production. Weight-call counters are not unique selected-event counts.')
audit['tune_flags']={k:v for k,v in vars(SU).items() if k.startswith(('USE_MNVTUNE_','V4P3P0_')) and isinstance(v,(str,bool,int,float,type(None)))}
opts.fsi_audit.parent.mkdir(parents=True,exist_ok=True)
def save():opts.fsi_audit.write_text(json.dumps(audit,indent=2,allow_nan=False)+'\n')
save()

def legacy(u):
    # One independent calculator per universe prevents cross-chain cache reuse.
    calc=u.__dict__.get('_fsi_scope_no_threshold_calculator')
    if calc is None:
        calc=ROOT.PlotUtils.weight_fsi()
        if bool(getattr(calc,'__use_tracking_threshold')):raise RuntimeError('Installed constructor does not default to threshold off')
        u.__dict__['_fsi_scope_no_threshold_calculator']=calc
    integers=[int(u.GetInt(k)) for k in ('mc_incoming','mc_primaryLepton','mc_charm','mc_intType','mc_targetA','mc_targetZ','mc_resID','mc_er_nPart')]
    vectors=[u.GetVecInt(k) for k in ('mc_er_ID','mc_er_status','mc_er_FD','mc_er_LD','mc_er_mother')]
    vectors += [u.GetVecDouble(k) for k in ('mc_er_Px','mc_er_Py','mc_er_Pz','mc_er_E')]
    calc.calcWeights(*(integers+vectors+[int(u.GetEntry()),False]))
    return calc.GetElasticWeight(1)

def overridden(u):
    counts['weight_calls']+=1
    counts['qe_weight_calls' if int(u.mc_intType)==1 else 'nonqe_weight_calls']+=1
    return scope_weight(u,opts.fsi_scope,legacy)

SU.CVPythonUniverse.GetStandardWeightV4p3p1=overridden
try:
    # Run the actual selection, histograms, backgrounds, truth paths and output
    # naming. No diagnostic reimplementation of its cuts or event classification.
    runpy.run_path(str(repo/'selection/eventSelection.py'),run_name='__main__')
    if not counts['weight_calls']:raise RuntimeError('Override never called; selection cannot be claimed to test this policy')
    audit['status']='complete';save()
except BaseException as exc:
    audit.update(status='failed',error=repr(exc));save();raise
finally:
    SU.CVPythonUniverse.GetStandardWeightV4p3p1=original

print('FSI scope test complete:',opts.fsi_scope,opts.fsi_audit)
