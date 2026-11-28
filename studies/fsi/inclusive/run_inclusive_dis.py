#!/usr/bin/env python3
"""Inclusive-in-tuple DIS check; run from the existing analysis repository root."""

# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import argparse,csv,gzip,hashlib,json,math,sys
from pathlib import Path
from studies.fsi.inclusive.balance import Balance

def main():
 p=argparse.ArgumentParser(add_help=False)
 p.add_argument('--inclusive-output',required=True,type=Path)
 p.add_argument('--inclusive-tree',required=True,choices=['truth','reco'])
 p.add_argument('--inclusive-expected-pdg',required=True,type=int,choices=[-14,14])
 p.add_argument('--inclusive-max-entries',type=int)
 o,rest=p.parse_known_args()
 if o.inclusive_max_entries is not None and o.inclusive_max_entries<1:raise ValueError('Entry limit must be positive')
 sys.path.insert(0,str(Path.cwd()));sys.argv=[sys.argv[0]]+rest
 import ROOT
 from config.AnalysisConfig import AnalysisConfig as AC
 from config import SystematicsConfig as SC
 from config.SignalDef import IsFiducial
 from tools import SystematicsUniverse as SU,Utilities
 if not AC.mc_only or AC.data_only or list(AC.exclude_universes)!=['all']:raise RuntimeError('Require --mc_only --exclude-universes all')
 if AC.is_pc or SC.USE_SWAPPED or AC.skip_2p2h:raise RuntimeError('Require ordinary unswapped CC configuration without skip_2p2h')
 if int(SC.AnaNuPDG)!=o.inclusive_expected_pdg:raise RuntimeError('Active analysis PDG differs from expected PDG')
 # This check calls the installed elastic calculator directly; tune weights are not multiplied.
 if not ROOT.gInterpreter.Declare('#include "PlotUtils/weight_fsi.h"'):raise RuntimeError('Cannot expose FSI calculator')
 out=o.inclusive_output.resolve();out.mkdir(parents=True,exist_ok=False)
 audit=dict(status='running',tree=o.inclusive_tree,playlist=AC.playlist,count=list(AC.count),analysis_pdg=int(SC.AnaNuPDG),argv=rest,baseline='Unit baseline only; installed elastic configuration 1; no absorption factor',denominator='Every mc_intType==3 entry present in the requested tuple tree, no CC/species/fiducial/reco filtering',limitations=['Inclusive within this saved tree; upstream tuple/generator filters are not removed.','Truth and reco trees are separate denominators, not matched event cohorts.','Mean standard error describes finite-sample fluctuations, not model uncertainty.'],root_version=str(ROOT.gROOT.GetVersion()),loaded_libraries=str(ROOT.gSystem.GetLibraries()),systematics_source_sha256=hashlib.sha256(Path(SU.__file__).read_bytes()).hexdigest())
 def save(): (out/'audit.json').write_text(json.dumps(audit,indent=2,allow_nan=False)+'\n')
 save()
 try:
  chain=Utilities.fileChain(AC.playlist,'mc',AC.ntuple_tag,'Truth' if o.inclusive_tree=='truth' else None,AC.count[0],AC.count[1])
  raw=chain.GetChain();n=int(chain.GetEntries())
  if n==0:raise RuntimeError('Empty input tree')
  raw.LoadTree(0)
  scalars=('mc_incoming','mc_primaryLepton','mc_charm','mc_intType','mc_targetA','mc_targetZ','mc_resID','mc_er_nPart')
  iv=('mc_er_ID','mc_er_status','mc_er_FD','mc_er_LD','mc_er_mother');dv=('mc_er_Px','mc_er_Py','mc_er_Pz','mc_er_E')
  for name in scalars+iv+dv+('mc_current',):
   if not raw.GetBranch(name):raise RuntimeError('Missing branch '+name)
  audit['input_files']=[str(f.GetTitle()) for f in raw.GetListOfFiles()]
  audit['total_tree_entries']=n
  if o.inclusive_max_entries:n=min(n,o.inclusive_max_entries)
  if AC.testing:n=min(n,2000)
  audit['requested_entries']=n
  us=SU.GetAllSystematicsUniverses(chain,False,False,exclude=['all'])
  if set(us)!={'cv'} or len(us['cv'])!=1:raise RuntimeError('Expected one CV universe')
  u=us['cv'][0]
  calc_on=ROOT.PlotUtils.weight_fsi();calc_on.UseTrackingThreshold()
  calc_off=ROOT.PlotUtils.weight_fsi()
  if bool(getattr(calc_off,'__use_tracking_threshold')):raise RuntimeError('Unexpected threshold default')
  if o.inclusive_tree=='reco':
   from config.CutConfig import SAMPLE_CUTS,KINEMATICS_CUTS
   from tools.EventClassification import EventClassifier
   from tools.KinematicsCalculator import KinematicsCalculator
   cuts=list(SAMPLE_CUTS['Signal'])+['Reco'+x for x in KINEMATICS_CUTS]
   kin=KinematicsCalculator(correct_beam_angle=True,correct_MC_energy_scale=False,calc_true=True,is_pc=False)
   classifier=EventClassifier(classifiers=['Reco','Truth'],use_kin_cuts=True,use_sideband=[])
   u.LoadTools(kin,classifier);audit['reco_cuts']=cuts
  save();acc=Balance();dis=0;maxdiff=0.
  fields=['entry','incoming','current','targetA','targetZ','charm','true_Enu_GeV','stages','threshold_on','threshold_off','contributors_on','contributors_off','nucleons_on','pions_on']
  with gzip.open(out/'events.csv.gz','wt',newline='') as f:
   writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader()
   for entry in range(n):
    if entry%10000==0:print('[inclusive DIS] {}/{} DIS={}'.format(entry,n,dis),flush=True)
    u.SetEntry(entry);u.ResetWeight()
    if int(u.mc_intType)!=3:continue
    dis+=1
    ints=[int(u.GetInt(k)) for k in scalars];vec=[u.GetVecInt(k) for k in iv]+[u.GetVecDouble(k) for k in dv]
    current=int(u.mc_current);incoming=ints[0];A=ints[4];Z=ints[5]
    stages=['00_all_DIS_in_tree']
    # Nested restrictions reproduce the older right-sign CC truth cohort.
    if current==1:
     stages.append('01_CC')
     if incoming==int(SC.AnaNuPDG):
      stages.append('02_CC_right_sign')
      if IsFiducial(u):
       stages.append('03_CC_right_sign_truth_fiducial')
       if o.inclusive_tree=='reco':
        u.__dict__.pop('_cached_new_true_l_over_e',None)
        kin.CalculateKinematics(u);classifier.Classify(u);passed=True
        for i,cut in enumerate(cuts):
         ok=not classifier.reco_cuts_passed[cut[7:]] if cut.startswith('Inverse') else classifier.reco_cuts_passed[cut]
         passed=passed and bool(ok)
         if passed:stages.append('{:02d}_{}'.format(i+4,cut))
        if passed!=(classifier.side_band=='Signal'):raise RuntimeError('Cut-flow mismatch at '+str(entry))
    values={};counts={}
    for policy,calc in [('threshold_on',calc_on),('threshold_off',calc_off)]:
     calc.calcWeights(*(ints+vec+[entry,False]));w=float(calc.GetElasticWeight(1))
     nn=int(getattr(calc,'__count_elastic_nucleon'));np=int(getattr(calc,'__count_elastic_pion'));nt=nn+np
     if not math.isfinite(w) or w<0:raise RuntimeError('Invalid FSI at '+str(entry))
     values[policy]=w;counts[policy]=(nt,nn,np)
     # Joint stratum prevents target/flavor/current mixing from hiding imbalance.
     splits=[('all','all'),('target',f'A{A}_Z{Z}'),('incoming',incoming),('current',current),('charm',ints[2]),('contributors',nt),('target_species_current',f'A{A}_Z{Z}_pdg{incoming}_current{current}_charm{ints[2]}'),('target_species_current_multiplicity',f'A{A}_Z{Z}_pdg{incoming}_current{current}_charm{ints[2]}_n{nt}')]
     for stage in stages:
      for split,value in splits:acc.add(stage,policy,split,value,w)
    # Compare installed direct calculator with the exact wrapper used in production.
    wrapper=float(u.GetFSIWeight(1));diff=abs(wrapper-values['threshold_on']);maxdiff=max(maxdiff,diff)
    if not math.isclose(wrapper,values['threshold_on'],rel_tol=1e-10,abs_tol=1e-10):raise RuntimeError('Wrapper/direct mismatch at '+str(entry))
    writer.writerow(dict(entry=entry,incoming=incoming,current=current,targetA=A,targetZ=Z,charm=ints[2],true_Enu_GeV=float(u.mc_incomingE)*1e-3,stages=';'.join(stages),**values,contributors_on=counts['threshold_on'][0],contributors_off=counts['threshold_off'][0],nucleons_on=counts['threshold_on'][1],pions_on=counts['threshold_on'][2]))
  rows=acc.rows()
  if not dis:raise RuntimeError('No DIS events in input')
  with (out/'balance.csv').open('w',newline='') as f:
   writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
  totals=[r for r in rows if r['split']=='all']
  (out/'summary.json').write_text(json.dumps(dict(totals=totals),indent=2,allow_nan=False)+'\n')
  audit.update(status='complete',processed_entries=n,DIS_events=dis,max_wrapper_direct_difference=maxdiff);save()
  for r in totals:print(r,flush=True)
  print('Completed:',out,flush=True)
 except BaseException as e:
  audit.update(status='failed',error=repr(e));save();raise
if __name__=='__main__':main()
