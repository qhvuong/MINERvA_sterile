#!/usr/bin/env python3
"""DIS shape/weight audit with exactly the Eavail requirement omitted."""

# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import argparse,csv,gzip,hashlib,heapq,json,math,sys
from pathlib import Path
from collections import defaultdict
from studies.fsi.tools.FSIProbabilityBalance import diagnostic_cpp,inspect_hadrons

def group(w):
 if w==0:return 'zero'
 if math.isclose(w,1.,rel_tol=0.,abs_tol=1e-12):return 'unchanged'
 return 'increased' if w>1 else 'decreased_nonzero'
def pass_cut(results,name):return not results[name[7:]] if name.startswith('Inverse') else bool(results[name])
def predicates(results,cuts):
 loose=all(pass_cut(results,c) for c in cuts if c!='Eavail')
 return loose,loose and pass_cut(results,'Eavail')
def dump(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def main():
 p=argparse.ArgumentParser(add_help=False)
 p.add_argument('--shape-output',required=True,type=Path);p.add_argument('--shape-expected-pdg',required=True,type=int,choices=[-14,14])
 p.add_argument('--shape-source',default='/exp/minerva/app/users/qvuong/MAT_AL9/MAT-MINERvA/weighters/weight_fsi.cxx')
 p.add_argument('--shape-header');p.add_argument('--shape-top',type=int,default=30);p.add_argument('--shape-max-entries',type=int)
 o,args=p.parse_known_args()
 if o.shape_top<1 or (o.shape_max_entries is not None and o.shape_max_entries<1):raise ValueError('Limits must be positive')
 sys.path.insert(0,str(Path.cwd()));sys.argv=[sys.argv[0]]+args
 import ROOT
 from config.AnalysisConfig import AnalysisConfig as AC
 from config import SystematicsConfig as SC
 from config.SignalDef import IsFiducial
 from config.CutConfig import SAMPLE_CUTS,KINEMATICS_CUTS
 from tools import SystematicsUniverse as SU,Utilities
 from tools.EventClassification import EventClassifier
 from tools.KinematicsCalculator import KinematicsCalculator
 from tools.CutLibrary import CUTS
 if not AC.mc_only or AC.data_only or list(AC.exclude_universes)!=['all']:raise RuntimeError('Require MC CV only')
 if AC.is_pc or SC.USE_SWAPPED or AC.skip_2p2h or int(SC.AnaNuPDG)!=o.shape_expected_pdg:raise RuntimeError('Wrong analysis configuration')
 cuts=list(SAMPLE_CUTS['Signal'])+['Reco'+k for k in KINEMATICS_CUTS]
 if cuts.count('Eavail')!=1:raise RuntimeError('Expected exactly one Eavail signal cut')
 source=Path(o.shape_source).resolve();header=Path(o.shape_header).resolve() if o.shape_header else source.with_suffix('.h')
 cpp=source.read_text();h=header.read_text();derived=diagnostic_cpp(h,cpp,str(header))
 out=o.shape_output.resolve();out.mkdir(parents=True,exist_ok=False)
 audit=dict(status='running',playlist=AC.playlist,count=list(AC.count),argv=args,analysis_pdg=int(SC.AnaNuPDG),cuts=cuts,omitted_cut='Eavail',retained_cuts=[c for c in cuts if c!='Eavail'],baseline='unit and exact production V430 (all other tune/detector factors retained); FSI elastic-only',source_sha256=hashlib.sha256(cpp.encode()).hexdigest(),header_sha256=hashlib.sha256(h.encode()).hexdigest(),universe_sha256=hashlib.sha256(Path(SU.__file__).read_bytes()).hexdigest(),cut_definition=repr(vars(CUTS['Eavail'])),limitations=['Saved reco tree only; no claim of generator-level inclusiveness.','Fates are inferred by weight_fsi, not stored GENIE RescatterCode.','Individual raw factors precede event combination rules; their naive product is not the final weight.','Unchanged means within 1e-12 of unity.','Production baseline is evaluated only for the all-other-cuts sample.'])
 dump(out/'audit.json',audit)
 try:
  chain=Utilities.fileChain(AC.playlist,'mc',AC.ntuple_tag,None,AC.count[0],AC.count[1]);raw=chain.GetChain();n=int(chain.GetEntries())
  if not n:raise RuntimeError('Empty input')
  raw.LoadTree(0);audit['input_files']=[str(f.GetTitle()) for f in raw.GetListOfFiles()];audit['total_entries']=n
  us=SU.GetAllSystematicsUniverses(chain,False,False,exclude=['all'])
  if set(us)!={'cv'} or len(us['cv'])!=1:raise RuntimeError('Expected one CV universe')
  u=us['cv'][0];kin=KinematicsCalculator(correct_beam_angle=True,correct_MC_energy_scale=False,calc_true=True,is_pc=False);cl=EventClassifier(classifiers=['Reco','Truth'],use_kin_cuts=True,use_sideband=[]);u.LoadTools(kin,cl)
  (out/'calculator_clone.C').write_text(derived)
  if not ROOT.gInterpreter.Declare(derived):raise RuntimeError('Cannot compile diagnostic clone')
  calc=ROOT.PlotUtils.FSIBalanceCalculator();calc.UseTrackingThreshold();fate=ROOT.PlotUtils.fate_code()
  scalars=('mc_incoming','mc_primaryLepton','mc_charm','mc_intType','mc_targetA','mc_targetZ','mc_resID','mc_er_nPart');iv=('mc_er_ID','mc_er_status','mc_er_FD','mc_er_LD','mc_er_mother');dv=('mc_er_Px','mc_er_Py','mc_er_Pz','mc_er_E')
  for name in scalars+iv+dv:
   if not raw.GetBranch(name):raise RuntimeError('Missing branch '+name)
  if o.shape_max_entries:n=min(n,o.shape_max_entries)
  if AC.testing:n=min(n,2000)
  audit['processed_limit']=n;dump(out/'audit.json',audit)
  totals=defaultdict(lambda:[0,0.,0.,0.,0.]);heaps={k:[] for k in ('largest_factor','largest_positive_delta430','largest_negative_delta430')};maxdiff=0.;dis=loose_count=0
  fields=['entry','incoming','current','targetA','targetZ','charm','truth_fiducial','right_sign_CC','stages','weight_group','elastic','baseline430','delta430','Eavail_GeV','lepton_E_GeV','lepton_pt_GeV','lepton_angle_rad','true_Enu_GeV','contributors','pions','nucleons','passes_Eavail']
  with gzip.open(out/'events.csv.gz','wt',newline='') as ef,gzip.open(out/'hadrons.jsonl.gz','wt') as hf:
   ew=csv.DictWriter(ef,fieldnames=fields);ew.writeheader()
   for entry in range(n):
    if entry%10000==0:print('[DIS Eavail] {}/{} DIS={} loose={}'.format(entry,n,dis,loose_count),flush=True)
    u.SetEntry(entry);u.ResetWeight();u.__dict__.pop('_cached_new_true_l_over_e',None)
    if int(u.mc_intType)!=3:continue
    dis+=1;ints=[int(u.GetInt(k)) for k in scalars];vs=[u.GetVecInt(k) for k in iv]+[u.GetVecDouble(k) for k in dv]
    w=float(u.GetFSIWeight(1));calc.calcWeights(*(ints+vs+[entry,False]));ref=float(calc.GetElasticWeight(1));maxdiff=max(maxdiff,abs(w-ref))
    if not math.isfinite(w) or w<0 or not math.isclose(w,ref,rel_tol=1e-10,abs_tol=1e-10):raise RuntimeError('Invalid/mismatched factor at '+str(entry))
    kin.CalculateKinematics(u);cl.Classify(u);loose,selected=predicates(cl.reco_cuts_passed,cuts)
    if selected!=(cl.side_band=='Signal'):raise RuntimeError('Selection predicate mismatch')
    stages=['all_reco_DIS']
    # Exact N-minus-one: final Pt and every other configured requirement retained.
    if loose:stages.append('all_other_cuts');loose_count+=1
    if selected:stages.append('selected')
    right=int(u.mc_current)==1 and ints[0]==int(SC.AnaNuPDG);fid=bool(IsFiducial(u));nt=int(getattr(calc,'__count_elastic_nucleon'))+int(getattr(calc,'__count_elastic_pion'))
    b=float(u.GetStandardWeightV4p3p0()) if loose else None
    if b is not None and not math.isfinite(b):raise RuntimeError('Nonfinite production baseline')
    g=group(w);ea=float(kin.reco_visE);pt=float(kin.reco_P_lep)*math.sin(float(kin.reco_theta_lep_rad))
    if loose and not all(math.isfinite(x) for x in [ea,pt,float(kin.reco_E_lep)]):raise RuntimeError('Nonfinite loose-sample kinematics')
    # Invalid nonselected kinematics are retained explicitly as missing, not silently dropped.
    def finite(x):return float(x) if math.isfinite(float(x)) else None
    row=dict(entry=entry,incoming=ints[0],current=int(u.mc_current),targetA=ints[4],targetZ=ints[5],charm=ints[2],truth_fiducial=int(fid),right_sign_CC=int(right),stages=';'.join(stages),weight_group=g,elastic=w,baseline430=b,delta430=b*(w-1) if b is not None else None,Eavail_GeV=finite(ea),lepton_E_GeV=finite(kin.reco_E_lep),lepton_pt_GeV=finite(pt),lepton_angle_rad=finite(kin.reco_theta_lep_rad),true_Enu_GeV=finite(u.mc_incomingE*1e-3),contributors=nt,pions=int(getattr(calc,'__count_elastic_pion')),nucleons=int(getattr(calc,'__count_elastic_nucleon')),passes_Eavail=int(pass_cut(cl.reco_cuts_passed,'Eavail')))
    ew.writerow(row)
    scopes=['all_DIS']+(['right_sign_CC'] if right else [])+(['right_sign_CC_truth_fiducial'] if right and fid else [])
    for stage in stages:
     for scope in scopes:
      for grp in ('all',g):
       for basis,v in [('unit',1.)]+([('production430',b)] if b is not None else []):
        r=totals[(stage,scope,grp,basis)];r[0]+=1;r[1]+=v;r[2]+=v*w;r[3]+=max(v*(w-1),0);r[4]+=min(v*(w-1),0)
    # Top-factor examples include every DIS entry, not just the selected sample.
    scores={'largest_factor':w}
    if loose:scores.update(largest_positive_delta430=max(row['delta430'],0),largest_negative_delta430=max(-row['delta430'],0))
    qualify=any(len(heaps[k])<o.shape_top or (score,entry)>(heaps[k][0][0],heaps[k][0][1]) for k,score in scores.items())
    if loose or qualify:
     fate.calcFates(*(ints[:6]+ints[7:]+vs+[entry,False]));hs=[]
     for part in fate.GetIntranukeParticles():
      pdg=int(getattr(part,'__pdg'));fc=int(getattr(part,'__fate'));ke=float(getattr(part,'__ke'));rw=ROOT.PlotUtils.FSIBalanceRawWeights(calc,fc,ke/1000.,ints[4],pdg)
      hs.append(dict(pdg=pdg,fate=fc,ke_MeV=ke,raw1=float(rw[0])))
     records,variants,budget,count=inspect_hadrons(hs,ints[3],ints[6],ints[2],ints[4])
     if count!=nt or not math.isclose(w,variants['standard'],rel_tol=1e-10,abs_tol=1e-10):raise RuntimeError('Individual-factor recombination mismatch at '+str(entry))
     detail=dict(event=row,hadrons=records,variants=variants,budget=budget)
     if loose:hf.write(json.dumps(detail,allow_nan=False)+'\n')
     # Include original generator vectors for top-event lineage and transverse checks.
     detail=dict(detail,generator={name:list(v) for name,v in zip(iv+dv,vs)})
     for k,score in scores.items():
      item=(score,entry,detail)
      if len(heaps[k])<o.shape_top:heapq.heappush(heaps[k],item)
      elif (score,entry)>(heaps[k][0][0],heaps[k][0][1]):heapq.heapreplace(heaps[k],item)
  rows=[dict(zip(('stage','scope','group','basis'),key),events=v[0],sum_before=v[1],sum_after=v[2],gain=v[3],loss=v[4],ratio=v[2]/v[1] if v[1] else None) for key,v in sorted(totals.items())]
  dump(out/'summary.json',dict(totals=rows));dump(out/'top_events.json',{k:[item[2] for item in sorted(v,reverse=True)] for k,v in heaps.items()})
  audit.update(status='complete',processed_entries=n,DIS_events=dis,all_other_cuts_DIS=loose_count,max_wrapper_clone_difference=maxdiff);dump(out/'audit.json',audit)
  print('Complete:',out,flush=True)
 except BaseException as e:
  audit.update(status='failed',error=repr(e));dump(out/'audit.json',audit);raise
if __name__=='__main__':main()
