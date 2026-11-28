"""Offline replay of complete collected standard calculators with small ROOT shims.

Only ROOT scalar types, TMath::Abs and the unused ChainWrapper overload are
stubbed; vector/event calculation code is compiled from the collected files.
This is not a ROOT build, binary-provenance check, or detector simulation.
"""

# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import argparse,ctypes as ct,csv,gzip,hashlib,json,math,subprocess
from pathlib import Path

p=argparse.ArgumentParser();p.add_argument('--snapshot',type=Path,default=Path('studies/fsi/results/source_snapshot'));p.add_argument('--records',type=Path,required=True);p.add_argument('--output',type=Path,default=Path('studies/fsi/results/replay'));args=p.parse_args();out=args.output;out.mkdir(parents=True,exist_ok=True)
build=out/'build';build.mkdir(exist_ok=True);(build/'PlotUtils').mkdir(exist_ok=True)
(build/'Rtypes.h').write_text('#pragma once\nusing Long64_t=long long;using Int_t=int;using Double_t=double;\n')
(build/'TMath.h').write_text('#pragma once\n#include <cmath>\nnamespace TMath {template<class T> auto Abs(T x) {return std::abs(x);}}\n')
chain='''#pragma once
#include <vector>
#include <stdexcept>
#include "Rtypes.h"
namespace PlotUtils {class ChainWrapper {public:
int GetInt(const char*,Long64_t){throw std::runtime_error("Unused ChainWrapper method");}
template<class T> std::vector<T> GetValueVector(const char*,Long64_t){throw std::runtime_error("Unused ChainWrapper method");}
};}
'''
(build/'ChainWrapper.h').write_text(chain);(build/'PlotUtils/ChainWrapper.h').write_text(chain)
areas={'quinn':'MAT-MINERvA/weighters','dan_v22':'Ana/PlotUtils/PlotUtils','tejin_dan_v21':'Ana/PlotUtils/PlotUtils','tejin_mat':'MAT-MINERvA/weighters'}
libs={};source_checks={}
for area,relative in areas.items():
 source=(args.snapshot/area/relative/'weight_fsi.cxx').resolve();header=source.with_suffix('.h')
 wrapper='''#include <vector>
#include <iostream>
#include <cmath>
#include <functional>
#include <algorithm>
#define private public
#include HEADER
#undef private
#include SOURCE
extern "C" void event_weight(int incoming,int type,int A,int Z,int res,int n,const int* ids,const int* status,const int* fd,const int* ld,const int* mother,const double* px,const double* py,const double* pz,const double* E,int threshold,double* out){
 PlotUtils::weight_fsi w;if(threshold)w.UseTrackingThreshold();
 w.calcWeights(incoming,incoming>0?13:-13,0,type,A,Z,res,n,ids,status,fd,ld,mother,px,py,pz,E,0,false);
 out[0]=w.GetElasticWeight(1);out[1]=w.GetAbsorptionWeight();out[2]=w.__count_elastic_pion;out[3]=w.__count_elastic_nucleon;
}
extern "C" double scalar_weight(int fate,double ke,int A,int pdg){PlotUtils::weight_fsi w;double a=-1,b=-1;w.GetQEElasticWeight(a,b,fate,ke,A,pdg);return a;}
'''.replace('HEADER',json.dumps(str(header))).replace('SOURCE',json.dumps(str(source)))
 (build/(area+'.cc')).write_text(wrapper)
 library=(build/(area+'.so')).resolve()
 result=subprocess.run(['g++','-std=c++14','-O2','-shared','-fPIC','-Wl,-Bsymbolic','-I'+str(build.resolve()),'-I'+str(source.parent.parent),'-I'+str(source.parent),str(build/(area+'.cc')),'-o',str(library)],text=True,capture_output=True)
 (build/(area+'_compiler.log')).write_text(result.stdout+result.stderr)
 if result.returncode:raise RuntimeError(result.stderr)
 lib=ct.CDLL(str(library));lib.event_weight.argtypes=[ct.c_int]*6+[ct.POINTER(ct.c_int)]*5+[ct.POINTER(ct.c_double)]*4+[ct.c_int,ct.POINTER(ct.c_double)]
 lib.scalar_weight.argtypes=[ct.c_int,ct.c_double,ct.c_int,ct.c_int];lib.scalar_weight.restype=ct.c_double;libs[area]=lib
 source_checks[area]=dict(cxx_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),header_sha256=hashlib.sha256(header.read_bytes()).hexdigest())

# Dense scalar scan at thresholds, fit breakpoints, high cut and beyond.
energies=sorted(set([i/10000 for i in range(1,50001)]+[.029999,.03,.030001,.034999,.035,.035001,.109999,.11,.110001,1.009999,1.01,1.010001,3.799999,3.8,3.800001]))
max_scalar={area:0. for area in libs if area!='quinn'};grid_points=0
for A in [4,12,16,28,40,56,208]:
 for pdg in [2212,2112,211,-211,111]:
  for fate in [1,3,4]:
   for ke in energies:
    ref=libs['quinn'].scalar_weight(fate,ke,A,pdg);grid_points+=1
    for area in max_scalar:
     x=libs[area].scalar_weight(fate,ke,A,pdg)
     if not (math.isfinite(ref) and math.isfinite(x)):raise RuntimeError('Nonfinite scalar scan')
     max_scalar[area]=max(max_scalar[area],abs(x-ref))

totals={};maxevent={area:0. for area in libs if area!='quinn'};maxexport=0.;changed={};examples=[];count=0
with gzip.open(args.records,'rt') as f, (out/'event_replay.csv').open('w',newline='') as g:
 writer=csv.DictWriter(g,fieldnames=['entry','category','baseline','threshold_on','threshold_off','scope_qe_on','scope_qe_off']);writer.writeheader()
 for line in f:
  e=json.loads(line);count+=1
  # Export is carbon QE/DIS non-charm; primaryLepton is unused in these bodies.
  assert e['category'] in ('QE','DIS') and e['targetA']==12
  ints=[(ct.c_int*e['nPart'])(*e[k]) for k in ['pdg','status','first_daughter','last_daughter','mother']]
  doubles=[(ct.c_double*e['nPart'])(*e[k]) for k in ['px_MeV','py_MeV','pz_MeV','E_MeV']]
  values={}
  for threshold in [0,1]:
   for area,lib in libs.items():
    result=(ct.c_double*4)();lib.event_weight(e['incoming'],e['interaction_type'],e['targetA'],e['targetZ'],e['resID'],e['nPart'],*ints,*doubles,threshold,result);values[(area,threshold)]=result[0]
    if area!='quinn':maxevent[area]=max(maxevent[area],abs(result[0]-values[('quinn',threshold)]))
  on,off=values[('quinn',1)],values[('quinn',0)];maxexport=max(maxexport,abs(on-e['elastic_weight']))
  if abs(on-off)>1e-10:
   changed[e['category']]=changed.get(e['category'],0)+1
   if len(examples)<10:examples.append(dict(entry=e['chain_entry'],category=e['category'],threshold_on=on,threshold_off=off))
  for basis,w in [('unit',1.),('generator_flux',e['baseline'])]:
   key=(e['category'],basis);t=totals.setdefault(key,[0,0.,0.,0.]);t[0]+=1;t[1]+=w;t[2]+=w*on;t[3]+=w*off
  writer.writerow(dict(entry=e['chain_entry'],category=e['category'],baseline=e['baseline'],threshold_on=on,threshold_off=off,scope_qe_on=on if e['category']=='QE' else 1.,scope_qe_off=off if e['category']=='QE' else 1.))
assert maxexport<1e-9 and all(x==0 for x in maxevent.values()) and all(x==0 for x in max_scalar.values())
summary=dict(method='Complete collected standard calculator compiled with ROOT scalar/TMath::Abs/unused ChainWrapper shims. No ROOT binary validation. Fresh calculator per event avoids cache-dependent effects; cache behavior reviewed separately.',sources=source_checks,scalar_grid_points=grid_points,scalar_max_differences=max_scalar,events=count,event_max_differences=maxevent,max_difference_from_uploaded_installed_weights=maxexport,threshold_changed_events=changed,examples=examples,totals=[dict(category=k[0],basis=k[1],events=v[0],baseline=v[1],threshold_on=v[2],threshold_off=v[3],ratio_on=v[2]/v[1],ratio_off=v[3]/v[1]) for k,v in sorted(totals.items())],scope='Only exported carbon QE/DIS events containing a pre-FSI neutron; not an inclusive sample or full selection.')
(out/'replay_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({k:v for k,v in summary.items() if k not in ('sources','examples')},indent=2))
