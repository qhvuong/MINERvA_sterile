"""Execute the exact collected Cai scalar functions, independent of ROOT.

Does not execute the particle classifier or histogram-based getWeight interface.
Unused ROOT includes are replaced by forward declarations and TString alias;
read("") is a no-op, as in the original. Calculation function bodies unchanged.
"""

# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import ctypes as ct,csv,json,re,subprocess
from pathlib import Path

root=Path('studies/fsi/results/source_snapshot/tejin_dan_v21/Ana/PlotUtils/PlotUtils');out=Path('studies/fsi/results/cai_scalar');out.mkdir(parents=True,exist_ok=True)
source=(root/'weight_fsi_cai.cxx').read_text();header=(root/'weight_fsi_cai.h').read_text()
def extract(name):
 scrub=re.sub(r'//[^\n]*|/\*[\s\S]*?\*/|"(?:\\.|[^"\\])*"',lambda m:' '*len(m[0]),source)
 start=scrub.index(name);start=scrub.rfind('\n',0,start)+1;opening=scrub.index('{',start);depth=0
 for i in range(opening,len(scrub)):
  depth+=scrub[i]=='{';depth-=scrub[i]=='}'
  if depth==0:return source[start:i+1]
 raise RuntimeError(name)
declaration=re.sub(r'^\s*#include[^\n]*','',header,flags=re.M).replace('private:','public:')
shim='''#include <string>
#include <vector>
#include <map>
#include <iostream>
#include <cmath>
#include <stdexcept>
using TString=std::string;
class TH1D;class TH2D;class TFile;
namespace TMath {double DegToRad(){return std::acos(-1.)/180.;}}
'''
body=shim+declaration+'\nusing namespace PlotUtils;\nvoid weight_fsi_cai::read(const TString f){if(!f.empty())throw std::runtime_error("No histogram path in scalar replay");}\n'
body+='\n'.join(extract(name) for name in ['double weight_fsi_cai::getGenieBE','double weight_fsi_cai::getWeightInternalRik','double* weight_fsi_cai::polySwitcher'])
body+='\nextern "C" double scalar(int config,int nu,int A,int mode,double ke){weight_fsi_cai w("",nu?2212:2112,true,nu,config);return w.getWeightInternalRik(ke,A,mode,config);}\n'
(out/'cai_scalar.cc').write_text(body);library=(out/'cai_scalar.so').resolve()
r=subprocess.run(['g++','-std=c++14','-O2','-fPIC','-shared',str(out/'cai_scalar.cc'),'-o',str(library)],capture_output=True,text=True);(out/'compiler.log').write_text(r.stdout+r.stderr)
if r.returncode:raise RuntimeError(r.stderr)
lib=ct.CDLL(str(library));lib.scalar.argtypes=[ct.c_int]*4+[ct.c_double];lib.scalar.restype=ct.c_double
rows=[]
for config in [0,1,2,3,4]:
 for nu in [0,1]:
  for A in [12,16,40,56,208]:
   for mode in [1,3,4,11]:
    for ke in [.029999,.03,.034999,.035,.035001,.05,.1,.109999,.11,.110001,.2,.5,1.,1.009999,1.01,1.010001,2.,3.8,5.,10.]:
     rows.append(dict(config=config,neutrino_mode=nu,targetA=A,inferred_mode=mode,KE_GeV=ke,weight=lib.scalar(config,nu,A,mode,ke)))
with (out/'cai_scalar_grid.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
summary=dict(method='Exact scalar function bodies compiled with class access opened; ROOT data/histogram/particle interfaces not exercised.',config4_all_unity=all(r['weight']==1 for r in rows if r['config']==4),config1_no_scattering_all_unity=all(r['weight']==1 for r in rows if r['config']==1 and r['inferred_mode']==1),config2_default_carbon_no_scatter=[r for r in rows if r['config']==2 and r['neutrino_mode']==1 and r['targetA']==12 and r['inferred_mode']==1 and r['KE_GeV'] in [.05,.1,.2,.5,1.,2.,5.]])
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
