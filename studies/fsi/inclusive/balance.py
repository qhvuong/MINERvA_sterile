"""Unit-baseline rate accounting. Selection never follows the FSI weight."""

# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import math
from collections import defaultdict
class Balance:
 def __init__(self): self.data=defaultdict(lambda:[0,0.,0.,0.,0.,0,0.,0.])
 def add(self,stage,policy,split,value,w):
  if not math.isfinite(w) or w<0: raise ValueError('Invalid elastic factor')
  r=self.data[(stage,policy,split,str(value))];r[0]+=1;r[1]+=w;r[2]+=w*w
  r[3]+=max(w-1.,0.);r[4]+=min(w-1.,0.);r[5]+=int(w==0.)
  r[6]+=w-1.;r[7]+=(w-1.)**2
 def rows(self):
  out=[]
  for (stage,policy,split,value),r in sorted(self.data.items()):
   n,s,s2,g,l,z,delta,d2=r
   if not math.isclose(delta,g+l,rel_tol=1e-10,abs_tol=1e-8):raise RuntimeError('Gain/loss partition failed')
   out.append(dict(stage=stage,policy=policy,split=split,value=value,events=n,sum_elastic=s,mean_elastic=s/n,gain=g,loss=l,net_delta=delta,zero_events=z,sum_delta2=d2,mean_standard_error=math.sqrt(max(0.,(d2-delta*delta/n)/(n-1))/n) if n>1 else None))
  return out
