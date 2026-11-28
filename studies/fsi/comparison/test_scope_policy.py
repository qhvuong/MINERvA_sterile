
# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import math,unittest
from studies.fsi.comparison.FSIScopeStudy import scope_weight

class Universe:
    def __init__(self,t,b,f):self.mc_intType=t;self.b=b;self.f=f;self.calls=0
    def GetStandardWeightV4p3p0(self):return self.b
    def GetFSIWeight(self,i):self.calls+=1;assert i==1;return self.f

class ScopeTests(unittest.TestCase):
    def test_qe_and_nonqe_invariants(self):
        for t in (1,2,3,4,8):
            u=Universe(t,2.,1.7)
            self.assertEqual(scope_weight(u,'none'),2.)
            self.assertEqual(scope_weight(u,'all'),3.4)
            self.assertEqual(scope_weight(u,'qe_only'),3.4 if t==1 else 2.)
    def test_zero_elastic_events_are_restored_only_outside_scope(self):
        self.assertEqual(scope_weight(Universe(3,2.,0.),'qe_only'),2.)
        self.assertEqual(scope_weight(Universe(1,2.,0.),'qe_only'),0.)
    def test_threshold_getter_only_used_for_qe(self):
        def fail(u):raise RuntimeError('Should not be called for non-QE')
        self.assertEqual(scope_weight(Universe(3,2.,0.),'qe_only_legacy_threshold',fail),2.)
        self.assertEqual(scope_weight(Universe(1,2.,0.),'qe_only_legacy_threshold',lambda u:4.),8.)
    def test_zero_baseline_no_division(self):
        self.assertEqual(scope_weight(Universe(1,0.,0.),'qe_only'),0.)
    def test_nonfinite_rejected(self):
        with self.assertRaises(RuntimeError):scope_weight(Universe(1,2.,math.nan),'all')

if __name__=='__main__':unittest.main()
