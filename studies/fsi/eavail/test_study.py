
# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import unittest
from studies.fsi.eavail.run_eavail_study import group,predicates
class Tests(unittest.TestCase):
 def test_nminusone_retains_later_pt(self):
  cuts=['NoCut','Eavail','Pt'];r=dict(NoCut=True,Eavail=False,Pt=True)
  self.assertEqual(predicates(r,cuts),(True,False));r['Pt']=False;self.assertEqual(predicates(r,cuts),(False,False))
 def test_full_sample_nested(self):
  cuts=['NoCut','Eavail','InverseTrack','Pt'];r=dict(NoCut=True,Eavail=True,Track=False,Pt=True)
  self.assertEqual(predicates(r,cuts),(True,True));r['Track']=True;self.assertEqual(predicates(r,cuts),(False,False))
 def test_weight_groups(self):
  self.assertEqual([group(w) for w in [0,.5,1,1.5]],['zero','decreased_nonzero','unchanged','increased'])
 def test_recombination(self):
  from studies.fsi.tools.FSIProbabilityBalance import inspect_hadrons
  hs=[dict(pdg=2112,fate=1,ke_MeV=200,raw1=2),dict(pdg=211,fate=1,ke_MeV=150,raw1=1.5)]
  records,v,b,n=inspect_hadrons(hs,3,0,0,12);self.assertEqual(n,2);self.assertAlmostEqual(v['standard'],2.55);self.assertAlmostEqual(sum(b.values()),1.55)
if __name__=='__main__':unittest.main()
