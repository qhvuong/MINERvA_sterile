
# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import unittest
from studies.fsi.inclusive.balance import Balance
class Tests(unittest.TestCase):
 def test_compensation_and_zero(self):
  b=Balance()
  for w in [0.,1.,2.]:b.add('all','on','all','all',w)
  r=b.rows()[0];self.assertEqual(r['mean_elastic'],1.);self.assertEqual(r['gain'],1.);self.assertEqual(r['loss'],-1.);self.assertEqual(r['zero_events'],1)
 def test_selection_can_change_mean(self):
  b=Balance()
  for w in [0.,2.]:b.add('inclusive','on','all','all',w)
  b.add('selected','on','all','all',2.)
  rs={r['stage']:r for r in b.rows()};self.assertEqual(rs['inclusive']['mean_elastic'],1);self.assertEqual(rs['selected']['mean_elastic'],2)
 def test_single_event(self):
  b=Balance();b.add('all','on','all','all',1.5);self.assertIsNone(b.rows()[0]['mean_standard_error'])
 def test_invalid(self):
  for w in [-1,float('inf'),float('nan')]:
   with self.assertRaises(ValueError):Balance().add('all','on','all','all',w)
if __name__=='__main__':unittest.main()
