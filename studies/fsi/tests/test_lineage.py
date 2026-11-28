
# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import unittest
from studies.fsi.tools.FSILineage import observations,serialize_event

class LineageTest(unittest.TestCase):
    def vectors(self):return [[2112,2112],[14,1],[1,-1],[1,-1],[-1,0],[100.,100.],[0.,0.],[0.,0.],[1000.,1000.]]
    def test_dis_unchanged(self):
        r=observations({'record_index':0},self.vectors(),3,12)
        self.assertEqual(r['lineage_check'],'energy_and_direction_compatible')
        self.assertEqual(r['energy_residual_MeV'],0)
    def test_direction_change_without_energy_change(self):
        v=self.vectors();v[5][1]=0;v[6][1]=100
        r=observations({'record_index':0},v,3,12)
        self.assertEqual(r['lineage_check'],'energy_compatible_but_direction_changed')
    def test_species_change_not_called_no_scattering(self):
        v=self.vectors();v[0][1]=2212
        self.assertEqual(observations({'record_index':0},v,3,12)['lineage_check'],'different_daughter_species')
    def test_qe_binding_offset(self):
        v=self.vectors();v[8][1]=975;v[5][1]=90
        r=observations({'record_index':0},v,1,12)
        self.assertEqual(r['energy_residual_MeV'],0)
        self.assertEqual(r['lineage_check'],'energy_and_direction_compatible')
    def test_broken_link(self):
        v=self.vectors();v[4][1]=-1
        self.assertEqual(observations({'record_index':0},v,3,12)['lineage_check'],'daughter_backlink_mismatch')
    def test_invalid_daughter(self):
        v=self.vectors();v[2][0]=-1
        self.assertEqual(observations({'record_index':0},v,3,12)['lineage_check'],'invalid_daughter_range')
    def test_serialized_full_record(self):
        v=self.vectors();r=serialize_event([ -14,13,0,3,12,6,0,2],v,[[0,1],[0,0],[0,0]],1,2)
        self.assertEqual(r['first_daughter'],[1,-1]);self.assertEqual(r['E_MeV'],[1000,1000])

if __name__=='__main__':unittest.main()
