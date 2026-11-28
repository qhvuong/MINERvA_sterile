"""Exercise process-local override through runpy with a small fake selection.

Tests integration mechanics only, not ROOT/MAT behavior.
"""

# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import json,subprocess,sys,tempfile,textwrap,unittest
from pathlib import Path
HERE=Path(__file__).resolve().parent
class LauncherTest(unittest.TestCase):
 def test_original_selection_called_and_source_unmodified(self):
  with tempfile.TemporaryDirectory() as d:
   root=Path(d)
   def put(path,s):
    p=root/path;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(textwrap.dedent(s))
   for name in ['tools/__init__.py','config/__init__.py']:put(name,'')
   put('ROOT.py','''
   class Root:
       def GetVersion(self):return 'fake'
   class System:
       def GetLibraries(self):return 'fake'
   gROOT=Root();gSystem=System()
   ''')
   put('config/AnalysisConfig.py','''
   class AnalysisConfig:
       mc_only=True;data_only=False;exclude_universes=['all'];is_pc=False;skip_2p2h=False
       playlist='test';count=[0,1];selection_tag='unique';truth=False
   ''')
   put('config/SystematicsConfig.py','USE_SWAPPED=False\nAnaNuPDG=-14\n')
   put('config/CutConfig.py',"SAMPLE_CUTS={'Signal':['test_cut']}\nKINEMATICS_CUTS=[]\n")
   put('tools/SystematicsUniverse.py','''
   USE_MNVTUNE_V1=False
   USE_MNVTUNE_V4P3P0=False
   USE_MNVTUNE_V4P3P1=True
   USE_MNVTUNE_V4P4P1=False
   class CVPythonUniverse:
       def __init__(self,t):self.mc_intType=t
       def GetStandardWeightV4p3p0(self):return 2.
       def GetFSIWeight(self,i):return 1.5
       def GetStandardWeightV4p3p1(self):
           weight=self.GetStandardWeightV4p3p0()
           weight*=self.GetFSIWeight(1)
           return weight
   ''')
   put('selection/eventSelection.py','''
   import json
   from tools.SystematicsUniverse import CVPythonUniverse
   with open('weights.json','w') as f:json.dump([CVPythonUniverse(t).GetStandardWeightV4p3p1() for t in [1,2,3]],f)
   ''')
   source=(root/'tools/SystematicsUniverse.py').read_text()
   subprocess.run([sys.executable,str(HERE/'run_scope_selection.py'),'--fsi-scope','qe_only','--fsi-audit',str(root/'audit.json'),'--selection_tag','unique'],cwd=root,check=True,capture_output=True)
   self.assertEqual(json.loads((root/'weights.json').read_text()),[3.,2.,2.])
   self.assertEqual(json.loads((root/'audit.json').read_text())['status'],'complete')
   self.assertEqual((root/'tools/SystematicsUniverse.py').read_text(),source)
if __name__=='__main__':unittest.main()
