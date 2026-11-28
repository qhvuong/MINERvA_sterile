
# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[4]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import hashlib,json,subprocess,sys,tempfile,unittest
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]

class SourceReviewTests(unittest.TestCase):
 def compare(self,left,right):
  self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
  root=Path(self.tmp.name);snapshot=root/'snapshot';snapshot.mkdir();manifest=[]
  for area,text in [('a',left),('b',right)]:
   f=snapshot/area/'weight_fsi.cxx';f.parent.mkdir();f.write_text(text)
   manifest.append(dict(area=area,relative_path='weight_fsi.cxx',status='copied',sha256=hashlib.sha256(text.encode()).hexdigest(),requested_path=str(f)))
  (snapshot/'manifest.json').write_text(json.dumps(manifest));out=root/'comparison'
  subprocess.run([sys.executable,str(ROOT/'compare_fsi_sources.py'),str(snapshot),'--output',str(out)],check=True,capture_output=True)
  return out
 def test_equal_coefficients_do_not_hide_changed_scope(self):
  out=self.compare('double p[2]={1,2};\nif(type!=1)return 1;\n','double p[2]={1,2};\n')
  self.assertFalse(json.loads((out/'full_file_comparison.json').read_text())[0]['byte_identical'])
  self.assertEqual(json.loads((out/'coefficient_differences.json').read_text()),[])
  self.assertTrue(list(out.glob('*.diff')))
 def test_changed_coefficient_and_added_array_reported(self):
  out=self.compare('double p[2]={1,2};\n','double p[2]={1,3};\ndouble q[1]={4};\n')
  changed=json.loads((out/'coefficient_differences.json').read_text())
  self.assertEqual({r['array'] for r in changed},{'p','q'})
 def test_collector_copies_complete_user_source_without_mutation(self):
  with tempfile.TemporaryDirectory() as d:
   root=Path(d);repo=root/'analysis';repo.mkdir();src=root/'MAT-MINERvA/weighters/weight_fsi.cxx';src.parent.mkdir(parents=True);src.write_text('complete test source\n')
   out=root/'snapshot'
   subprocess.run([sys.executable,str(ROOT/'collect_fsi_sources.py'),'--analysis-dir',str(repo),'--output',str(out)],check=True,capture_output=True)
   self.assertEqual(src.read_text(),'complete test source\n')
   self.assertEqual((out/'quinn/MAT-MINERvA/weighters/weight_fsi.cxx').read_text(),src.read_text())
   rows=json.loads((out/'manifest.json').read_text());self.assertTrue(any(r['status']=='unavailable' for r in rows));self.assertTrue(out.with_suffix('.zip').is_file())

if __name__=='__main__':unittest.main()
