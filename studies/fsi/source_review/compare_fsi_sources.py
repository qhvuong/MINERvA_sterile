#!/usr/bin/env python3
"""Compare complete collected implementations and numerical coefficient arrays.

Reports exact equality and unified diffs. Whitespace/comment stripping and array
extraction are navigation aids; neither establishes full semantic equivalence.
"""

# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import argparse,collections,difflib,hashlib,itertools,json,re
from pathlib import Path

p=argparse.ArgumentParser();p.add_argument('snapshot',type=Path);p.add_argument('--output',type=Path,default=Path('studies/fsi/results/source_comparison'));args=p.parse_args()
root=args.snapshot;out=args.output;out.mkdir(parents=True,exist_ok=False)
manifest=json.loads((root/'manifest.json').read_text());groups=collections.defaultdict(list)
names={'weight_fsi.cxx','weight_fsi.h','weight_fsi_cai.cxx','weight_fsi_cai.h','weight_fsi_absorption.cxx','weight_fsi_absorption.h','genie_particle.h','genie_particle.cxx'}
for row in manifest:
 if row['status']=='copied' and Path(row['relative_path']).name in names:
  groups[Path(row['relative_path']).name].append(row)
def arrays(text):
 text=re.sub(r'/\*[\s\S]*?\*/|//[^\n]*','',text)
 result={}
 for m in re.finditer(r'\b(?:double|float)\s+(\w+)\s*\[\s*(\d+)\s*\]\s*=\s*\{([^}]+)\}',text):
  try:result[m[1]]=[float(x.strip()) for x in m[3].split(',') if x.strip()]
  except ValueError:continue
 return result
comparison=[];coefficient=[]
for name,items in sorted(groups.items()):
 for a,b in itertools.combinations(items,2):
  at=(root/a['area']/a['relative_path']).read_text();bt=(root/b['area']/b['relative_path']).read_text()
  tag=f"{a['area']}__vs__{b['area']}__{name}";same=at==bt
  comparison.append(dict(file=name,left=a['area'],right=b['area'],byte_identical=same,left_sha256=a['sha256'],right_sha256=b['sha256']))
  if not same:
   diff=''.join(difflib.unified_diff(at.splitlines(True),bt.splitlines(True),fromfile=a['requested_path'],tofile=b['requested_path'],n=5))
   (out/(tag+'.diff')).write_text(diff)
  aa,bb=arrays(at),arrays(bt)
  for key in sorted(set(aa)|set(bb)):
   if aa.get(key)!=bb.get(key):coefficient.append(dict(file=name,left=a['area'],right=b['area'],array=key,left_values=aa.get(key),right_values=bb.get(key)))
(out/'full_file_comparison.json').write_text(json.dumps(comparison,indent=2)+'\n')
(out/'coefficient_differences.json').write_text(json.dumps(coefficient,indent=2)+'\n')
landmarks=[]
pattern=re.compile(r'getWeightPoly|calcFates|calcWeights|GetElasticWeight|UseTrackingThreshold|smallKElargeWeightBuffer|lowthreshold|factor\s*=|ntot\s*==|DOELASTICFSI|doElasticFSI|fsi_config|m_reweighQE|fLastEntry|mc_intType\s*[!=]=')
for row in manifest:
 if row['status']!='copied':continue
 file=root/row['area']/row['relative_path'];text=file.read_text()
 hits=[dict(line=i,text=line) for i,line in enumerate(text.splitlines(),1) if pattern.search(line)]
 if hits:landmarks.append(dict(area=row['area'],file=row['relative_path'],hits=hits))
(out/'source_landmarks.json').write_text(json.dumps(landmarks,indent=2)+'\n')
print('Compared {} complete file pairs; {} differ. {} coefficient-array differences.'.format(len(comparison),sum(not x['byte_identical'] for x in comparison),len(coefficient)))
print('Review full diffs and source context: hashes/array equality alone do not establish equivalent behavior.')
