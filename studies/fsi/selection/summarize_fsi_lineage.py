#!/usr/bin/env python3
"""Summarize parent/daughter observations; does not declare true GENIE fates."""

# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import csv,gzip,json,sys
from pathlib import Path
from collections import defaultdict
p=Path(sys.argv[1]);a=json.loads((p/'audit.json').read_text())
if a.get('status')!='complete' or a.get('version',0)<6:raise SystemExit('Need completed lineage run (version >=6)')
d=defaultdict(lambda:dict(hadrons=0,gain=0.,loss=0.));examples=[]
with gzip.open(p/'hadrons.csv.gz','rt') as f:
 for r in csv.DictReader(f):
  if r['category'] not in ('QE','DIS') or r['targetA']!='12' or r['pdg']!='2112':continue
  key=(r['category'],r['fate'],r['lineage_check']);row=d[key];row['hadrons']+=1
  delta=float(r['effective1'])-1;row['gain']+=max(0,delta);row['loss']+=min(0,delta)
  if r['fate']=='1' and r['lineage_check']!='energy_and_direction_compatible' and len(examples)<20:examples.append(r)
print('Carbon-neutron observations: category inferred_fate check count gain loss')
for key,value in sorted(d.items()):print(*key,value)
print('Examples needing inspection:',json.dumps(examples,indent=2))
print('These are kinematic/topology checks; true RescatterCode is not available.')
