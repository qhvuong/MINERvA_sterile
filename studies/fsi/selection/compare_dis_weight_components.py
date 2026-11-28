#!/usr/bin/env python3
"""Compare two completed component dumps. Requires only standard Python."""

# Resolve production imports when this study is run directly.
import sys as _fsi_sys
from pathlib import Path as _FSIPath
_fsi_repo = _FSIPath(__file__).resolve().parents[3]
if str(_fsi_repo) not in _fsi_sys.path:
    _fsi_sys.path.append(str(_fsi_repo))


import argparse
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from studies.fsi.tools.FSIEventPair import compare_runs

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--v430',required=True)
    parser.add_argument('--v431',required=True)
    parser.add_argument('--output',required=True)
    args=parser.parse_args()
    summary=compare_runs(args.v430,args.v431,args.output)
    print('Comparison: {} ({} matched events)'.format(summary['status'],summary['matched_events']))
    for row in summary['totals']:
        print(row)
    sys.exit(0 if summary['status']=='passed' else 1)
