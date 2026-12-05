#!/usr/bin/env python3
"""Run compare_flux_outputs.py on known Ryan LE files. No input mutation."""
import argparse,json,subprocess,sys
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ours-dir',type=Path,required=True)
    p.add_argument('--ryan-root',type=Path,default=Path('/pnfs/minerva/scratch/users/rhowell'))
    p.add_argument('--samples',nargs='+',default=['LE1_numu','LE13C_numu'],
                   choices=['LE1_numu','LE1_nue','LE5_numubar','LE5_nuebar','LE13C_numu','LE13C_nue'])
    p.add_argument('--hist',default='flux_E_cvweighted')
    p.add_argument('--band',default='Flux')
    p.add_argument('--flux-kind',choices=['density','integrated'],default='density')
    p.add_argument('--common-bins',action='store_true')
    p.add_argument('--dry-run',action='store_true')
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();report=[]
    helper=Path(__file__).with_name('compare_flux_outputs.py')
    for sample in a.samples:
        ours=a.ours_dir/(sample+'.root')
        matches=sorted(a.ryan_root.glob('generate_flux_2026-11-27-1*hists/'+sample+'.root'))
        row=dict(sample=sample,ours=str(ours),ryan_candidates=list(map(str,matches)))
        if not ours.is_file() or len(matches)!=1:
            row['status']='missing_or_ambiguous_input';print('SKIP',row);report.append(row);continue
        cmd=[sys.executable,str(helper),'--ours',str(ours),'--ryan',str(matches[0]),
             '--hist',a.hist,'--band',a.band,'--flux-kind',a.flux_kind,
             '--label',sample,'--output',str(a.output/sample)]
        if a.common_bins:cmd+=['--common-bins']
        print('COMMAND:',cmd,flush=True)
        if a.dry_run:row['status']='dry_run'
        else:
            result=subprocess.run(cmd,check=False)
            row['returncode']=result.returncode;row['status']='completed' if result.returncode==0 else 'failed'
        report.append(row)
    a.output.mkdir(parents=True,exist_ok=True)
    (a.output/'batch_inputs.json').write_text(json.dumps(report,indent=2)+'\n')
    if any(r['status'] in ('failed','missing_or_ambiguous_input') for r in report):sys.exit(1)
if __name__=='__main__':main()
