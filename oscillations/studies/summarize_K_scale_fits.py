#!/usr/bin/env python3
"""Summarize the 16 K/scale fits and collect a compact, ROOT-free review archive.

Run from the usual analysis environment. No fits or Git operations are performed.
ROOT inputs are not modified or copied. Current sources are captured separately;
they are not claimed to be the exact source versions used by earlier fits.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import zipfile


def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()


def inspect_result(path,mode,k,scale):
    d=json.loads(path.read_text());p=d['parameters'];old=d['null'];new=d['best']
    row=dict(mode=mode,K=k,scale=scale,status='OK',null_chi2=float(d['chi2_null']),
        best_chi2=float(d['chi2_best']),delta_chi2=float(d['delta_chi2']),
        null_residual=float(old['residual_chi2']),null_penalty=float(old['pull_penalty']),
        best_residual=float(new['residual_chi2']),best_penalty=float(new['pull_penalty']),
        dm2=float(p['dm2']),Ue4_sq=float(p['ue4_sq']),Umu4_sq=float(p['umu4_sq']),Utau4_sq=float(p['utau4_sq']))
    for key,value in row.items():
        if isinstance(value,float) and not math.isfinite(value):raise ValueError('Nonfinite '+key)
    checks=[(d['k']==k,'K does not match requested directory'),
        (math.isclose(float(d['flux_scale']),scale),'Scale does not match requested directory'),
        (d['hist_config_tag']==f'p8_LEME_generalized_{mode}_v1','Unexpected input tag'),
        (d['flux_source']=='residual','Flux source is not residual'),
        (not d['exclude_ratios_from_profiling'],'Ratio exclusion was enabled'),
        (d['n_profile_bins']==d['n_score_bins'],'Not all scored bins were profiled'),
        (math.isclose(row['null_chi2']-row['best_chi2'],row['delta_chi2'],rel_tol=1e-8,abs_tol=1e-6),'Delta chi2 does not close'),
        (math.isclose(row['null_residual']+row['null_penalty'],row['null_chi2'],rel_tol=1e-8,abs_tol=1e-6),'Null decomposition does not close'),
        (math.isclose(row['best_residual']+row['best_penalty'],row['best_chi2'],rel_tol=1e-8,abs_tol=1e-6),'Best decomposition does not close'),
        (row['best_chi2']<=row['null_chi2']+1e-6,'Best fit is worse than null')]
    issues=[msg for ok,msg in checks if not ok]
    if issues:row['status']='CHECK'
    row['n_bins']=d['n_score_bins']
    row['n_profile_bins']=d['n_profile_bins']
    row['n_universes']=d.get('n_universes')
    row['full_rank']=d.get('full_rank')
    row['appearance_amplitude']=4*row['Ue4_sq']*row['Umu4_sq']
    row['muon_disappearance_amplitude']=4*row['Umu4_sq']*(1-row['Umu4_sq'])
    row['Ue4_at_zero']=abs(row['Ue4_sq'])<1e-8
    row['Umu4_near_half']=abs(row['Umu4_sq']-.5)<.02
    row['fit_json']=str(path)
    # These flags describe the point, not the correctness of the template.
    return row,d,issues


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-root',type=Path,help='Default: newest K_scale_fits_* directory')
    parser.add_argument('--repo',type=Path,default=Path.cwd().parent if Path.cwd().name=='oscillations' else Path.cwd())
    args=parser.parse_args()
    root=args.results_root
    if root is None:
        candidates=[p for p in Path('/exp/minerva/data/users/qvuong/studies').glob('K_scale_fits_*') if p.is_dir()]
        if not candidates:parser.error('No K_scale_fits_* directory found; pass --results-root')
        root=max(candidates,key=lambda p:p.name)
    root=root.resolve();repo=args.repo.resolve()
    if not root.is_dir():parser.error('Missing results directory: '+str(root))
    print('Results:',root)
    rows=[];reports={};issues=[];archive_files={}
    for mode in ('direct','ratio'):
        for scale in (1.,3.5):
            for k in (20,30,50,116):
                name=f'{mode}_K{k}_s{scale:g}';folder=root/name
                paths=sorted(folder.glob('*_fit.json'))
                if len(paths)!=1:
                    rows.append(dict(mode=mode,K=k,scale=scale,status='MISSING' if not paths else 'AMBIGUOUS'))
                    issues.append(dict(fit=name,error=f'Expected one fit JSON, found {len(paths)}'))
                else:
                    try:
                        row,d,problems=inspect_result(paths[0],mode,k,scale)
                        rows.append(row);reports[name]=d
                        if problems:issues.append(dict(fit=name,error=problems))
                    except (ValueError,KeyError,TypeError) as exc:
                        rows.append(dict(mode=mode,K=k,scale=scale,status='INVALID'))
                        issues.append(dict(fit=name,error=str(exc)))
                for pattern in ('*_fit.json','*.csv','*.png'):
                    for p in folder.glob(pattern):
                        if p.is_file():archive_files['results/'+str(p.relative_to(root))]=p
                log=root/(name+'.log')
                if log.is_file():archive_files['results/'+log.name]=log
    # All input arrays/configurations must agree within a mode across K and scale.
    for mode in ('direct','ratio'):
        members=[(name,d) for name,d in reports.items() if name.startswith(mode+'_')]
        if not members:continue
        first,reference=members[0]
        for name,d in members[1:]:
            for key in ('root_file','hist_config_contents','data','nonflux_residual_covariance'):
                if d.get(key)!=reference.get(key):issues.append(dict(fit=name,error='Input differs from '+first+': '+key))
            if d['null']['prediction']!=reference['null']['prediction']:
                issues.append(dict(fit=name,error='Null prediction differs from '+first))
    print(f"{'Fit':25} {'status':8} {'null':>9} {'best':>9} {'delta':>9} {'dm2':>9} {'Ue4^2':>10} {'Umu4^2':>10} {'Utau4^2':>10} {'best pen':>10}")
    lines=[]
    for r in rows:
        name=f"{r['mode']}_K{r['K']}_s{r['scale']:g}"
        if 'best_chi2' not in r:line=f"{name:25} {r['status']:8}"
        else:line=(f"{name:25} {r['status']:8} {r['null_chi2']:9.3f} {r['best_chi2']:9.3f} "
            f"{r['delta_chi2']:9.3f} {r['dm2']:9.3f} {r['Ue4_sq']:10.6f} {r['Umu4_sq']:10.6f} {r['Utau4_sq']:10.6f} {r['best_penalty']:10.3f}")
        print(line);lines.append(line)
    summary=root/'fit_comparison.csv'
    fields=list(dict.fromkeys(key for r in rows for key in r))
    with summary.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    (root/'fit_comparison.txt').write_text('\n'.join(lines)+'\n')
    source_names=['oscillations/fitData_normalizedFluxPrior.py','oscillations/stitch.py',
        'tools/StitchedHistogram.py','tools/StitchSamples.py','tools/SwappedFlux.py','tools/Fitters.py',
        'oscillations/stitch_input_files.json','studies/validate_swapped_flux.py',
        'oscillations/studies/validate_swapped_flux.py']
    for mode in ('direct','ratio'):source_names.append(f'oscillations/HIST_CONFIG_p8_LEME_generalized_{mode}_v1.json')
    missing_sources=[]
    for name in source_names:
        p=repo/name
        if p.is_file():archive_files['current_sources/'+name]=p
        else:missing_sources.append(name)
    # Include the swapped configurations that select era/PDG/flux normalization.
    for config in ('CCNuESwap','CCAntiNuESwap'):
        for p in (repo/'configs'/config/'config').glob('*.py'):
            archive_files['current_sources/'+str(p.relative_to(repo))]=p
    for p in (summary,root/'fit_comparison.txt'):archive_files[p.name]=p
    manifest=dict(results_root=str(root),repo=str(repo),expected_fits=16,parsed_fits=len(reports),
        issues=issues,missing_optional_sources=missing_sources,
        note='Sources are current snapshots, not guaranteed historical run versions. ROOT files are not included.',
        files={name:dict(bytes=p.stat().st_size,sha256=digest(p)) for name,p in archive_files.items()})
    audit=root/'fit_review_manifest.json';audit.write_text(json.dumps(manifest,indent=2)+'\n')
    archive=root/'K_scale_fit_review.zip'
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for name,p in archive_files.items():z.write(p,name)
        z.write(audit,audit.name)
    print('\nParsed:',len(reports),'/ 16; review issues:',len(issues))
    for issue in issues:print('CHECK:',issue)
    print('CSV:',summary)
    print('Upload:',archive)

if __name__=='__main__':main()
