#!/usr/bin/env python3
"""Prepare an isolated legacy-template control, then compare fixed hypotheses.

Both cases use identical CC inputs, nu+e null predictions and Flux universes.
The control restores the earlier selected-sample electron-energy/L/E templates
and the earlier nu+e oscillation formula. Chi-square values are diagnostic,
using a fixed covariance without flux profiling, not a new best fit.
"""
import argparse
import copy
import json
from pathlib import Path
import sys


def prepare(args):
    original=json.loads(args.original_config.read_text())
    config=json.loads(args.new_config.read_text())
    section=copy.deepcopy(config[args.new_set])
    source=original[args.source_set]
    if args.control_set in config or args.output.exists():
        raise FileExistsError('Use a new control-set name and output configuration path')
    elastic=[k for k,v in section.items() if isinstance(v,dict) and v.get('flux_oscillation_model')]
    if not elastic:raise ValueError('No inclusive flux models found in the new set')
    for key in elastic:
        template=source[key]['prediction_template_2d']
        if not Path(template).is_file():raise FileNotFoundError('Legacy template missing: '+template)
        section[key].pop('flux_oscillation_model')
        section[key].pop('electron_resolution_approximation',None)
        section[key]['prediction_template_2d']=template
        # Explicitly allow the same true-electron-energy reference for the
        # control. This does not introduce any migration or efficiency model.
        section[key]['allow_truth_prediction']=True
        expected=copy.deepcopy(config[args.new_set][key])
        for k in ('flux_oscillation_model','electron_resolution_approximation'):expected.pop(k,None)
        expected['prediction_template_2d']=template;expected['allow_truth_prediction']=True
        assert section[key]==expected
        print('Control template:',key,template)
    for key,value in section.items():
        if key not in elastic:
            assert value==config[args.new_set][key]
            if isinstance(value,dict):
                print('\nCC INPUTS:',key)
                for k,v in value.items():print(' ',k,'=',v)
    config[args.control_set]=section
    with args.output.open('x') as f:json.dump(config,f,indent=2);f.write('\n')
    print('\nWrote',args.output,'control set:',args.control_set)


def compare(args):
    import numpy as np
    # AnalysisConfig parses argv at import time. Keep these tool options out.
    sys.argv=[sys.argv[0]]
    sys.path.insert(0,str(args.repo.resolve()))
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    from tools.StitchedHistogram import StitchedHistogram
    from tools.NuEElasticFluxModel import histogram_values
    ROOT.gROOT.SetBatch(True)
    if args.output.exists():raise FileExistsError(args.output)
    config=json.loads(args.hist_config.read_text())
    def load(path):
        hist=StitchedHistogram('sample')
        hist.SetHistConfig(str(args.hist_config.resolve()))
        hist.Load(str(path))
        return hist
    old,new=load(args.old_root),load(args.new_root)
    if old.elastic_flux_models:raise ValueError('Control unexpectedly contains new flux models')
    if not new.elastic_flux_models:raise ValueError('New file has no embedded flux models')
    n=old.mc_hist.GetNbinsX()
    if n!=new.mc_hist.GetNbinsX():raise ValueError('Old/new bin counts differ')
    def check(a,b,label):
        try:np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-9)
        except AssertionError as error:raise AssertionError(label+': '+str(error)) from error
        return float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    def universes(hist):return np.array([histogram_values(h) for h in hist.GetVertErrorBand('Flux').GetHists()])
    base=histogram_values(new.mc_hist);data=histogram_values(new.data_hist)
    equality={
        'mc_max_difference':check(histogram_values(old.mc_hist),base,'null MC'),
        'data_max_difference':check(histogram_values(old.data_hist),data,'data'),
        'flux_max_difference':check(universes(old.mc_hist),universes(new.mc_hist),'paired null Flux universes'),
        'covariance_max_difference':check(old.GetCovarianceMatrix(),new.GetCovarianceMatrix(),'null covariance'),
        'sans_flux_covariance_max_difference':check(old.GetCovarianceMatrix(True),new.GetCovarianceMatrix(True),'sans-flux covariance'),
    }
    # Same ordering and local-bin identity are required, not just same totals.
    check(histogram_values(old.elastic_id),histogram_values(new.elastic_id),'elastic IDs')
    check(histogram_values(old.ratio_id),histogram_values(new.ratio_id),'ratio IDs')
    check(histogram_values(old.beam_id),histogram_values(new.beam_id),'beam IDs')
    for name,bounds in config.items():
        if name not in old.mc_hists or name not in new.mc_hists:raise ValueError('Histogram config/sample mismatch: '+name)
        check(histogram_values(old.mc_hists[name]),histogram_values(new.mc_hists[name]),name+' local MC')
        indices=list(range(int(bounds['start']),int(bounds['end'])+1))
        if not indices or indices[-1]>=n:raise ValueError('Invalid sample range '+name)
    covered=sorted(i for bounds in config.values() for i in range(int(bounds['start']),int(bounds['end'])+1))
    if covered!=list(range(n)):raise ValueError('Histogram config does not partition the stitched bins')
    cc=np.flatnonzero(histogram_values(new.elastic_id)==0)
    inverse=new.GetInverseCovarianceMatrix()
    points=[('null',0,0,0,0),('zero_mixing',5,0,0,0),('zero_dm2',0,.02,.01,0),
            ('e_only',5,.02,0,0),('mu_only',5,0,.01,0),('mixed_dm5',5,.02,.01,0),('mixed_dm40',40,.02,.01,0)]
    records=[]
    for label,*params in points:
        old.OscillateHistogram(*params);new.OscillateHistogram(*params)
        oh,nh=old.GetOscillatedHistogram(),new.GetOscillatedHistogram()
        ov,nv=histogram_values(oh),histogram_values(nh)
        check(ov[cc],nv[cc],label+' CC spectra')
        check(universes(oh)[:,cc],universes(nh)[:,cc],label+' CC Flux universes')
        if label in ('null','zero_mixing','zero_dm2'):
            check(ov,base,label+' old null');check(nv,base,label+' new null')
        ro,rn=data-ov,data-nv
        record=dict(point=label,dm2=params[0],ue=params[1],umu=params[2],utau=params[3],
                    chi2_old_fixed_covariance=float(ro@inverse@ro),chi2_new_fixed_covariance=float(rn@inverse@rn),
                    old=ov.tolist(),new=nv.tolist(),difference=(nv-ov).tolist(),samples={})
        for sample in new.elastic_flux_models:
            bounds=config[sample];indices=slice(bounds['start'],bounds['end']+1)
            record['samples'][sample]=dict(old=ov[indices].tolist(),new=nv[indices].tolist(),
                old_total=float(ov[indices].sum()),new_total=float(nv[indices].sum()),
                max_bin_absolute_difference=float(np.max(np.abs(nv[indices]-ov[indices]))))
        records.append(record)
        print(label,'chi2 old/new:',record['chi2_old_fixed_covariance'],record['chi2_new_fixed_covariance'])
    report=dict(status='passed',old_root=str(args.old_root),new_root=str(args.new_root),
                hist_config=str(args.hist_config),null_equality=equality,
                diagnostic='Fixed covariance; no flux profiling or parameter minimization. This is not a best-fit comparison.',
                interpretation='Template source and oscillation channel treatment change together; their effects are not separated by this two-case comparison.',
                points=records)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open('x') as f:json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print('PASS: same null/data/covariance/paired universes and unchanged CC predictions. Wrote',args.output)


def main():
    ap=argparse.ArgumentParser(description=__doc__);sub=ap.add_subparsers(dest='action',required=True)
    p=sub.add_parser('prepare')
    p.add_argument('--original-config',type=Path,required=True)
    p.add_argument('--source-set',required=True)
    p.add_argument('--new-config',type=Path,required=True)
    p.add_argument('--new-set',required=True)
    p.add_argument('--control-set',required=True)
    p.add_argument('--output',type=Path,required=True)
    p=sub.add_parser('compare')
    p.add_argument('--repo',type=Path,required=True)
    p.add_argument('--old-root',type=Path,required=True)
    p.add_argument('--new-root',type=Path,required=True)
    p.add_argument('--hist-config',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    (prepare if args.action=='prepare' else compare)(args)

if __name__=='__main__':main()
