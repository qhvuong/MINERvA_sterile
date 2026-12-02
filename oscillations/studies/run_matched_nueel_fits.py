#!/usr/bin/env python3
"""Matched old/new nu+e fits using the existing normalized-prior implementation.

Keeps CC inputs, data, null predictions, full-rank scale-1 flux prior, production
multistart search, physical constraints and random seed common. No plots.
"""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import sys
import hashlib
import numpy as np


def physical_objective(x, evaluate):
    """Keep an optimizer trial outside the physical simplex out of the model."""
    x=np.asarray(x,float)
    if not np.isfinite(x).all():return 1e12
    violation=max(0.,-float(x[0]))+float(np.maximum(-x[1:],0).sum())+max(0.,float(x[1:].sum()-1.))
    if violation>1e-12:return 1e12+1e8*violation
    return float(evaluate(x))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--repo',required=True,type=Path)
    ap.add_argument('--old-root',required=True,type=Path)
    ap.add_argument('--new-root',required=True,type=Path)
    ap.add_argument('--hist-config',required=True,type=Path)
    ap.add_argument('--output-dir',required=True,type=Path)
    ap.add_argument('--seed',type=int,default=271828)
    ap.add_argument('--null-only',action='store_true')
    a=ap.parse_args()
    for path in (a.repo/'oscillations/fitData_normalizedFluxPrior.py',a.repo/'tools/Fitters.py',a.old_root,a.new_root,a.hist_config):
        if not path.is_file():raise FileNotFoundError(path)
    if a.output_dir.exists():raise FileExistsError('Use a new output directory: '+str(a.output_dir))
    sys.argv=[sys.argv[0]]
    sys.path.insert(0,str(a.repo.resolve()));os.environ.setdefault('CCNUEROOT',str(a.repo.resolve()))
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
    from tools.StitchedHistogram import StitchedHistogram
    from tools.Fitters import OscillationFitter
    from tools.NuEElasticFluxModel import histogram_values
    path=a.repo/'oscillations/fitData_normalizedFluxPrior.py'
    spec=importlib.util.spec_from_file_location('existing_normalized_prior',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    def load(path):
        h=StitchedHistogram('sample',include_shared_ratio_stats=True)
        h.SetHistConfig(str(a.hist_config.resolve()));h.Load(str(path));return h
    histograms={'old':load(a.old_root),'new':load(a.new_root)}
    if histograms['old'].elastic_flux_models:raise ValueError('Old control contains new flux models')
    if not histograms['new'].elastic_flux_models:raise ValueError('New input contains no embedded models')
    def inputs(h):
        data=histogram_values(h.GetDataHistogram());mc=histogram_values(h.GetMCHistogram())
        shifts=np.asarray(h.GetAMatrix(),float)
        data_hist=h.GetDataHistogram()
        band=data_hist.GetVertErrorBand('Flux')
        if shifts.shape!=(1000,len(data)) or not band or band.GetNHists()!=1000:
            raise ValueError('Require paired 1000-universe MC/data bands')
        shifts=np.array([histogram_values(band.GetHist(i))-data for i in range(1000)])-shifts
        return data,mc,h.GetCovarianceMatrix(True),h.GetCovarianceMatrix(False),shifts
    old_inputs=inputs(histograms['old']);new_inputs=inputs(histograms['new'])
    for label,o,n in zip(('data','null MC','nonflux covariance','full covariance','residual Flux shifts'),old_inputs,new_inputs):
        np.testing.assert_allclose(o,n,rtol=1e-10,atol=1e-9,err_msg='Old/new '+label+' differs')
    data,mc,nonflux,full,shifts=new_inputs
    covariance_check=module.NormalizedFluxPrior(nonflux,shifts,scale=1.)
    covariance_check.assert_flux_covariance(full-nonflux)
    prior=module.RetainedModeFluxPrior(nonflux,shifts,k=None,profile_bins=None,scale=1.)
    null_score,null_residual,null_penalty,_=prior.evaluate(data-mc)
    np.testing.assert_allclose(null_score,(data-mc)@np.linalg.solve(full,data-mc),rtol=1e-9,atol=1e-7)
    report=dict(status='null_checked',seed=a.seed,old_root=str(a.old_root),new_root=str(a.new_root),
                hist_config=str(a.hist_config),flux_source='residual',flux_scale=1.,
                n_universes=1000,retained_modes=prior.K,full_rank=prior.full_K,n_bins=len(data),
                chi2_null=null_score,null_residual_chi2=null_residual,null_pull_penalty=null_penalty,
                notes=['Same normalized prior and full available rank in both fits; no Nprof truncation.',
                       'Same existing production DoFit bounds, simplex constraint and multistart seeds.',
                       'Same numpy random seed before each DoFit; infeasible objective trials receive a finite large penalty.',
                       'Tau scattering retains the documented muon-cross-section approximation.',
                       'Diagnostic CC inputs are those in the already matched ROOT files; no selection inputs changed.'],
                source_sha256={str(p.relative_to(a.repo)):hashlib.sha256(p.read_bytes()).hexdigest() for p in
                               (a.repo/'tools/Fitters.py',a.repo/'oscillations/fitData_normalizedFluxPrior.py')},fits={})
    a.output_dir.mkdir(parents=True)
    output=a.output_dir/'matched_fit_results.json'
    def save():output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    save()
    print('MATCHED NULL: chi2 =',null_score,'residual =',null_residual,'penalty =',null_penalty,flush=True)
    print('Prior: K =',prior.K,'/',prior.full_K,'scale = 1; 1000 universes; bins =',len(data),flush=True)
    if a.null_only:return
    def prediction(h,x):
        h.OscillateHistogram(100.*x[0],*x[1:]);return histogram_values(h.GetOscillatedHistogram())
    best_points={}
    for label,h in histograms.items():
        class MatchedFitter(OscillationFitter):
            def CalChi2(self,x):
                return physical_objective(x,lambda xx:prior.evaluate(data-prediction(h,xx))[0])
        print('\n===== FIT',label.upper(),'=====',flush=True)
        np.random.seed(a.seed)
        fitter=MatchedFitter(h,exclude='',marginalize_flux=False,hist_config=str(a.hist_config.resolve()))
        score,params=fitter.DoFit()
        x=np.array([params['m']/100.,params['ue4'],params['umu4'],params['utau4']])
        if x[1:].sum()>1+1e-12 or np.any(x<0):raise ValueError('Returned best fit is outside the model domain')
        pred=prediction(h,x);total,residual,penalty,shift=prior.evaluate(data-pred)
        np.testing.assert_allclose(total,score,rtol=1e-9,atol=1e-7)
        best_points[label]=x
        report['fits'][label]=dict(chi2_best=total,delta_chi2=null_score-total,residual_chi2=residual,pull_penalty=penalty,
                                  parameters=dict(dm2=float(params['m']),ue4_sq=float(x[1]),umu4_sq=float(x[2]),utau4_sq=float(x[3])),
                                  data=data.tolist(),null=mc.tolist(),best_unprofiled=pred.tolist(),flux_correction=shift.tolist(),
                                  best_profiled=(pred+shift).tolist())
        report['status']='old_fit_done' if label=='old' else 'both_fits_done';save()
        print(label,'best chi2 =',total,'delta chi2 =',null_score-total,'params =',params,flush=True)
    cross={}
    for point_label,x in best_points.items():
        cross[point_label+'_best']={}
        for model_label,h in histograms.items():
            score,residual,penalty,_=prior.evaluate(data-prediction(h,x))
            cross[point_label+'_best'][model_label]=dict(chi2=score,residual_chi2=residual,pull_penalty=penalty)
    report['cross_evaluation']=cross;report['status']='passed';save()
    print('Wrote',output,flush=True)

if __name__=='__main__':main()
