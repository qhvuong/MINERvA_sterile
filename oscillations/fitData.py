#!/usr/bin/env python3
"""Production multistart fit with the original raw first-N MC Flux prior.

Uses current generalized stitching statistics and ME/LE plotting. The null
objective is checked against tools.Fitters.Statistics before optimization.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import sys
import numpy as np


def scan_module(path=None):
    path=path or Path(__file__).resolve().parent/'studies/lambda_scan.py'
    spec=importlib.util.spec_from_file_location('_legacy_lambda_scan',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    for name in ('make_plan','RawUniverseScan','metric','load_inputs'):
        if not hasattr(module,name):raise RuntimeError('Install the updated studies/lambda_scan.py first')
    return module


class RawFluxPrior:
    def __init__(self,C,A,plan,nprof,lam,api):
        if not math.isfinite(lam) or lam<=0:raise ValueError('Lambda must be positive')
        self.C=np.asarray(C,dtype=float);self.lam=lam;self.nprof=nprof
        self.plan=plan;self.n_bins=plan['bins'];self.n_universes=len(A)
        zero=np.zeros(self.n_bins)
        scan=api.RawUniverseScan(zero,zero,C,A,plan,nprof)
        self.A=scan.A;self.W=scan.W;self.score=np.asarray(scan.score,dtype=int)
        self.profile=np.asarray(plan['profile_bins'],dtype=int)
        white,_=api.metric(self.C[np.ix_(self.profile,self.profile)])
        self.pull_map=scan.vh.T@((scan.s/(scan.s**2+lam))[:,None]*scan.U.T)@white
        self.L=np.linalg.cholesky(self.C)
        self.K=nprof  # compatibility only; displayed label explicitly says Nprof
        self.plot_label=f'legacy MC prior, Nprof={nprof}, #lambda={lam:g}'
        self.plot_file_tag=f'legacyMC_Nprof{nprof}_lambda{lam:g}'

    def solution(self,residual):
        r=np.asarray(residual,dtype=float)
        if r.shape!=(self.n_bins,) or not np.isfinite(r).all():raise ValueError('Invalid residual')
        pulls=self.pull_map@r[self.profile]
        shift=pulls@self.A
        after=(r-shift)[self.score]
        residual_chi2=float(after@self.W@after);penalty=float(self.lam*(pulls@pulls))
        return residual_chi2+penalty,residual_chi2,penalty,shift,pulls

    def evaluate(self,residual):return self.solution(residual)[:4]


def physical_objective(x,evaluate):
    x=np.asarray(x,dtype=float)
    if x.shape!=(4,) or not np.isfinite(x).all():return 1e12
    violation=max(0.,-float(x[0]))+float(np.maximum(-x[1:],0).sum())+max(0.,float(x[1:].sum()-1.))
    if violation>1e-12:return 1e12+1e8*violation
    return float(evaluate(x))


def self_test():
    import unittest
    api=scan_module()
    class Tests(unittest.TestCase):
        def test_cached_objective_matches_scan_and_normal_equations(self):
            rng=np.random.default_rng(19341);A=rng.normal(size=(60,10));X=rng.normal(size=(10,10));C=X@X.T+np.eye(10)
            cfg={'fhc_ratio':{'start':0,'end':3},'fhc_numu_selection_me':{'start':4,'end':9}}
            for ex,mask in [(None,'none'),('ratio','none'),('ratio','ratio')]:
                plan=api.make_plan(cfg,ex,mask)
                for lam in [.1,1.,10.]:
                    prior=RawFluxPrior(C,A,plan,40,lam,api)
                    for _ in range(3):
                        r=rng.normal(size=10)
                        reference=api.RawUniverseScan(r,np.zeros(10),C,A,plan,40).evaluate(lam)
                        actual=prior.solution(r)
                        np.testing.assert_allclose(actual[0],reference['chi2_null'],rtol=1e-10,atol=1e-10)
                        self.assertAlmostEqual(actual[0],actual[1]+actual[2])
                        self.assertAlmostEqual(actual[2],lam*(actual[4]@actual[4]))
        def test_excluded_ratios_still_scored(self):
            cfg={'fhc_ratio':{'start':0,'end':0},'fhc_numu_selection_me':{'start':1,'end':1}}
            plan=api.make_plan(cfg,'ratio','none');A=np.array([[1.,1.]])
            prior=RawFluxPrior(np.eye(2),A,plan,1,1.,api)
            # Ratio residual cannot influence pulls, but is still penalized.
            one=prior.solution([0.,1.]);two=prior.solution([5.,1.])
            np.testing.assert_allclose(one[4],two[4]);self.assertNotEqual(one[0],two[0])
            self.assertEqual(len(plan['profile_bins']),1);self.assertEqual(len(plan['scored_bins']),2)
        def test_guard_and_plot_label(self):
            self.assertGreaterEqual(physical_objective([.1,.7,.5,0.],lambda _:0.),1e12)
            self.assertEqual(physical_objective([.1,.1,.1,0.],lambda _:5.),5.)
            p=api.make_plan({'fhc_ratio':{'start':0,'end':0}})
            prior=RawFluxPrior(np.eye(1),np.ones((40,1)),p,40,1.,api)
            self.assertIn('Nprof=40',prior.plot_label);self.assertNotIn('normalized',prior.plot_label)
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Tests))
    if not result.wasSuccessful():raise SystemExit(1)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--hist-config-tag')
    parser.add_argument('--hist-config',type=Path)
    parser.add_argument('--root-file',type=Path)
    parser.add_argument('--exclude',default='None',help='Exclude samples from profiling only')
    parser.add_argument('--mask',default='none',help='Remove bins from both profiling and scored chi-square')
    parser.add_argument('--profile-only',default=None)
    parser.add_argument('--profile-n-universes',type=int,default=40)
    parser.add_argument('--lam',type=float,default=1.)
    parser.add_argument('--profile-flux',action='store_true',help='Compatibility flag; profiling is on by default')
    parser.add_argument('--seed',type=int,default=19341)
    parser.add_argument('--plots-dir',type=Path)
    parser.add_argument('--ntuple-tag',default='MAD')
    parser.add_argument('--no-plots',action='store_true')
    parser.add_argument('--check-only',action='store_true')
    parser.add_argument('--null-only',action='store_true')
    parser.add_argument('--plan',action='store_true')
    parser.add_argument('--self-test',action='store_true')
    args=parser.parse_args()
    if args.self_test:self_test();return
    if not args.hist_config_tag:parser.error('--hist-config-tag is required')
    repo=Path(os.environ.get('CCNUEROOT',Path(__file__).resolve().parent.parent)).resolve()
    osc=repo/'oscillations';tag=args.hist_config_tag
    cfg=(args.hist_config or osc/f'HIST_CONFIG_{tag}.json').resolve()
    root=(args.root_file or osc/'rootfiles'/f'NuE_stitched_hists_{tag}.root').resolve()
    api=scan_module();config=json.loads(cfg.read_text())
    plan=api.make_plan(config,args.exclude,args.mask,args.profile_only)
    print(json.dumps(plan,indent=2))
    if args.plan:return
    # The direct Statistics cross-check supports the production selectors used here.
    if args.profile_only is not None or str(args.exclude).lower() not in ('none','','ratio'):
        parser.error('For these fits use --exclude None or ratio; arbitrary profiling selectors are not enabled')
    for flag in ('USE_RELATIVE_FLUX_A','USE_HYBRID_EXCLUDED_FLUX_COV'):
        if os.environ.get(flag,'0')=='1':
            raise ValueError('Unset '+flag+' for this fixed-response legacy comparison')
    h,data,mc,C,A=api.load_inputs(repo,root,cfg,plan)
    from tools.Fitters import Statistics, OscillationFitter
    prior=RawFluxPrior(C,A,plan,args.profile_n_universes,args.lam,api)
    null=prior.evaluate(data-mc)
    masked=set(range(plan['bins']))-set(plan['scored_bins'])
    mask_spec={r['name']:[i-r['start']+1 for i in range(r['start'],r['end']+1) if i in masked] for r in plan['samples']}
    mask_spec={name:bins for name,bins in mask_spec.items() if bins}
    exclude='' if str(args.exclude).lower() in ('none','') else 'ratio'
    stat=Statistics(h,exclude=exclude,lam=args.lam,mask_spec=mask_spec or None,
                    profile_n_universes=args.profile_n_universes,hist_config=str(cfg))
    legacy_q,legacy_penalty=stat.Chi2DataMC(marginalize=True,useOsc=False)
    np.testing.assert_allclose([null[0],null[2]],[legacy_q,legacy_penalty],rtol=1e-9,atol=1e-7,
                               err_msg='Raw prior does not match current legacy Statistics')
    print(f'PASS legacy Statistics null check: chi2={null[0]:.9f}, residual={null[1]:.9f}, penalty={null[2]:.9f}')
    print(f'Raw MC prior: Nprof={prior.nprof}, lambda={args.lam:g}; profile bins={len(prior.profile)}; scored bins={len(prior.score)}')
    def prediction(dm2,ue,umu,utau):
        h.OscillateHistogram(dm2,ue,umu,utau,False,False)
        result=api.vector(h.GetOscillatedHistogram())
        if result.shape!=data.shape or not np.isfinite(result).all():raise ValueError('Invalid oscillated prediction')
        return result
    np.testing.assert_allclose(prediction(0.,0.,0.,0.),mc,rtol=1e-7,atol=1e-8)
    if not args.no_plots:
        import inspect
        from tools.PlotNormalizedFluxPrior import PlotNormalizedFluxPrior
        if 'plot_label' not in inspect.getsource(PlotNormalizedFluxPrior):
            raise RuntimeError('Install the legacy plot-label hooks before running fits')
    if args.check_only:return
    dest=args.plots_dir or osc/'plots'
    case='ratios_not_profiled' if exclude=='ratio' else 'all_profiled'
    if args.mask.lower()!='none':case+='_mask_'+args.mask
    stem=f'{tag}_{case}_legacyMC_Nprof{prior.nprof}_lambda{args.lam:g}'
    if args.null_only:stem+='_null'
    result_path=dest/(stem+'_fit.json')
    if result_path.exists():raise FileExistsError(str(result_path))
    class RawFitter(OscillationFitter):
        def CalChi2(self,x):
            return physical_objective(x,lambda xx:prior.evaluate(data-prediction(100.*xx[0],*xx[1:]))[0])
    def snapshot(pred):
        total,residual,penalty,shift,pulls=prior.solution(data-pred)
        return dict(chi2=total,residual_chi2=residual,pull_penalty=penalty,prediction=pred.tolist(),
                    flux_correction=shift.tolist(),profiled=(pred+shift).tolist(),raw_universe_pulls=pulls.tolist())
    if args.null_only:
        params=dict(m=0.,ue4=0.,umu4=0.,utau4=0.);best_pred=mc.copy();fit_q=null[0]
    else:
        fitter=RawFitter(h,exclude='',marginalize_flux=False,hist_config=str(cfg))
        np.random.seed(args.seed)
        fit_q,params=fitter.DoFit()
        best_pred=prediction(*(params[k] for k in ('m','ue4','umu4','utau4')))
    best=prior.evaluate(data-best_pred)
    np.testing.assert_allclose(best[0],fit_q,rtol=1e-9,atol=1e-7)
    print(f'Null chi2={null[0]:.9f}; best chi2={best[0]:.9f}; delta chi2={null[0]-best[0]:.9f}')
    print('Best fit parameters:',params)
    dest.mkdir(parents=True,exist_ok=True)
    data_hist=h.GetDataHistogram()
    report=dict(prior_kind='legacy_raw_mc',hist_config_tag=tag,hist_config=str(cfg),hist_config_contents=config,
                root_file=str(root),hist_config_sha256=hashlib.sha256(cfg.read_bytes()).hexdigest(),
                seed=args.seed,nprof=prior.nprof,lambda_value=args.lam,n_universes=prior.n_universes,
                n_profile_bins=len(prior.profile),n_score_bins=len(prior.score),sample_plan=plan,
                parameters=dict(zip(('dm2','ue4_sq','umu4_sq','utau4_sq'),(float(params[k]) for k in ('m','ue4','umu4','utau4')))),
                chi2_null=null[0],chi2_best=best[0],delta_chi2=null[0]-best[0],
                legacy_null_check=dict(chi2=float(legacy_q),penalty=float(legacy_penalty)),
                data=data.tolist(),data_bin_errors=[float(data_hist.GetBinError(i)) for i in range(1,len(data)+1)],
                nonflux_residual_covariance=C.tolist(),null=snapshot(mc),best=snapshot(best_pred))
    result_path.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    with (dest/(stem+'_spectra.csv')).open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['bin','data','null_cv','best_cv','null_profiled','best_profiled','scored','profiled'])
        writer.writerows([i+1,data[i],mc[i],best_pred[i],report['null']['profiled'][i],report['best']['profiled'][i],i in prior.score,i in prior.profile] for i in range(len(data)))
    print('Saved:',result_path)
    if not args.no_plots:
        from tools.PlotNormalizedFluxPrior import PlotNormalizedFluxPrior
        PlotNormalizedFluxPrior(h,prior,data,mc,best_pred,params,cfg,dest,tag+'_'+case,args.ntuple_tag,'mc',1.,null_only=args.null_only)


if __name__=='__main__':main()
