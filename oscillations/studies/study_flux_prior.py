#!/usr/bin/env python3
"""Study normalized flux scale and K, using all active bins in a stitched file.

Run from the oscillations directory in the usual ROOT/PlotUtils environment.
The default studies fixed null and optional saved sterile points. Production
multistart refits at selected K/scales are explicit optional operations.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import numpy as np

REPO=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(REPO))
from tools.FluxPriorStudy import FluxStudy, sample_ranges, lcurve, conditional_sample_scan


def vector(hist):
    return np.array([hist.GetBinContent(i) for i in range(1,hist.GetNbinsX()+1)])


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()


def write_json(path, value):
    path=Path(path);tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');tmp.replace(path)


def write_csv(path, rows):
    if not rows:return
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def snapshot(study,data,pred,k,s,groups):
    row=study.evaluate(data-pred,k,float(s),details=True)
    terms=row.pop('bin_chi2_contributions')
    row['sample_chi2_contributions']={g['name']:float(terms[g['start']:g['end']+1].sum()) for g in groups}
    for key in ('correction','base_pulls','standardized_pulls','inverse_residual'):row[key]=row[key].tolist()
    row['prediction']=pred.tolist();row['profiled_prediction']=(pred+row['correction']).tolist()
    return row


def load_root(args,config):
    sys.argv=[sys.argv[0]]  # the analysis config parser must not see study options
    os.environ.setdefault('CCNUEROOT',str(REPO))
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
    from tools.StitchedHistogram import StitchedHistogram
    h=StitchedHistogram('sample',include_shared_ratio_stats=True)
    h.SetHistConfig(str(args.hist_config));h.Load(str(args.root_file))
    data_hist=h.GetDataHistogram()
    mc_hist=h.GetMCHistogram()
    data=vector(data_hist);mc=vector(mc_hist)
    groups=sample_ranges(config,len(data),getattr(h,'stitchKeys',None))
    for group in groups:
        if group['name'] not in h.mc_hists:raise ValueError('Missing active ROOT sample: '+group['name'])
    A=np.asarray(h.GetAMatrix(),dtype=float)
    if A.ndim!=2 or A.shape[1]!=len(data):raise ValueError('Invalid MC Flux shifts')
    d_band=data_hist.GetVertErrorBand('Flux')
    if not d_band or d_band.GetNHists()!=len(A):raise ValueError('Data/MC Flux universes differ')
    residual_shifts=np.array([vector(d_band.GetHist(i))-data for i in range(len(A))])-A
    C=np.asarray(h.GetCovarianceMatrix(True),dtype=float)
    V=np.asarray(h.GetCovarianceMatrix(False),dtype=float)
    metadata=getattr(h,'sample_metadata',None)
    def predict(p):
        h.OscillateHistogram(p['dm2'],p['ue4_sq'],p['umu4_sq'],p['utau4_sq'],False,False)
        return vector(h.GetOscillatedHistogram())
    np.testing.assert_allclose(predict(dict(dm2=0.,ue4_sq=0.,umu4_sq=0.,utau4_sq=0.)),mc,rtol=1e-7,atol=1e-8)
    return h,data,mc,C,V,residual_shifts,groups,metadata,predict


def validate_saved(report,data,mc,C,config,root_file,predict):
    # A saved best point from another sample combination is unsafe to reuse.
    if report.get('hist_config_contents')!=config:raise ValueError('Saved fit sample mapping differs')
    np.testing.assert_allclose(report['data'],data,rtol=1e-10,atol=1e-8)
    np.testing.assert_allclose(report['null']['prediction'],mc,rtol=1e-10,atol=1e-8)
    np.testing.assert_allclose(report['nonflux_residual_covariance'],C,rtol=1e-10,atol=1e-8)
    if Path(report['root_file']).resolve()!=root_file.resolve():raise ValueError('Saved fit uses another ROOT path')
    params=report['parameters']
    v=np.array([params[k] for k in ('dm2','ue4_sq','umu4_sq','utau4_sq')],dtype=float)
    if not np.isfinite(v).all() or np.any(v<0) or sum(v[1:])>1+1e-12:raise ValueError('Invalid saved physical point')
    pred=predict(params)
    np.testing.assert_allclose(report['best']['prediction'],pred,rtol=1e-7,atol=1e-7)
    return pred,params


def plot_scan(out,scans,study,cv):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    for which,axis in [('k_scan','k'),('scale_scan','scale')]:
        fig,axs=plt.subplots(2,2,figsize=(12,8),constrained_layout=True)
        for name,entry in scans.items():
            rows=entry[which];x=np.array([r[axis] for r in rows])
            axs[0,0].plot(x,[r['chi2'] for r in rows],label=name)
            axs[0,1].plot(x,[r['residual_chi2'] for r in rows],label=name+' residual')
            axs[0,1].plot(x,[r['pull_penalty'] for r in rows],ls='--',label=name+' penalty')
            good=[r for r in rows if r['base_pull_norm']>0 and r['residual_norm']>0]
            axs[1,0].loglog([r['residual_norm'] for r in good],[r['base_pull_norm'] for r in good],'.-',label=name)
            knee=entry[which+'_lcurve'].get('candidate')
            if knee:
                r=rows[knee['index']];axs[1,0].plot(r['residual_norm'],r['base_pull_norm'],'o',mfc='none',ms=10)
                axs[1,0].annotate(f"candidate {axis}={r[axis]:.3g}",(r['residual_norm'],r['base_pull_norm']))
            baseline=entry['nominal']['marginal_objective']
            axs[1,1].plot(x,[r['marginal_objective']-baseline for r in rows],label=name)
        for ax in (axs[0,0],axs[0,1],axs[1,1]):
            ax.set_xlabel('Retained K (scale=1)' if axis=='k' else 'Flux standard-deviation scale s (all modes)')
            if axis=='scale':ax.set_xscale('symlog',linthresh=.05)
        axs[0,0].set_ylabel('Profiled total chi-square')
        axs[0,1].set_ylabel('Residual and standardized pull penalty')
        axs[1,0].set_xlabel('Residual norm sqrt(chi-square residual)')
        axs[1,0].set_ylabel('Unscaled-basis coefficient norm ||a||')
        axs[1,1].set_ylabel('Marginal objective minus K=full, s=1')
        for ax in axs.flat:ax.grid(alpha=.25);ax.legend(fontsize=8)
        fig.suptitle('Fixed prediction points; '+('nested mode scan' if axis=='k' else 'scale scan'))
        fig.savefig(out/(which+'.pdf'));fig.savefig(out/(which+'.png'),dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4),constrained_layout=True)
    ax.semilogy(np.arange(1,study.rank+1),study.d,'.-')
    ax.set(xlabel='Whitened flux mode',ylabel='Flux / nonflux variance eigenvalue',title='One fixed basis for all K and scale scans')
    ax.grid(alpha=.25);fig.savefig(out/'mode_eigenvalues.png',dpi=160);fig.savefig(out/'mode_eigenvalues.pdf');plt.close(fig)
    if cv:
        fig,ax=plt.subplots(figsize=(8,4),constrained_layout=True)
        for name,rows in cv.items():
            x=[r['scale'] for r in rows];v=np.array([r['conditional_objective'] for r in rows])
            ax.plot(x,v-v.min(),label=name)
        ax.set_xscale('symlog',linthresh=.05);ax.set(xlabel='Scale s',ylabel='Conditional predictive objective minus minimum',title='Leave-one-sample-out, fixed prediction, full correlated covariance')
        ax.legend();fig.savefig(out/'conditional_prediction.png',dpi=160);fig.savefig(out/'conditional_prediction.pdf');plt.close(fig)


def plot_refits(out,refits,rank):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    for variable,subset in [('k',[r for r in refits if r['scale']==1.]),('scale',[r for r in refits if r['k']==rank])]:
        subset=sorted(subset,key=lambda r:r[variable])
        if not subset:continue
        fig,axs=plt.subplots(2,3,figsize=(14,8),constrained_layout=True)
        x=[r[variable] for r in subset]
        for key,label in [('chi2','Best fit'),('null_chi2','Null')]:axs[0,0].plot(x,[r[key] for r in subset],'.-',label=label)
        for key,label in [('residual_chi2','Residual'),('pull_penalty','Penalty')]:axs[0,1].plot(x,[r[key] for r in subset],'.-',label=label)
        good=[r for r in subset if r['base_pull_norm']>0 and r['residual_norm']>0]
        axs[0,2].loglog([r['residual_norm'] for r in good],[r['base_pull_norm'] for r in good],'.-')
        for r in good:axs[0,2].annotate(f"{r[variable]:g}",(r['residual_norm'],r['base_pull_norm']),fontsize=7)
        axs[0,2].set(xlabel='Residual norm',ylabel='Unscaled coefficient norm')
        axs[1,0].plot(x,[r['delta_chi2'] for r in subset],'.-');axs[1,0].set_ylabel('Null minus best chi-square')
        axs[1,1].plot(x,[r['parameters']['dm2'] for r in subset],'.-');axs[1,1].set_ylabel('Best mass splitting (eV squared)')
        for key,label in [('ue4_sq','|Ue4| squared'),('umu4_sq','|Umu4| squared'),('utau4_sq','|Utau4| squared')]:axs[1,2].plot(x,[r['parameters'][key] for r in subset],'.-',label=label)
        axs[1,2].set_ylabel('Best mixing parameters')
        for ax in [axs[0,0],axs[0,1],*axs[1]]:
            ax.set_xlabel('K (scale=1)' if variable=='k' else 'Scale (all modes)')
            if variable=='scale':ax.set_xscale('log')
        for ax in axs.flat:
            ax.grid(alpha=.25)
            if ax.get_legend_handles_labels()[0]:ax.legend(fontsize=8)
        fig.suptitle('Oscillation refits at selected points; not fixed-point scans')
        fig.savefig(out/('refit_'+variable+'.png'),dpi=160);fig.savefig(out/('refit_'+variable+'.pdf'));plt.close(fig)


def toy_scan(study,scales,n,truths,seed):
    rng=np.random.default_rng(seed);result={}
    for true in truths:
        estimates=[];boundary=0;nominal_scores=[]
        for j in range(n):
            y=rng.normal(size=study.n)+study.U@(true*study.singular*rng.normal(size=study.rank))
            r=study.L@y;fit=study.select_scale(r,scales)
            estimates.append(fit['scale']);boundary+=int(fit.get('upper_boundary',False))
            nominal_scores.append(study.evaluate(r,scale=true)['chi2'])
        valid=np.array([s for s in estimates if s is not None])
        result[str(true)]=dict(true_scale=true,n=n,estimates=estimates,upper_boundary_count=boundary,
            median=float(np.median(valid)) if len(valid) else None,
            interval_16_84=np.quantile(valid,[.16,.84]).tolist() if len(valid) else None,
            mean_chi2_at_true_scale=float(np.mean(nominal_scores)),expected_chi2_at_true_scale=study.n)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--hist-config-tag',required=True)
    parser.add_argument('--hist-config',type=Path)
    parser.add_argument('--root-file',type=Path)
    parser.add_argument('--output-dir',type=Path,required=True)
    parser.add_argument('--saved-fit',type=Path,help='Optional saved normalized-prior best point; checked against all current inputs')
    parser.add_argument('--scale-min',type=float,default=.05)
    parser.add_argument('--scale-max',type=float,default=64.)
    parser.add_argument('--scale-points',type=int,default=161)
    parser.add_argument('--refit-k',default='',help='Comma-separated K values, full, or all (expensive); refit at scale=1')
    parser.add_argument('--refit-scales',default='',help='Comma-separated positive scales; refit with all modes')
    parser.add_argument('--conditional-prediction',action='store_true')
    parser.add_argument('--toys',type=int,default=0,help='Conditional Gaussian scale-recovery toys per true scale; not significance toys')
    parser.add_argument('--toy-scales',default='.5,1,2')
    parser.add_argument('--seed',type=int,default=19341)
    parser.add_argument('--no-plots',action='store_true')
    parser.add_argument('--overwrite',action='store_true')
    args=parser.parse_args()
    if not 0<args.scale_min<1<args.scale_max or args.scale_points<21 or args.toys<0:parser.error('Invalid scale grid or toy count')
    osc=REPO/'oscillations'
    args.hist_config=(args.hist_config or osc/f'HIST_CONFIG_{args.hist_config_tag}.json').resolve()
    args.root_file=(args.root_file or osc/'rootfiles'/f'NuE_stitched_hists_{args.hist_config_tag}.root').resolve()
    out=args.output_dir.resolve()
    if out.exists() and any(out.iterdir()) and not args.overwrite:parser.error('Output directory is not empty; use a new directory or --overwrite')
    out.mkdir(parents=True,exist_ok=True)
    config=json.loads(args.hist_config.read_text())
    h,data,mc,C,V,A,groups,metadata,predict=load_root(args,config)
    study=FluxStudy(C,A);closure=study.check_closure(V-C)
    from scipy.linalg import cho_factor,cho_solve
    factor=cho_factor(V)
    raw=data-mc;nominal=study.evaluate(raw)
    np.testing.assert_allclose(nominal['chi2'],raw@cho_solve(factor,raw),rtol=1e-9,atol=1e-7)
    print('ALL ACTIVE SAMPLES (no exclusions):',flush=True)
    for group in groups:print(' ',group['name'],group['bins'],'bins',flush=True)
    print(f'Bins={study.n}; universes={study.n_universes}; rank={study.rank}; ROOT closure={closure:.3g}; null chi2={nominal["chi2"]:.9f}',flush=True)
    points={'null':(mc,dict(dm2=0.,ue4_sq=0.,umu4_sq=0.,utau4_sq=0.))}
    saved=None
    if args.saved_fit:
        saved=json.loads(args.saved_fit.read_text())
        points['saved_best_fixed']=validate_saved(saved,data,mc,C,config,args.root_file,predict)
        if saved.get('flux_source')=='residual' and saved.get('flux_scale')==1 and saved.get('k')==study.rank and not saved.get('exclude_ratios_from_profiling',False):
            np.testing.assert_allclose(study.evaluate(data-points['saved_best_fixed'][0])['chi2'],saved['chi2_best'],rtol=1e-9,atol=1e-7)
            np.testing.assert_allclose(nominal['chi2'],saved['chi2_null'],rtol=1e-9,atol=1e-7)
    scales=np.unique(np.r_[0.,1.,np.geomspace(args.scale_min,args.scale_max,args.scale_points)])
    dense=np.unique(np.r_[0.,1.,np.geomspace(args.scale_min,args.scale_max,2*args.scale_points-1)])
    scans={};cv={}
    for name,(pred,params) in points.items():
        residual=data-pred
        mode=study.scan(residual,range(study.rank+1),np.ones(study.rank+1))
        scale=study.scan(residual,[study.rank]*len(scales),scales)
        entry=dict(parameters=params,k_scan=mode,scale_scan=scale,nominal=study.evaluate(residual),
            k_scan_lcurve=lcurve(mode),scale_scan_lcurve=lcurve(scale),
            scale_scan_lcurve_doubled_grid=lcurve(study.scan(residual,[study.rank]*len(dense),dense)),
            marginal_scale_selection=study.select_scale(residual,scales))
        selections={'nominal':(study.rank,1.)}
        opt=entry['marginal_scale_selection'].get('scale')
        if opt is not None:selections['marginal_preferred_scale']=(study.rank,opt)
        for field in ('k_scan','scale_scan'):
            knee=entry[field+'_lcurve'].get('candidate')
            if knee:selections[field+'_heuristic_corner']=(knee['k'],knee['scale'])
        entry['selected_snapshots']={key:snapshot(study,data,pred,k,s,groups) for key,(k,s) in selections.items()}
        scans[name]=entry
        write_csv(out/(name+'_K_scan.csv'),mode);write_csv(out/(name+'_scale_scan.csv'),scale)
        if args.conditional_prediction:
            print('Conditional sample prediction:',name,flush=True)
            cv[name]=conditional_sample_scan(study,residual,groups,scales)
            write_json(out/(name+'_conditional_prediction.json'),cv[name])
        print(name,'marginal scale:',entry['marginal_scale_selection'].get('scale'),
              'upper boundary:',entry['marginal_scale_selection'].get('upper_boundary'),flush=True)
        print(name,'K-curve candidate:',entry['k_scan_lcurve'].get('candidate'),flush=True)
    np.savez_compressed(out/'study_inputs.npz',data=data,null=mc,nonflux=C,full_covariance=V,
        residual_shifts=A,singular_values=study.singular,**{name:pred for name,(pred,_) in points.items() if name!='null'})
    notes=[
        'All active JSON ranges are scored and profiled together; hidden ratio source histograms are not extra observations.',
        'The fixed null and fixed saved-best scans are conditional diagnostics, not newly optimized sterile fits.',
        'K scans retain the largest nonflux-whitened singular modes; scale=1 keeps nominal covariance only when K=full.',
        'Dropping modes changes prior covariance shape and size. It is not a pure uncertainty-amplitude change.',
        'K refers to the current normalized, nonflux-whitened basis for this sample combination; do not equate it with historical Nprof values or raw-universe coefficients.',
        'Marginal objective = profiled quadratic + logdet(V/C); the omitted Gaussian constant and logdet(C) are fixed within this dataset.',
        'Absolute objectives cannot be compared between direct and ratio datasets or different bin selections.',
        'An L-like curve is not guaranteed. Curvature candidates are descriptive and may be unstable or have competing peaks.',
        'Per-sample chi2 contributions use the full inverse covariance, can be negative, and are not independent chi-squares.',
        'Response and nonflux covariance remain fixed at their recorded CV values as in the current normalized fitter.',
        'A preferred scale can absorb interaction/detector mismodeling or signal. No physical flux-error measurement or significance is implied.',
        'Toys here fix the prediction and covariance and estimate scale recovery only; final significance requires rerunning the full selection and fit procedure in each toy.',
        'Conditional sample prediction retains cross-sample covariance and holds the physics prediction fixed; it does not train a new oscillation fit in each fold.'
    ]
    report=dict(status='fixed_point_checks_passed',hist_config_tag=args.hist_config_tag,
        root_file=str(args.root_file),root_sha256=digest(args.root_file),hist_config=str(args.hist_config),
        hist_config_sha256=digest(args.hist_config),hist_config_contents=config,root_metadata=metadata,
        saved_fit=str(args.saved_fit.resolve()) if args.saved_fit else None,
        saved_fit_sha256=digest(args.saved_fit) if args.saved_fit else None,
        samples=groups,n_bins=study.n,n_universes=study.n_universes,numerical_rank=study.rank,
        singular_threshold=study.threshold,eigenvalues=study.d.tolist(),closure_whitened_max_abs=closure,
        flux_centering='Subtract sample mean over universes; covariance divided by N.',
        seed=args.seed,scans=scans,refits=[],limitations=notes,
        code_sha256={str(path.relative_to(REPO)):digest(path) for path in (Path(__file__).resolve(),
            REPO/'tools/FluxPriorStudy.py',REPO/'tools/StitchedHistogram.py',
            REPO/'oscillations/fitData_normalizedFluxPrior.py') if path.is_file()})
    write_json(out/'study_results.json',report)
    if not args.no_plots:plot_scan(out,scans,study,cv)
    if args.toys:
        truths=[float(s) for s in args.toy_scales.split(',')]
        if not truths or any(not np.isfinite(s) or s<0 for s in truths):parser.error('Invalid toy truth scales')
        print('Running conditional scale-recovery toys:',args.toys,'per truth',flush=True)
        report['scale_recovery_toys']=toy_scan(study,scales,args.toys,truths,args.seed)
        write_json(out/'study_results.json',report)
    requests=[]
    k_requests=(list(map(str,range(study.rank+1))) if args.refit_k=='all' else args.refit_k.split(','))
    for text in filter(None,k_requests):
        k=study.rank if text=='full' else int(text)
        if not 0<=k<=study.rank:parser.error('Requested refit K outside available rank')
        requests.append((k,1.))
    for text in filter(None,args.refit_scales.split(',')):
        s=float(text)
        if not np.isfinite(s) or s<=0:parser.error('Invalid refit scale')
        requests.append((study.rank,s))
    requests=list(dict.fromkeys(requests))
    if requests:
        from tools.Fitters import OscillationFitter
        spec=importlib.util.spec_from_file_location('_normalized_flux_baseline',osc/'fitData_normalizedFluxPrior.py')
        baseline=importlib.util.module_from_spec(spec);spec.loader.exec_module(baseline)
        for k,s in requests:
            # Agreement with the actual existing normalized-prior solver is checked
            # at both fixed points before every optional production refit.
            prior=baseline.RetainedModeFluxPrior(C,A,k=k,scale=s)
            for pred,_ in points.values():
                np.testing.assert_allclose(prior.evaluate(data-pred)[0],study.evaluate(data-pred,k,s)['chi2'],rtol=1e-9,atol=1e-7)
            class Fitter(OscillationFitter):
                def CalChi2(self,x):
                    return baseline.physical_objective(x,lambda xx:study.evaluate(data-predict(dict(dm2=100*xx[0],ue4_sq=xx[1],umu4_sq=xx[2],utau4_sq=xx[3])),k,s)['chi2'])
            print(f'Production multistart refit: K={k}, scale={s}',flush=True)
            np.random.seed(args.seed)
            fitter=Fitter(h,exclude='',marginalize_flux=False,hist_config=str(args.hist_config))
            score,params=fitter.DoFit()
            p=dict(zip(('dm2','ue4_sq','umu4_sq','utau4_sq'),[float(params[v]) for v in ('m','ue4','umu4','utau4')]))
            pred=predict(p);row=snapshot(study,data,pred,k,s,groups)
            np.testing.assert_allclose(row['chi2'],score,rtol=1e-9,atol=1e-7)
            # Ensure this refit is no worse than evaluated null/saved candidates.
            candidates=[(study.evaluate(data-v,k,s)['chi2'],q,v) for v,q in points.values()]
            candidate=min(candidates,key=lambda v:v[0]);fallback=candidate[0]<score-1e-7
            if fallback:p,pred=candidate[1:];row=snapshot(study,data,pred,k,s,groups)
            row.update(parameters=p,optimizer_score=float(score),used_better_fixed_candidate=fallback,
                null_chi2=study.evaluate(data-mc,k,s)['chi2'],delta_chi2=study.evaluate(data-mc,k,s)['chi2']-row['chi2'])
            report['refits'].append(row);write_json(out/'study_results.json',report)
            write_csv(out/'refit_summary.csv',[{v:r[v] for v in ('k','scale','chi2','residual_chi2','pull_penalty','marginal_objective','null_chi2','delta_chi2','used_better_fixed_candidate')}|r['parameters'] for r in report['refits']])
    if report['refits'] and not args.no_plots:plot_refits(out,report['refits'],study.rank)
    full_refits=[r for r in report['refits'] if r['k']==study.rank]
    if full_refits:
        best=min(full_refits,key=lambda r:r['marginal_objective'])
        report['preferred_scale_on_refitted_grid']=dict(scale=best['scale'],marginal_objective=best['marginal_objective'],
            note='Minimum among requested refit scales only; not a continuous joint optimum or a significance.')
    report['status']='completed';write_json(out/'study_results.json',report)
    print('Completed:',out/'study_results.json',flush=True)

if __name__=='__main__':main()
