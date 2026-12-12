#!/usr/bin/env python3
"""Null L-curves with the original, unnormalized first-N MC Flux prior.

Select active samples from the tagged HIST_CONFIG and load current stitching
statistics. Does not modify the shared HIST_CONFIG.json or fit/production code.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import numpy as np

DEFAULT_LAMBDAS = '0.01,0.03,0.1,0.2,0.3,0.5,0.7,0.85,1,1.15,1.3,1.5,2,3,5,10,30,100'


def sample_ranges(config):
    ranges = []
    for name, info in config.items():
        if not isinstance(info, dict) or type(info.get('start')) is not int or type(info.get('end')) is not int:
            raise ValueError('Invalid histogram range: '+name)
        lo, hi = info['start'], info['end']
        if lo < 0 or hi < lo-1:
            raise ValueError('Invalid histogram range: '+name)
        if hi >= lo:
            ranges.append(dict(name=name, start=lo, end=hi))
    ranges.sort(key=lambda r:r['start'])
    cursor = 0
    for r in ranges:
        if r['start'] != cursor:
            raise ValueError('Gap/overlap in histogram JSON: '+r['name'])
        cursor = r['end']+1
    if not ranges:
        raise ValueError('No active samples')
    return ranges, cursor


def select_names(selector, ranges):
    selector = (selector or '').strip().lower()
    names = [r['name'] for r in ranges]
    if selector in ('', 'none'):
        return []
    if selector == 'ratio':
        selected = [n for n in names if 'ratio' in n.lower()]
    elif selector == 'nonratio':
        selected = [n for n in names if 'ratio' not in n.lower()]
    elif selector == 'all':
        selected = names
    else:
        tokens = [s.strip() for s in selector.split(',')]
        selected = []
        for token in tokens:
            if token in names:
                selected.append(token)
            elif token in ('elastic','numu','nue','imd','fhc','rhc'):
                selected.extend(n for n in names if token in n.lower())
            else:
                raise ValueError('Unknown sample selector: '+token)
    if not selected:
        raise ValueError('Selector matched no active samples: '+selector)
    return sorted(set(selected), key=names.index)


def bins_for(names, ranges):
    return [i for r in ranges if r['name'] in names for i in range(r['start'],r['end']+1)]


def make_plan(config, exclude=None, mask='none', profile_only=None):
    ranges, n = sample_ranges(config)
    names = [r['name'] for r in ranges]
    excluded = set(bins_for(select_names(exclude,ranges),ranges))
    special = {'bin1':[1], 'bins9_10':[9,10], 'bins1_9_10':[1,9,10],
               'fhc_bins1_9_10':[1,9,10], 'rhc_bins1_9_10':[1,9,10]}
    if mask in special:
        targets = select_names('ratio',ranges)
        if mask.startswith(('fhc_', 'rhc_')):
            targets = [name for name in targets if name.startswith(mask[:3]+'_')]
        if not targets:
            raise ValueError('Mask matched no ratio samples')
        masked = set()
        for r in ranges:
            if r['name'] in targets:
                for local in special[mask]:
                    if local > r['end']-r['start']+1:
                        raise ValueError('Mask bin outside '+r['name'])
                    masked.add(r['start']+local-1)
    else:
        masked = set(bins_for(select_names(mask,ranges),ranges))
    only = select_names(profile_only,ranges)
    candidates = set(bins_for(only,ranges)) if only else set(range(n))
    solve = sorted(candidates-excluded-masked)
    score = sorted(set(range(n))-masked)
    if not solve or not score:
        raise ValueError('No profiling or scored bins remain')
    return dict(samples=ranges, bins=n, profile_bins=solve, scored_bins=score,
                exclude=exclude, mask=mask, profile_only=profile_only,
                response='Uncentered MC Flux universe minus MC CV; no 1/sqrt(N) factor',
                covariance='Current stitched nonflux residual covariance; shared ratio statistics enabled')


def metric(cov):
    cov = np.asarray(cov,dtype=float)
    if cov.ndim != 2 or cov.shape[0] != cov.shape[1] or not np.isfinite(cov).all():
        raise ValueError('Invalid covariance')
    if not np.allclose(cov,cov.T,rtol=1e-10,atol=1e-10):
        raise ValueError('Asymmetric covariance')
    values, vectors = np.linalg.eigh((cov+cov.T)/2)
    scale = max(float(np.max(np.abs(values))),np.finfo(float).tiny)
    if values.min() < -1e-10*scale:
        raise ValueError('Nonflux covariance is not positive semidefinite')
    inverse = np.zeros_like(values)
    keep = values > 1e-15*scale
    inverse[keep] = 1/values[keep]
    white = np.sqrt(inverse)[:,None]*vectors.T
    return white, (vectors*inverse)@vectors.T


class RawUniverseScan:
    def __init__(self, data, mc, covariance, shifts, plan, nprof):
        self.r = np.asarray(data,dtype=float)-np.asarray(mc,dtype=float)
        all_a = np.asarray(shifts,dtype=float)
        n = plan['bins']
        if all_a.ndim!=2 or all_a.shape[1]!=n or len(self.r)!=n or np.shape(covariance)!=(n,n):
            raise ValueError('ROOT/JSON/response dimensions differ')
        if not np.isfinite(self.r).all() or not np.isfinite(all_a).all():
            raise ValueError('Nonfinite spectrum or universe response')
        if not 1 <= nprof <= len(all_a):
            raise ValueError('Nprof must be between 1 and '+str(len(all_a)))
        self.A = all_a[:nprof].copy()
        self.nprof = nprof
        p, q = plan['profile_bins'], plan['scored_bins']
        white, _ = metric(np.asarray(covariance)[np.ix_(p,p)])
        self.score = q
        self.n_profile = len(p)
        _, self.W = metric(np.asarray(covariance)[np.ix_(q,q)])
        self.U, self.s, self.vh = np.linalg.svd(white@self.A[:,p].T,full_matrices=False)
        self.z = self.U.T@(white@self.r[p])

    def evaluate(self, lam):
        if not np.isfinite(lam) or lam <= 0:
            raise ValueError('Lambda must be finite and positive')
        a = self.vh.T@(self.s/(self.s*self.s+lam)*self.z)
        residual = (self.r-a@self.A)[self.score]
        resid = float(residual@self.W@residual)
        penalty = float(lam*(a@a))
        return dict(lambda_=float(lam), log_lambda=float(np.log10(lam)), nprof=self.nprof,
                    chi2_null=resid+penalty, resid_null=resid, penalty_null=penalty,
                    norm_a_null=float(np.linalg.norm(a)), max_abs_a_null=float(np.max(np.abs(a))),
                    profile_bins=self.n_profile, scored_bins=len(self.score))


def vector(hist):
    return np.array([hist.GetBinContent(i) for i in range(1,hist.GetNbinsX()+1)],dtype=float)


def load_inputs(repo, root_path, config_path, plan):
    sys.path.insert(0,str(repo))
    os.environ.setdefault('CCNUEROOT',str(repo))
    sys.argv = [sys.argv[0]]
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    from tools.StitchedHistogram import StitchedHistogram
    h = StitchedHistogram('sample',include_shared_ratio_stats=True)
    h.SetHistConfig(str(config_path))
    h.Load(str(root_path))
    if not getattr(h,'sample_metadata',None):
        raise ValueError('Use the generalized stitched ROOT file with sample metadata')
    expected = [r['name'] for r in plan['samples']]
    active = [k for k in h.stitchKeys if k in expected]
    if active != expected or set(h.stitchKeys)!=set(expected):
        raise ValueError('ROOT active samples disagree with tagged JSON: '+repr(h.stitchKeys))
    for r in plan['samples']:
        for mapping in (h.data_hists,h.mc_hists):
            if r['name'] not in mapping:
                raise ValueError('Missing ROOT sample '+r['name'])
    # Keep clones alive while extracting arrays; never access a band's deleted parent.
    dh, mh = h.GetDataHistogram(), h.GetMCHistogram()
    data, mc = vector(dh), vector(mh)
    C = np.asarray(h.GetCovarianceMatrix(sansFlux=True),dtype=float).copy()
    A = np.asarray(h.GetAMatrix(),dtype=float).copy()
    if len(data)!=plan['bins'] or A.ndim!=2 or A.shape[1]!=len(data):
        raise ValueError('ROOT bin/universe count disagrees with JSON')
    # Legacy response: MC-only shifts. Do not silently use the normalized residual prior.
    return h, data, mc, C, A


def self_test():
    import unittest
    class Tests(unittest.TestCase):
        def config(self):
            names=['fhc_elastic','fhc_elastic_me','rhc_elastic_me','fhc_ratio','rhc_ratio',
                   'fhc_numu_selection','rhc_numu_selection','fhc_numu_selection_me','rhc_numu_selection_me']
            sizes=[6,6,6,12,12,12,12,25,25]
            cfg={};start=0
            for name,size in zip(names,sizes):
                cfg[name]=dict(start=start,end=start+size-1);start+=size
            return cfg
        def test_current_samples(self):
            c=self.config();p=make_plan(c);self.assertEqual(len(p['profile_bins']),116)
            p=make_plan(c,'ratio','ratio');self.assertEqual(len(p['profile_bins']),92);self.assertEqual(len(p['scored_bins']),92)
            p=make_plan(c,'nonratio','nonratio','ratio');self.assertEqual(p['profile_bins'],list(range(18,42)));self.assertEqual(p['scored_bins'],p['profile_bins'])
        def test_future_me_ratios(self):
            c=self.config();c['fhc_ratio_me']=dict(start=116,end=140)
            p=make_plan(c,'nonratio','nonratio','ratio');self.assertEqual(len(p['profile_bins']),49)
        def test_reject_missing_and_bad_ranges(self):
            c=self.config();del c['fhc_ratio'];self.assertRaises(ValueError,make_plan,c)
            c={'fhc_nue_selection':dict(start=0,end=11)}
            self.assertRaises(ValueError,make_plan,c,'ratio')
            self.assertRaises(ValueError,make_plan,self.config(),None,'typo')
        def test_same_as_original_normal_equations(self):
            rng=np.random.default_rng(19);A=rng.normal(size=(20,8));r=rng.normal(size=8)
            M=rng.normal(size=(8,8));C=M@M.T+np.eye(8)
            cfg={'fhc_ratio':dict(start=0,end=3),'fhc_numu_selection_me':dict(start=4,end=7)}
            for p in [make_plan(cfg),make_plan(cfg,'ratio','none'),make_plan(cfg,'nonratio','nonratio','ratio')]:
                for N in (2,20):
                    for lam in (.01,1,100):
                        q=RawUniverseScan(r,np.zeros(8),C,A,p,N).evaluate(lam)
                        inds=p['profile_bins'];W=np.linalg.inv(C[np.ix_(inds,inds)]);a0=A[:N,inds]
                        a=np.linalg.solve(a0@W@a0.T+lam*np.eye(N),a0@W@r[inds])
                        inds=p['scored_bins'];rr=(r-a@A[:N])[inds]
                        resid=rr@np.linalg.inv(C[np.ix_(inds,inds)])@rr
                        self.assertAlmostEqual(q['chi2_null'],resid+lam*(a@a),places=9)
        def test_prior_scales_with_duplicate_universes(self):
            cfg={'fhc_ratio':dict(start=0,end=0)};p=make_plan(cfg)
            one=RawUniverseScan([1],[0],np.eye(1),[[1]],p,1).evaluate(1)
            two=RawUniverseScan([1],[0],np.eye(1),[[1],[1]],p,2).evaluate(1)
            self.assertAlmostEqual(one['chi2_null'],.5);self.assertAlmostEqual(two['chi2_null'],1/3)
        def test_limits_and_invalid_inputs(self):
            p=make_plan({'fhc_ratio':dict(start=0,end=0)})
            self.assertRaises(ValueError,RawUniverseScan,[1],[0],np.eye(1),[[1]],p,2)
            obj=RawUniverseScan([1],[0],np.eye(1),[[0]],p,1)
            self.assertAlmostEqual(obj.evaluate(1)['chi2_null'],1)
            self.assertRaises(ValueError,obj.evaluate,0)
            self.assertRaises(ValueError,metric,np.array([[-1.]]))
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(Tests))
    if not result.wasSuccessful():raise SystemExit(1)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--hist-config-tag')
    parser.add_argument('--hist-config',type=Path)
    parser.add_argument('--root-file',type=Path)
    parser.add_argument('--exclude',default='None')
    parser.add_argument('--mask',default='none')
    parser.add_argument('--profile-only',default=None)
    parser.add_argument('--profile-n-universes',type=int,default=None)
    parser.add_argument('--lambdas',default=DEFAULT_LAMBDAS)
    parser.add_argument('--skip-bf',action='store_true')
    parser.add_argument('--out',type=Path)
    parser.add_argument('--plan',action='store_true')
    parser.add_argument('--check-only',action='store_true')
    parser.add_argument('--self-test',action='store_true')
    args=parser.parse_args()
    if args.self_test:self_test();return
    if not args.hist_config_tag:parser.error('--hist-config-tag is required')
    repo=Path(os.environ.get('CCNUEROOT',Path(__file__).resolve().parents[2])).resolve()
    hist_config=(args.hist_config or repo/'oscillations'/('HIST_CONFIG_'+args.hist_config_tag+'.json')).resolve()
    root_file=(args.root_file or repo/'oscillations/rootfiles'/('NuE_stitched_hists_'+args.hist_config_tag+'.root')).resolve()
    config=json.loads(hist_config.read_text());plan=make_plan(config,args.exclude,args.mask,args.profile_only)
    plan.update(hist_config=str(hist_config),root_file=str(root_file))
    print(json.dumps(plan,indent=2))
    if args.plan:return
    if not args.skip_bf and not args.check_only:parser.error('This legacy-prior diagnostic is null-only; pass --skip-bf')
    lambdas=[float(s) for s in args.lambdas.split(',')]
    if not lambdas or not all(np.isfinite(x) and x>0 for x in lambdas):parser.error('Invalid lambda list')
    parent,data,mc,C,A=load_inputs(repo,root_file,hist_config,plan)
    N=args.profile_n_universes if args.profile_n_universes is not None else len(A)
    scan=RawUniverseScan(data,mc,C,A,plan,N)
    plan.update(n_flux_universes=len(A),nprof=N,profile_bins_count=len(plan['profile_bins']),scored_bins_count=len(plan['scored_bins']))
    print('PASS input checks: Nprof={}, profile bins={}, scored bins={}'.format(N,len(plan['profile_bins']),len(plan['scored_bins'])))
    if args.check_only:return
    out=args.out or Path('lambda_scan_'+args.hist_config_tag+'.csv')
    out.parent.mkdir(parents=True,exist_ok=True)
    if out.exists():raise FileExistsError('Output exists: '+str(out))
    plan['hist_config_sha256']=hashlib.sha256(hist_config.read_bytes()).hexdigest()
    out.with_suffix('.metadata.json').write_text(json.dumps(plan,indent=2)+'\n')
    with out.open('w',newline='') as f:
        writer=None
        for lam in lambdas:
            row=scan.evaluate(lam);row['lambda']=row.pop('lambda_')
            # Preserve columns expected by old L-curve plotting tools.
            for key in ('chi2_bf','resid_bf','penalty_bf','norm_a_bf','max_abs_a_bf','delta_chi2','dm2','ue4','umu4','utau4'):row[key]=float('nan')
            if writer is None:writer=csv.DictWriter(f,fieldnames=list(row));writer.writeheader()
            writer.writerow(row);f.flush()
            print('lambda={:g}: chi2={:.9f}, residual={:.9f}, penalty={:.9f}'.format(lam,row['chi2_null'],row['resid_null'],row['penalty_null']),flush=True)
    print('Saved:',out)


if __name__=='__main__':main()
