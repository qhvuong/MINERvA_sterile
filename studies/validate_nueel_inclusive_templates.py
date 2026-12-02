#!/usr/bin/env python3
"""Audit six inclusive truth-template files without changing the inputs.

Run in the usual ROOT/PlotUtils shell. No analysis configuration is imported.
Exit 0: structural checks passed (warnings may remain); exit 1: failures.
This does not establish correct source exposure mixing, generation weights,
FV provenance, or completeness of upstream tuples.
"""
import argparse
import csv
import json
import math
from pathlib import Path

DEFAULTS = [
    ('LE_FHC_numu', 'nu_mu/kin_dist_mcleFHC_CCnumu_trueEL_MAD.root'),
    ('LE_FHC_nue', 'nu_e/kin_dist_mcleFHC_CCnue_trueEL_MAD.root'),
    ('ME_FHC_numu', 'nu_mu/kin_dist_mcmeFHC_CCnumu_trueEL_MAD.root'),
    ('ME_FHC_nue', 'nu_e/kin_dist_mcmeFHC_CCnue_trueEL_MAD.root'),
    ('ME_RHC_numu', 'antinu_mu/kin_dist_mcmeRHC_CCnumubar_trueEL_MAD.root'),
    ('ME_RHC_nue', 'antinu_e/kin_dist_mcmeRHC_CCnuebar_trueEL_MAD.root'),
]


def flow_stats(a, np):
    regular = float(a[1:-1, 1:-1].sum())
    total = float(a.sum())
    return dict(regular=regular, including_flow=total,
                flow=total-regular,
                flow_fraction=(total-regular)/total if total else None,
                loe_underflow=float(a[:, 0].sum()),
                loe_overflow=float(a[:, -1].sum()),
                energy_underflow=float(a[0, :].sum()),
                energy_overflow=float(a[-1, :].sum()))


def sin2_bin_average(edges, dm2, np):
    a = 1.267 * dm2
    mid = (edges[1:] + edges[:-1])/2
    width = np.diff(edges)
    return 0.5*(1-np.cos(2*a*mid)*np.sinc(a*width/np.pi))


def check_closure(total, parts, np):
    delta = sum(parts, np.zeros_like(total))-total
    return float(np.max(np.abs(delta)))


def self_test(np):
    a = np.zeros((4, 5)); a[1, 1]=3; a[2, 3]=2
    a[0, 0]=1; a[-1, -1]=4
    s=flow_stats(a, np)
    assert s['regular']==5 and s['flow']==5 and s['including_flow']==10
    assert check_closure(a, [a*.25, a*.75], np)==0
    assert check_closure(a, [a*.25, a*.5], np)>0
    edges=np.array([0., .2, .8])
    np.testing.assert_allclose(sin2_bin_average(edges, 0, np), 0, atol=1e-15)
    # Independent numerical integral of the oscillation term.
    for lo, hi, v in zip(edges[:-1], edges[1:], sin2_bin_average(edges, 5, np)):
        x=np.linspace(lo, hi, 100001)
        f=np.sin(1.267*5*x)**2
        ref=np.sum((f[:-1]+f[1:])*np.diff(x)/2)/(hi-lo)
        assert abs(v-ref)<1e-8
    print('PASS: flow/corner accounting, closure detection, oscillation averaging.')


def read_hist(h, np):
    if h.GetDimension()!=2:
        raise ValueError(h.GetName()+' is not 2D')
    nx, ny=h.GetNbinsX(), h.GetNbinsY()
    x=np.array([h.GetXaxis().GetBinLowEdge(i) for i in range(1,nx+2)])
    y=np.array([h.GetYaxis().GetBinLowEdge(i) for i in range(1,ny+2)])
    # ROOT global-bin ordering is x fastest. Include both axes' flow cells.
    values=np.fromiter((h.GetBinContent(i) for i in range(h.GetNcells())),
                       dtype=float).reshape(ny+2,nx+2)
    errors=np.fromiter((h.GetBinError(i) for i in range(h.GetNcells())),
                       dtype=float).reshape(ny+2,nx+2)
    if not (np.all(np.isfinite(x)) and np.all(np.diff(x)>0)
            and np.all(np.isfinite(y)) and np.all(np.diff(y)>0)):
        raise ValueError('Nonfinite or unordered edges: '+h.GetName())
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(errors)):
        raise ValueError('Nonfinite contents/errors: '+h.GetName())
    if np.any(values < -1e-10) or np.any(errors < 0):
        raise ValueError('Negative contents/errors: '+h.GetName())
    return x,y,values,errors


def audit_file(label, path, prefix, ROOT, np, min_events):
    result=dict(label=label,path=str(path),failures=[],warnings=[],histograms={})
    slices=[]
    f=ROOT.TFile.Open(str(path),'READ')
    if not f or f.IsZombie():
        raise RuntimeError('Cannot open file')
    try:
        if f.TestBit(ROOT.TFile.kRecovered):
            raise RuntimeError('ROOT file was recovered')
        names=sorted({k.GetName() for k in f.GetListOfKeys()
                      if k.GetName()==prefix or k.GetName().startswith(prefix+'_')})
        if prefix not in names:
            raise RuntimeError('Missing '+prefix+'; keys: '+', '.join(k.GetName() for k in f.GetListOfKeys()))
        hist_data={}; reference=None
        for name in names:
            h=f.Get(name)
            x,y,a,e=read_hist(h,np)
            if reference is None: reference=(x,y)
            if not (np.array_equal(x,reference[0]) and np.array_equal(y,reference[1])):
                raise RuntimeError('Inconsistent axes: '+name)
            hist_data[name]=(a,e)
            bands={}
            for kind in ('Vert','Lat'):
                get_names=getattr(h,'Get'+kind+'ErrorBandNames',None)
                if get_names:
                    for band in get_names():
                        bands[kind+':'+str(band)]=int(getattr(h,'Get'+kind+'ErrorBand')(band).GetNHists())
            stats=flow_stats(a,np)
            stats.update(entries=float(h.GetEntries()),error_bands=bands,
                         noninteger_cells=int(np.count_nonzero(np.abs(a-np.rint(a))>1e-8)),
                         max_unit_sumw2_difference=float(np.max(np.abs(e*e-a))))
            result['histograms'][name]=stats
            if bands: result['warnings'].append(name+' has error bands; expected CV-only production.')
            if stats['noninteger_cells'] or stats['max_unit_sumw2_difference']>1e-6:
                result['warnings'].append(name+' is not consistent with untouched unit-weight counts/errors; check merge scaling.')
        x,y=reference
        result['x_axis']=dict(title=f.Get(prefix).GetXaxis().GetTitle(),edges=x.tolist())
        result['y_axis']=dict(title=f.Get(prefix).GetYaxis().GetTitle(),edges=y.tolist())
        parts=[a for name,(a,e) in hist_data.items() if name!=prefix]
        if not parts: raise RuntimeError('No truth-category copies found')
        closure=check_closure(hist_data[prefix][0],parts,np)
        result['max_category_closure_difference']=closure
        if closure>1e-8: result['failures'].append('Truth-category sum does not equal total, including flow.')
        # Existing classification is exclusive: right sign has five components;
        # wrong sign is one inclusive category. Keep both signs separate.
        nonempty=[]
        for name,(a,e) in hist_data.items():
            if name==prefix: continue
            category=name[len(prefix)+1:]
            if a.sum()>0: nonempty.append(category)
            if not category.startswith(('CCNuMu','CCNuE')) and a.sum()>0:
                result['failures'].append('Unexpected populated truth category: '+category)
        result['nonempty_categories']=nonempty
        for sign in ('right_sign','wrong_sign'):
            selected=[(a,e) for name,(a,e) in hist_data.items()
                      if name!=prefix and name[len(prefix)+1:].startswith(('CCNuMu','CCNuE'))
                      and (('WrongSign' in name)==(sign=='wrong_sign'))]
            a=sum((v for v,e in selected),np.zeros_like(hist_data[prefix][0]))
            v=sum((e*e for v,e in selected),np.zeros_like(a))
            stats=flow_stats(a,np)
            result[sign]=stats
            if not a.sum(): result['failures'].append('Empty '+sign+' flavor template')
            if stats['flow']>0: result['warnings'].append(sign+' has flow entries; assess relevance before normalizing slices.')
            counts=a[1:-1,1:-1].sum(axis=1)
            sumw2=v[1:-1,1:-1].sum(axis=1)
            for j,(lo,hi) in enumerate(zip(y[:-1],y[1:])):
                n=float(counts[j]); sw2=float(sumw2[j])
                neff=n*n/sw2 if sw2 else 0.
                row=dict(sample=label,sign=sign,energy_low_GeV=float(lo),
                         energy_high_GeV=float(hi),sum_weights=n,effective_events=neff,
                         occupied_loe_bins=int(np.count_nonzero(a[j+1,1:-1])))
                for dm2 in (1.,5.,20.,100.):
                    row['mean_sin2_dm2_'+str(int(dm2))]=float(a[j+1,1:-1]@sin2_bin_average(x,dm2,np)/n) if n else None
                slices.append(row)
            relevant=(y[:-1]>=.8)&(y[:-1]<100.)
            stats['empty_slices_0p8_to_100']=int(np.count_nonzero((counts==0)&relevant))
            stats['low_stat_slices_0p8_to_100']=int(np.count_nonzero((counts>0)&(counts<min_events)&relevant))
            if stats['low_stat_slices_0p8_to_100'] or stats['empty_slices_0p8_to_100']:
                result['warnings'].append(sign+' has sparse/empty energy slices; use flux-weighted coverage checks before building predictions.')
        return result,slices
    finally:
        f.Close()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--base-dir',type=Path,default=Path('/exp/minerva/data/users/qvuong'))
    ap.add_argument('--output-dir',type=Path,default=Path('/exp/minerva/data/users/qvuong/nueel_prediction_studies/template_validation_v1'))
    ap.add_argument('--hist-prefix',default='ETrue_LE_Inclusive')
    ap.add_argument('--min-events',type=int,default=100,help='Diagnostic threshold only; not an acceptance cut')
    ap.add_argument('--self-test',action='store_true')
    args=ap.parse_args()
    if args.self_test:
        import numpy as np
        self_test(np);return 0
    # ROOT first, matching the analysis environment's library-loading order.
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    import numpy as np
    ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
    reports=[]; slices=[]; axes=None
    for label,rel in DEFAULTS:
        path=args.base_dir/rel
        try:
            report,rows=audit_file(label,path,args.hist_prefix,ROOT,np,args.min_events)
            this_axes=(report['x_axis']['edges'],report['y_axis']['edges'])
            if axes is None: axes=this_axes
            elif axes!=this_axes: report['failures'].append('Binning differs across files')
            slices.extend(rows)
        except Exception as exc:
            report=dict(label=label,path=str(path),failures=[str(exc)],warnings=[])
        reports.append(report)
        print('\n'+label+': '+('FAIL' if report['failures'] else 'PASS structural checks'),flush=True)
        for sign in ('right_sign','wrong_sign'):
            if sign in report:
                s=report[sign]
                print('  {}: regular={:g}, flow={:g}, empty slices={}, low-stat slices={}'.format(sign,s['regular'],s['flow'],s['empty_slices_0p8_to_100'],s['low_stat_slices_0p8_to_100']))
        for text in report['failures']: print('  FAIL: '+text)
        for text in report['warnings']: print('  WARN: '+text)
    args.output_dir.mkdir(parents=True,exist_ok=True)
    payload=dict(files=reports,all_structural_checks_pass=all(not r['failures'] for r in reports),
                 notes=['Flow margins overlap at corners; total flow counts each corner once.',
                        'Axes are expected to be x=true L/E in km/GeV, y=true Enu in GeV.',
                        'Oscillation moments assume uniform density within each L/E bin.',
                        'No inputs were normalized or modified. Empty slices are not filled.',
                        'This audit does not validate generation weights, exposure mixing, true FV provenance, or upstream tuple inclusivity.'])
    (args.output_dir/'template_audit.json').write_text(json.dumps(payload,indent=2,allow_nan=False)+'\n')
    if slices:
        with (args.output_dir/'energy_slices.csv').open('w',newline='') as stream:
            w=csv.DictWriter(stream,fieldnames=list(slices[0]));w.writeheader();w.writerows(slices)
    print('\nReports: '+str(args.output_dir))
    return 0 if payload['all_structural_checks_pass'] else 1


if __name__=='__main__':
    raise SystemExit(main())
