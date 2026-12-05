#!/usr/bin/env python3
"""Read-only ROOT/MnvH1D flux comparison. Requires ROOT, PlotUtils, numpy, matplotlib.

No POT rescaling, fitted normalization, cross-file universe pairing or significance
calculation. File labels describe intended productions, not verified provenance.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np


def ratio(a, b):
    return np.divide(a, b, out=np.full_like(np.asarray(a, dtype=float), np.nan), where=np.asarray(b)!=0)


def correlation(c):
    s=np.sqrt(np.maximum(np.diag(c), 0))
    return ratio(c, np.outer(s, s))


def common_edges(a, b):
    e=np.array([x for x in a if np.any(np.isclose(b, x, rtol=1e-10, atol=1e-12))])
    if len(e)<2:
        raise ValueError('No complete common bins. No interpolation is performed.')
    return e


def rebin_matrix(old, new, density):
    result=np.zeros((len(new)-1,len(old)-1))
    for j,(lo,hi) in enumerate(zip(new[:-1],new[1:])):
        left=np.flatnonzero(np.isclose(old,lo,rtol=1e-10,atol=1e-12))
        right=np.flatnonzero(np.isclose(old,hi,rtol=1e-10,atol=1e-12))
        if len(left)!=1 or len(right)!=1:
            raise ValueError('Common rebinning would split an input bin.')
        i,k=int(left[0]),int(right[0])
        result[j,i:k]=np.diff(old)[i:k]/(hi-lo) if density else 1.
    return result


def metrics(cv, cov, widths):
    integral=float(widths@cv)
    if integral<=0:
        raise ValueError('Nonpositive CV integral.')
    err=np.sqrt(np.maximum(np.diag(cov),0))
    # Linear propagation for the normalized shape f_i / integral(f).
    # This is a diagnostic only. Original CV/covariance remain unchanged.
    jac=(np.eye(len(cv))-np.outer(cv,widths)/integral)/integral
    shape_cov=jac@cov@jac.T
    return dict(integral=integral,
                integral_sigma=float(np.sqrt(max(0.,widths@cov@widths))),
                fractional_error=ratio(err,cv),
                shape_fractional_error=ratio(np.sqrt(np.maximum(np.diag(shape_cov),0)),cv/integral))


def read_root(ROOT,path,hist_name,band_name):
    f=ROOT.TFile.Open(str(path),'READ')
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        raise ValueError('Missing, damaged or recovered file: '+str(path))
    try:
        h=f.Get(hist_name)
        if not h or not h.InheritsFrom('TH1') or h.GetDimension()!=1:
            keys=[k.GetName() for k in f.GetListOfKeys()]
            raise ValueError(f'{path}: missing/non-1D {hist_name}. Keys: {keys}')
        n=h.GetNbinsX()
        edges=np.array([h.GetXaxis().GetBinLowEdge(i) for i in range(1,n+2)])
        cv=np.array([h.GetBinContent(i) for i in range(1,n+1)])
        stat=h.GetCVHistoWithStatError() if hasattr(h,'GetCVHistoWithStatError') else h
        stat_var=np.array([stat.GetBinError(i)**2 for i in range(1,n+1)])
        vert=list(map(str,h.GetVertErrorBandNames())) if hasattr(h,'GetVertErrorBandNames') else []
        lat=list(map(str,h.GetLatErrorBandNames())) if hasattr(h,'GetLatErrorBandNames') else []
        if band_name not in vert:
            raise ValueError(f'{path}: missing vertical band {band_name}. Bands: {vert}; lateral: {lat}')
        band=h.GetVertErrorBand(band_name)
        count=band.GetNHists()
        if count<2:
            raise ValueError('At least two universes are required.')
        universes=np.array([[band.GetHist(u).GetBinContent(i) for i in range(1,n+1)] for u in range(count)])
        mat=band.CalcCovMx(False, False)
        dim=mat.GetNrows()
        if dim!=n+2:
            raise ValueError(f'Unexpected covariance dimension {dim}, expected {n+2}.')
        cov=np.array([[mat[i][j] for j in range(1,n+1)] for i in range(1,n+1)])
        metadata={}
        # Preserve short metadata objects without assuming a particular schema.
        for key in f.GetListOfKeys():
            name=key.GetName()
            if any(t in name.lower() for t in ('pot','meta','config')):
                obj=f.Get(name)
                if obj.InheritsFrom('TTree'):
                    pot_leaves=[str(l.GetName()) for l in obj.GetListOfLeaves() if 'pot' in l.GetName().lower()]
                    totals={}
                    for leaf in pot_leaves:
                        total=0.
                        for entry in range(obj.GetEntries()):
                            obj.GetEntry(entry)
                            item=obj.GetLeaf(leaf)
                            if item.GetLen()!=1:
                                total=None;break
                            total+=item.GetValue()
                        totals[leaf]=total
                    metadata[name]={'class':str(obj.ClassName()),'entries':int(obj.GetEntries()),'POT_sums':totals}
                elif hasattr(obj,'GetVal'):
                    metadata[name]=str(obj.GetVal())
                elif obj.InheritsFrom('TObjString'):
                    metadata[name]=str(obj.GetString())[:20000]
                elif obj.InheritsFrom('TNamed'):
                    metadata[name]=str(obj.GetTitle())[:20000]
        for value in (edges,cv,stat_var,universes,cov):
            if not np.isfinite(value).all():
                raise ValueError(f'Nonfinite values in {path}.')
        if np.any(np.diff(edges)<=0) or np.any(cv<0):
            raise ValueError('Invalid energy binning or negative CV flux.')
        return dict(edges=edges,cv=cv,stat_cov=np.diag(stat_var),cov=cov,universes=universes,
            info=dict(path=str(path),histogram=hist_name,band=band_name,universes=int(count),
                      vertical_bands=vert,lateral_bands=lat,metadata=metadata,
                      underflow=float(h.GetBinContent(0)),overflow=float(h.GetBinContent(n+1)),
                      original_edges=edges.tolist(),negative_universe_bins=int((universes<0).sum()),
                      covariance_method='PlotUtils vertical error-band CalcCovMx(False, False), regular bins',
                      x_title=str(h.GetXaxis().GetTitle()),y_title=str(h.GetYaxis().GetTitle())))
    finally:
        f.Close()


def plain(value):
    if isinstance(value,dict):return {k:plain(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [plain(v) for v in value]
    if isinstance(value,np.ndarray):return plain(value.tolist())
    if isinstance(value,(float,np.floating)):return float(value) if np.isfinite(value) else None
    if isinstance(value,np.integer):return int(value)
    return value


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--ours',type=Path,required=True)
    ap.add_argument('--ryan',type=Path,required=True)
    ap.add_argument('--hist',default='flux_E_cvweighted')
    ap.add_argument('--band',default='Flux')
    ap.add_argument('--flux-kind',choices=('density','integrated'),default='density',
                    help='density: integrate with energy-bin widths; integrated: sum bin contents.')
    ap.add_argument('--common-bins',action='store_true',help='Explicitly aggregate to shared bin edges over common coverage.')
    ap.add_argument('--label',default='Flux comparison')
    ap.add_argument('--plot-max',type=float,default=20.,help='Only controls spectrum plots; reports/covariances use all common bins.')
    ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args()
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
    a.output.mkdir(parents=True,exist_ok=True)
    datasets=[read_root(ROOT,p,a.hist,a.band) for p in (a.ours,a.ryan)]
    e0,e1=[d['edges'] for d in datasets]
    equal=len(e0)==len(e1) and np.allclose(e0,e1,rtol=1e-10,atol=1e-12)
    if not equal and not a.common_bins:
        raise ValueError('Energy bins differ. Inspect the input edges, then use --common-bins for exact aggregation.\nOurs: '+str(e0)+'\nRyan: '+str(e1))
    edges=e0 if equal else common_edges(e0,e1)
    weights=np.diff(edges) if a.flux_kind=='density' else np.ones(len(edges)-1)
    for d in datasets:
        oldw=np.diff(d['edges']) if a.flux_kind=='density' else np.ones(len(d['edges'])-1)
        original_integral=float(oldw@d['cv'])
        matrix=rebin_matrix(d['edges'],edges,a.flux_kind=='density')
        d['cv']=matrix@d['cv'];d['cov']=matrix@d['cov']@matrix.T
        d['stat_cov']=matrix@d['stat_cov']@matrix.T
        d['universes']=d['universes']@matrix.T
        d['metrics']=metrics(d['cv'],d['cov'],weights)
        d['info']['original_regular_integral']=original_integral
        d['info']['retained_CV_integral_fraction']=float(weights@d['cv']/original_integral) if original_integral else None
        integrals=d['universes']@weights
        d['metrics']['universe_integral_rms_about_CV']=float(np.sqrt(np.mean((integrals-d['metrics']['integral'])**2)))
        d['info']['negative_universe_integrals']=int((integrals<0).sum())
    q,r=datasets
    report=dict(label=a.label,flux_kind=a.flux_kind,histogram=a.hist,band=a.band,
        common_edges=edges,common_rebinning=not equal,
        ryan_over_ours_integral=r['metrics']['integral']/q['metrics']['integral'],
        inputs={k:dict(**d['info'],summary=d['metrics']) for k,d in zip(('ours','ryan'),datasets)},
        warnings=['Production labels and POT-correlation status require source/command verification.',
                  'No POT or area scaling is applied. Verify matching units, geometry, cross sections and input coverage.',
                  'Only regular common energy bins enter integrals and covariance. Original flow contents are recorded separately.',
                  'No cross-file universe pairing or ratio significance is assumed.',
                  'Shape uncertainty uses linear covariance propagation after dividing by the common-range CV integral.',
                  'Statistical errors are the stored histogram errors; their POT-counting correlations are not inferred.'])
    (a.output/'comparison_summary.json').write_text(json.dumps(plain(report),indent=2,allow_nan=False)+'\n')
    with (a.output/'bins.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['low_GeV','high_GeV','ours_CV','ryan_CV','ryan_over_ours','ours_Flux_fractional_error','ryan_Flux_fractional_error','ours_stat_fractional_error','ryan_stat_fractional_error','ours_shape_fractional_error','ryan_shape_fractional_error'])
        for i in range(len(weights)):
            writer.writerow([edges[i],edges[i+1],q['cv'][i],r['cv'][i],plain(ratio(r['cv'],q['cv'])[i])]+[plain(d['metrics']['fractional_error'][i]) for d in datasets]+[plain(ratio(np.sqrt(np.maximum(np.diag(d['stat_cov']),0)),d['cv'])[i]) for d in datasets]+[plain(d['metrics']['shape_fractional_error'][i]) for d in datasets])
    np.savez_compressed(a.output/'comparison_arrays.npz',edges=edges,ours_cv=q['cv'],ryan_cv=r['cv'],ours_cov=q['cov'],ryan_cov=r['cov'],ours_stat_cov=q['stat_cov'],ryan_stat_cov=r['stat_cov'])
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    colors=['#19334F','#008596'];labels=['Ours','Ryan']
    with PdfPages(a.output/'flux_comparison.pdf') as pdf:
        fig,ax=plt.subplots(3,1,figsize=(10,9),sharex=True,gridspec_kw={'height_ratios':[2,1,1]})
        for d,c,l in zip(datasets,colors,labels):
            ax[0].stairs(d['cv'],edges,label=l,color=c)
            ax[2].stairs(100*ratio(np.sqrt(np.maximum(np.diag(d['stat_cov']),0)),d['cv']),edges,color=c,label=l+' stored stat.')
        ax[0].set_ylabel('Flux (as stored)');ax[0].legend();ax[0].set_title(a.label)
        ax[1].stairs(ratio(r['cv'],q['cv']),edges,color=colors[1]);ax[1].axhline(1,color='gray',ls='--');ax[1].set_ylabel('Ryan / ours')
        ax[2].set_ylabel('Stored stat. (%)');ax[2].set_xlabel('Neutrino energy (GeV)');ax[2].legend(fontsize=9)
        ax[2].set_xlim(max(0.,edges[0]),min(a.plot_max,edges[-1]));fig.tight_layout();pdf.savefig(fig);fig.savefig(a.output/'cv_and_statistics.png',dpi=160);plt.close(fig)
        fig,ax=plt.subplots(2,1,figsize=(10,7),sharex=True)
        for d,c,l in zip(datasets,colors,labels):
            ax[0].stairs(100*d['metrics']['fractional_error'],edges,color=c,label=l)
            ax[1].stairs(100*d['metrics']['shape_fractional_error'],edges,color=c,label=l)
        ax[0].set_title(a.label+' — '+a.band+' band');ax[0].set_ylabel('Fractional uncertainty (%)');ax[0].legend()
        ax[1].set_ylabel('Shape uncertainty (%)');ax[1].set_xlabel('Neutrino energy (GeV)')
        ax[1].set_xlim(max(0.,edges[0]),min(a.plot_max,edges[-1]));fig.tight_layout();pdf.savefig(fig);fig.savefig(a.output/'flux_uncertainties.png',dpi=160);plt.close(fig)
        cq,cr=[correlation(d['cov']) for d in datasets]
        fig,axes=plt.subplots(1,3,figsize=(15,4.5),layout='constrained')
        for axis,values,title,limit in zip(axes,[cq,cr,cr-cq],['Ours','Ryan','Ryan minus ours'],[1,1,2]):
            image=axis.pcolormesh(edges,edges,np.ma.masked_invalid(values),vmin=-limit,vmax=limit,cmap='RdBu_r',shading='flat')
            axis.set_title(title);axis.set_xlabel('Neutrino energy (GeV)');axis.set_ylabel('Neutrino energy (GeV)');fig.colorbar(image,ax=axis,label='Correlation' if limit==1 else 'Correlation difference')
        pdf.savefig(fig);fig.savefig(a.output/'correlation_matrices.png',dpi=160);plt.close(fig)
    for label,d in zip(labels,datasets):
        m=d['metrics'];print(f'{label}: integral={m["integral"]:.10g}; {a.band} integral uncertainty={100*m["integral_sigma"]/m["integral"]:.6g}%; universes={d["info"]["universes"]}')
    print('Ryan/ours integral:',report['ryan_over_ours_integral'])
    print('Wrote',a.output)


if __name__=='__main__':main()
