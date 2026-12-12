#!/usr/bin/env python3
"""Prepare common ME CC fit inputs with reconstructed energy >=0.75 GeV.

The selection binning has 28 regular bins, beginning [0,0.75). Fit copies
move this excluded interval into underflow and have 27 regular bins.
Reuse the existing LE engine for CV, bands, covariance, copying and readback.
Original selection files and fit/stitch algorithms are never edited.
"""
import argparse
import ast
from array import array
import importlib.util
import json
import math
import os
from pathlib import Path
import unittest

ME_EDGES = [0., .25, .5, .75, 1., 1.25, 1.5, 1.75, 2., 2.25, 2.5, 2.75,
            3., 3.25, 3.5, 3.75, 4., 4.5, 5., 5.5, 6., 6.5, 7., 7.5,
            8., 9., 10., 12.5, 15., 17.5, 20.]


def load_core(repo):
    path = repo/'studies/rebin_le_ccmu_files.py'
    spec = importlib.util.spec_from_file_location('me_cc_rebin_engine', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    for name in ('rebin_counts','process_file','verify_histogram','merge_groups','stored_matrix_names'):
        if not callable(getattr(module,name,None)):
            raise RuntimeError('Existing rebin script lacks '+name)
    return module


def target_edges(upper):
    if upper <= 0 or upper >= ME_EDGES[-1] or upper not in ME_EDGES:
        raise ValueError('First-bin upper edge must be an existing internal ME edge')
    return [ME_EDGES[0]] + [x for x in ME_EDGES if x >= upper]


def definitions(repo, config):
    tree = ast.parse((repo/'configs'/config/'config/SignalDef.py').read_text())
    categories=[]
    signal=None
    for node in tree.body:
        if not isinstance(node,ast.Assign): continue
        for target in node.targets:
            if isinstance(target,ast.Name) and target.id=='SIGNAL_DEFINITION':
                signal=ast.literal_eval(node.value)
            if (isinstance(target,ast.Subscript) and isinstance(target.value,ast.Name)
                    and target.value.id=='TRUTH_CATEGORIES'):
                categories.append(ast.literal_eval(target.slice))
    if not signal or not categories or not set(signal).issubset(categories):
        raise RuntimeError('Cannot determine category groups from '+config)
    if 'Other' not in categories: categories.append('Other')
    return signal,categories


def two_region_status(sr,sb):
    if not all(math.isfinite(v) for r in (sr,sb) for part in r for v in part):
        return dict(status='nonfinite')
    if any(v<0 for r in (sr,sb) for v in r[1]):
        return dict(status='negative_variance')
    if all(v==0 for r in (sr,sb) for part in r for v in part):
        return dict(status='empty')
    (_,s,b,_),(_,vs,vb,_)=sr
    (_,S,B,_),(_,vS,vB,_)=sb
    det=s*B-S*b
    variance=B*B*vs+S*S*vb+b*b*vS+s*s*vB
    if not math.isfinite(det) or not math.isfinite(variance):
        return dict(status='nonfinite')
    if det==0: return dict(status='singular',determinant=det)
    denominator=abs(s*B)+abs(S*b)
    return dict(status='regular',determinant=det,
                determinant_over_sigma=det/math.sqrt(variance) if variance else None,
                relative_determinant=abs(det)/denominator if denominator else None)


def check_edges(core,h):
    if not any(core.same_edges(core.axis_edges(h.GetXaxis()),e) for e in (ME_EDGES,SELECTION_EDGES)):
        raise RuntimeError('Unexpected source EN4 binning: '+h.GetName())


def validate_source_axes(core,source):
    import ROOT
    f=ROOT.TFile.Open(str(source),'READ')
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError('Invalid/recovered input: '+str(source))
    try:
        h=f.Get('EN4')
        if not h:raise RuntimeError('Missing EN4: '+str(source))
        check_edges(core,h)
        template=f.Get('EReco_LE')
        if template and (template.GetDimension()!=2 or
                not any(core.same_edges(core.axis_edges(template.GetYaxis()),e) for e in (ME_EDGES,SELECTION_EDGES))):
            raise RuntimeError('Unexpected reconstructed-energy axis in EReco_LE: '+str(source))
    finally:f.Close()


def audit_electron_pair(core,repo,data_path,mc_path,config,new_edges):
    """Audit parent CV, band CV and all MC universes before publishing files.

    MC stays at native POT: determinant significance is invariant under a
    common POT scaling. Data remain fixed for each MC universe, as in the fit.
    """
    import ROOT
    signal,categories=definitions(repo,config)
    files=[ROOT.TFile.Open(str(p),'READ') for p in (data_path,mc_path)]
    if not all(f and not f.IsZombie() and not f.TestBit(ROOT.TFile.kRecovered) for f in files):
        raise RuntimeError('Cannot audit clean data/MC inputs')
    groups={}
    try:
        for region,prefix in [('SR','EN4'),('SB','EN4_dEdX')]:
            data=files[0].Get(prefix)
            if not data: raise RuntimeError('Missing '+prefix+' in '+str(data_path))
            check_edges(core,data)
            d=core.rebin_counts(data,new_edges,'x',region+'_data_audit')
            aggregate=[]
            for group_name,names in [('signal',signal),('background',[c for c in categories if c not in signal and c!='NuEElastic']),
                                      ('elastic',['NuEElastic'])]:
                hist=None
                for category in names:
                    h=files[1].Get(prefix+'_'+category)
                    if not h: raise RuntimeError('Missing '+prefix+'_'+category+' in '+str(mc_path))
                    check_edges(core,h)
                    if hist is None:
                        hist=h.Clone(region+'_'+group_name+'_source_audit');hist.SetDirectory(0)
                    else:
                        if not hist.Add(h): raise RuntimeError('Cannot sum MC categories')
                aggregate.append(core.rebin_counts(hist,new_edges,'x',region+'_'+group_name+'_audit'))
            groups[region]=(d,aggregate)
        reference=groups['SR'][1][0]
        band_names=[str(n) for n in reference.GetVertErrorBandNames()]
        if list(reference.GetLatErrorBandNames()):
            raise RuntimeError('The current background fitter expects vertical bands; EN4 contains lateral bands')
        for _,components in groups.values():
            for h in components:
                if [str(n) for n in h.GetVertErrorBandNames()]!=band_names or list(h.GetLatErrorBandNames()):
                    raise RuntimeError('MC category error-band layout differs')
                for band in band_names:
                    if h.GetVertErrorBand(band).GetNHists()!=reference.GetVertErrorBand(band).GetNHists():
                        raise RuntimeError('Universe counts differ: '+band)
        states=[('CV',None,None)]
        for band in band_names:
            states.append((band+'/bandCV',band,None))
            states.extend((band+'/'+str(i),band,i) for i in range(reference.GetVertErrorBand(band).GetNHists()))
        failures=[]
        weak=[]
        cv=[]
        empty_count=0
        minimum_relative=None
        low_significance=[]
        for label,band,u in states:
            views={}
            for region,(data,components) in groups.items():
                picked=[]
                for hist in components:
                    if band is None: h=hist
                    else:
                        eb=hist.GetVertErrorBand(band)
                        h=eb if u is None else eb.GetHist(u)
                    picked.append(h)
                views[region]=[data]+picked
            for i in range(1,len(new_edges)):
                values={r:(tuple(float(h.GetBinContent(i)) for h in hs),
                           tuple(float(h.GetBinError(i))**2 for h in hs)) for r,hs in views.items()}
                result=two_region_status(values['SR'],values['SB'])
                entry=dict(state=label,bin=i,low=new_edges[i-1],high=new_edges[i],**result)
                # Prediction scale also divides by the sideband background.
                if result['status']=='regular' and values['SB'][0][2]==0:
                    result['status']='zero_sideband_background'
                    entry['status']=result['status']
                if result['status']=='empty':
                    # The production joint-stat guard still rejects empty bins.
                    empty_count+=1;failures.append(entry)
                elif result['status']!='regular': failures.append(entry)
                else:
                    rel=result['relative_determinant']
                    minimum_relative=rel if minimum_relative is None else min(rel,minimum_relative)
                    if rel is not None and rel<1e-10: weak.append(entry)
                    significance=result['determinant_over_sigma']
                    if significance is not None and abs(significance)<5:low_significance.append(entry)
                if band is None: cv.append(entry)
        print('Preflight %s: %d states x %d bins; invalid=%d; near-singular=%d' %
              (config,len(states),len(new_edges)-1,len(failures),len(weak)),flush=True)
        for row in cv:
            z=row.get('determinant_over_sigma')
            if z is not None and abs(z)<5:
                print('  WARNING linearized statistics: bin %d [%g,%g), |det|/sigma=%g'%(row['bin'],row['low'],row['high'],abs(z)),flush=True)
        first=cv[0]
        print('  First RETAINED CV bin: '+json.dumps(first),flush=True)
        return dict(passed=not failures and not weak,config=config,data=str(data_path),mc=str(mc_path),
                    states=len(states),bins=len(new_edges)-1,cv=cv,invalid_count=len(failures),
                    invalid_examples=failures[:30],empty_states_bins=empty_count,
                    near_singular_count=len(weak),near_singular_examples=weak[:30],
                    minimum_relative_determinant=minimum_relative,
                    below_5sigma_count=len(low_significance),below_5sigma_examples=low_significance[:30])
    finally:
        for f in files:
            if f:f.Close()


def source_plan(base,args):
    pairs=[]
    for folder,playlist,tag,config in [
        ('nu_e','meFHC',args.electron_tag,'CCNuE'),
        ('antinu_e','meRHC',args.antielectron_tag,'CCAntiNuE'),
        ('nu_mu','meFHC',args.muon_tag,None),
        ('antinu_mu','meRHC',args.antimuon_tag,None),
    ]:
        data=base/folder/('kin_dist_data%s_%s_MAD.root'%(playlist,tag))
        mc=base/folder/('kin_dist_mc%s_%s_MAD.root'%(playlist,tag))
        pairs.append((data,mc,config))
    return pairs


def me_root_checks(core):
    import ROOT
    import PlotUtils
    new=target_edges(1.5)
    for dim in (1,2):
        h=(PlotUtils.MnvH1D('ME_test1','ME',30,array('d',ME_EDGES)) if dim==1 else
           PlotUtils.MnvH2D('ME_test2','ME',2,array('d',[0.,.1,.2]),30,array('d',ME_EDGES)))
        h.SetDirectory(0)
        h.AddVertErrorBand('Flux',3)
        band=h.GetVertErrorBand('Flux')
        weights=ROOT.std.vector('double')()
        for w in (1.,.5,2.):weights.push_back(w)
        band.SetUnivWgts(weights)
        for i in range(h.GetNcells()):
            h.SetBinContent(i,i+.25);h.SetBinError(i,.1+i*.01)
            band.SetBinContent(i,2*(i+.25));band.SetBinError(i,.2+i*.01)
            for u in range(3):
                band.GetHist(u).SetBinContent(i,(-1 if u==0 else u)*(i+.5))
                band.GetHist(u).SetBinError(i,.3+u+i*.01)
        axis='x' if dim==1 else 'y'
        out=core.rebin_counts(h,new,axis)
        for i in range(h.GetNbinsX()+2) if dim==2 else (None,):
            cells=[j if dim==1 else h.GetBin(i,j) for j in range(1,7)]
            cell=1 if dim==1 else out.GetBin(i,1)
            for a,b in [(h,out),(band,out.GetVertErrorBand('Flux'))]+[
                    (band.GetHist(u),out.GetVertErrorBand('Flux').GetHist(u)) for u in range(3)]:
                assert core.close(b.GetBinContent(cell),math.fsum(a.GetBinContent(k) for k in cells))
                assert core.close(b.GetBinError(cell)**2,math.fsum(a.GetBinError(k)**2 for k in cells))
        assert out.GetNbinsX()==(25 if dim==1 else 2)
        if dim==2: assert out.GetNbinsY()==25
        assert [out.GetVertErrorBand('Flux').GetUnivWgt(u) for u in range(3)]==[1.,.5,2.]
        print('PASS ME %dD: first six bins merged; signed/weighted universes, band CV and errors preserved'%dim)


SELECTION_EDGES = target_edges(.75)
FIT_EDGES = SELECTION_EDGES[1:]


def fit_groups(old_edges,new_edges,tol=1e-8):
    """Partition all ROOT bins, assigning excluded low bins to underflow.

    This is a scoped policy used by this wrapper only. The original engine's
    unchanged-limits merge_groups remains unchanged on disk.
    """
    old=list(old_edges);new=list(new_edges)
    for edges in (old,new):
        if (len(edges)<2 or not all(math.isfinite(x) for x in edges)
                or any(b<=a for a,b in zip(edges,edges[1:]))):
            raise ValueError('Invalid edges')
    if abs(old[-1]-new[-1])>tol or new[0]<old[0]-tol:
        raise ValueError('Only low-range exclusion with fixed upper limit is supported')
    indices=[]
    for edge in new:
        hits=[i for i,x in enumerate(old) if abs(x-edge)<=tol]
        if len(hits)!=1:raise ValueError('Cannot split bins or recover previously merged edges: '+str(edge))
        indices.append(hits[0])
    return ([list(range(indices[0]+1))]
            +[list(range(a+1,b+1)) for a,b in zip(indices,indices[1:])]
            +[[len(old)]])


def activate_fit_policy(core):
    core.merge_groups=fit_groups
    def correct(hist):
        dim=int(hist.GetDimension());name=str(hist.GetName())
        axis='x' if name=='EN4' or name.startswith('EN4_') else 'y'
        if (axis=='x' and dim!=1) or (axis=='y' and dim!=2):
            raise RuntimeError('Unexpected selected histogram dimension: '+name)
        actual=core.axis_edges(hist.GetXaxis() if axis=='x' else hist.GetYaxis())
        if not any(core.same_edges(actual,e) for e in (ME_EDGES,SELECTION_EDGES)):
            raise RuntimeError('Selected energy axis is not original 30-bin/new 28-bin ME: '+name)
        return core.rebin_counts(hist,FIT_EDGES,axis,name),[axis]
    core.corrected_histogram=correct


def mask_root_checks(core):
    """Actual ROOT closure for both 30/28 sources, with 1D/2D flow covariance."""
    import ROOT
    import PlotUtils
    ROOT.TH1.AddDirectory(False)
    original_groups=core.merge_groups
    try:
        core.merge_groups=fit_groups
        for source_edges in (ME_EDGES,SELECTION_EDGES):
            for dim in (1,2):
                n=len(source_edges)-1
                h=(PlotUtils.MnvH1D('mask1','mask',n,array('d',source_edges)) if dim==1 else
                   PlotUtils.MnvH2D('mask2','mask',2,array('d',[0.,.1,.2]),n,array('d',source_edges)))
                h.SetDirectory(0)
                for kind in ('Vert','Lat'):
                    getattr(h,'Add'+kind+'ErrorBand')(kind,3)
                for kind in ('Vert','Lat'):
                    band=getattr(h,'Get'+kind+'ErrorBand')(kind)
                    weights=ROOT.std.vector('double')()
                    for w in (1.,.5,2.):weights.push_back(w)
                    band.SetUnivWgts(weights);band.SetUseSpreadError(False)
                    for i in range(h.GetNcells()):
                        band.SetBinContent(i,2*i+.5);band.SetBinError(i,.4+i*.01)
                        for u in range(3):
                            band.GetHist(u).SetBinContent(i,(-1 if u==0 else u)*(i+.5))
                            band.GetHist(u).SetBinError(i,.2+u+i*.01)
                for i in range(h.GetNcells()):
                    h.SetBinContent(i,i+.25);h.SetBinError(i,.1+i*.01)
                cov=ROOT.TMatrixD(h.GetNcells(),h.GetNcells())
                for i in range(h.GetNcells()):
                    for j in range(h.GetNcells()):cov[i][j]=(i-2.)*(j-2.)*.01
                assert h.FillSysErrorMatrix('stored',cov)
                out=core.rebin_counts(h,FIT_EDGES,'x' if dim==1 else 'y','fit_mask')
                groups=fit_groups(source_edges,FIT_EDGES)
                cells=groups if dim==1 else [[h.GetBin(x,y) for y in g] for g in groups for x in range(4)]
                pairs=[(h,out)]
                for kind in ('Vert','Lat'):
                    a=getattr(h,'Get'+kind+'ErrorBand')(kind);b=getattr(out,'Get'+kind+'ErrorBand')(kind)
                    assert [b.GetUnivWgt(u) for u in range(3)]==[1.,.5,2.]
                    assert b.GetUseSpreadError()==a.GetUseSpreadError()
                    pairs += [(a,b)]+[(a.GetHist(u),b.GetHist(u)) for u in range(3)]
                for src,dst in pairs:
                    for i,g in enumerate(cells):
                        assert core.close(dst.GetBinContent(i),math.fsum(src.GetBinContent(j) for j in g))
                        assert core.close(dst.GetBinError(i)**2,math.fsum(src.GetBinError(j)**2 for j in g))
                saved=out.GetSysErrorMatrix('stored')
                for i,rows in enumerate(cells):
                    for j,cols in enumerate(cells):
                        assert core.close(saved[i][j],math.fsum(cov[a][b] for a in rows for b in cols))
                import tempfile
                with tempfile.TemporaryDirectory() as td:
                    file=Path(td)/'mask.root';f=ROOT.TFile(str(file),'RECREATE');out.Write('fit_mask');f.Close()
                    f=ROOT.TFile.Open(str(file));core.verify_histogram(out,f.Get('fit_mask'));f.Close()
                assert (out.GetNbinsX() if dim==1 else out.GetNbinsY())==27
                print('PASS ROOT mask: %d-bin source, %dD; flows, errors, signed/weighted bands, covariance and serialization'%(n,dim))
    finally:core.merge_groups=original_groups


def output_name(path):
    suffix='_MAD.root'
    if not path.name.endswith(suffix):raise ValueError('Expected _MAD.root basename: '+str(path))
    return path.name[:-len(suffix)]+'_fitEmin0p75_v2'+suffix


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repo',type=Path,default=Path(os.environ.get('CCNUEROOT',Path(__file__).resolve().parents[1])))
    p.add_argument('--data-base',type=Path,default=Path('/exp/minerva/data/users/qvuong'))
    p.add_argument('--output-dir',type=Path)
    p.add_argument('--electron-tag',default='CCnue_LECuts_finalFluxes_v4p3p1')
    p.add_argument('--antielectron-tag',default='CCnuebar_LECuts_finalFluxes_v4p3p1')
    p.add_argument('--muon-tag',default='CCnumu_FullCuts_finalFlux_v4p3p1')
    p.add_argument('--antimuon-tag',default='CCnumubar_FullCuts_finalFlux_v4p3p1')
    p.add_argument('--input',type=Path,action='append',default=[],help='Additional swapped selection files; originals must have 30 or 28 bins')
    p.add_argument('--inputs-only',action='store_true',help='Process only explicit --input files (for swapped samples); no electron-fit audit')
    p.add_argument('--plan',action='store_true')
    p.add_argument('--apply',action='store_true')
    p.add_argument('--self-test',action='store_true')
    args=p.parse_args();core=load_core(args.repo)
    if args.self_test:
        result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(core.MapTests))
        if not result.wasSuccessful():raise SystemExit(1)
        import ROOT
        import PlotUtils.LoadPlotUtilsLib
        ROOT.TH1.AddDirectory(False)
        core.root_checks();core.root_file_checks();me_root_checks(core);mask_root_checks(core)
        print('PASS original engine tests and ME masking ROOT tests');return
    if args.output_dir is None:p.error('--output-dir is required')
    pairs=[] if args.inputs_only else source_plan(args.data_base,args)
    sources=[s for data,mc,_ in pairs for s in (data,mc)]+args.input
    if not sources:p.error('No inputs')
    if len({s.name for s in sources})!=len(sources):p.error('Input basenames must be unique')
    print('Selection edges (28 bins):',SELECTION_EDGES)
    print('FIT edges (27 bins):',FIT_EDGES)
    print('Excluded [0,0.75) and original underflow are combined in FIT underflow; L/E is unchanged.')
    for s in sources:print('Input:',s,'->',output_name(s))
    missing=[str(s) for s in sources if not s.is_file()]
    if missing:raise FileNotFoundError('Missing inputs: '+str(missing))
    if args.plan:return
    if args.output_dir.exists() and any(args.output_dir.iterdir()):p.error('Use an absent or empty output directory')
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    ROOT.TH1.AddDirectory(False)
    for source in sources:validate_source_axes(core,source)
    activate_fit_policy(core)
    audits=[audit_electron_pair(core,args.repo,data,mc,config,FIT_EDGES) for data,mc,config in pairs if config]
    report=dict(passed=False,selection_edges=SELECTION_EDGES,fit_edges=FIT_EDGES,
        excluded_interval=[0.,.75],flow_policy='excluded low bins are stored in underflow',
        fit_preflight=audits,files=[],input_units='counts; not bin-width normalized',
        preflight_scope='none: explicit inputs only' if args.inputs_only else 'both electron CVs, band CVs and every universe',
        note='Use ONLY regular energy bins in fit and stitch. Do not manually add underflow to the first bin. L/E axes unchanged.')
    args.output_dir.mkdir(parents=True,exist_ok=True)
    report_path=args.output_dir/'rebin_validation.json'
    report_path.write_text(json.dumps(report,indent=2)+'\n')
    if not all(a['passed'] for a in audits):
        for a in audits:
            if not a['passed']:print(json.dumps(a,indent=2),flush=True)
        raise RuntimeError('Retained bins fail preflight; report saved, no ROOT files written. Do not bypass the guard.')
    if not args.apply:
        print('PASS preflight only. Report:',report_path)
        print('Use a NEW output directory with --apply to publish fit copies.');return
    try:
        for source in sources:
            print('Processing:',source,flush=True)
            report['files'].append(core.process_file(source,args.output_dir/output_name(source),['EN4','EReco_LE']))
        report['passed']=True
    except Exception as error:
        report['error']=str(error);raise
    finally:report_path.write_text(json.dumps(report,indent=2)+'\n')
    print('PASS fit-input serialization checks. Report:',report_path)
    print('Original files, background-fit/stitch algorithms, JSON, Git and jobs unchanged.')


if __name__=='__main__':main()
