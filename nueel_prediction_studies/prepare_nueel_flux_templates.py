#!/usr/bin/env python3
"""Prepare experimental flux-level nu+e oscillation models on GPVM.

Uses existing prediction scripts beside this file, existing inclusive ROOT
templates, and an existing nominal prediction for independent null closure.
Does not edit existing predictions, stitching, or fit inputs.
"""
import argparse
from array import array
import csv
import hashlib
import importlib.util
import json
import math
from pathlib import Path

from nueel_prediction_math import bin_center_kernel, integration_kernel

FLAVORS=('nue','nuebar','numu','numubar')

BASE=Path('/exp/minerva/data/users/qvuong')
TEMPLATES={
    'LE_FHC':('nu_e/kin_dist_mcleFHC_CCnue_trueEL_MAD.root',
              'nu_mu/kin_dist_mcleFHC_CCnumu_trueEL_MAD.root'),
    'ME_FHC':('nu_e/kin_dist_mcmeFHC_CCnue_trueEL_MAD.root',
              'nu_mu/kin_dist_mcmeFHC_CCnumu_trueEL_MAD.root'),
    'ME_RHC':('antinu_e/kin_dist_mcmeRHC_CCnuebar_trueEL_MAD.root',
              'antinu_mu/kin_dist_mcmeRHC_CCnumubar_trueEL_MAD.root'),
}
PREFIX='ETrue_LE_Inclusive'


def load_module(path,name):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod


def open_root(ROOT,path):
    f=ROOT.TFile.Open(str(path),'READ')
    if not f or f.IsZombie():raise RuntimeError('Cannot open '+str(path))
    if f.TestBit(ROOT.TFile.kRecovered):
        f.Close();raise RuntimeError('Recovered ROOT file: '+str(path))
    return f


def hist_arrays(h,np):
    if not h or h.GetDimension()!=2:raise ValueError('Missing/non-2D template')
    nx,ny=h.GetNbinsX(),h.GetNbinsY()
    x=np.array([h.GetXaxis().GetBinLowEdge(i) for i in range(1,nx+2)])
    y=np.array([h.GetYaxis().GetBinLowEdge(i) for i in range(1,ny+2)])
    a=np.fromiter((h.GetBinContent(i) for i in range(h.GetNcells())),float).reshape(ny+2,nx+2)
    v=np.fromiter((h.GetBinError(i)**2 for i in range(h.GetNcells())),float).reshape(ny+2,nx+2)
    if not np.isfinite(a).all() or not np.isfinite(v).all() or np.any(a<0):
        raise ValueError('Invalid template contents')
    if not np.isfinite(x).all() or not np.isfinite(y).all() or np.any(np.diff(x)<=0) or np.any(np.diff(y)<=0):
        raise ValueError('Invalid template edges')
    return x,y,a,v


def read_templates(sample,base,ROOT,np,empty_policy):
    from nueel_flux_model import normalize_shapes
    out={};axes=None
    for family,rel in zip(('nue','numu'),TEMPLATES[sample]):
        f=open_root(ROOT,base/rel)
        try:
            stem='CCNuE' if family=='nue' else 'CCNuMu'
            names=sorted({k.GetName() for k in f.GetListOfKeys() if k.GetName().startswith(PREFIX+'_'+stem)})
            if not names:raise ValueError('No flavor templates: '+str(base/rel))
            for wrong in (False,True):
                selected=[n for n in names if ('WrongSign' in n)==wrong]
                if not selected:raise ValueError('Missing right/wrong sign categories')
                values=[];variances=[]
                for name in selected:
                    x,y,a,v=hist_arrays(f.Get(name),np)
                    if axes is None:axes=(x,y)
                    if not np.array_equal(x,axes[0]) or not np.array_equal(y,axes[1]):
                        raise ValueError('Template binning differs')
                    values.append(a);variances.append(v)
                a=sum(values);v=sum(variances)
                # FHC right sign = nu; RHC right sign = antinu.
                anti=(not wrong) if sample.endswith('RHC') else wrong
                flavor=family+('bar' if anti else '')
                pdf,donors,counts,neff=normalize_shapes(a[1:-1,1:-1],v[1:-1,1:-1],empty_policy)
                out[flavor]=dict(pdf=pdf,donors=donors,counts=counts,neff=neff,
                                 flow=a[1:-1,0]+a[1:-1,-1],path=str(base/rel),categories=selected)
        finally:f.Close()
    return axes,out


def sources_from_metadata(meta):
    """Read LE/ME reference provenance, including numerical and physics choices."""
    inputs=meta.get('inputs',[])
    if not inputs:raise ValueError('Reference has no saved flux inputs')
    if meta.get('response_json'):
        raise ValueError('Reference includes energy migration; use a truth-energy reference')
    if all('metadata' in item for item in inputs):
        rows=[r for item in inputs for r in sources_from_metadata(item['metadata'])]
    else:
        required=('flavor','path','data_POT')
        if not all(all(k in item for k in required) for item in inputs):
            raise ValueError('Cannot interpret reference flux metadata')
        rows=[]
        era=meta.get('era','ME') # Metadata-bearing historical files were ME.
        method=meta.get('integration_method','gauss')
        model=meta.get('xsec_model','tomalak')
        weak=meta.get('sin2thetaW') if model=='lo' else None
        if model=='lo' and weak is None:weak=.23129
        if model not in ('tomalak','lo') or method not in ('gauss','bin-center'):
            raise ValueError('Unsupported recorded cross-section/integration choice')
        for item in inputs:
            if item['flavor'] not in FLAVORS:raise ValueError('Unknown input flavor')
            rows.append(dict(initial_flavor=item['flavor'],path=item['path'],pot=float(item['data_POT']),
                target_electrons=float(meta['target_electrons']),
                area_unit=meta.get('input_flux_area_unit','m2'),
                hist_name=meta.get('flux_hist_name','flux_E_cvweighted'),
                band_name=meta.get('flux_band_name','Flux'),
                enu_order=int(meta.get('enu_order',8)),electron_order=int(meta.get('electron_order',32)),
                playlist=item.get('playlist'),recorded_scales=meta.get('xsec_total_scales'),
                era=era,integration_method=method,xsec_model=model,sin2thetaW=weak,
                tomalak_dir=meta.get('tomalak_dir')))
    if len({(r['xsec_model'],r['integration_method'],r['sin2thetaW']) for r in rows})!=1:
        raise ValueError('Reference combines different cross-section/integration settings')
    return rows


def legacy_kernel(edges,ee,dsigma,me,np):
    """Compatibility name for the shared midpoint matrix; no duplicated recipe."""
    return bin_center_kernel(edges,ee,dsigma,me,np)


def compare_reference(ROOT,path,model,rtol,atol,np):
    result={};f=open_root(ROOT,path)
    try:
        for flavor in ('total',)+FLAVORS:
            h=f.Get('h_nue_elastic_'+flavor)
            if not h:raise ValueError('Reference missing flavor '+flavor)
            edge=np.array([h.GetBinLowEdge(i) for i in range(1,h.GetNbinsX()+2)])
            np.testing.assert_allclose(edge,model.arrays['electron_edges'],rtol=0,atol=1e-10)
            ref=np.array([h.GetBinContent(i) for i in range(1,h.GetNbinsX()+1)])
            # Null contribution is determined by INITIAL flavor.
            cv=np.zeros_like(ref);u=np.zeros((model.metadata['n_universes'],len(ref)))
            for b in model.metadata['blocks']:
                if flavor!='total' and b['initial_flavor']!=flavor:continue
                key=b['key'];final='e' if b['initial_flavor'].startswith('nue') else 'mu'
                k=model.arrays[key+'_kernel_'+final]
                cv+=k@model.arrays[key+'_flux_cv'];u+=model.arrays[key+'_flux_u']@k.T
            if not h.HasVertErrorBand('Flux'):raise ValueError('Reference missing Flux band')
            band=h.GetVertErrorBand('Flux')
            if band.GetNHists()!=len(u):raise ValueError('Reference universe count differs')
            ru=np.array([[band.GetHist(j).GetBinContent(i) for i in range(1,len(ref)+1)] for j in range(len(u))])
            result[flavor]=dict(reference=ref.tolist(),rebuilt=cv.tolist(),difference=(cv-ref).tolist(),
                                max_cv_absolute_difference=float(np.max(np.abs(cv-ref))),
                                max_universe_absolute_difference=float(np.max(np.abs(u-ru))),
                                passed=bool(np.allclose(cv,ref,rtol=rtol,atol=atol) and np.allclose(u,ru,rtol=rtol,atol=atol)))
    finally:f.Close()
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--sample',required=True,choices=tuple(TEMPLATES))
    ap.add_argument('--reference',required=True,type=Path,help='Existing nominal truth-electron-energy prediction ROOT file')
    ap.add_argument('--base-dir',type=Path,default=BASE)
    ap.add_argument('--prediction-dir',type=Path,default=Path(__file__).resolve().parent)
    ap.add_argument('--tomalak-dir',type=Path,help='Override recorded correction directory; legacy default retained if metadata lacks one')
    ap.add_argument('--output',required=True,type=Path,help='New model .npz; existing files are never overwritten')
    ap.add_argument('--flux-dir',type=Path,help='Override saved flux directory, preserving filenames')
    ap.add_argument('--n-universes',type=int,default=1000)
    ap.add_argument('--empty-policy',choices=('error','nearest'),default='error')
    ap.add_argument('--reference-rtol',type=float,default=1e-4)
    ap.add_argument('--reference-atol',type=float,default=1e-8)
    ap.add_argument('--le-flux',action='append',default=[],metavar='FLAVOR=PATH',help='LE only: repeat for all four flavors')
    ap.add_argument('--le-sources-json',type=Path,help='LE only: explicit list of flux source records, preserving separate LE1/LE13 exposures')
    ap.add_argument('--le-pot',type=float,default=3.331982991676675e20)
    ap.add_argument('--le-target-electrons',type=float,default=1.98e30)
    ap.add_argument('--le-area-unit',choices=('m2','cm2'),default='m2')
    ap.add_argument('--le-flux-bin-integrated',action='store_true')
    ap.add_argument('--xsec',choices=('tomalak','lo'),help='Require this reference model; defaults to recorded model')
    ap.add_argument('--integration',choices=('gauss','bin-center'),help='Require this recorded integration method')
    args=ap.parse_args()
    if args.output.suffix!='.npz':ap.error('--output must end in .npz')
    if args.n_universes<1:ap.error('Positive universe count required')
    output_paths=[args.output,args.output.with_suffix('.json'),args.output.with_suffix('.root'),args.output.with_name(args.output.stem+'_coverage.csv')]
    if any(p.exists() for p in output_paths):ap.error('Use a fresh output stem; an output already exists')
    if args.reference.resolve() in [p.resolve() for p in output_paths]:ap.error('Output collides with reference')
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    import numpy as np
    from nueel_flux_model import FluxModel
    ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
    me=load_module(args.prediction_dir/'make_nue_elastic_prediction.py','shared_prediction')
    xs=load_module(args.prediction_dir/'nueel_cross_sections.py','shared_cross_sections')
    ref_file=open_root(ROOT,args.reference)
    try:
        obj=ref_file.Get('prediction_metadata_json')
        refmeta=json.loads(str(obj.GetString().Data())) if obj else None
        h=ref_file.Get('h_nue_elastic_total')
        if not h:raise ValueError('Missing nominal prediction histogram')
        ee=np.array([h.GetBinLowEdge(i) for i in range(1,h.GetNbinsX()+2)])
    finally:ref_file.Close()
    if refmeta is not None:
        if args.le_flux or args.le_sources_json or args.le_flux_bin_integrated:
            ap.error('Reference already records flux sources; do not supply LE source overrides')
        era,beam=args.sample.split('_')
        if refmeta.get('era','ME')!=era or refmeta.get('beam')!=beam:
            raise ValueError('Reference era/beam mismatch')
        if int(refmeta.get('n_universes',1000))!=args.n_universes:
            raise ValueError('Reference universe count differs from requested model')
        sources=sources_from_metadata(refmeta)
    elif args.sample.startswith('ME'):
        raise ValueError('ME reference lacks flux provenance metadata')
    else:
        if args.le_sources_json and args.le_flux:ap.error('Choose --le-sources-json or --le-flux')
        fluxes={}
        for item in args.le_flux:
            flavor,path=item.split('=',1)
            if flavor not in FLAVORS or flavor in fluxes:ap.error('Require four unique valid --le-flux flavors')
            fluxes[flavor]=path
        if args.le_sources_json:
            sources=json.loads(args.le_sources_json.read_text())
            if not isinstance(sources,list) or not sources:raise ValueError('LE sources JSON must be a nonempty list')
            for source in sources:
                if not all(k in source for k in ('initial_flavor','path','pot')):raise ValueError('Each LE source needs initial_flavor, path, pot')
                for k,value in dict(target_electrons=args.le_target_electrons,area_unit=args.le_area_unit,hist_name='flux_E_cvweighted',band_name='Flux').items():source.setdefault(k,value)
        else:
            if set(fluxes)!=set(FLAVORS):ap.error('Old LE prediction does not save flux paths. Supply --le-sources-json for separate LE1/LE13 exposures, or four --le-flux arguments for an already exposure-averaged flux.')
            sources=[dict(initial_flavor=f,path=fluxes[f],pot=args.le_pot,target_electrons=args.le_target_electrons,
                          area_unit=args.le_area_unit,hist_name='flux_E_cvweighted',band_name='Flux',playlist='LE_combined') for f in FLAVORS]
    if {s['initial_flavor'] for s in sources}!=set(FLAVORS):raise ValueError('Flux inputs must cover all four initial flavors')
    if args.flux_dir:
        for source in sources:
            source['recorded_path'] = source['path']
            source['path'] = str(args.flux_dir / Path(source['path']).name)
    for s in sources:
        # Historical LE references have no metadata: preserve their old policy.
        s.setdefault('xsec_model','tomalak')
        s.setdefault('integration_method','bin-center' if args.sample.startswith('LE') else 'gauss')
        s.setdefault('sin2thetaW',.23129 if s['xsec_model']=='lo' else None)
        if not all(math.isfinite(s[k]) and s[k]>0 for k in ('pot','target_electrons')):
            raise ValueError('Invalid exposure/target count')
        if s['area_unit'] not in ('m2','cm2'):raise ValueError('Unknown flux area unit')
    settings={(s['xsec_model'],s['integration_method'],s['sin2thetaW']) for s in sources}
    if len(settings)!=1:raise ValueError('Mixed source cross-section/integration settings')
    model_name,method,weak_angle=settings.pop()
    if model_name not in ('lo','tomalak') or method not in ('gauss','bin-center'):
        raise ValueError('Unsupported reference model/method')
    if args.xsec is not None and args.xsec!=model_name:ap.error('--xsec differs from reference')
    if args.integration is not None and args.integration!=method:ap.error('--integration differs from reference')
    expected_scales=xs.xsec_scales(model_name)
    for s in sources:
        if s.get('recorded_scales') is not None and s['recorded_scales']!=expected_scales:
            raise ValueError('Reference cross-section scales differ from current model')
    saved_dirs={s.get('tomalak_dir') for s in sources if s.get('tomalak_dir')}
    if len(saved_dirs)>1:raise ValueError('Reference contains different Tomalak correction directories')
    tomalak_dir=args.tomalak_dir or (Path(saved_dirs.pop()) if saved_dirs else BASE/'nueel_prediction_studies/tomalak_inputs')
    (q,en),templates=read_templates(args.sample,args.base_dir,ROOT,np,args.empty_policy)
    arrays=dict(electron_edges=ee,loe_edges=q)
    meta=dict(schema='nueel-flux-model-v1',sample=args.sample,reference=str(args.reference),n_universes=args.n_universes,
              xsec_model=model_name,integration_method=method,sin2thetaW=weak_angle,
              xsec_total_scales=expected_scales,phase_coefficient=1.27,blocks=[],coverage=[],
              code_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                  [Path(__file__),Path(__file__).with_name('nueel_flux_model.py'),
                   args.prediction_dir/'make_nue_elastic_prediction.py',
                   args.prediction_dir/'nueel_prediction_math.py',
                   args.prediction_dir/'nueel_cross_sections.py']},
              empty_policy=args.empty_policy,
              assumptions=['Inclusive merged conditional baseline PDF is shared by all flux sources within a beam/era; source-specific PDFs were not supplied.',
                           'Within each template energy slice, the regular-bin L/E shape is treated as constant in neutrino energy.',
                           'L/E probability is averaged uniformly within histogram bins.',
                           'Conditional baseline shapes are fixed across flux universes; only energy-dependent flux varies.',
                           'Tau-electron scattering is approximated by muon-electron scattering of the same helicity.',
                           'Electron-energy resolution is neglected, following Kevin; published measurement covariance is unchanged.',
                           'No template MC statistical uncertainty is propagated in this prototype.'],
              template_inputs={f:dict(path=t['path'],categories=t['categories']) for f,t in templates.items()})
    funcs={};kernel_cache={};coverage=[];blocked=False
    def cross_section(flavor):
        if flavor not in funcs:
            funcs[flavor]=xs.cross_section(flavor,model_name,tomalak_dir,
                                           weak_angle if weak_angle is not None else .23129)
        return funcs[flavor]
    for index,source in enumerate(sources):
        initial=source['initial_flavor'];key='b'+str(index);t=templates[initial]
        print('Preparing',args.sample,initial,source['path'],flush=True)
        fe,fc,fu=me.read_flux(ROOT,np,source['path'],source['hist_name'],source['band_name'],args.n_universes)
        if np.any(fc < 0):
            raise ValueError('Negative central-value input flux')
        source['flux_diagnostics'] = {
            'negative_universe_bins': int(np.count_nonzero(fu < 0)),
            'universes_with_negative_bins': int(
                np.count_nonzero(np.any(fu < 0, axis=1))
            ),
            'minimum_universe_flux': float(fu.min()),
        }
        if np.any(fu < 0):
            print('Preserving signed Flux variations:',
                  source['flux_diagnostics'], flush=True)
        if method=='bin-center':
            seg=fe;mid=(seg[1:]+seg[:-1])/2;fi=np.arange(len(fc))
            if args.le_flux_bin_integrated:
                if refmeta:raise ValueError('Metadata-bearing reference fluxes are differential per GeV')
                fc=fc/np.diff(fe);fu=fu/np.diff(fe)
        else:
            seg=np.unique(np.r_[fe,en[(en>fe[0])&(en<fe[-1])]])
            mid=(seg[1:]+seg[:-1])/2;fi=np.searchsorted(fe,mid,side='right')-1
        ti=np.searchsorted(en,mid,side='right')-1
        outside=(ti<0)|(ti>=len(en)-1);safe=np.clip(ti,0,len(en)-2)
        pdf=t['pdf'][safe].copy();pdf[outside]=0
        key_e='nuebar' if initial.endswith('bar') else 'nue'
        key_mu='numubar' if initial.endswith('bar') else 'numu'
        factor=source['pot']*source['target_electrons']*(1e-4 if source['area_unit']=='m2' else 1.)
        kernels={}
        for final,flavor in [('e',key_e),('mu',key_mu)]:
            cache=(flavor,tuple(seg),method,model_name,weak_angle,source.get('enu_order',8),source.get('electron_order',32))
            if cache not in kernel_cache:
                fn=cross_section(flavor)
                k=integration_kernel(seg,ee,fn,xs.ME,method,source.get('enu_order',8),source.get('electron_order',32),np)
                kernel_cache[cache]=k
            kernels[final]=factor*kernel_cache[cache]
            arrays[key+'_kernel_'+final]=kernels[final]
        cv=fc[fi];univ=fu[:,fi]
        arrays[key+'_flux_cv']=cv;arrays[key+'_flux_u']=univ;arrays[key+'_pdf']=pdf
        arrays[key+'_energy_edges']=seg
        meta['blocks'].append(dict(key=key,initial_flavor=initial,source=source))
        empty=t['counts'][safe]==0
        for final,k in kernels.items():
            weights=cv*k.sum(axis=0)
            support=np.maximum(cv,np.max(np.abs(univ),axis=0))*k.sum(axis=0)>0
            missing=support&(outside|empty)
            if np.any(support&outside) or (args.empty_policy=='error' and np.any(missing)):blocked=True
            denom=float(weights.sum())
            flowden=t['counts'][safe]+t['flow'][safe]
            flowfrac=np.divide(t['flow'][safe],flowden,out=np.zeros_like(flowden),where=flowden>0)
            meta['coverage'].append(dict(source=index,initial=initial,final=final,
                null_events=denom,empty_slice_fraction=float(weights[empty].sum()/denom) if denom else 0.,
                outside_energy_fraction=float(weights[outside].sum()/denom) if denom else 0.,
                low_stat_fraction=float(weights[t['neff'][safe]<100].sum()/denom) if denom else 0.,
                estimated_loe_flow_fraction=float(weights@flowfrac/denom) if denom else 0.))
        for j in range(len(mid)):
            donor=int(t['donors'][safe[j]])
            coverage.append(dict(source=index,initial=initial,energy_low=float(seg[j]),energy_high=float(seg[j+1]),
                template_count=float(t['counts'][safe[j]]),effective_events=float(t['neff'][safe[j]]),
                empty=bool(empty[j]),outside=bool(outside[j]),donor_energy_low=float(en[donor]),donor_energy_high=float(en[donor+1]),
                null_e_events=float(cv[j]*kernels['e'][:,j].sum()),null_mu_events=float(cv[j]*kernels['mu'][:,j].sum())))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with output_paths[3].open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(coverage[0]));writer.writeheader();writer.writerows(coverage)
    if blocked:
        meta['status']='blocked_missing_template_support'
        args.output.with_suffix('.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n')
        raise RuntimeError('Missing template support. Coverage report saved. No model created. Inspect prediction-weighted gaps; --empty-policy nearest is an explicitly experimental fallback.')
    model=FluxModel(meta,arrays)
    meta['reference_comparison']=compare_reference(ROOT,args.reference,model,args.reference_rtol,args.reference_atol,np)
    # Factorized model must reproduce its direct flux-folded null for CV and every universe.
    for use_u in (False,True):
        pred,_=model.predict(universes=use_u)
        direct=np.zeros_like(pred)
        for b in meta['blocks']:
            key=b['key'];final='e' if b['initial_flavor'].startswith('nue') else 'mu'
            k=arrays[key+'_kernel_'+final];flux=arrays[key+('_flux_u' if use_u else '_flux_cv')]
            direct+=flux@k.T if use_u else k@flux
        np.testing.assert_allclose(pred,direct,rtol=1e-12,atol=1e-9)
    passed=all(v['passed'] for v in meta['reference_comparison'].values())
    meta['status']='ready_for_fixed_point_validation' if passed else 'reference_mismatch'
    args.output.with_suffix('.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n')
    if not passed:raise RuntimeError('Reference closure failed; report saved, no model created. Do not renormalize away the discrepancy.')
    with args.output.open('xb') as f:np.savez_compressed(f,metadata_json=json.dumps(meta),**arrays)
    fout=ROOT.TFile(str(args.output.with_suffix('.root')),'RECREATE')
    if not fout or fout.IsZombie():raise RuntimeError('Cannot create diagnostic ROOT file')
    total,components=model.predict();total_u,cu=model.predict(universes=True)
    for flavor in ('total',)+FLAVORS:
        if flavor=='total':cv,u=total,total_u
        else:
            cv=sum((v for name,v in components.items() if name.startswith(flavor+'_to_')),np.zeros_like(total))
            u=sum((v for name,v in cu.items() if name.startswith(flavor+'_to_')),np.zeros_like(total_u))
        me.mnv_hist(ROOT,'h_nue_elastic_'+flavor,ee,cv,u,'Flux').Write()
    # Inspectable CV electron-energy vs L/E channel templates. Cross-channel
    # templates have no null contribution, but enter through appearance.
    channel_templates={}
    for block in meta['blocks']:
        key=block['key'];initial=block['initial_flavor']
        for final in ('e','mu'):
            name='T_'+initial+'_to_'+final+('bar' if initial.endswith('bar') else '')
            values=arrays[key+'_kernel_'+final]@(arrays[key+'_flux_cv'][:,None]*arrays[key+'_pdf'])
            channel_templates[name]=channel_templates.get(name,0)+values
    for name,values in channel_templates.items():
        hist=ROOT.TH2D(name,name+';True L/E (km/GeV);True electron energy (GeV)',len(q)-1,array('d',q),len(ee)-1,array('d',ee))
        hist.SetDirectory(0)
        for j in range(len(ee)-1):
            for k in range(len(q)-1):hist.SetBinContent(k+1,j+1,float(values[j,k]))
        hist.Write()
    ROOT.TObjString(json.dumps(meta)).Write('prediction_metadata_json')
    fout.Close()
    print('Wrote',args.output,flush=True)
    print('Null closure passed for all four flavors and all paired Flux universes.')
    print('Experimental model only: validate coverage assumptions and fixed points before fit integration.')


if __name__=='__main__':main()
