#!/usr/bin/env python3
"""Compare existing corrected flux productions at two apothems; read-only ROOT inputs."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys
import unittest

import numpy as np

SPECIES = {'numu': r'$\nu_\mu$', 'nue': r'$\nu_e$',
           'numubar': r'$\bar\nu_\mu$', 'nuebar': r'$\bar\nu_e$'}


def percent_change(old, new):
    """Undefined zero-denominator bins remain masked, including 0/0."""
    old, new = np.asarray(old, dtype=float), np.asarray(new, dtype=float)
    if old.shape != new.shape:
        raise ValueError('Different shapes')
    result = np.full_like(old, np.nan)
    np.divide(new-old, old, out=result, where=old != 0)
    return 100*result


def selected_universes(n, count, seed):
    if not 0 <= count <= n:
        raise ValueError('Invalid number of displayed universes')
    return sorted(int(i) for i in np.random.default_rng(seed).choice(n, count, replace=False))


def parameter(f, name, required=True):
    obj = f.Get(name)
    if not obj:
        if required:
            raise ValueError('Missing ROOT parameter: '+name)
        return None
    value = float(obj.GetVal())
    if not math.isfinite(value):
        raise ValueError('Nonfinite ROOT parameter: '+name)
    return value


def read_file(ROOT, path, states, indices, expected_apothem):
    f = ROOT.TFile.Open(str(path), 'READ')
    if not f or f.IsZombie():
        raise RuntimeError('Cannot open '+str(path))
    try:
        if f.TestBit(ROOT.TFile.kRecovered):
            raise RuntimeError('Recovered ROOT input: '+str(path))
        geometry = {key: parameter(f, key) for key in
                    ('n_planes', 'n_scattering_centers', 'total_POT')}
        geometry['recorded_area_m2'] = parameter(f, 'area', required=False)
        geometry['recorded_apothem_mm'] = parameter(f, 'fiducial_apothem_mm', required=False)
        if geometry['recorded_apothem_mm'] is not None and not math.isclose(
                geometry['recorded_apothem_mm'], expected_apothem, rel_tol=1e-12):
            raise ValueError('Recorded apothem disagrees with plot label: '+str(path))
        for key in ('n_planes', 'n_scattering_centers', 'total_POT'):
            if geometry[key] <= 0:
                raise ValueError('Nonpositive '+key)
        obj = f.Get('pot_correlation_metadata_json')
        if not obj:
            raise ValueError('Missing corrected POT provenance: '+str(path))
        metadata = json.loads(str(obj.GetString().Data()))
        if metadata.get('baseline') or metadata['n_universes'] != 1000:
            raise ValueError('Require corrected production with 1000 universes')
        histograms = {}
        for state in states:
            name = 'flux_E_'+state
            h = f.Get(name)
            if not h or not h.HasVertErrorBand('Flux'):
                raise ValueError('Missing histogram or Flux band: '+name)
            band = h.GetVertErrorBand('Flux')
            if band.GetNHists() != 1000:
                raise ValueError('Expected 1000 Flux universes')
            n = h.GetNbinsX()
            edges = np.array([h.GetXaxis().GetBinLowEdge(i) for i in range(1,n+2)])
            cv = np.array([h.GetBinContent(i) for i in range(1,n+1)])
            universes = np.array([[band.GetHist(u).GetBinContent(i)
                                   for i in range(1,n+1)] for u in indices])
            if not (np.diff(edges)>0).all() or not all(np.isfinite(x).all()
                    for x in (edges,cv,universes)):
                raise ValueError('Invalid binning or nonfinite flux: '+str(path))
            histograms[state] = dict(edges=edges, cv=cv, universes=universes)
        return dict(path=str(path), geometry=geometry, metadata=metadata,
                    histograms=histograms)
    finally:
        f.Close()


def check_pair(old, new, old_apothem, new_apothem):
    a,b=old['geometry'],new['geometry']
    for key in ('n_planes','total_POT'):
        if not math.isclose(a[key],b[key],rel_tol=1e-12):
            raise ValueError('Production settings differ: '+key)
    x,y=old['metadata'],new['metadata']
    for key in ('offset','n_universes','incoming_pdg','beamfocus_mode','filelist_sha256'):
        if x[key] != y[key]:
            raise ValueError('Cannot pair productions: '+key)
    for table in ('source','target'):
        for key in ('sha256','column','response'):
            if x[table][key] != y[table][key]:
                raise ValueError('Different POT table '+table+'/'+key)
    np.testing.assert_allclose(x['corrections'],y['corrections'],rtol=1e-14,atol=0)
    if ('flat_source' in x) != ('flat_source' in y):
        raise ValueError('Different flat-weight source types')
    if 'flat_source' in x and x['flat_source']['sha256'] != y['flat_source']['sha256']:
        raise ValueError('Different flat-weight CSVs')
    for state in old['histograms']:
        np.testing.assert_allclose(old['histograms'][state]['edges'],
                                   new['histograms'][state]['edges'],rtol=0,atol=1e-12)
    expected=(new_apothem/old_apothem)**2
    observed=b['n_scattering_centers']/a['n_scattering_centers']
    # Permit rounding of the historical 2.20722e27 constant, but expose convention changes.
    return dict(carbon_count_ratio=observed, geometric_area_ratio=expected,
                normalized_carbon_density_ratio=observed/expected,
                same_carbon_convention_to_1e_minus_5=math.isclose(
                    observed/expected,1.,rel_tol=1e-5))


def draw_era(era, cases, state, indices, args, output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
    plt.rcParams.update({'font.size':11,'axes.labelsize':11,'axes.titlesize':12})
    fig=plt.figure(figsize=(13,9))
    outer=GridSpec(2,2,figure=fig,left=.09,right=.98,bottom=.09,top=.89,
                  wspace=.24,hspace=.39)
    rows=[]
    universe_colors = ["#D55E00", "#009E73", "#CC79A7", "#E69F00"]
    for panel,case in enumerate(cases):
        grid=GridSpecFromSubplotSpec(2,1,subplot_spec=outer[panel],
                                    height_ratios=[2,1],hspace=.05)
        ax=fig.add_subplot(grid[0]); delta=fig.add_subplot(grid[1],sharex=ax)
        a=case['old']['histograms'][state];b=case['new']['histograms'][state]
        e=a['edges']
        for h,label,color in ((a,f'{args.old_apothem_mm/10:g} cm','black'),
                               (b,f'{args.new_apothem_mm/10:g} cm','#0067b1')):
            v=np.where(h['cv']>0,h['cv'],np.nan)
            ax.step(e,np.r_[v,v[-1]],where='post',label=label,color=color,lw=1.8)
        ax.set_yscale('log');ax.set_xlim(args.emin,args.emax)
        ax.tick_params(labelbottom=False)
        ax.set_title(case['playlist']+' '+case['beam']+'  '+SPECIES[case['species']],
                     loc='left',fontweight='bold')
        ax.set_ylabel(r'Flux / (m$^2$ POT GeV)')
        ax.grid(alpha=.2)
        if panel==0:
            ax.legend(frameon=False,loc='best')
        for j,u in enumerate(indices):
            change=percent_change(a['universes'][j],b['universes'][j])
            delta.step(
                e, np.r_[change, change[-1]],
                where='post',
                color=universe_colors[j % len(universe_colors)],
                alpha=0.9,
                lw=1.2,
                label=f'Universe {u}',
            )
        change=percent_change(a['cv'],b['cv'])
        delta.step(e,np.r_[change,change[-1]],where='post',color='#0067b1',lw=1.8,
                   label='Central value')
        delta.axhline(0,color='black',lw=.7,ls='--')
        delta.set_ylabel('Change (%)');delta.set_xlabel(r'$E_\nu$ (GeV)')
        delta.grid(alpha=.2)
        if panel==0:
            delta.legend(frameon=False, fontsize=8, loc='best', ncol=2)
        ia=float(np.dot(a['cv'],np.diff(e)));ib=float(np.dot(b['cv'],np.diff(e)))
        if ia<=0:
            raise ValueError('Nonpositive CV integral')
        rows.append(dict(era=era,playlist=case['playlist'],species=case['species'],
                         state=state,old_integrated_flux=ia,new_integrated_flux=ib,
                         integrated_change_percent=100*(ib/ia-1),
                         zero_old_cv_bins=int(np.sum(a['cv']==0))))
    mode='CV-weighted' if state=='cvweighted' else 'Unweighted'
    fig.suptitle(f'{era}: flux at {args.old_apothem_mm/10:g} and '
                 f'{args.new_apothem_mm/10:g} cm apothem — {mode}',
                 y=.98,fontsize=17,fontweight='bold')
    fig.text(.09,.94,'Matched universe indices: '+', '.join(map(str,indices))+
             '. Lines are examples, not an uncertainty band.',fontsize=10)
    stem=output/f'{era}_apothem_comparison_{state}'
    for ext in ('png','pdf'):
        fig.savefig(str(stem)+'.'+ext,dpi=170)
    plt.close(fig)
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--old-dir',type=Path)
    p.add_argument('--new-dir',type=Path)
    p.add_argument('--output-dir',type=Path)
    p.add_argument('--me-fhc',default='ME1D')
    p.add_argument('--old-apothem-mm',type=float,default=850.)
    p.add_argument('--new-apothem-mm',type=float,default=881.25)
    p.add_argument('--states',nargs='+',choices=('cvweighted','unweighted'),
                   default=['cvweighted','unweighted'])
    p.add_argument('--universes',type=int,default=4)
    p.add_argument('--seed',type=int,default=19341)
    p.add_argument('--emin',type=float,default=0.)
    p.add_argument('--emax',type=float,default=20.)
    p.add_argument('--self-test',action='store_true')
    args=p.parse_args()
    if args.self_test:
        result=unittest.main(argv=['apothem-test'],exit=False,verbosity=2).result
        if not result.wasSuccessful():
            raise SystemExit(1)
        return
    if not all((args.old_dir,args.new_dir,args.output_dir)):
        p.error('--old-dir, --new-dir and --output-dir are required')
    if not args.emax>args.emin or min(args.old_apothem_mm,args.new_apothem_mm)<=0:
        p.error('Invalid energy limits or apothems')
    indices=selected_universes(1000,args.universes,args.seed)
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    ROOT.TH1.AddDirectory(False)
    groups={}
    audit=[]
    for era,fhc,rhc in (('LE','LE1','LE5'),('ME',args.me_fhc.upper(),'ME6A')):
        groups[era]=[]
        for playlist,beam,flavors in ((fhc,'FHC',('numu','nue')),
                                     (rhc,'RHC',('numubar','nuebar'))):
            for species in flavors:
                filename=f'{playlist}_{species}.root'
                print('Reading:',filename,flush=True)
                a=read_file(ROOT,args.old_dir/filename,args.states,indices,args.old_apothem_mm)
                b=read_file(ROOT,args.new_dir/filename,args.states,indices,args.new_apothem_mm)
                pair=check_pair(a,b,args.old_apothem_mm,args.new_apothem_mm)
                case=dict(playlist=playlist,beam=beam,species=species,old=a,new=b)
                groups[era].append(case)
                audit.append(dict(sample=filename,old_path=a['path'],new_path=b['path'],
                                  old_geometry=a['geometry'],new_geometry=b['geometry'],**pair))
    # No outputs until every selected pair has passed provenance/binning checks.
    args.output_dir.mkdir(parents=True,exist_ok=False)
    rows=[]
    for era,cases in groups.items():
        for state in args.states:
            rows.extend(draw_era(era,cases,state,indices,args,args.output_dir))
    with (args.output_dir/'integrated_flux_comparison.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
    report=dict(universe_indices=indices,seed=args.seed,comparisons=audit,
                plotted_energy_range_GeV=[args.emin,args.emax],
                integral_definition='Regular bins over full input energy range, flux density times bin width.',
                qualifications=[
                    'No shape or area renormalization is applied to the produced flux.',
                    'The historical 85 mm x 10 apothem label is checked against saved metadata when present; the old area parameter was unused and inconsistent.',
                    'Matched universe examples are not confidence intervals.',
                    'Selections at the two apothems overlap; no independent-sample statistical errors are assigned to their ratio.',
                    'Input-file hash, POT, plane count, POT pulls/corrections, universe count and energy edges are checked; this is not an independent detector-material validation.'])
    (args.output_dir/'comparison_audit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    for row in rows:
        print(f"{row['playlist']:6} {row['species']:7} {row['state']:12} "
              f"integrated change = {row['integrated_change_percent']:+.4f}%")
    print('Saved:',args.output_dir)


class Tests(unittest.TestCase):
    def test_percent_change_and_empty_bins(self):
        actual=percent_change([2,0,-2],[3,0,-1])
        np.testing.assert_allclose(actual[[0,2]],[50,-50])
        self.assertTrue(np.isnan(actual[1]))

    def test_uniform_flux_cancels_geometry_change(self):
        area_ratio=(881.25/850)**2
        counts=np.array([100.,20.])
        old=counts/2.207216911871e27
        new=counts*area_ratio/(2.207216911871e27*area_ratio)
        np.testing.assert_allclose(percent_change(old,new),0,atol=1e-12)

    def test_same_universe_indices_reproducible(self):
        self.assertEqual(selected_universes(1000,5,19341),selected_universes(1000,5,19341))
        self.assertEqual(len(set(selected_universes(1000,5,19341))),5)

    def test_provenance_and_normalization(self):
        import copy
        a=dict(geometry=dict(n_planes=92,total_POT=10,n_scattering_centers=2.20722e27),
               metadata=dict(offset=509,n_universes=1000,incoming_pdg=14,beamfocus_mode=0,
                             filelist_sha256='same',source=dict(sha256='a',column='POT',response=.02),
                             target=dict(sha256='b',column='POTcounting',response=.02),corrections=[1,2]),
               histograms=dict(cvweighted=dict(edges=np.array([0,1,2]))))
        b=copy.deepcopy(a);b['geometry']['n_scattering_centers']=2.372495643648e27
        self.assertTrue(check_pair(a,b,850,881.25)['same_carbon_convention_to_1e_minus_5'])
        b['metadata']['filelist_sha256']='different'
        with self.assertRaises(ValueError):check_pair(a,b,850,881.25)


if __name__=='__main__':
    main()
