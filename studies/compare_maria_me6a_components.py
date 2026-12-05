#!/usr/bin/env python3
"""Read-only ME6A component audit. Default comparison is AS STORED, not POT normalized.

Reads all three GPVM files, inventories their histograms/POT, compares matching
2D axes (with transposition), and writes component and per-bin reports.
No histogram is area-normalized or rebinned. Scale flags are explicit because
Maria's xsec output may already have been scaled. Review category definitions
before interpreting the RES/Delta or optional summed-DIS comparison.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import ROOT
import PlotUtils.LoadPlotUtilsLib
ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

BASE=Path('/exp/minerva/data/users/qvuong/nu_mu')
TAG='ME_CCnumubar_MariasCuts_legacyFluxes_v1_MAD.root'
MARIA='/exp/minerva/data/users/mmehmood/2026-10-24-NoNuEConstraint/MnvTunev1_RHC_ME6A_NoNuEIMDLownu_2026-11-23/xsec_notBinWidthNorm_me6A.root'
KEEP=[]

def edges(axis):return [float(axis.GetBinLowEdge(i)) for i in range(1,axis.GetNbins()+2)]
def visible(h):return float(h.Integral(1,h.GetNbinsX(),1,h.GetNbinsY()))
def open_file(path):
    f=ROOT.TFile.Open(str(path),'READ')
    if not f or f.IsZombie():raise RuntimeError('Cannot open '+str(path))
    KEEP.append(f);return f

def inventory(f):
    records=[];pots={}
    def walk(directory,prefix=''):
        names=sorted({k.GetName() for k in directory.GetListOfKeys()})
        for name in names:
            obj=directory.Get(name);path=prefix+name
            if obj.InheritsFrom('TDirectory'):
                walk(obj,path+'/');continue
            if obj.InheritsFrom('TH2'):
                rec=dict(key=path,class_name=obj.ClassName(),title=obj.GetTitle(),
                         x_title=obj.GetXaxis().GetTitle(),y_title=obj.GetYaxis().GetTitle(),
                         x_edges=edges(obj.GetXaxis()),y_edges=edges(obj.GetYaxis()),visible=visible(obj))
                records.append(rec)
            elif 'pot' in name.lower() and hasattr(obj,'GetVal'):
                pots[path]=float(obj.GetVal())
            elif obj.InheritsFrom('TTree'):
                for branch in obj.GetListOfBranches():
                    bn=branch.GetName()
                    if 'pot' in bn.lower():
                        try:pots[path+'/'+bn]=sum(float(getattr(entry,bn)) for entry in obj)
                        except (TypeError,ValueError):pots[path+'/'+bn]='non-scalar'
    walk(f);return dict(file=f.GetName(),pot=pots,histograms_2d=records)

def get_hist(f,key):
    h=f.Get(key)
    if not h or not h.InheritsFrom('TH2'):return None
    KEEP.append(h)
    if hasattr(h,'GetCVHistoWithStatError'):out=h.GetCVHistoWithStatError()
    else:out=h.Clone('audit_'+str(len(KEEP)))
    out.SetDirectory(0);KEEP.append(out);return out

def same(a,b):return len(a)==len(b) and all(math.isclose(x,y,rel_tol=1e-9,abs_tol=1e-8) for x,y in zip(a,b))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--maria',default=MARIA)
    ap.add_argument('--our-data',default=str(BASE/('kin_dist_datame6A_'+TAG)))
    ap.add_argument('--our-mc',default=str(BASE/('kin_dist_mcme6A_'+TAG)))
    ap.add_argument('--output-dir',type=Path,required=True)
    ap.add_argument('--our-mc-scale',type=float,default=1.)
    ap.add_argument('--maria-mc-scale',type=float,default=1.)
    ap.add_argument('--inventory-only',action='store_true')
    ap.add_argument('--compare-dis-sum',action='store_true',
                    help='Explicitly compare Maria trueDIS + softDIS to our DIS; definition equivalence is NOT established')
    a=ap.parse_args()
    if any(not math.isfinite(x) or x<=0 for x in (a.our_mc_scale,a.maria_mc_scale)):
        ap.error('MC scales must be finite and positive')
    fm,fd,fc=map(open_file,(a.maria,a.our_data,a.our_mc))
    a.output_dir.mkdir(parents=True,exist_ok=True)
    inv={k:inventory(f) for k,f in [('maria',fm),('our_data',fd),('our_mc',fc)]}
    (a.output_dir/'inventory.json').write_text(json.dumps(inv,indent=2,allow_nan=False)+'\n')
    for k,v in inv.items():
        print('\n'+k+': '+v['file']);print('POT metadata:',v['pot'])
        for h in v['histograms_2d']:
            if any(t in h['key'].lower() for t in ('pzmu','ptmu','lepton_pt_ppar','lepton_ppar_pt')):
                print(' ',h['key'],'visible=',h['visible'],'axes=',h['x_title'],'/',h['y_title'])
    if a.inventory_only:return
    print('\nAS-STORED audit; applied MC multipliers: ours=',a.our_mc_scale,'Maria=',a.maria_mc_scale)
    print('Do not interpret rate differences until POT and existing histogram scaling are confirmed.')
    # Category names follow the previous comparison; missing objects are reported.
    # Our Delta category may differ from Maria full RES, so label it a candidate.
    pairs=[('DATA','h_data_pZmu_pTmu','Lepton_Pt_Ppar','data','selected-data comparison'),
           ('MC_TOTAL','h_mc_pZmu_pTmu','Lepton_Pt_Ppar','mc','selected-total comparison'),
           ('QE','reco_QE_pZmu_pTmu','Lepton_Pt_Ppar_CCNuMuQE','mc','check current/sign/charm scope'),
           ('2p2h','reco_2p2h_pZmu_pTmu','Lepton_Pt_Ppar_CCNuMu2p2h','mc','check current/sign scope'),
           ('RES_vs_Delta_candidate','reco_resonant_pZmu_pTmu','Lepton_Pt_Ppar_CCNuMuDelta','mc','category equivalence unconfirmed')]
    maria_dis=None
    if a.compare_dis_sum:
        ds=[get_hist(fm,'reco_'+t+'_pZmu_pTmu') for t in ('trueDIS','softDIS')]
        if all(h is not None for h in ds):
            maria_dis=ds[0].Clone('audit_maria_dis_sum');maria_dis.SetDirectory(0);maria_dis.Add(ds[1]);KEEP.append(maria_dis)
            pairs.append(('DIS_sum_candidate','__DIS_SUM__','Lepton_Pt_Ppar_CCNuMuDIS','mc','trueDIS+softDIS equivalence unconfirmed'))
    totals=[];bins=[];slices=[]
    for group,mkey,ukey,kind,note in pairs:
        mh=maria_dis if mkey=='__DIS_SUM__' else get_hist(fm,mkey)
        uh=get_hist(fd if kind=='data' else fc,ukey)
        rec=dict(group=group,maria_key=mkey,our_key=ukey,definition_note=note)
        if mh is None or uh is None:
            rec['status']='missing histogram';totals.append(rec);print('[MISSING]',group,mkey,ukey);continue
        mx,my=edges(mh.GetXaxis()),edges(mh.GetYaxis());ux,uy=edges(uh.GetXaxis()),edges(uh.GetYaxis())
        if same(mx,uy) and same(my,ux):transpose=True
        elif same(mx,ux) and same(my,uy):transpose=False
        else:
            rec.update(status='binning mismatch',maria_x=mx,maria_y=my,our_x=ux,our_y=uy)
            totals.append(rec);print('[BINNING MISMATCH]',group,'see summary.json');continue
        ms=a.maria_mc_scale if kind=='mc' else 1.;us=a.our_mc_scale if kind=='mc' else 1.
        mv=visible(mh)*ms;uv=visible(uh)*us
        rec.update(status='compared',transpose_ours=transpose,maria=mv,ours=uv,
                   ours_over_maria=uv/mv if mv else None,difference=uv-mv)
        totals.append(rec);print('[COMPARE]',group,'Maria=',mv,'ours=',uv,'ours/Maria=',rec['ours_over_maria'])
        local=[]
        for i in range(1,mh.GetNbinsX()+1):
            for j in range(1,mh.GetNbinsY()+1):
                ui,uj=(j,i) if transpose else (i,j)
                m=ms*float(mh.GetBinContent(i,j));u=us*float(uh.GetBinContent(ui,uj))
                if not math.isfinite(m) or not math.isfinite(u):raise RuntimeError('Nonfinite content: '+group)
                row=dict(group=group,maria_x_low=mx[i-1],maria_x_high=mx[i],maria_y_low=my[j-1],maria_y_high=my[j],
                         maria=m,ours=u,difference=u-m,ours_over_maria=u/m if m else '',
                         maria_stat_error=ms*float(mh.GetBinError(i,j)),our_stat_error=us*float(uh.GetBinError(ui,uj)))
                bins.append(row);local.append(row)
        # Slice totals in both directions; full per-bin spectra are in bins.csv.
        for axis in ('x','y'):
            ed=mx if axis=='x' else my
            for lo,hi in zip(ed[:-1],ed[1:]):
                subset=[r for r in local if r['maria_'+axis+'_low']==lo and r['maria_'+axis+'_high']==hi]
                m=sum(r['maria'] for r in subset);u=sum(r['ours'] for r in subset)
                slices.append(dict(group=group,maria_slice_axis=axis,low=lo,high=hi,maria=m,ours=u,difference=u-m,ours_over_maria=u/m if m else ''))
    report=dict(status='diagnostic_only',normalization='as stored, with explicit MC multipliers',
                maria_mc_scale=a.maria_mc_scale,our_mc_scale=a.our_mc_scale,comparisons=totals,
                notes=['POT metadata and upstream histogram scaling need review.',
                       'RES/Delta and optional DIS sums are candidate matches, not validated definitions.',
                       'All remaining components, including wrong-sign and other, are listed separately in inventory.json.',
                       'No flow bins, rebinning, area normalization, chi2 or independent-error significance are used.'])
    (a.output_dir/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    for name,rows in [('bins.csv',bins),('slices.csv',slices)]:
        if rows:
            with (a.output_dir/name).open('w',newline='') as f:
                w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print('\nReports:',a.output_dir)
    print('Send inventory.json and summary.json first; bins.csv and slices.csv contain the detailed comparison.')
    if not any(r['status']=='compared' for r in totals):
        raise SystemExit('No comparable histogram pair found; inventory saved. Inspect actual file keys before proceeding.')

if __name__=='__main__':main()
