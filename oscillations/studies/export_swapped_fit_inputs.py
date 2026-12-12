#!/usr/bin/env python3
"""Export compact CV histograms and metadata for a swapped-normalization audit.

Read-only ROOT access. No rebuilding, reweighting, fitting or Git operations.
Keep every TFile alive until its file-owned histograms have been converted.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import zipfile


def histogram_payload(h):
    dim=int(h.GetDimension())
    if dim not in (1,2):raise ValueError('Require 1D/2D histogram')
    nx=h.GetNbinsX()
    out=dict(name=str(h.GetName()),class_name=str(h.ClassName()),dimension=dim,
        x_edges=[float(h.GetXaxis().GetBinLowEdge(i)) for i in range(1,nx+2)],
        storage='Includes underflow and overflow; 2D array indices are [x][y].')
    if dim==1:
        out['contents']=[float(h.GetBinContent(i)) for i in range(nx+2)]
        out['errors']=[float(h.GetBinError(i)) for i in range(nx+2)]
    else:
        ny=h.GetNbinsY()
        out['y_edges']=[float(h.GetYaxis().GetBinLowEdge(i)) for i in range(1,ny+2)]
        out['contents']=[[float(h.GetBinContent(i,j)) for j in range(ny+2)] for i in range(nx+2)]
        out['errors']=[[float(h.GetBinError(i,j)) for j in range(ny+2)] for i in range(nx+2)]
    return out


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--repo',type=Path,required=True)
    ap.add_argument('--results-root',type=Path)
    ap.add_argument('--output',type=Path)
    a=ap.parse_args();repo=a.repo.resolve()
    if a.results_root is None:
        roots=[p for p in Path('/exp/minerva/data/users/qvuong/studies').glob('K_scale_fits_*') if p.is_dir()]
        if not roots:ap.error('Pass --results-root')
        a.results_root=max(roots,key=lambda p:p.name)
    result_root=a.results_root.resolve()
    output=a.output or result_root/'swapped_input_audit.zip'
    if output.exists():ap.error('Output already exists; pass a different --output')
    output.parent.mkdir(parents=True,exist_ok=True)
    sys.path.insert(0,str(repo));os.environ.setdefault('CCNUEROOT',str(repo));sys.argv=[sys.argv[0]]
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
    report=dict(results_root=str(result_root),modes={},original_inputs={},warnings=[],
        limitation='Exports CV histograms and current source snapshots, not event-level job provenance or production weight recomputation.')
    originals=set()
    for mode in ('direct','ratio'):
        fits=sorted(result_root.glob(mode+'_K*/*_fit.json'))
        if not fits:raise RuntimeError('Missing saved fits for '+mode)
        summaries=[json.loads(p.read_text()) for p in fits]
        root_paths={d['root_file'] for d in summaries}
        if len(root_paths)!=1:raise RuntimeError('Fits use different ROOT files within '+mode)
        path=Path(next(iter(root_paths)));f=ROOT.TFile.Open(str(path),'READ')
        if not f or f.IsZombie():raise RuntimeError('Cannot open '+str(path))
        try:
            item=dict(root_file=str(path),hist_config=summaries[0]['hist_config_contents'],histograms={})
            metadata=f.Get('stitch_samples_json')
            if metadata:
                item['metadata']=json.loads(str(metadata.GetString().Data()))
                for cfg in item['metadata'].get('input_paths',{}).values():
                    for field in ('data','mc','swap_mc','bkgfit'):
                        if cfg.get(field):originals.add(cfg[field])
            names={str(key.GetName()) for key in f.GetListOfKeys()}
            wanted=[name for name in names if name in (
                'sample_mc','sample_data','sample_nue','sample_numu','sample_swap',
                'sample_nue_template','sample_numu_template','sample_swap_template',
                'sample_beamID','sample_nueelID','sample_ratioID') or name.startswith(
                ('nue_','numu_','swap_','mc_','data_'))]
            for name in sorted(wanted):
                hist=f.Get(name)
                if hist and hist.InheritsFrom('TH1') and hist.GetDimension() in (1,2):
                    item['histograms'][name]=histogram_payload(hist)
            for essential in ('sample_mc','sample_data','sample_nue','sample_numu','sample_swap','sample_nue_template','sample_numu_template','sample_swap_template'):
                if essential not in item['histograms']:raise RuntimeError('Missing '+essential+' in '+mode)
            report['modes'][mode]=item
            print('Exported',mode,len(item['histograms']),'histograms',flush=True)
        finally:f.Close()
    for text in sorted(originals):
        path=Path(text)
        if not path.is_file():report['warnings'].append('Unavailable original input: '+text);continue
        f=ROOT.TFile.Open(text,'READ')
        if not f or f.IsZombie():report['warnings'].append('Cannot open original input: '+text);continue
        try:
            item=dict(bytes=path.stat().st_size,mtime=path.stat().st_mtime,histograms={},pot_branches={})
            meta=f.Get('Meta')
            if meta and meta.InheritsFrom('TTree'):
                branches={str(b.GetName()) for b in meta.GetListOfBranches()}
                item['meta_branches']=sorted(branches)
                for name in sorted(branches & {'POT_Used','POT_Total','POT','POTUsed','POT_Used_Total'}):
                    try:item['pot_branches'][name]=sum(float(getattr(e,name)) for e in meta)
                    except Exception as exc:item['pot_branches'][name]=dict(error=str(exc))
            for key in f.GetListOfKeys():
                name=str(key.GetName())
                if name=='EN4' or name.startswith('EN4_'):
                    hist=f.Get(name)
                    if hist and hist.InheritsFrom('TH1') and hist.GetDimension()==1:item['histograms'][name]=histogram_payload(hist)
            report['original_inputs'][text]=item
            print('Read original metadata/EN4:',path.name,flush=True)
        finally:f.Close()
    sources=['tools/Helper.py','tools/PlotLibrary.py','tools/SystematicsUniverse.py','tools/SwappedFlux.py',
             'tools/StitchedHistogram.py','selection/eventSelection.py','tools/Utilities.py']
    with zipfile.ZipFile(output,'w',zipfile.ZIP_DEFLATED) as z:
        z.writestr('swapped_input_audit.json',json.dumps(report,allow_nan=False))
        hashes={}
        for name in sources:
            p=repo/name
            if p.is_file():
                z.write(p,'current_sources/'+name);hashes[name]=hashlib.sha256(p.read_bytes()).hexdigest()
        z.writestr('source_sha256.json',json.dumps(hashes,indent=2))
    print('Warnings:',report['warnings'])
    print('Upload:',output)

if __name__=='__main__':main()
