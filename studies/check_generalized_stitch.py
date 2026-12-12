"""GPVM ROOT round-trip and null-oscillation checks for generalized stitched output.

Run from oscillations/ with the usual FeldmanCousins environment active.
"""
import argparse
import json
from pathlib import Path
import sys
import tempfile
import os
import numpy as np
parser=argparse.ArgumentParser(add_help=False)
parser.add_argument('--root',required=True)
parser.add_argument('--hist-config',required=True)
parser.add_argument('--report',required=True)
parser.add_argument('--legacy-root',default=None)
args,remaining=parser.parse_known_args()
sys.argv=[sys.argv[0]]+remaining
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import ROOT
import PlotUtils.LoadPlotUtilsLib
from tools.StitchedHistogram import StitchedHistogram
from tools.Helper import GetSliceIndices
ROOT.TH1.AddDirectory(False)
rootpath=Path(args.root).resolve(); histpath=Path(args.hist_config).resolve()
reportpath=Path(args.report).resolve()
if reportpath.exists(): raise FileExistsError('Refusing to overwrite '+str(reportpath))
with histpath.open() as f: config=json.load(f)
fin=ROOT.TFile.Open(str(rootpath),'READ')
if not fin or fin.IsZombie() or fin.TestBit(ROOT.TFile.kRecovered):
    raise RuntimeError('Invalid stitched ROOT file')
meta=fin.Get('stitch_samples_json')
if not meta: raise RuntimeError('Missing generalized sample metadata')
metadata=json.loads(str(meta.GetString().Data()));fin.Close()
if list(config)!=metadata['stitch_keys']:
    raise AssertionError('Histogram config order does not match ROOT metadata')
obj=StitchedHistogram('sample');obj.SetHistConfig(str(histpath));obj.Load(str(rootpath))
if obj.keys!=metadata['keys'] or obj.stitchKeys!=metadata['stitch_keys']:
    raise AssertionError('Sample list/order lost during Load')

def values(h): return np.array([h.GetBinContent(i) for i in range(1,h.GetNbinsX()+1)])
def spectra_equal(a,b,label):
    np.testing.assert_allclose(values(a),values(b),rtol=1e-11,atol=1e-9,err_msg=label)
    np.testing.assert_allclose([a.GetBinError(i) for i in range(1,a.GetNbinsX()+1)],
        [b.GetBinError(i) for i in range(1,b.GetNbinsX()+1)],rtol=1e-11,atol=1e-9,err_msg=label+' errors')
    aa,bb=a.GetVertErrorBand('Flux'),b.GetVertErrorBand('Flux')
    if aa.GetNHists()!=bb.GetNHists(): raise AssertionError(label+' universe count')
    for u in range(aa.GetNHists()):
        np.testing.assert_allclose(values(aa.GetHist(u)),values(bb.GetHist(u)),rtol=1e-11,atol=1e-9,err_msg=label+' Flux '+str(u))

expected=[]
for name in obj.stitchKeys:
    local=obj.mc_hists[name]
    bins=[i for i in range(1,local.GetNbinsX()+1) if local.GetBinContent(i)>1]
    expected.extend(local.GetBinContent(i) for i in bins)
    indices=GetSliceIndices(str(histpath),'',[name])
    if len(indices)!=len(bins): raise AssertionError('Bin map mismatch '+name)
np.testing.assert_allclose(values(obj.mc_hist),expected,rtol=1e-11,atol=1e-9)
count=obj.mc_hist.GetVertErrorBand('Flux').GetNHists()
if count!=metadata['n_flux_universes']: raise AssertionError('Flux universe count changed')
cov=obj.StatisticalResidualCovariance()
if not np.all(np.isfinite(cov)): raise AssertionError('Nonfinite statistical covariance')
np.testing.assert_allclose(cov,cov.T,rtol=1e-11,atol=1e-9)
if np.linalg.eigvalsh(cov).min() < -1e-8*max(1,np.abs(cov).max()):
    raise AssertionError('Statistical covariance not positive semidefinite')
obj.OscillateHistogram(1.,0.,0.,0.)
np.testing.assert_allclose(values(obj.GetOscillatedHistogram()),values(obj.mc_hist),rtol=1e-9,atol=1e-8)
# Exercise the actual writer+reader used by the fit without changing source output.
with tempfile.TemporaryDirectory(prefix='stitch-roundtrip-') as td:
    copyfile=str(Path(td)/'roundtrip.root')
    obj.Write(copyfile)
    restored=StitchedHistogram('sample');restored.SetHistConfig(str(histpath));restored.Load(copyfile)
    if restored.keys!=obj.keys or restored.stitchKeys!=obj.stitchKeys:
        raise AssertionError('Sample list/order changed in round trip')
    spectra_equal(obj.mc_hist,restored.mc_hist,'combined MC')
    for name in obj.keys:
        spectra_equal(obj.mc_hists[name],restored.mc_hists[name],name)
    np.testing.assert_allclose(restored.StatisticalResidualCovariance(),cov,rtol=1e-10,atol=1e-8)
    restored.OscillateHistogram(1.,0.,0.,0.)
    np.testing.assert_allclose(values(restored.GetOscillatedHistogram()),values(obj.mc_hist),rtol=1e-9,atol=1e-8)
legacy_checked=[]
if args.legacy_root:
    old=ROOT.TFile.Open(args.legacy_root,'READ')
    if not old or old.IsZombie(): raise RuntimeError('Cannot open legacy comparison')
    for name in obj.keys:
        h=old.Get('mc_'+name)
        if h:
            spectra_equal(h,obj.mc_hists[name],'legacy '+name);legacy_checked.append(name)
    old.Close()
    if not legacy_checked: raise AssertionError('No common legacy samples to compare')
report=dict(passed=True,root=str(rootpath),hist_config=str(histpath),keys=obj.keys,
            stitch_keys=obj.stitchKeys,bins=obj.mc_hist.GetNbinsX(),
            n_flux_universes=count,root_roundtrip=True,null_closure=True,
            legacy_samples_compared=legacy_checked,
            limitation='Checks nominal closure and statistical propagation, not fit convergence or independent physics validation.')
reportpath.parent.mkdir(parents=True,exist_ok=True)
with reportpath.open('x') as f: json.dump(report,f,indent=2);f.write('\n')
print(json.dumps(report,indent=2))
