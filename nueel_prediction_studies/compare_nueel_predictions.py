#!/usr/bin/env python3
"""Compare prediction CVs and all paired Flux universes, including flow bins."""
import argparse
import json
import math
from pathlib import Path


def read(ROOT,np,path):
    f=ROOT.TFile.Open(str(path),'READ')
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError('Invalid prediction: '+str(path))
    try:
        obj=f.Get('prediction_metadata_json')
        result={'metadata':json.loads(obj.GetString().Data()) if obj else None}
        for flavor in ('total','nue','nuebar','numu','numubar'):
            h=f.Get('h_nue_elastic_'+flavor)
            if not h or not h.HasVertErrorBand('Flux'):
                raise RuntimeError('Missing histogram/Flux band: '+flavor)
            b=h.GetVertErrorBand('Flux');n=h.GetNbinsX()
            result[flavor]=dict(edges=np.array([h.GetBinLowEdge(i) for i in range(1,n+2)]),
                cv=np.array([h.GetBinContent(i) for i in range(n+2)]),
                universes=np.array([[b.GetHist(u).GetBinContent(i) for i in range(n+2)] for u in range(b.GetNHists())]),
                stored_errors=np.array([h.GetBinError(i) for i in range(n+2)]))
        for field in ('cv','universes'):
            np.testing.assert_allclose(result['total'][field],sum(result[f][field] for f in ('nue','nuebar','numu','numubar')),
                                       rtol=1.e-10,atol=1.e-9)
        return result
    finally:f.Close()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--reference',type=Path,required=True)
    ap.add_argument('--prediction',type=Path,required=True)
    ap.add_argument('--report',type=Path,required=True)
    ap.add_argument('--rtol',type=float,default=1.e-9)
    ap.add_argument('--atol',type=float,default=1.e-8)
    ap.add_argument('--report-only',action='store_true',help='Quantify a changed integration/model without requiring equality')
    a=ap.parse_args()
    if a.report.exists():raise FileExistsError(a.report)
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    import numpy as np
    ROOT.TH1.AddDirectory(False)
    ref,new=(read(ROOT,np,p) for p in (a.reference,a.prediction))
    checks={};passed=True
    for flavor in ('total','nue','nuebar','numu','numubar'):
        old,current=ref[flavor],new[flavor]
        np.testing.assert_allclose(old['edges'],current['edges'],rtol=0,atol=1.e-10)
        if old['universes'].shape!=current['universes'].shape:raise ValueError('Universe count differs')
        row={}
        for key in ('cv','universes'):
            x,y=old[key],current[key]
            if not np.isfinite(x).all() or not np.isfinite(y).all():raise ValueError('Nonfinite values')
            equal=bool(np.allclose(x,y,rtol=a.rtol,atol=a.atol))
            passed &= equal
            row[key+'_passed']=equal
            row[key+'_max_absolute_difference']=float(np.max(np.abs(y-x)))
        before,after=float(old['cv'][1:-1].sum()),float(current['cv'][1:-1].sum())
        row.update(reference_events=before,predicted_events=after,
                   total_fractional_difference=(after-before)/before if before else None,
                   stored_error_max_absolute_difference=float(np.max(np.abs(current['stored_errors']-old['stored_errors']))))
        checks[flavor]=row
        print(f'{flavor:8s} reference={before:.9f} prediction={after:.9f} CV/universes match={row["cv_passed"] and row["universes_passed"]}')
    payload=dict(passed=passed,report_only=a.report_only,reference=str(a.reference),prediction=str(a.prediction),
                 checks=checks,note='Numerical parity checks compare CV and Flux universe contents. Legacy LE stored bin errors may differ; unified predictions explicitly store zero MC statistical errors.',
                 reference_metadata=ref['metadata'],prediction_metadata=new['metadata'])
    a.report.parent.mkdir(parents=True,exist_ok=True)
    with a.report.open('x') as f:json.dump(payload,f,indent=2,allow_nan=False)
    print('Wrote',a.report)
    if not passed and not a.report_only:raise SystemExit('Prediction comparison failed; inspect report')


if __name__=='__main__':main()
