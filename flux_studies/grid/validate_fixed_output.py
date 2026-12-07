"""Compare actual original and candidate ROOT output after closing/reopening."""
import argparse
import hashlib
import json
import math
from pathlib import Path

# Use the correction implementation exported by the ORIGINAL production driver.
from compute_flux import read_pulls, replacement_factors, csv_record


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--original', type=Path, required=True)
    ap.add_argument('--fixed', type=Path, required=True)
    ap.add_argument('--report', type=Path, required=True)
    ap.add_argument('--rtol', type=float, default=1.e-9)
    ap.add_argument('--atol', type=float, default=1.e-22)
    args = ap.parse_args()
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    ROOT.TH1.AddDirectory(False)
    fs = [ROOT.TFile.Open(str(p), 'READ') for p in (args.original, args.fixed)]
    if any(not f or f.IsZombie() for f in fs):
        raise RuntimeError('Cannot open original/candidate ROOT files')
    before, after = fs
    obj = after.Get('pot_correlation_metadata_json')
    if not obj:
        raise RuntimeError('Candidate lacks POT provenance metadata')
    if before.Get('pot_correlation_metadata_json'):
        raise RuntimeError('Original already has a POT replacement marker')
    meta = json.loads(obj.GetString().Data())
    baseline_obj = before.Get('pot_baseline_metadata_json')
    if baseline_obj:
        baseline = json.loads(baseline_obj.GetString().Data())
        if not baseline['baseline'] or any(x != 1. for x in baseline['corrections']):
            raise RuntimeError('Control file did not use unit replacement factors')
        for field in ('source', 'target', 'filelist_sha256', 'offset',
                      'n_universes', 'incoming_pdg', 'beamfocus_mode'):
            if baseline[field] != meta[field]:
                raise RuntimeError('Baseline/fixed settings differ: ' + field)
    if meta.get('baseline'):
        raise RuntimeError('Fixed file was run in baseline mode')
    source, target = meta['source'], meta['target']
    if 'flat_source' in meta:
        flat = meta['flat_source']
        if hashlib.sha256(Path(flat['path']).read_bytes()).hexdigest() != flat['sha256']:
            raise RuntimeError('Flat CSV changed since production')
        if baseline_obj and baseline.get('flat_source') != flat:
            raise RuntimeError('Baseline/fixed flat CSV provenance differs')
    for spec in (source, target):
        if csv_record(spec['path'], spec['column'], spec['response']) != spec:
            raise RuntimeError('Pull-table content changed since production')
    n = meta['n_universes']
    factors = replacement_factors(
        read_pulls(source['path'], source['column'], n),
        read_pulls(target['path'], target['column'], n),
        meta['offset'], source['response'], target['response'])
    if factors != meta['corrections']:
        raise RuntimeError('Recorded corrections disagree with input tables')
    checks = []
    for name in ('eventcount_E_unweighted', 'eventcount_E_cvweighted',
                 'rate_E_unweighted', 'rate_E_cvweighted',
                 'flux_E_unweighted', 'flux_E_cvweighted'):
        a, b = before.Get(name), after.Get(name)
        if not a or not b or not hasattr(a, 'GetVertErrorBand') or not hasattr(b, 'GetVertErrorBand'):
            raise RuntimeError('Missing MnvH1D: ' + name)
        if a.GetNbinsX() != b.GetNbinsX():
            raise RuntimeError('Binning changed: ' + name)
        for i in range(1, a.GetNbinsX()+2):
            if a.GetXaxis().GetBinLowEdge(i) != b.GetXaxis().GetBinLowEdge(i):
                raise RuntimeError('Energy edges changed: ' + name)
        sa, sb = a.GetCVHistoWithStatError(), b.GetCVHistoWithStatError()
        for i in range(a.GetNbinsX()+2):
            if sa.GetBinContent(i) != sb.GetBinContent(i) or sa.GetBinError(i) != sb.GetBinError(i):
                raise RuntimeError(f'CV/statistics changed: {name} bin {i}')
        for band_name in ('ppfx1_Total', 'Flux_BeamFocus', 'Flux'):
            ba, bb = a.GetVertErrorBand(band_name), b.GetVertErrorBand(band_name)
            if not ba or not bb or ba.GetNHists() != n or bb.GetNHists() != n:
                raise RuntimeError(f'Missing/mismatched band {name}/{band_name}')
            for i in range(a.GetNbinsX()+2):
                if ba.GetBinContent(i) != bb.GetBinContent(i):
                    raise RuntimeError('Error-band CV changed')
            for u in range(n):
                ha, hb = ba.GetHist(u), bb.GetHist(u)
                factor = 1. if band_name == 'ppfx1_Total' else factors[u]
                for i in range(a.GetNbinsX()+2):
                    for getter in ('GetBinContent', 'GetBinError'):
                        expected = getattr(ha, getter)(i)*factor
                        actual = getattr(hb, getter)(i)
                        if not math.isclose(actual, expected, rel_tol=args.rtol, abs_tol=args.atol):
                            raise RuntimeError(f'{name}/{band_name} u={u} bin={i} {getter}: '
                                               f'expected {expected}, got {actual}')
            checks.append(f'{name}/{band_name}')
        print('PASS CV/statistics, unchanged PPFX, corrected BeamFocus/Flux:', name)
    summary = {}
    for label, f in [('original', before), ('fixed', after)]:
        h = f.Get('flux_E_cvweighted')
        cv = sum(h.GetBinContent(i)*h.GetBinWidth(i) for i in range(1, h.GetNbinsX()+1))
        band = h.GetVertErrorBand('Flux')
        cov = band.CalcCovMx(False, False)
        variance = sum(cov[i][j]*h.GetBinWidth(i)*h.GetBinWidth(j)
                       for i in range(1, h.GetNbinsX()+1)
                       for j in range(1, h.GetNbinsX()+1))
        negative = 0
        for u in range(n):
            hu = band.GetHist(u)
            negative += sum(hu.GetBinContent(i)*hu.GetBinWidth(i)
                            for i in range(1, hu.GetNbinsX()+1)) < 0.
        summary[label] = dict(integral=cv, integral_flux_fractional_sigma=
                             math.sqrt(max(0., variance))/cv,
                             negative_universe_integrals=negative)
    report = dict(passed=True, metadata=meta, validated=checks, summary=summary,
                  limitation='Algebra/serialization closure does not independently validate the original ME POT response model or cross-sample covariance.')
    args.report.parent.mkdir(parents=True, exist_ok=True)
    with args.report.open('x') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write('\n')
    for f in fs:
        f.Close()
    print(json.dumps(summary, indent=2))
    print('Wrote', args.report)


if __name__ == '__main__':
    main()
