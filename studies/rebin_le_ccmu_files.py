#!/usr/bin/env python3
"""One-time LE muon bin correction. Write new ROOT files; preserve original inputs.

Run --self-test on GPVM first. --le-muon-defaults processes the four specified
finalFlux files. Default histogram families are EN4 and EReco_LE, including
all category suffixes and related underscore-suffixed histograms. Only axes
whose complete edges match OLD are merged. Every other object is copied.
"""
import argparse
from pathlib import Path
import json
import os
import tempfile
import unittest

"""Merge aligned bins of count MnvH1D/MnvH2D histograms, including flows.

Only coarsening with unchanged axis limits is allowed. Histogram density
normalization must be undone before calling this function.
"""
from array import array
import math


def merge_groups(old_edges, new_edges, tol=1e-8):
    old_edges, new_edges = list(old_edges), list(new_edges)
    for edges in (old_edges, new_edges):
        if (len(edges) < 2 or not all(math.isfinite(x) for x in edges)
                or any(b <= a for a, b in zip(edges, edges[1:]))):
            raise ValueError("Bin edges must be finite and strictly increasing")
    if abs(old_edges[0]-new_edges[0]) > tol or abs(old_edges[-1]-new_edges[-1]) > tol:
        raise ValueError("Rebinning must retain the original axis limits")
    indices = []
    for edge in new_edges:
        matches = [i for i, x in enumerate(old_edges) if abs(x-edge) <= tol]
        if len(matches) != 1:
            raise ValueError("Requested edge is not an existing unique edge: {}".format(edge))
        indices.append(matches[0])
    return ([[0]] + [list(range(a+1, b+1)) for a, b in zip(indices, indices[1:])]
            + [[len(old_edges)]])


def axis_edges(axis):
    return [float(axis.GetBinLowEdge(i)) for i in range(1, axis.GetNbins()+2)]


def stored_matrix_names(hist):
    # MAT's GetSysErrorMatricesNames also enumerates vertical/lateral bands
    # and uncorrelated errors. Only explicit matrices belong in R C R^T.
    return list(dict.fromkeys(str(n) for n in hist.GetSysErrorMatricesNames()
                              if hist.HasErrorMatrix(str(n))))


def rebin_counts(hist, edges, axis="x", name=None):
    """Return a detached histogram, retaining all universes and covariance.

    Universe ordering, weights, spread convention and error-band CV histograms
    are preserved. Stored statistical errors add in quadrature; standalone
    systematic covariance matrices transform by R C R^T. Unsupported removed
    covariance matrices cause an explicit error rather than being discarded.
    """
    import ROOT
    import PlotUtils

    dim = int(hist.GetDimension())
    if dim not in (1, 2) or axis not in ("x", "y") or (dim == 1 and axis != "x"):
        raise ValueError("Only x for 1D, or x/y for 2D, is supported")
    expected = "PlotUtils::MnvH{}D".format(dim)
    if not hist.InheritsFrom(expected):
        raise TypeError("Expected {}, got {}".format(expected, hist.ClassName()))
    # Removed matrices cannot be enumerated consistently across MAT releases.
    if hasattr(hist, "GetNRemovedSysErrorMatrices") and hist.GetNRemovedSysErrorMatrices():
        raise RuntimeError("Cannot rebin a histogram with removed covariance matrices")
    old = axis_edges(hist.GetXaxis() if axis == "x" else hist.GetYaxis())
    selected = merge_groups(old, edges)
    name = name or hist.GetName()+"_merged"
    if len(old) == len(edges):
        out = hist.Clone(name)
        out.SetDirectory(0)
        return out
    xe = list(edges) if axis == "x" else axis_edges(hist.GetXaxis())
    ye = (list(edges) if axis == "y" else axis_edges(hist.GetYaxis())) if dim == 2 else None
    xgroups = selected if axis == "x" else [[i] for i in range(hist.GetNbinsX()+2)]
    ygroups = (selected if axis == "y" else [[i] for i in range(hist.GetNbinsY()+2)]) if dim == 2 else None
    if dim == 1:
        out = PlotUtils.MnvH1D(name, hist.GetTitle(), len(xe)-1, array("d", xe))
        out.SetNormBinWidth(hist.GetNormBinWidth())
    else:
        out = PlotUtils.MnvH2D(name, hist.GetTitle(), len(xe)-1, array("d", xe),
                             len(ye)-1, array("d", ye))
        out.SetNormBinWidthX(hist.GetNormBinWidthX())
        out.SetNormBinWidthY(hist.GetNormBinWidthY())
    out.SetDirectory(0)
    if out.GetSumw2N() == 0:
        out.Sumw2()
    for getter in ("GetXaxis", "GetYaxis", "GetZaxis"):
        getattr(out, getter)().SetTitle(getattr(hist, getter)().GetTitle())
    # Global-bin groups follow ROOT's x-fastest storage, including every flow cell.
    if dim == 1:
        cells = xgroups
    else:
        cells = [[hist.GetBin(x, y) for y in ys for x in xs]
                 for ys in ygroups for xs in xgroups]

    def transfer(src, dst):
        for newbin, oldbins in enumerate(cells):
            dst.SetBinContent(newbin, math.fsum(src.GetBinContent(i) for i in oldbins))
            dst.SetBinError(newbin, math.sqrt(math.fsum(src.GetBinError(i)**2 for i in oldbins)))
        dst.SetEntries(src.GetEntries())

    transfer(hist, out)
    for kind in ("Vert", "Lat"):
        for raw_name in getattr(hist, "Get{}ErrorBandNames".format(kind))():
            band_name = str(raw_name)
            src = getattr(hist, "Get{}ErrorBand".format(kind))(band_name)
            added = getattr(out, "Add{}ErrorBand".format(kind))(band_name, src.GetNHists())
            if not added:
                raise RuntimeError("Cannot create error band: "+band_name)
            dst = getattr(out, "Get{}ErrorBand".format(kind))(band_name)
            transfer(src, dst)  # Preserve the band's own CV, which need not equal the parent CV.
            dst.SetUseSpreadError(src.GetUseSpreadError())
            weights = src.GetUnivWgts()
            if weights:
                dst.SetUnivWgts(weights)
            for u in range(src.GetNHists()):
                transfer(src.GetHist(u), dst.GetHist(u))
    if dim == 1:
        for raw_name in hist.GetUncorrErrorNames():
            err_name = str(raw_name)
            if not out.AddUncorrError(err_name):
                raise RuntimeError("Cannot create uncorrelated error: "+err_name)
            transfer(hist.GetUncorrError(err_name), out.GetUncorrError(err_name))
    for raw_name in stored_matrix_names(hist):
        matrix_name = str(raw_name)
        cov = hist.GetSysErrorMatrix(matrix_name)
        if cov.GetNrows() != hist.GetNcells() or cov.GetNcols() != hist.GetNcells():
            raise RuntimeError("Covariance dimension does not include expected flow bins: "+matrix_name)
        merged = ROOT.TMatrixD(len(cells), len(cells))
        for i, rows in enumerate(cells):
            for j, cols in enumerate(cells):
                merged[i][j] = math.fsum(cov[a][b] for a in rows for b in cols)
        if not out.FillSysErrorMatrix(matrix_name, merged):
            raise RuntimeError("Cannot save covariance: "+matrix_name)
    return out

OLD = [.8, 1, 1.5, 2, 2.5, 3, 3.8, 4.6, 5.5, 6.5, 8, 10, 12.5, 16, 20]
NEW = [.8, 2, 2.5, 3, 3.8, 4.6, 5.5, 6.5, 8, 10, 12.5, 16, 20]


class MapTests(unittest.TestCase):
    def test_only_explicit_covariance_matrices(self):
        class Hist:
            def GetSysErrorMatricesNames(self):
                return ['Vert', 'Lat', 'uncorrelated', 'stored']
            def HasErrorMatrix(self, name):
                return name == 'stored'
        self.assertEqual(stored_matrix_names(Hist()), ['stored'])

    def test_first_three_and_flows(self):
        groups = merge_groups(OLD, NEW)
        self.assertEqual(groups[:3], [[0], [1, 2, 3], [4]])
        self.assertEqual(groups[-1], [15])
        self.assertEqual(sorted(i for g in groups for i in g), list(range(16)))

    def test_reject_split_or_changed_limits(self):
        for edges in ([.8, 1.2, 20], [0, 2, 20], [.8, 20.1], [.8, 2, 2, 20]):
            with self.assertRaises(ValueError):
                merge_groups(OLD, edges)

    def test_covariance_transform(self):
        import numpy as np
        groups = merge_groups(OLD, NEW)
        R = np.zeros((len(groups), 16))
        for i, group in enumerate(groups):
            R[i, group] = 1
        shifts = np.arange(16)-3.
        cov = np.outer(shifts, shifts)
        np.testing.assert_allclose(R@cov@R.T, np.outer(R@shifts, R@shifts))
        self.assertEqual((R@cov@R.T)[1, 1], sum(shifts[1:4])**2)


def root_checks():
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    import PlotUtils
    ROOT.TH1.AddDirectory(False)
    for dim in (1, 2):
        h = (PlotUtils.MnvH1D("test1", "test", 14, array('d', OLD)) if dim == 1 else
             PlotUtils.MnvH2D("test2", "test", 2, array('d', [0, .015, .03]),
                              14, array('d', OLD)))
        h.SetDirectory(0)
        for i in range(h.GetNcells()):
            h.SetBinContent(i, i+.25)
            h.SetBinError(i, .1*(i+1))
        h.SetEntries(123)
        for kind in ('Vert', 'Lat'):
            getattr(h, 'Add'+kind+'ErrorBand')(kind, 2)
            b = getattr(h, 'Get'+kind+'ErrorBand')(kind)
            b.SetUseSpreadError(kind == 'Lat')
            w = ROOT.std.vector('double')()
            for val in (.8, 1.2):
                w.push_back(val)
            # MAT forbids weighted universes with the spread-error convention.
            # Exercise the two supported settings separately.
            if kind == 'Vert':
                b.SetUnivWgts(w)
            for i in range(h.GetNcells()):
                b.SetBinContent(i, i+2.)
                b.SetBinError(i, .2)
                for u in range(2):
                    b.GetHist(u).SetBinContent(i, (-1 if u == 0 else 1)*(i+.5))
                    b.GetHist(u).SetBinError(i, .3)
        cov = ROOT.TMatrixD(h.GetNcells(), h.GetNcells())
        for i in range(h.GetNcells()):
            for j in range(h.GetNcells()):
                cov[i][j] = (i+1.)*(j+1.)
        assert h.FillSysErrorMatrix('stored', cov)
        if dim == 1:
            h.AddUncorrError('uncorrelated')
            for i in range(h.GetNcells()):
                h.GetUncorrError('uncorrelated').SetBinError(i, .4*(i+1))
        out = rebin_counts(h, NEW, 'x' if dim == 1 else 'y')
        assert stored_matrix_names(out) == ['stored']
        assert not out.HasErrorMatrix('Vert') and not out.HasErrorMatrix('Lat')
        g = merge_groups(OLD, NEW)
        cells = g if dim == 1 else [[h.GetBin(x, y) for y in ys]
                                  for ys in g for x in range(h.GetNbinsX()+2)]
        pairs = [(h, out)]
        for kind in ('Vert', 'Lat'):
            a = getattr(h, 'Get'+kind+'ErrorBand')(kind)
            b = getattr(out, 'Get'+kind+'ErrorBand')(kind)
            assert a.GetUseSpreadError() == b.GetUseSpreadError()
            assert [a.GetUnivWgt(u) for u in range(2)] == [b.GetUnivWgt(u) for u in range(2)]
            pairs.append((a, b))
            pairs.extend((a.GetHist(u), b.GetHist(u)) for u in range(2))
        if dim == 1:
            pairs.append((h.GetUncorrError('uncorrelated'), out.GetUncorrError('uncorrelated')))
        for a, b in pairs:
            for i, group in enumerate(cells):
                assert math.isclose(b.GetBinContent(i), sum(a.GetBinContent(j) for j in group), abs_tol=1e-10)
                assert math.isclose(b.GetBinError(i)**2, sum(a.GetBinError(j)**2 for j in group), abs_tol=1e-10)
        cm = out.GetSysErrorMatrix('stored')
        for i, rows in enumerate(cells):
            for j, cols in enumerate(cells):
                assert math.isclose(cm[i][j], sum(cov[a][b] for a in rows for b in cols), abs_tol=1e-8)
        assert out.GetEntries() == 123
        if dim == 2:
            assert axis_edges(out.GetXaxis()) == axis_edges(h.GetXaxis())
        print('PASS actual ROOT: {}D CV, errors, flow bins, vertical/lateral bands, '
              'signed universes, band CV, weights, spread settings and stored covariance'.format(dim))


def close(a, b):
    return math.isclose(float(a), float(b), rel_tol=1e-11, abs_tol=1e-10)


def same_edges(a, b):
    return len(a) == len(b) and all(abs(x-y) < 1e-8 for x, y in zip(a, b))


def verify_histogram(expected, actual):
    """Verify every serialized CV/band/universe cell, error and covariance."""
    if not actual or actual.ClassName() != expected.ClassName():
        raise RuntimeError('Missing or wrong output histogram type: '+expected.GetName())
    dim = expected.GetDimension()
    for getter in ('GetXaxis', 'GetYaxis')[:dim]:
        if not same_edges(axis_edges(getattr(expected, getter)()), axis_edges(getattr(actual, getter)())):
            raise RuntimeError('Output edges differ: '+expected.GetName())
    def compare(a, b):
        if a.GetNcells() != b.GetNcells():
            raise RuntimeError('Output cell count differs')
        for i in range(a.GetNcells()):
            if not close(a.GetBinContent(i), b.GetBinContent(i)) or not close(a.GetBinError(i), b.GetBinError(i)):
                raise RuntimeError('Output cell content/error differs: {} bin {}'.format(a.GetName(), i))
        if not close(a.GetEntries(), b.GetEntries()):
            raise RuntimeError('Output entry count differs')
    compare(expected, actual)
    for kind in ('Vert', 'Lat'):
        names = [str(x) for x in getattr(expected, 'Get'+kind+'ErrorBandNames')()]
        if names != [str(x) for x in getattr(actual, 'Get'+kind+'ErrorBandNames')()]:
            raise RuntimeError('Output error-band names differ')
        for name in names:
            a = getattr(expected, 'Get'+kind+'ErrorBand')(name)
            b = getattr(actual, 'Get'+kind+'ErrorBand')(name)
            if a.GetNHists() != b.GetNHists() or a.GetUseSpreadError() != b.GetUseSpreadError():
                raise RuntimeError('Output error-band settings differ')
            compare(a, b)
            for u in range(a.GetNHists()):
                if not close(a.GetUnivWgt(u), b.GetUnivWgt(u)):
                    raise RuntimeError('Output universe weights differ')
                compare(a.GetHist(u), b.GetHist(u))
    uncorr = [str(x) for x in expected.GetUncorrErrorNames()]
    if uncorr != [str(x) for x in actual.GetUncorrErrorNames()]:
        raise RuntimeError('Output uncorrelated error names differ')
    for name in uncorr:
        compare(expected.GetUncorrError(name), actual.GetUncorrError(name))
    names = stored_matrix_names(expected)
    if names != stored_matrix_names(actual):
        raise RuntimeError('Output covariance names differ')
    for name in names:
        a, b = expected.GetSysErrorMatrix(name), actual.GetSysErrorMatrix(name)
        if a.GetNrows() != b.GetNrows() or a.GetNcols() != b.GetNcols():
            raise RuntimeError('Output covariance size differs')
        for i in range(a.GetNrows()):
            for j in range(a.GetNcols()):
                if not close(a[i][j], b[i][j]):
                    raise RuntimeError('Output covariance differs')


def selected_name(name, prefixes):
    return any(name == p or name.startswith(p+'_') for p in prefixes)


def corrected_histogram(hist):
    """Merge each matching energy axis; all other axes are untouched."""
    out = hist
    changed = []
    if hist.GetDimension() not in (1, 2):
        raise RuntimeError('Selected histogram must be 1D or 2D: '+hist.GetName())
    for axis, getter in [('x', 'GetXaxis'), ('y', 'GetYaxis')][:hist.GetDimension()]:
        if same_edges(axis_edges(getattr(out, getter)()), OLD):
            out = rebin_counts(out, NEW, axis, hist.GetName())
            changed.append(axis)
    return out, changed


def histogram_summary(before, after, axes, path):
    # GetNcells includes every underflow/overflow cell in both dimensions.
    old = math.fsum(before.GetBinContent(i) for i in range(before.GetNcells()))
    new = math.fsum(after.GetBinContent(i) for i in range(after.GetNcells()))
    if not close(old, new):
        raise RuntimeError('Count integral changed: '+path)
    for kind in ('Vert', 'Lat'):
        for name in getattr(before, 'Get'+kind+'ErrorBandNames')():
            a = getattr(before, 'Get'+kind+'ErrorBand')(str(name))
            b = getattr(after, 'Get'+kind+'ErrorBand')(str(name))
            for u in range(a.GetNHists()):
                old_u = math.fsum(a.GetHist(u).GetBinContent(i) for i in range(a.GetNcells()))
                new_u = math.fsum(b.GetHist(u).GetBinContent(i) for i in range(b.GetNcells()))
                if not close(old_u, new_u):
                    raise RuntimeError('Universe integral changed: {} {} {}'.format(path, name, u))
    return dict(histogram=path, merged_axes=axes,
                bins_before=[before.GetNbinsX()]+([before.GetNbinsY()] if before.GetDimension()==2 else []),
                bins_after=[after.GetNbinsX()]+([after.GetNbinsY()] if after.GetDimension()==2 else []),
                all_cell_integral_before=old, all_cell_integral_after=new,
                vertical_bands={str(n):before.GetVertErrorBand(str(n)).GetNHists() for n in before.GetVertErrorBandNames()},
                lateral_bands={str(n):before.GetLatErrorBand(str(n)).GetNHists() for n in before.GetLatErrorBandNames()})


def process_file(source, destination, prefixes):
    import ROOT
    source, destination = Path(source).resolve(), Path(destination).resolve()
    if source == destination or destination.exists():
        raise RuntimeError('Output must be a new file: '+str(destination))
    if not source.is_file():
        raise RuntimeError('Missing input: '+str(source))
    destination.parent.mkdir(parents=True, exist_ok=True)
    fd, tempname = tempfile.mkstemp(prefix=destination.stem+'_partial_', suffix='.root', dir=str(destination.parent))
    os.close(fd)
    f = output = check = None
    rows, trees, inventory = [], {}, {}
    try:
        f = ROOT.TFile.Open(str(source), 'READ')
        if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
            raise RuntimeError('Invalid/recovered input: '+str(source))
        if not f.Get('EN4'):
            raise RuntimeError('Input has no total EN4 histogram: '+str(source))
        output = ROOT.TFile.Open(tempname, 'RECREATE')
        if not output or output.IsZombie():
            raise RuntimeError('Cannot create temporary output')

        def walk(srcdir, dstdir, prefix=''):
            # Preserve the latest cycle of every key, rather than obsolete copies.
            keys = {str(k.GetName()):k for k in srcdir.GetListOfKeys()}
            for name in keys:
                obj = keys[name].ReadObj()
                path = prefix+name
                inventory[path] = str(obj.ClassName())
                if obj.InheritsFrom('TDirectory'):
                    child = dstdir.mkdir(name)
                    walk(obj, child, path+'/')
                    continue
                dstdir.cd()
                if obj.InheritsFrom('TTree'):
                    copy = obj.CloneTree(-1, 'fast')
                    if not copy or copy.Write(name) <= 0:
                        raise RuntimeError('Failed copying tree: '+path)
                    trees[path] = int(obj.GetEntries())
                elif obj.InheritsFrom('TH1') and selected_name(name, prefixes):
                    corrected, axes = corrected_histogram(obj)
                    if axes:
                        rows.append(histogram_summary(obj, corrected, axes, path))
                        print('  {}: {} -> {}'.format(path, rows[-1]['bins_before'], rows[-1]['bins_after']), flush=True)
                    if corrected.Write(name) <= 0:
                        raise RuntimeError('Failed writing histogram: '+path)
                elif obj.Write(name) <= 0:
                    raise RuntimeError('Failed copying object: '+path)
        walk(f, output)
        if not rows:
            raise RuntimeError('No old-binned histogram was found; no output published')
        output.Close(); output = None
        check = ROOT.TFile.Open(tempname, 'READ')
        if not check or check.IsZombie() or check.TestBit(ROOT.TFile.kRecovered):
            raise RuntimeError('Cannot reopen clean output')
        # Verify all copied object types and trees, then every cell/universe of
        # corrected histograms after the ROOT serialization round trip.
        for path, classname in inventory.items():
            obj = check.Get(path)
            if not obj or str(obj.ClassName()) != classname:
                raise RuntimeError('Output inventory differs: '+path)
        for path, entries in trees.items():
            if check.Get(path).GetEntries() != entries:
                raise RuntimeError('Output tree entries differ: '+path)
        for row in rows:
            original = f.Get(row['histogram'])
            expected, axes = corrected_histogram(original)
            verify_histogram(expected, check.Get(row['histogram']))
        check.Close(); check = None
        f.Close(); f = None
        # Hard-link publication refuses an output created by another process.
        os.link(tempname, destination)
        os.unlink(tempname)
        return dict(passed=True, input=str(source), output=str(destination),
                    objects_copied=len(inventory), copied_tree_entries=trees,
                    rebinned_histograms=rows)
    finally:
        for handle in (check, output, f):
            if handle:
                handle.Close()
        if os.path.exists(tempname):
            os.unlink(tempname)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test', action='store_true')
    p.add_argument('--le-muon-defaults', action='store_true')
    p.add_argument('--input', type=Path, action='append', default=[])
    p.add_argument('--output-dir', type=Path)
    p.add_argument('--hist-prefix', action='append', default=None,
                   help='Histogram family to merge; default EN4 and EReco_LE')
    a = p.parse_args()
    if a.self_test:
        result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(MapTests))
        if not result.wasSuccessful():
            raise SystemExit(1)
        root_checks()
        root_file_checks()
        return
    sources = list(a.input)
    if a.le_muon_defaults:
        base = Path('/exp/minerva/data/users/qvuong')
        for folder, playlist, tag in [('nu_mu', 'leFHC', 'CCnumu'), ('antinu_mu', 'le5', 'CCnumubar')]:
            for mode in ('data', 'mc'):
                sources.append(base/folder/('kin_dist_{}{}_{}_FullCuts_finalFlux_v4p3p1_MAD.root'.format(mode, playlist, tag)))
    if not sources or a.output_dir is None:
        p.error('Specify --le-muon-defaults or --input, and --output-dir')
    if len({s.name for s in sources}) != len(sources):
        p.error('Input basenames must be unique')
    out = a.output_dir.resolve()
    report = out/'rebin_validation.json'
    destinations = [out/s.name for s in sources]
    if report.exists() or any(x.exists() for x in destinations):
        p.error('Use a new output directory; an output/report already exists')
    if any(not s.is_file() for s in sources):
        p.error('Missing inputs: '+', '.join(str(s) for s in sources if not s.is_file()))
    import ROOT
    import PlotUtils.LoadPlotUtilsLib
    ROOT.TH1.AddDirectory(False)
    results = []
    try:
        for source, destination in zip(sources, destinations):
            print('Processing:', source, flush=True)
            results.append(process_file(source, destination, a.hist_prefix or ['EN4', 'EReco_LE']))
    except Exception as e:
        out.mkdir(parents=True, exist_ok=True)
        report.write_text(json.dumps(dict(passed=False, error=str(e), files=results), indent=2)+'\n')
        raise
    report.write_text(json.dumps(dict(passed=True, source_edges=OLD, target_edges=NEW,
                                      files=results, input_units='counts; not bin-width normalized'), indent=2)+'\n')
    print('PASS. Report:', report)
    print('Original ROOT files and oscillation scripts were not changed.')


def root_file_checks():
    """Exercise directory/tree copying and on-disk verification on a test file."""
    import ROOT
    import PlotUtils
    with tempfile.TemporaryDirectory() as td:
        source, destination = Path(td)/'input.root', Path(td)/'output.root'
        f = ROOT.TFile.Open(str(source), 'RECREATE')
        pot = array('d', [123.5])
        tree = ROOT.TTree('Meta', 'Metadata')
        tree.Branch('POT_Used', pot, 'POT_Used/D')
        tree.Fill(); tree.Write()
        for key, dim in [('EN4', 1), ('EN4_CCNuMuQE', 1), ('EReco_LE', 2)]:
            h = (PlotUtils.MnvH1D(key, key, 14, array('d', OLD)) if dim == 1 else
                 PlotUtils.MnvH2D(key, key, 2, array('d', [0, .015, .03]), 14, array('d', OLD)))
            h.SetDirectory(0)
            h.AddVertErrorBand('Flux', 2)
            for i in range(h.GetNcells()):
                h.SetBinContent(i, i+.5)
                h.SetBinError(i, .2)
                for u in range(2):
                    h.GetVertErrorBand('Flux').GetHist(u).SetBinContent(i, (u+1)*(i+.5))
            f.cd(); h.Write()
        d = f.mkdir('diagnostics'); d.cd()
        raw = ROOT.TH1D('untouched', 'untouched', 3, 0, 3)
        raw.SetBinContent(2, 7.5); raw.Write()
        f.Close()
        result = process_file(source, destination, ['EN4', 'EReco_LE'])
        assert result['passed'] and len(result['rebinned_histograms']) == 3
        f = ROOT.TFile.Open(str(destination), 'READ')
        tree = f.Get('Meta'); tree.GetEntry(0)
        assert tree.POT_Used == 123.5
        assert f.Get('diagnostics/untouched').GetBinContent(2) == 7.5
        assert f.Get('EN4').GetNbinsX() == 12
        assert f.Get('EReco_LE').GetNbinsY() == 12
        assert f.Get('EReco_LE').GetNbinsX() == 2
        f.Close()
        try:
            process_file(source, destination, ['EN4', 'EReco_LE'])
        except RuntimeError:
            pass
        else:
            raise AssertionError('Existing output must be rejected')
        print('PASS ROOT file copying, categories, directory/metadata preservation and overwrite protection')


if __name__ == '__main__':
    main()
