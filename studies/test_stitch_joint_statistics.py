"""ROOT-independent algebra tests for the production statistical propagation.

The methods are extracted from the real sources so ROOT/analysis configuration
is not needed. Production ROOT-file I/O still requires a GPVM smoke test.
"""
import ast
import contextlib
import copy
import io
import json
from pathlib import Path
import types
import unittest

import numpy as np
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
# Load the reviewed helper by file path. A regular tools package elsewhere
# on PYTHONPATH otherwise takes precedence over this staged namespace folder.
import importlib.util
_helper_spec = importlib.util.spec_from_file_location(
    '_review_stitch_samples', Path(__file__).resolve().parents[1] / 'tools/StitchSamples.py')
_helper = importlib.util.module_from_spec(_helper_spec)
_helper_spec.loader.exec_module(_helper)
ratio_sources = _helper.ratio_sources

BASE = Path(__file__).resolve().parents[1]


class Matrix:
    def __init__(self, values):
        self.a = np.asarray(values, dtype=float)


class Histogram:
    def __init__(self, values, variance=None, edges=None, name="hist"):
        self.values = np.asarray(values, dtype=float)
        self.variance = np.zeros_like(self.values) if variance is None else np.asarray(variance, dtype=float)
        self.edges = np.arange(len(self.values) + 1, dtype=float) if edges is None else np.asarray(edges)
        self.name = name
        n = len(self.values)
        self.flux = np.zeros((n, n))
        self.nonflux = np.zeros((n, n))

    def GetNbinsX(self): return len(self.values)
    def GetDimension(self): return 1
    def GetBinLowEdge(self, i): return self.edges[i - 1]
    def GetBinContent(self, i): return self.values[i - 1]
    def GetBinError(self, i): return np.sqrt(self.variance[i - 1])
    def SetBinError(self, i, value): self.variance[i - 1] = value**2
    def GetName(self): return self.name
    def Clone(self, name=None): return copy.deepcopy(self)
    def Add(self, other, scale):
        self.values += scale * other.values
        self.variance += scale**2 * other.variance
        self.flux += scale**2 * other.flux
        self.nonflux += scale**2 * other.nonflux
    def matrix_with_flows(self, a):
        out = np.zeros((len(self.values) + 2,) * 2)
        out[1:-1, 1:-1] = a
        return Matrix(out)
    def GetStatErrorMatrix(self): return self.matrix_with_flows(np.diag(self.variance))
    def GetSysErrorMatrix(self, name): return self.matrix_with_flows(self.flux)
    def GetTotalErrorMatrix(self, *args):
        return self.matrix_with_flows(np.diag(self.variance) + self.flux + self.nonflux)


class RootString:
    objects = {}
    def __init__(self, value): self.value = value
    def Write(self, name, *args): self.objects[name] = self
    def GetString(self): return self
    def Data(self): return self.value


class File:
    def __init__(self, objects): self.objects = objects
    def Get(self, name): return self.objects.get(name)
    def GetName(self): return "background.root"


def slice_indices(config, exclude, samples):
    return [i for sample in samples for i in config.get(sample, [])]


def production_methods():
    source = ast.parse((BASE / "tools/StitchedHistogram.py").read_text())
    original = next(n for n in source.body if isinstance(n, ast.ClassDef) and n.name == "StitchedHistogram")
    selected = {
        "AddJointStatistics", "WriteJointStatistics", "LoadJointStatistics",
        "StatisticalResidualCovariance", "SetCovarianceMatrices",
        "GetExternalCovarianceSelection", "GetExternalCovarianceBinIndices", "ApplyExternalCovariances",
    }
    node = ast.ClassDef(name="Harness", bases=[], keywords=[], decorator_list=[],
                        body=[n for n in original.body if isinstance(n, ast.FunctionDef) and n.name in selected])
    env = dict(np=np, copy=copy, json=json, minBinCont=1, ratio_sources=ratio_sources,
               GetSliceIndices=slice_indices, TMatrix_to_Numpy=lambda m: m.a,
               PlotUtils=types.SimpleNamespace(MnvH1D=Histogram),
               ROOT=types.SimpleNamespace(TObjString=RootString, TObject=types.SimpleNamespace(kOverwrite=1)))
    exec(compile(ast.fix_missing_locations(ast.Module(body=[node], type_ignores=[])), "<production>", "exec"), env)
    stitch = ast.parse((BASE / "oscillations/stitch.py").read_text())
    loader = next(n for n in stitch.body if isinstance(n, ast.FunctionDef)
                  and n.name == "load_cc_electron_joint_statistics")
    exec(compile(ast.Module(body=[loader], type_ignores=[]), "<stitch>", "exec"), env)
    return env["Harness"], env["load_cc_electron_joint_statistics"]


Harness, load_inputs = production_methods()


def fixture(mode="direct", include_electron=False):
    obj = Harness()
    obj.joint_stat_inputs = {}
    obj.include_shared_ratio_stats = False  # New metadata must work for plots too.
    e, mu, ratio = "fhc_nue_selection", "fhc_numu_selection", "fhc_ratio"
    vd, vm, cross = 28.4754**2, 5.20889**2, -7.32
    obj.data_hists = {e: Histogram([200], [vd]), mu: Histogram([4000], [4000])}
    obj.mc_hists = {e: Histogram([100], [vm]), mu: Histogram([4200], [1000])}
    inputs = dict(edges=[0, 1], var_data=[vd], var_mc=[vm], cov_data_mc=[cross],
                  var_residual=[vd + vm - 2 * cross], source="background.root")
    obj.AddJointStatistics(e, inputs)
    if mode == "ratio":
        for hists in (obj.data_hists, obj.mc_hists):
            n, d = hists[mu], hists[e]
            variance = n.variance / d.values**2 + n.values**2 * d.variance / d.values**4
            hists[ratio] = Histogram(n.values / d.values, variance)
        order = ([e] if include_electron else []) + [ratio, mu]
    else:
        order = [e, mu]
    order += ["fhc_elastic"]
    obj.data_hists["fhc_elastic"] = Histogram([150], [49])
    obj.mc_hists["fhc_elastic"] = Histogram([151], [0])
    obj.hist_config = {name: [i] for i, name in enumerate(order)}
    obj.stitchKeys = list(obj.mc_hists)  # Load() retains non-stitched sources as well.
    obj.data_hist = Histogram([obj.data_hists[n].values[0] for n in order],
                              [obj.data_hists[n].variance[0] for n in order])
    obj.mc_hist = Histogram([obj.mc_hists[n].values[0] for n in order],
                            [obj.mc_hists[n].variance[0] for n in order])
    obj.pseudo_hist = obj.mc_hist.Clone()
    obj.external_covariances = {"fhc_elastic": Matrix([[33]])}
    n = len(order)
    obj.data_hist.flux = np.ones((n, n)) * .5 + np.eye(n)
    obj.data_hist.nonflux = np.eye(n) * 2
    return obj, inputs


class JointStatisticsTests(unittest.TestCase):
    def test_direct_variance_includes_negative_cross_covariance(self):
        h, inputs = fixture()
        covariance = h.StatisticalResidualCovariance()
        self.assertAlmostEqual(covariance[0, 0], inputs["var_residual"][0])
        self.assertAlmostEqual(np.sqrt(covariance[0, 0]), 29.20, places=2)
        self.assertEqual(covariance[1, 1], 5000)

    def test_ratio_jacobian_and_shared_numerator_against_finite_difference(self):
        for include_e in (False, True):
            h, inputs = fixture("ratio", include_e)
            x = np.array([200., 4000., 100., 4200., 150., 151.])
            primitive = np.diag([inputs["var_data"][0], 4000, inputs["var_mc"][0], 1000, 49, 0])
            primitive[0, 2] = primitive[2, 0] = inputs["cov_data_mc"][0]
            def residual(z):
                de, dn, me, mn, da, ma = z
                return np.array(([de - me] if include_e else []) + [dn/de - mn/me, dn-mn, da-ma])
            columns = []
            for i in range(len(x)):
                step = np.zeros_like(x); step[i] = 1e-3
                columns.append((residual(x + step) - residual(x - step)) / (2e-3))
            jacobian = np.array(columns).T
            expected = jacobian @ primitive @ jacobian.T
            np.testing.assert_allclose(h.StatisticalResidualCovariance(), expected, rtol=1e-8, atol=1e-7)
            ratio_bin = int(include_e)
            self.assertAlmostEqual(expected[ratio_bin, ratio_bin + 1], 4000/200 + 1000/100, places=5)

    def test_metadata_roundtrip_and_no_double_counting(self):
        h, _ = fixture("ratio")
        expected = h.StatisticalResidualCovariance()
        h.WriteJointStatistics()
        h.joint_stat_inputs = {}
        h.LoadJointStatistics(File(RootString.objects))
        np.testing.assert_allclose(h.StatisticalResidualCovariance(), expected)
        with contextlib.redirect_stdout(io.StringIO()):
            h.SetCovarianceMatrices()
            first = h.covariance.copy()
            h.SetCovarianceMatrices()
        np.testing.assert_allclose(h.covariance, first)
        # Replacement affects statistics only; global flux cross terms survive.
        np.testing.assert_allclose(h.covariance - h.covariance_sans_flux, h.data_hist.flux)
        self.assertEqual(h.covariance_sans_flux[-1, -1], 33)
        self.assertAlmostEqual(h.covariance_sans_flux[0, 1], 30)

    def test_invalid_joint_inputs_fail(self):
        h, inputs = fixture()
        for key, value in (("var_residual", [1.]), ("cov_data_mc", [1e6]),
                           ("var_data", [-1.]), ("edges", [0, 2])):
            bad = copy.deepcopy(inputs); bad[key] = value
            with self.assertRaises(ValueError): h.AddJointStatistics("fhc_nue_selection", bad)

    def test_new_stitch_requires_complete_background_diagnostics(self):
        h, inputs = fixture()
        names = {"var_data": "varDataSub", "var_mc": "varPrediction",
                 "cov_data_mc": "covDataSubPrediction", "var_residual": "varResidual"}
        objects = {"EN4_jointStat_" + suffix: Histogram(inputs[key]) for key, suffix in names.items()}
        data, mc = Histogram([200], [26**2]), Histogram([100], [25])
        with contextlib.redirect_stdout(io.StringIO()):
            saved = load_inputs(File(objects), data, mc, "fhc_nue_selection")
        self.assertAlmostEqual(data.GetBinError(1), 28.4754)
        self.assertEqual(saved["cov_data_mc"], [-7.32])
        del objects["EN4_jointStat_varResidual"]
        with self.assertRaisesRegex(RuntimeError, "Regenerate"):
            load_inputs(File(objects), data, mc, "fhc_nue_selection")

    def test_old_root_is_explicit_legacy(self):
        h, _ = fixture()
        output = io.StringIO()
        with contextlib.redirect_stdout(output): h.LoadJointStatistics(File({}))
        self.assertEqual(h.joint_stat_inputs, {})
        self.assertIn("legacy stitched file", output.getvalue())

    def test_zero_and_positive_cross_covariance(self):
        h, inputs = fixture()
        for cross in (0., 7.32):
            inputs["cov_data_mc"] = [cross]
            inputs["var_residual"] = [inputs["var_data"][0] + inputs["var_mc"][0] - 2 * cross]
            h.AddJointStatistics("fhc_nue_selection", inputs)
            self.assertAlmostEqual(h.StatisticalResidualCovariance()[0, 0], inputs["var_residual"][0])

    def test_dropped_direct_bin_keeps_original_covariance_index(self):
        h = Harness()
        e = "rhc_nue_selection"
        h.joint_stat_inputs = {}
        h.hist_config = {e: [0]}
        h.mc_hists = {e: Histogram([.5, 20], [1, 4])}
        h.data_hists = {e: Histogram([5, 30], [9, 16])}
        h.mc_hist = Histogram([20], [4])
        h.data_hist = Histogram([30], [16])
        inputs = dict(edges=[0, 1, 2], var_data=[9, 16], var_mc=[1, 4],
                      cov_data_mc=[-.2, -.7], var_residual=[10.4, 21.4])
        h.AddJointStatistics(e, inputs)
        self.assertAlmostEqual(h.StatisticalResidualCovariance()[0, 0], 21.4)

    def test_full_covariance_equals_unit_gaussian_prior_after_correction(self):
        h, _ = fixture("ratio")
        with contextlib.redirect_stdout(io.StringIO()): h.SetCovarianceMatrices()
        c = h.covariance_sans_flux
        response = np.linalg.cholesky(h.data_hist.flux)
        residual = h.data_hist.values - h.mc_hist.values
        pulls = np.linalg.solve(np.eye(len(residual)) + response.T @ np.linalg.solve(c, response),
                                response.T @ np.linalg.solve(c, residual))
        after = residual - response @ pulls
        profiled = after @ np.linalg.solve(c, after) + pulls @ pulls
        full = residual @ np.linalg.solve(h.covariance, residual)
        self.assertAlmostEqual(profiled, full, places=10)


if __name__ == "__main__":
    unittest.main()
