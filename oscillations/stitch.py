import os
import sys
import argparse
import copy
import shutil
import json
import numpy as np
from array import array

SIGNAL_DEFINITION = [
    "CCNuEQE",
    "CCNuEDelta",
    "CCNuEDIS",
    "CCNuE",
    "CCNuE2p2h",
    "CCNuEWrongSign",
]

# POT normalization
# Published MINERvA nu+e paper exposure
PAPER_NUE_ELASTIC_POT = 3.43e20

# Full FHC data exposure:
# Minerva1 + 7 + 9 + 13A + 13B + 13C + 13D + 13E
FHC_ANALYSIS_POT = 3.331982991676675e20

# Parse stitch-only args before ANY analysis/config imports see sys.argv.
_stitch_parser = argparse.ArgumentParser(add_help=False)
_stitch_parser.add_argument('--plan', action='store_true', help='Print inferred samples and ratio pairs without ROOT or opening inputs.')
_stitch_parser.add_argument('--check-only', action='store_true', help='Load and validate all inputs without writing stitched files.')
_stitch_parser.add_argument("--hist-config-tag", "--hist_config_tag", default=None)
_stitch_parser.add_argument("--elastic-era", choices=["LE", "ME", "BOTH"], default=None)
_stitch_parser.add_argument("--stitched-output", default=None, help="New output ROOT path; refuses overwrite when supplied.")
_ratio_group = _stitch_parser.add_mutually_exclusive_group()
_ratio_group.add_argument("--ratio", dest="ratio_mode", action="store_true",
                          help="Stitch CC mu/e ratios plus the standalone CC muon samples.")
_ratio_group.add_argument("--direct-cc", dest="ratio_mode", action="store_false",
                          help="Stitch direct CC electron and muon samples.")
_stitch_parser.set_defaults(ratio_mode=None)

_stitch_parser.add_argument(
    "--stitch-input-config",
    "--stitch_input_config",
    dest="stitch_input_config",
    default="stitch_input_files.json",
)
_stitch_parser.add_argument(
    "--stitch-input-set",
    "--stitch_input_set",
    dest="stitch_input_set",
    default="p6",
    # choices=["p6", "p8", "p8_onlyPPFX", "p8_onlyBeamFocus", "p8_oldResponse"],
)

_stitch_args, _remaining_argv = _stitch_parser.parse_known_args()
sys.argv = [sys.argv[0]] + _remaining_argv

# The plan is available even without ROOT or an analysis environment.
if _stitch_args.plan:
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import importlib.util
    helper_path = Path(__file__).resolve().parents[1] / 'tools/StitchSamples.py'
    helper_spec = importlib.util.spec_from_file_location('_stitch_plan_samples', helper_path)
    helper = importlib.util.module_from_spec(helper_spec)
    helper_spec.loader.exec_module(helper)
    discover_samples, planned_order = helper.discover_samples, helper.planned_order
    with open(_stitch_args.stitch_input_config) as fin:
        section = json.load(fin)[_stitch_args.stitch_input_set]
    specs = discover_samples(section, _stitch_args.elastic_era)
    order, pairs = planned_order(specs, bool(_stitch_args.ratio_mode), section.get('_stitch', {}).get('order'))
    print(json.dumps(dict(samples=[{k:v for k,v in s.items() if k!='config'} for s in specs],
                          stitch_keys=order, ratio_pairs=pairs,
                          ratio_mode=bool(_stitch_args.ratio_mode),
                          note='Plan defaults to direct CC; pass --ratio explicitly for a ratio plan.'), indent=2))
    raise SystemExit(0)

import ROOT
import PlotUtils

from tools.StitchedHistogram import *
from tools.Helper import *

from config.SystematicsConfig import CONSOLIDATED_ERROR_GROUPS
from config.AnalysisConfig import AnalysisConfig
from tools import Utilities
from tools.PlotLibrary import HistHolder

AnalysisConfig.stitch_input_config = _stitch_args.stitch_input_config
AnalysisConfig.stitch_input_set = _stitch_args.stitch_input_set

ccnueroot = os.environ.get("CCNUEROOT")

def load_stitch_input_config():
    input_config_path = getattr(
        AnalysisConfig,
        "stitch_input_config",
        "stitch_input_files.json",
    )

    input_set = getattr(
        AnalysisConfig,
        "stitch_input_set",
        "p6",
    )

    with open(input_config_path, "r") as f:
        all_inputs = json.load(f)

    if input_set not in all_inputs:
        raise RuntimeError(
            "stitch_input_set={} not found in {}. Available sets = {}".format(
                input_set,
                input_config_path,
                sorted(all_inputs.keys()),
            )
        )

    print("Using stitch input config:", input_config_path)
    print("Using stitch input set   :", input_set)

    return all_inputs[input_set]


STITCH_INPUTS = load_stitch_input_config()


def stitch_path(sample, key):
    try:
        path = STITCH_INPUTS[sample][key]
    except KeyError:
        raise RuntimeError(
            "Missing stitch input path for sample='{}', key='{}'".format(
                sample, key
            )
        )

    print("[INPUT] {}.{} = {}".format(sample, key, path))
    return path


MNVPLOTTER = PlotUtils.MnvPlotter()
MNVPLOTTER.error_summary_group_map.clear()
for k, v in CONSOLIDATED_ERROR_GROUPS.items():
    vec = ROOT.vector("std::string")()
    for vs in v:
        vec.push_back(vs)
    MNVPLOTTER.error_summary_group_map[k] = vec

errsToRemove = ["LowQ2Pi","elETracker"]
ROOT.TH1.AddDirectory(False)

JAEWON_INPUT_FILE = "jaewon_nue_elastic_data.json"

PREDICTED_ELASTIC_FILE = (
    "/exp/minerva/data/users/qvuong/nueel_prediction_studies/nue_elastic_prediction_TomalakXS_fixedTotalNorm_newElectronResponse_mnv_FHC.root"
)

JAEWON_ELEP_EDGES = [0.8, 2.0, 3.0, 5.0, 7.0, 9.0, 100.0]


def check_1d_edges(h, expected_edges, label, tol=1e-8):
    if h.GetNbinsX() != len(expected_edges) - 1:
        raise RuntimeError(
            "{} has {} bins, expected {}".format(
                label,
                h.GetNbinsX(),
                len(expected_edges) - 1,
            )
        )

    actual = [
        h.GetXaxis().GetBinLowEdge(i)
        for i in range(1, h.GetNbinsX() + 1)
    ]
    actual.append(h.GetXaxis().GetBinUpEdge(h.GetNbinsX()))

    for i, (a, e) in enumerate(zip(actual, expected_edges)):
        if abs(a - e) > tol:
            raise RuntimeError(
                "{} edge {} mismatch: actual={} expected={}".format(
                    label,
                    i,
                    a,
                    e,
                )
            )

def check_1d_component_closure(
    h_total,
    components,
    label,
    tol=1e-8,
    raise_on_failure=False,
):
    """
    Check whether a list of 1D component histograms reproduces h_total
    bin by bin.

    The check includes regular bins only. It reports both absolute and
    fractional differences and optionally raises on failed closure.
    """
    if not components:
        raise RuntimeError(
            "{}: no component histograms were provided".format(label)
        )

    n_bins = h_total.GetNbinsX()

    for component in components:
        if component.GetNbinsX() != n_bins:
            raise RuntimeError(
                "{}: bin-count mismatch: total has {} bins, "
                "component {} has {} bins".format(
                    label,
                    n_bins,
                    component.GetName(),
                    component.GetNbinsX(),
                )
            )

    print("\n===== 1D COMPONENT CLOSURE: {} =====".format(label))

    max_abs_diff = 0.0
    max_frac_diff = 0.0
    failed_bins = []

    for i in range(1, n_bins + 1):
        total = h_total.GetBinContent(i)
        component_values = [
            component.GetBinContent(i)
            for component in components
        ]
        component_sum = sum(component_values)

        diff = component_sum - total
        frac = (
            diff / total
            if abs(total) > 1e-12
            else float("nan")
        )

        max_abs_diff = max(max_abs_diff, abs(diff))

        if np.isfinite(frac):
            max_frac_diff = max(max_frac_diff, abs(frac))

        print(
            "bin {:2d}: total={:12.6g} "
            "components={} sum={:12.6g} "
            "diff={:12.6g} frac={:12.6g}".format(
                i,
                total,
                ["{:.6g}".format(value) for value in component_values],
                component_sum,
                diff,
                frac,
            )
        )

        scale = max(1.0, abs(total))

        if abs(diff) > tol * scale:
            failed_bins.append(i)

    print("max absolute difference =", max_abs_diff)
    print("max fractional difference =", max_frac_diff)
    print("failed bins =", failed_bins)

    if failed_bins and raise_on_failure:
        raise RuntimeError(
            "{} failed component closure in bins {}".format(
                label,
                failed_bins,
            )
        )

    return failed_bins

def check_flux_universe_component_closure(
    h_total,
    components,
    label,
    band_name="Flux",
    tol=1e-8,
    max_universes_to_print=5,
    raise_on_failure=False,
):
    """
    Check whether component histograms reproduce h_total bin by bin
    for every universe in a vertical error band.

    Expected:
        sum_k component_k^(u)(i) == total^(u)(i)

    for every universe u and regular bin i.
    """

    print(
        "\n===== FLUX UNIVERSE COMPONENT CLOSURE: {} =====".format(
            label
        )
    )

    # Make sure the requested band exists everywhere.
    hists = [h_total] + list(components)

    for h in hists:
        band_names = [str(x) for x in h.GetVertErrorBandNames()]

        if band_name not in band_names:
            raise RuntimeError(
                "{} does not contain vertical error band '{}'. "
                "Available bands = {}".format(
                    h.GetName(),
                    band_name,
                    band_names,
                )
            )

    total_band = h_total.GetVertErrorBand(band_name)
    component_bands = [
        h.GetVertErrorBand(band_name)
        for h in components
    ]

    n_universes = total_band.GetNHists()

    print("band       =", band_name)
    print("universes  =", n_universes)

    for component, band in zip(components, component_bands):
        if band.GetNHists() != n_universes:
            raise RuntimeError(
                "{} has {} {} universes; total has {}".format(
                    component.GetName(),
                    band.GetNHists(),
                    band_name,
                    n_universes,
                )
            )

    failed = []
    max_abs_diff = 0.0
    max_frac_diff = 0.0

    for u in range(n_universes):
        h_total_u = total_band.GetHist(u)
        component_u = [
            band.GetHist(u)
            for band in component_bands
        ]

        universe_failed = False
        universe_max_abs = 0.0
        universe_max_frac = 0.0

        for i in range(1, h_total.GetNbinsX() + 1):
            total = h_total_u.GetBinContent(i)

            component_values = [
                h.GetBinContent(i)
                for h in component_u
            ]

            component_sum = sum(component_values)

            diff = component_sum - total

            frac = (
                diff / total
                if abs(total) > 1e-12
                else float("nan")
            )

            universe_max_abs = max(
                universe_max_abs,
                abs(diff),
            )

            max_abs_diff = max(
                max_abs_diff,
                abs(diff),
            )

            if np.isfinite(frac):
                universe_max_frac = max(
                    universe_max_frac,
                    abs(frac),
                )

                max_frac_diff = max(
                    max_frac_diff,
                    abs(frac),
                )

            scale = max(1.0, abs(total))

            if abs(diff) > tol * scale:
                universe_failed = True

                failed.append(
                    {
                        "universe": u,
                        "bin": i,
                        "total": total,
                        "components": component_values,
                        "sum": component_sum,
                        "diff": diff,
                        "frac": frac,
                    }
                )

        if (
            u < max_universes_to_print
            or universe_failed
        ):
            print(
                "univ {:4d}: max_abs_diff={:12.6g} "
                "max_frac_diff={:12.6g} {}".format(
                    u,
                    universe_max_abs,
                    universe_max_frac,
                    "FAIL" if universe_failed else "OK",
                )
            )

    print("")
    print("overall max absolute difference =", max_abs_diff)
    print("overall max fractional difference =", max_frac_diff)
    print("failed universe/bin pairs =", len(failed))

    if failed:
        print("\nFirst failed entries:")

        for entry in failed[:10]:
            print(
                "  univ {:4d} bin {:2d}: "
                "total={:12.6g} components={} "
                "sum={:12.6g} diff={:12.6g} "
                "frac={:12.6g}".format(
                    entry["universe"],
                    entry["bin"],
                    entry["total"],
                    [
                        "{:.6g}".format(x)
                        for x in entry["components"]
                    ],
                    entry["sum"],
                    entry["diff"],
                    entry["frac"],
                )
            )

        if raise_on_failure:
            raise RuntimeError(
                "{} failed {} universe closure in {} "
                "universe/bin pairs".format(
                    label,
                    band_name,
                    len(failed),
                )
            )

    else:
        print(
            "{} universes close exactly within tolerance.".format(
                band_name
            )
        )

    return failed

def get_pot_from_meta(fin):
    meta = fin.Get("Meta")
    if not meta:
        raise RuntimeError("Input file has no Meta tree.")

    branch_names = [b.GetName() for b in meta.GetListOfBranches()]

    candidates = [
        "POT_Used",
        "POTUsed",
        "used_POT",
        "UsedPOT",
        "POT",
        "pot",
        "POT_Total",
        "total_pot",
    ]

    for name in candidates:
        if name in branch_names:
            total = 0.0
            for i in range(meta.GetEntries()):
                meta.GetEntry(i)
                total += float(getattr(meta, name))

            print("Read POT from Meta branch {} = {}".format(name, total))
            return total

    raise RuntimeError(
        "Could not find POT branch in Meta. Available branches = {}".format(branch_names)
    )

def clone_total(holder, name):
    h = holder.hists["Total"].Clone(name)
    h.SetDirectory(0)
    return h

def clone_category_sum(hist_holder, categories, name):
    output = hist_holder.hists["Total"].Clone(name)
    output.Reset()
    output.SetDirectory(0)

    used_categories = []

    for category in categories:
        if category not in hist_holder.hists:
            raise RuntimeError(
                "Missing required signal category '{}' while building {}. "
                "Available categories: {}".format(
                    category,
                    name,
                    sorted(hist_holder.hists.keys()),
                )
            )

        output.Add(hist_holder.hists[category])
        used_categories.append(category)

    print("")
    print("===== SIGNAL CATEGORY SUM: {} =====".format(name))
    print("used categories =", used_categories)
    print("integral        =", output.Integral())

    return output

def get_hist_checked(root_file, names, label):
    """
    Try several possible histogram names and return the first one found.
    """
    for name in names:
        h = root_file.Get(name)
        if h:
            h = h.Clone(label)
            h.SetDirectory(0)
            print("Loaded {} from {}".format(label, name))
            return h

    print("\nAvailable keys containing Eel/EReco/Elastic:")
    for key in root_file.GetListOfKeys():
        kname = key.GetName()
        if ("Eel" in kname) or ("EReco" in kname) or ("Elastic" in kname):
            print("  ", kname)

    raise RuntimeError("Could not find {}. Tried: {}".format(label, names))

def sum_hists_from_file(root_file, hist_names, out_name):
    hsum = None

    for hist_name in hist_names:
        h = root_file.Get(hist_name)
        if not h:
            print("WARNING: missing", hist_name)
            continue

        h = h.Clone(out_name + "_" + hist_name)
        h.SetDirectory(0)

        if hsum is None:
            hsum = h.Clone(out_name)
            hsum.SetDirectory(0)
            hsum.Reset()

        hsum.Add(h)

    if hsum is None:
        raise RuntimeError("Could not build {}".format(out_name))

    return hsum

def check_bad_bins(h, label):
    print("\nChecking", label)
    print("Integral:", h.Integral())
    for i in range(0, h.GetNbinsX() + 2):
        v = h.GetBinContent(i)
        e = h.GetBinError(i)
        if not np.isfinite(v) or not np.isfinite(e):
            print("  BAD bin", i, "content =", v, "error =", e)

def print_hist_bins(h, label, max_bins=20):
    print("\n===== {} =====".format(label))
    print("Integral =", h.Integral())
    print("Nbins    =", h.GetNbinsX())
    for i in range(1, min(h.GetNbinsX(), max_bins) + 1):
        print(
            "  bin {:2d}: low={:8.3f} high={:8.3f} content={:12.6g} error={:12.6g}".format(
                i,
                h.GetBinLowEdge(i),
                h.GetBinLowEdge(i) + h.GetBinWidth(i),
                h.GetBinContent(i),
                h.GetBinError(i),
            )
        )

def print_pot_scale_check(label, data_pot, mc_pot, standPOT):
    print("\n===== POT SCALE CHECK: {} =====".format(label))
    print("  data_pot =", data_pot)
    print("  mc_pot   =", mc_pot)
    print("  standPOT =", standPOT)

    if mc_pot is None or mc_pot == 0:
        print("  MC scale = BAD")
    else:
        print("  MC scale = standPOT / mc_pot =", standPOT / mc_pot)

    if data_pot is None or data_pot == 0:
        print("  Data scale = no explicit scaling expected")
    else:
        print("  Data scale = standPOT / data_pot =", standPOT / data_pot)

def print_integral_change(label, h_raw, h_scaled):
    print("\n===== INTEGRAL CHANGE: {} =====".format(label))
    print("  raw integral    =", h_raw.Integral())
    print("  scaled integral =", h_scaled.Integral())

    if h_raw.Integral() != 0:
        print("  scaled/raw      =", h_scaled.Integral() / h_raw.Integral())
    else:
        print("  scaled/raw      = undefined")

def compare_1d_2d_template(label, h_1d, h_2d, project_axis="x"):
    """
    Compare a 1D spectrum integral to the integral of a 2D template.
    For your templates, total TH2 integral should usually match the 1D
    component integral after POT scaling, unless content is outside the
    template axis range or under/overflow is treated differently.
    """
    print("\n===== 1D vs 2D TEMPLATE CHECK: {} =====".format(label))
    print("  1D integral =", h_1d.Integral())
    print("  2D integral =", h_2d.Integral())

    diff = h_1d.Integral() - h_2d.Integral()
    print("  1D - 2D     =", diff)

    if h_1d.Integral() != 0:
        print("  frac diff   =", diff / h_1d.Integral())

    # Check under/overflow-inclusive integral if available.
    try:
        nx = h_2d.GetNbinsX()
        ny = h_2d.GetNbinsY()
        total_with_flow = h_2d.Integral(0, nx + 1, 0, ny + 1)
        print("  2D integral including under/overflow =", total_with_flow)
        print("  1D - 2D incl flow =", h_1d.Integral() - total_with_flow)
    except Exception as e:
        print("  Could not compute 2D flow-inclusive integral:", e)

def scale_tmatrix(mat, scale):
    """
    Scale a covariance matrix by scale^2.
    Counts scale as scale, covariance scales as scale^2.
    """
    if mat is None:
        return None

    for i in range(mat.GetNrows()):
        for j in range(mat.GetNcols()):
            mat[i][j] = mat[i][j] * scale * scale

    return mat


def scale_hist_list(hists, scale):
    """
    Scale ROOT histograms by a common POT factor.
    This scales contents and bin errors.
    """
    for h in hists:
        if h is not None:
            h.Scale(scale)


def exclude_has(exclude, token):
    """
    Check comma-separated AnalysisConfig.exclude safely.
    Example: exclude='nue,elastic'
    """
    if exclude is None:
        return False
    if isinstance(exclude, str):
        parts = [x.strip() for x in exclude.split(",") if x.strip()]
    else:
        parts = list(exclude)
    return token in parts

def normalize_template_reco_slices(
    h2,
    h1_target,
    out_name,
    reco_axis="y",
):
    """
    Normalize each reconstructed-energy slice of h2 so that its
    projection equals h1_target bin by bin.

    reco_axis="y":
        x = true L/E_nu
        y = reconstructed E_lep

    reco_axis="x":
        x = reconstructed E_lep
        y = true L/E_nu
    """
    h2_out = h2.Clone(out_name)
    h2_out.SetDirectory(0)

    if reco_axis == "y":
        n_reco = h2_out.GetNbinsY()
        n_osc = h2_out.GetNbinsX()
    elif reco_axis == "x":
        n_reco = h2_out.GetNbinsX()
        n_osc = h2_out.GetNbinsY()
    else:
        raise RuntimeError(
            "Unknown reco_axis: {}".format(reco_axis)
        )

    if n_reco != h1_target.GetNbinsX():
        raise RuntimeError(
            "{} reco bins do not match {} target bins".format(
                n_reco,
                h1_target.GetNbinsX(),
            )
        )

    for i_reco in range(1, n_reco + 1):
        target = h1_target.GetBinContent(i_reco)
        if not np.isfinite(target) or target < 0:
            raise RuntimeError("Invalid target prediction in reco bin {}".format(i_reco))

        current = 0.0

        for j_osc in range(1, n_osc + 1):
            value = (h2_out.GetBinContent(j_osc, i_reco)
                     if reco_axis == "y"
                     else h2_out.GetBinContent(i_reco, j_osc))
            if not np.isfinite(value) or value < 0:
                raise RuntimeError(
                    "{} has invalid template content in reco bin {}".format(out_name, i_reco)
                )
            if reco_axis == "y":
                current += h2_out.GetBinContent(
                    j_osc,
                    i_reco,
                )
            else:
                current += h2_out.GetBinContent(
                    i_reco,
                    j_osc,
                )

        if current == 0.0:
            if abs(target) > 1e-12:
                raise RuntimeError(
                    "{}: reco bin {} has zero template content "
                    "but target prediction is {}".format(
                        out_name,
                        i_reco,
                        target,
                    )
                )
            continue

        scale = target / current

        for j_osc in range(1, n_osc + 1):
            if reco_axis == "y":
                xbin = j_osc
                ybin = i_reco
            else:
                xbin = i_reco
                ybin = j_osc

            content = h2_out.GetBinContent(xbin, ybin)
            error = h2_out.GetBinError(xbin, ybin)

            h2_out.SetBinContent(
                xbin,
                ybin,
                content * scale,
            )
            h2_out.SetBinError(
                xbin,
                ybin,
                error * abs(scale),
            )

    return h2_out


def check_template_projection(
    h2,
    h1_target,
    label,
    reco_axis="y",
    tol=1e-8,
):
    if reco_axis == "y":
        # x = oscillation variable (true L/E)
        # y = reconstructed energy
        #
        # Use regular x bins only, matching
        # normalize_template_reco_slices().
        projection = h2.ProjectionY(
            label + "_reco_projection",
            1,
            h2.GetNbinsX(),
        )

    elif reco_axis == "x":
        # y = oscillation variable
        # x = reconstructed energy
        #
        # Use regular y bins only.
        projection = h2.ProjectionX(
            label + "_reco_projection",
            1,
            h2.GetNbinsY(),
        )

    else:
        raise RuntimeError(
            "Unknown reco_axis: {}".format(reco_axis)
        )

    projection.SetDirectory(0)

    if projection.GetNbinsX() != h1_target.GetNbinsX():
        raise RuntimeError(
            "{} projection has {} bins; target has {}".format(
                label,
                projection.GetNbinsX(),
                h1_target.GetNbinsX(),
            )
        )

    print(
        "\n===== TEMPLATE PROJECTION CHECK: {} =====".format(
            label
        )
    )

    for i in range(1, h1_target.GetNbinsX() + 1):
        target = h1_target.GetBinContent(i)
        actual = projection.GetBinContent(i)
        diff = actual - target

        print(
            "bin {:2d}: target={:12.6g} "
            "projection={:12.6g} diff={:12.6g}".format(
                i,
                target,
                actual,
                diff,
            )
        )

        scale = max(1.0, abs(target))

        if abs(diff) > tol * scale:
            raise RuntimeError(
                "{} projection closure failed in bin {}: "
                "target={}, actual={}".format(
                    label,
                    i,
                    target,
                    actual,
                )
            )

def check_2d_reco_edges(
    h2,
    expected_edges,
    label,
    reco_axis="y",
    tol=1e-8,
):
    axis = h2.GetYaxis() if reco_axis == "y" else h2.GetXaxis()

    if axis.GetNbins() != len(expected_edges) - 1:
        raise RuntimeError(
            "{} reco axis has {} bins, expected {}".format(
                label,
                axis.GetNbins(),
                len(expected_edges) - 1,
            )
        )

    actual_edges = [
        axis.GetBinLowEdge(i)
        for i in range(1, axis.GetNbins() + 1)
    ]
    actual_edges.append(axis.GetBinUpEdge(axis.GetNbins()))

    for i, (actual, expected) in enumerate(
        zip(actual_edges, expected_edges)
    ):
        if abs(actual - expected) > tol:
            raise RuntimeError(
                "{} edge {} mismatch: actual={}, expected={}".format(
                    label,
                    i,
                    actual,
                    expected,
                )
            )



def load_jaewon_data_json(path):
    """
    Load Jaewon's published nu+e elastic data and non-flux covariance
    directly from JSON.

    Returns:
        h_data : TH1D
        cov    : TMatrixD
        config : decoded JSON dictionary
    """

    with open(path, "r") as f:
        config = json.load(f)

    edges = config["binning"]["analysis_edges"]
    data = config["data"]
    errors = config["data_errors"]
    covariance = config["covariance"]

    n_bins = len(data)

    if len(edges) != n_bins + 1:
        raise RuntimeError(
            "Jaewon JSON has {} data bins but {} edges".format(
                n_bins,
                len(edges),
            )
        )

    if len(errors) != n_bins:
        raise RuntimeError(
            "Jaewon JSON data_errors length {} does not match "
            "{} data bins".format(
                len(errors),
                n_bins,
            )
        )

    if len(covariance) != n_bins:
        raise RuntimeError(
            "Jaewon JSON covariance has {} rows, expected {}".format(
                len(covariance),
                n_bins,
            )
        )

    for i, row in enumerate(covariance):
        if len(row) != n_bins:
            raise RuntimeError(
                "Jaewon JSON covariance row {} has {} entries, "
                "expected {}".format(
                    i,
                    len(row),
                    n_bins,
                )
            )

    # -------------------------------------------------
    # Data histogram
    # -------------------------------------------------
    h_data = PlotUtils.MnvH1D(
        "fhc_elastic_data",
        "Published #nu-e elastic data",
        n_bins,
        array("d", edges),
    )
    h_data.SetDirectory(0)

    for i in range(n_bins):
        h_data.SetBinContent(
            i + 1,
            float(data[i]),
        )
        h_data.SetBinError(
            i + 1,
            float(errors[i]),
        )

    # -------------------------------------------------
    # Published non-flux covariance
    # -------------------------------------------------
    cov = ROOT.TMatrixD(
        n_bins,
        n_bins,
    )

    for i in range(n_bins):
        for j in range(n_bins):
            cov[i][j] = float(
                covariance[i][j]
            )

    print("\n===== JAEWON NUE ELASTIC INPUT =====")
    print("file =", path)
    print("POT  =", config["pot"])
    print("edges =", edges)
    print("data  =", data)
    print("errors =", errors)

    print("\nCovariance:")
    for i in range(n_bins):
        print(
            "  " +
            " ".join(
                "{:12.6g}".format(cov[i][j])
                for j in range(n_bins)
            )
        )

    return h_data, cov, config


def load_nue_elastic_prediction(era="LE", beam="FHC", sample_name=None, compatibility_loe_edges=None):
    """Load a flux-folded prediction, measured spectrum, and L/E templates.

    LE: Jaewon's JSON measurement and drawnL_ElepReco_LE_* templates.
    ME: paper_data_{FHC,RHC} and ElepReco_LE_* templates.
    The 2D inputs supply CV conditional L/E shapes, not energy migration.
    Prediction files retain their paired Flux universes.
    """
    era, beam = str(era).upper(), str(beam).upper()
    if era not in ("LE", "ME") or beam not in ("FHC", "RHC"):
        raise ValueError("Invalid elastic era/beam: {}/{}".format(era, beam))
    if era == "LE" and beam != "FHC":
        raise ValueError("The current LE measurement supports FHC only")

    sample = sample_name or beam.lower() + "_elastic"
    cfg = STITCH_INPUTS[sample]
    edges = JAEWON_ELEP_EDGES
    flux_model = None
    if cfg.get("flux_oscillation_model"):
        from tools.NuEElasticFluxModel import IntegratedFluxModel
        if cfg.get("electron_resolution_approximation") != "identity":
            raise ValueError("Flux templates require explicit electron_resolution_approximation=identity")
        flux_model = IntegratedFluxModel.load(cfg["flux_oscillation_model"])
        if flux_model.metadata.get("sample") != era + "_" + beam:
            raise ValueError("Elastic model era/beam does not match stitch sample")
        print("[INPUT] inclusive flux oscillation model:", cfg["flux_oscillation_model"])
        print("Electron-energy resolution approximation: identity (no smearing).")
    categories = {
        "nue": "NuEElasticE", "nuebar": "NuEElasticEBar",
        "numu": "NuEElasticMu", "numubar": "NuEElasticMuBar",
    }

    def open_input(path):
        fin = ROOT.TFile.Open(path, "READ")
        if not fin or fin.IsZombie():
            raise RuntimeError("Cannot open elastic input: " + path)
        if fin.TestBit(ROOT.TFile.kRecovered):
            fin.Close()
            raise RuntimeError("Recovered elastic input: " + path)
        print("[INPUT]", path)
        return fin

    def positive_scale(key, default):
        value = float(cfg.get(key, default))
        if not np.isfinite(value) or value <= 0:
            raise ValueError("{} must be finite and positive".format(key))
        return value

    prediction_path = (
        cfg.get("prediction", PREDICTED_ELASTIC_FILE)
        if era == "LE" else stitch_path(sample, "prediction")
    )
    prefix = cfg.get(
        "prediction_hist_prefix",
        "h_nue_elastic_" if era == "LE" else "h_nue_elastic_reco_",
    )
    if prefix not in ("h_nue_elastic_", "h_nue_elastic_reco_"):
        raise ValueError("Unsupported prediction_hist_prefix: " + prefix)
    if flux_model is not None and prefix != "h_nue_elastic_":
        raise ValueError("Inclusive flux model requires true electron-energy prediction")
    if era == "ME" and prefix == "h_nue_elastic_" and flux_model is None:
        if cfg.get("allow_truth_prediction") is not True:
            raise RuntimeError(
                "ME h_nue_elastic_* are truth-energy predictions. "
                "Supply response-folded h_nue_elastic_reco_*; "
                "allow_truth_prediction=true permits a diagnostic only."
            )
        print("WARNING: ME truth-energy diagnostic; no energy response applied.")

    prediction_scale = positive_scale("prediction_pot_scale", 1.0)
    prediction_file = open_input(prediction_path)
    joint_cov = None
    try:
        prediction = {
            flavor: get_hist_checked(
                prediction_file, [prefix + flavor],
                sample + "_" + ("mc" if flavor == "total" else flavor),
            )
            for flavor in ("total",) + tuple(categories)
        }
        for hist in prediction.values():
            hist.Scale(prediction_scale)

        if era == "LE":
            h_data, cov, measurement = load_jaewon_data_json(
                cfg.get("measurement_json", JAEWON_INPUT_FILE)
            )
            paper_pot = float(measurement["pot"])
            if not np.isclose(paper_pot, PAPER_NUE_ELASTIC_POT, rtol=1e-6, atol=0):
                raise RuntimeError("Unexpected LE measurement POT: {}".format(paper_pot))
            data_scale = positive_scale(
                "data_pot_scale", FHC_ANALYSIS_POT / paper_pot
            )
            h_data.Scale(data_scale)
            scale_tmatrix(cov, data_scale)
        else:
            data_path = cfg.get("measurement_file", prediction_path)
            data_file = open_input(data_path)
            try:
                raw_data = get_hist_checked(
                    data_file, ["paper_data_" + beam], sample + "_data_raw"
                )
                # The published ME objects are TH1D, while stitched data use MnvH1D.
                h_data = PlotUtils.MnvH1D(raw_data)
                h_data.SetName(sample + "_data")
                h_data.SetDirectory(0)
                matrix = data_file.Get("cov_nonflux_ME_FHC_RHC")
                if not matrix or matrix.GetNrows() != 12 or matrix.GetNcols() != 12:
                    raise RuntimeError("Missing/invalid joint 12x12 ME measurement covariance")
                joint_cov = matrix.Clone(sample + "_joint_cov_raw")
            finally:
                data_file.Close()
            data_scale = positive_scale("data_pot_scale", 1.0)
            h_data.Scale(data_scale)
            cov = None
    finally:
        prediction_file.Close()

    h_mc = prediction.pop("total")
    for label, hist in [("data", h_data), ("total", h_mc)] + list(prediction.items()):
        check_1d_edges(hist, edges, sample + "_" + label)
        values = [hist.GetBinContent(i) for i in range(1, hist.GetNbinsX() + 1)]
        if not np.all(np.isfinite(values)) or np.any(np.array(values) < 0):
            raise RuntimeError("Nonfinite/negative elastic spectrum: " + label)

    for label, hist in [("total", h_mc)] + list(prediction.items()):
        if "Flux" not in [str(x) for x in hist.GetVertErrorBandNames()]:
            raise RuntimeError(sample + " " + label + " has no Flux band")
        if hist.GetVertErrorBand("Flux").GetNHists() != 1000:
            raise RuntimeError(sample + " " + label + " must have 1000 Flux universes")
    check_1d_component_closure(
        h_mc, list(prediction.values()), sample + " CV flavor closure",
        raise_on_failure=True,
    )
    check_flux_universe_component_closure(
        h_mc, list(prediction.values()), sample + " Flux flavor closure",
        raise_on_failure=True,
    )

    if flux_model is not None:
        from tools.NuEElasticFluxModel import compatibility_templates, validate_model_histogram
        flux_model = flux_model.scaled(prediction_scale)
        validate_model_histogram(flux_model, h_mc)
        # Validate flavor identity as well as the total, including universe pairing.
        _, flavor_cv = flux_model.predict()
        _, flavor_u = flux_model.predict(universes=True)
        for flavor, hist in prediction.items():
            final = "e" if flavor.startswith("nue") else "mu"
            component = flavor + "_to_" + final + ("bar" if flavor.endswith("bar") else "")
            np.testing.assert_allclose(
                [hist.GetBinContent(i) for i in range(1, hist.GetNbinsX()+1)],
                flavor_cv[component], rtol=1e-10, atol=1e-9)
            band = hist.GetVertErrorBand("Flux")
            np.testing.assert_allclose(
                [[band.GetHist(u).GetBinContent(i) for i in range(1, hist.GetNbinsX()+1)]
                 for u in range(band.GetNHists())],
                flavor_u[component], rtol=1e-10, atol=1e-9)
        templates = compatibility_templates(flux_model, prediction, compatibility_loe_edges, sample)
    else:
        template_file = open_input(stitch_path(sample, "prediction_template_2d"))
        templates = {}
        try:
            template_prefix = "drawnL_ElepReco_LE_" if era == "LE" else "ElepReco_LE_"
            for flavor, category in categories.items():
                raw = get_hist_checked(
                    template_file, [template_prefix + category],
                    sample + "_template_" + flavor + "_raw",
                )
                if raw.GetDimension() != 2:
                    raise RuntimeError(raw.GetName() + " is not two-dimensional")
                # Oscillation templates use CV shapes only. Do not retain unscaled
                # MnvH2D universe bands while normalizing its CV slices.
                if hasattr(raw, "GetCVHistoWithStatError"):
                    raw = raw.GetCVHistoWithStatError()
                    raw.SetDirectory(0)
                check_2d_reco_edges(raw, edges, sample + "_" + flavor, reco_axis="y")
                templates[flavor] = normalize_template_reco_slices(
                    raw, prediction[flavor], sample + "_template_" + flavor,
                    reco_axis="y",
                )
                check_template_projection(
                    templates[flavor], prediction[flavor],
                    sample + "_" + flavor, reco_axis="y",
                )
        finally:
            template_file.Close()

    def combine(first, second, name):
        hist = first.Clone(name)
        hist.SetDirectory(0)
        hist.Add(second)
        return hist

    electron = combine(prediction["nue"], prediction["nuebar"], "electron_" + sample)
    muon = combine(prediction["numu"], prediction["numubar"], "muon_" + sample)
    template_electron = combine(
        templates["nue"], templates["nuebar"], sample + "_template_electron"
    )
    template_muon = combine(
        templates["numu"], templates["numubar"], sample + "_template_muon"
    )
    check_template_projection(template_electron, electron, sample + "_electron")
    check_template_projection(template_muon, muon, sample + "_muon")
    print("Elastic era/beam:", era, beam)
    print("Measurement scale:", data_scale, "prediction scale:", prediction_scale)
    print_hist_bins(h_data, sample + " measured data")
    print_hist_bins(h_mc, sample + " predicted MC")

    return dict(
        mc=h_mc, data=h_data, electron=electron, muon=muon,
        template_electron=template_electron, template_muon=template_muon,
        cov=cov, joint_cov=joint_cov, data_scale=data_scale, flux_model=flux_model,
        **prediction,
        **{"template_" + flavor: hist for flavor, hist in templates.items()}
    )


def load_cc_electron_joint_statistics(tuned_file, h_data, h_mc, sample):
    """Load the saved per-bin joint diagnostics; do not assume D_sub and MC independent."""
    names = {
        "var_data": "EN4_jointStat_varDataSub",
        "var_mc": "EN4_jointStat_varPrediction",
        "cov_data_mc": "EN4_jointStat_covDataSubPrediction",
        "var_residual": "EN4_jointStat_varResidual",
    }
    n = h_mc.GetNbinsX()
    edges = [float(h_mc.GetBinLowEdge(i)) for i in range(1, n + 2)]
    if (h_data.GetNbinsX() != n or not np.allclose(
        edges, [h_data.GetBinLowEdge(i) for i in range(1, n + 2)], rtol=0, atol=1e-9
    )):
        raise RuntimeError("CC electron data/MC binning differs for " + sample)
    inputs = {"edges": edges, "source": tuned_file.GetName()}
    for key, name in names.items():
        hist = tuned_file.Get(name)
        if not hist:
            raise RuntimeError(
                "{} is missing {}. Regenerate this background-fit file with "
                "the updated joint-stat propagation; no selection rerun is needed."
                .format(tuned_file.GetName(), name)
            )
        if hist.GetDimension() != 1 or hist.GetNbinsX() != n:
            raise RuntimeError("Invalid joint-stat histogram: " + name)
        hist_edges = [hist.GetBinLowEdge(i) for i in range(1, n + 2)]
        if not np.allclose(edges, hist_edges, rtol=0, atol=1e-9):
            raise RuntimeError("Joint-stat bin edges differ for " + sample)
        inputs[key] = [float(hist.GetBinContent(i)) for i in range(1, n + 1)]

    # The diagnostics supply the marginal variances as well as their covariance.
    # Updating only the diagonal data errors would still miss the residual term.
    for hist, key in ((h_data, "var_data"), (h_mc, "var_mc")):
        variance = np.asarray(inputs[key])
        if not np.all(np.isfinite(variance)) or np.any(variance < 0):
            raise RuntimeError("Invalid joint-stat marginal variance for " + sample)
        for i, value in enumerate(variance, start=1):
            hist.SetBinError(i, float(np.sqrt(value)))

    # Informative stability diagnostic from the earlier nonlinear-tail study.
    determinant = tuned_file.Get("EN4_jointStat_determinant")
    sigma = tuned_file.Get("EN4_jointStat_determinantSigma")
    if determinant and sigma:
        for i in range(1, n + 1):
            error = sigma.GetBinContent(i)
            if error > 0:
                significance = abs(determinant.GetBinContent(i)) / error
                if significance < 5:
                    print("WARNING: {} bin {} has |det|/sigma_det={:.3g}; "
                          "joint statistics are a linearized approximation."
                          .format(sample, i, significance))

    print("\n===== JOINT CC ELECTRON STATISTICS: {} =====".format(sample))
    print("bin  sigma_data  sigma_MC  cov_data_MC  sigma_residual")
    for i in range(n):
        print("{:3d} {:11.6g} {:9.6g} {:12.6g} {:14.6g}".format(
            i + 1, h_data.GetBinError(i + 1), h_mc.GetBinError(i + 1),
            inputs["cov_data_mc"][i],
            np.sqrt(inputs["var_residual"][i])
            if inputs["var_residual"][i] >= 0 else float("nan"),
        ))
    return inputs




def open_root_checked(path):
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError("Invalid/recovered ROOT input: "+str(path))
    return f


def load_cc_sample(spec):
    """Preserve the legacy POT, background-solve and swapped normalization."""
    cfg, name = spec['config'], spec['name']
    handles = []
    def opened(field):
        f = open_root_checked(cfg[field]); handles.append(f); return f
    def holder(f, mc, pot, target, plot):
        h = HistHolder(plot, f, 'Signal', mc, pot, target)
        h.POTScale(False)
        return h
    try:
        data_file, mc_file = opened('data'), opened('mc')
        data_pot = Utilities.getPOTFromFile(cfg['data'])
        mc_pot = Utilities.getPOTFromFile(cfg['mc'])
        if not all(v is not None and np.isfinite(v) and v > 0 for v in (data_pot, mc_pot)):
            raise RuntimeError('Invalid POT metadata for '+name)
        if spec['kind'] == 'muon':
            hm = holder(mc_file, True, mc_pot, data_pot, 'Biased Neutrino Energy')
            hd = holder(data_file, False, data_pot, data_pot, 'Biased Neutrino Energy')
            ht = holder(mc_file, True, mc_pot, data_pot, 'Reco Energy vs L/E')
            out = dict(mc=clone_total(hm, name+'_mc'), data=clone_total(hd, name+'_data'),
                       template_numu=clone_total(ht, name+'_template'))
        else:
            tuned_file = opened('bkgfit')
            mc = get_hist_checked(tuned_file, ['EN4_predicted_Signal'], name+'_mc')
            data = get_hist_checked(tuned_file, ['EN4_data_bkgSubbed'], name+'_data')
            joint = load_cc_electron_joint_statistics(tuned_file, data, mc, name)
            ht = holder(mc_file, True, mc_pot, data_pot, 'Reco Energy vs L/E')
            template = clone_category_sum(ht, SIGNAL_DEFINITION, name+'_template')
            swap_file = opened('swap_mc')
            swap_pot = Utilities.getPOTFromFile(cfg['swap_mc'])
            if swap_pot is None or not np.isfinite(swap_pot) or swap_pot <= 0:
                raise RuntimeError('Invalid swapped MC POT: '+name)
            hs = holder(swap_file, True, swap_pot, data_pot, 'Biased Neutrino Energy')
            hst = holder(swap_file, True, swap_pot, data_pot, 'Reco Energy vs L/E')
            swap = clone_category_sum(hs, SIGNAL_DEFINITION, name+'_swap')
            swap_template = clone_category_sum(hst, SIGNAL_DEFINITION, name+'_swap_template')
            out = dict(mc=mc, data=data, swap=swap, template_nue=template,
                       template_swap=swap_template, joint_stats=joint)
        out['exposure'] = dict(data_pot=data_pot, mc_pot=mc_pot)
        return out
    finally:
        for f in reversed(handles):
            f.Close()


def validate_payload(spec, payload, n_universes):
    """Validate axes, finite spectra and paired Flux universe counts before output."""
    name = spec['name']
    mc, data = payload['mc'], payload['data']
    edges = [mc.GetBinLowEdge(i) for i in range(1, mc.GetNbinsX()+2)]
    check_1d_edges(data, edges, name+' data')
    for key in ('mc', 'data', 'swap', 'electron', 'muon'):
        h = payload.get(key)
        if h is None:
            continue
        check_1d_edges(h, edges, name+' '+key)
        for b in range(h.GetNbinsX()+2):
            if not np.isfinite(h.GetBinContent(b)) or not np.isfinite(h.GetBinError(b)):
                raise RuntimeError('Nonfinite spectrum: '+name+'/'+key)
        # Swapped appearance input may be CV-only.
        if key != 'data' and (key != 'swap' or h.HasVertErrorBand('Flux')):
            band = h.GetVertErrorBand('Flux')
            if not band or band.GetNHists() != n_universes:
                raise RuntimeError('Unexpected Flux universe count: '+name+'/'+key)
            for u in range(n_universes):
                universe = band.GetHist(u)
                if any(not np.isfinite(universe.GetBinContent(b)) for b in range(h.GetNbinsX()+2)):
                    raise RuntimeError('Nonfinite Flux universe: '+name+'/'+key+' u='+str(u))
    for key in ('template_numu', 'template_nue', 'template_swap',
                'template_electron', 'template_muon'):
        if key in payload:
            check_2d_reco_edges(payload[key], edges, name+'/'+key, reco_axis='y')
    print('[VALIDATED]', spec['key'], '->', name, 'bins=', mc.GetNbinsX(),
          'MC=', mc.Integral(), 'data=', data.Integral())


def add_measurement_covariances(stitched, specs, loaded):
    elastic = [s for s in specs if s['kind'] == 'elastic']
    for s in elastic:
        p = loaded[s['name']]
        if s['era'] == 'LE' and p['cov'] is not None:
            stitched.external_covariances[s['name']] = p['cov'].Clone(s['name']+'_paper_covariance_matrix')
    me = [s for s in elastic if s['era'] == 'ME']
    if not me:
        return
    # The published matrix always has 12 rows even when only one beam is used.
    cov = loaded[me[0]['name']]['joint_cov'].Clone('me_elastic_paper_covariance_matrix')
    scales = [1.]*12
    for s in me:
        payload = loaded[s['name']]
        other = payload['joint_cov']
        if cov.GetNrows() != 12 or other.GetNrows() != 12:
            raise RuntimeError('ME elastic requires the published 12x12 covariance')
        for i in range(12):
            for j in range(12):
                if not np.isclose(cov[i][j], other[i][j], rtol=1e-10, atol=1e-12):
                    raise RuntimeError('ME measurement covariance differs between inputs')
        start = 0 if s['beam'] == 'fhc' else 6
        scales[start:start+6] = [payload['data_scale']]*6
    for i in range(12):
        for j in range(12):
            cov[i][j] *= scales[i]*scales[j]
    stitched.external_covariances['me_elastic'] = cov


def main_generalized():
    from pathlib import Path
    from tools.StitchSamples import discover_samples, planned_order, PATH_FIELDS
    specs = discover_samples(STITCH_INPUTS, _stitch_args.elastic_era)
    settings = STITCH_INPUTS.get('_stitch', {})
    ratio_mode = (_stitch_args.ratio_mode if _stitch_args.ratio_mode is not None
                  else bool(getattr(AnalysisConfig, 'ratio', False)))
    order, pairs = planned_order(specs, ratio_mode, settings.get('order'))
    input_set = _stitch_args.stitch_input_set
    n_universes = settings.get('n_flux_universes', 1000 if input_set.startswith(('p8', 'me_p8')) else 100)
    if type(n_universes) is not int or n_universes <= 0:
        raise ValueError('n_flux_universes must be a positive integer')
    removals = settings.get('remove_error_bands', errsToRemove)
    if not isinstance(removals, list) or not all(isinstance(x, str) for x in removals):
        raise ValueError('remove_error_bands must be a list of names')
    if getattr(AnalysisConfig, 'binwidth', False):
        raise ValueError('Generalized stitching uses counts; disable bin-width normalization')
    # Explicit paths never silently fall back to an older file or skip a sample.
    for s in specs:
        for field in PATH_FIELDS:
            path = s['config'].get(field)
            if path is not None and not Path(path).is_file():
                raise FileNotFoundError('{} {}: {}'.format(s['key'], field, path))
    tag = _stitch_args.hist_config_tag or getattr(AnalysisConfig, 'hist_config_tag', None) or 'generalized'
    rootpath = Path(_stitch_args.stitched_output or (Path(ccnueroot)/'oscillations/rootfiles'/('NuE_stitched_hists_'+tag+'.root'))).resolve()
    histpath = Path('HIST_CONFIG_'+tag+'.json').resolve()
    reportpath = rootpath.with_suffix('.manifest.json')
    if not _stitch_args.check_only:
        for p in (rootpath, histpath, reportpath):
            if p.exists():
                raise FileExistsError('Refusing to overwrite '+str(p))
    loaded = {}
    # Load CC first so elastic compatibility histograms can share their L/E axis.
    for s in specs:
        if s['kind'] != 'elastic':
            loaded[s['name']] = load_cc_sample(s)
            validate_payload(s, loaded[s['name']], n_universes)
    loe = None
    for payload in loaded.values():
        template = payload.get('template_numu') or payload.get('template_nue')
        if template is not None:
            loe = [template.GetXaxis().GetBinLowEdge(i) for i in range(1, template.GetNbinsX()+2)]
            break
    if loe is None:
        # Compatibility templates are unused by a flux-folded elastic model;
        # retain the currently agreed common L/E grid for elastic-only setups.
        loe = [i*.015 for i in range(34)]
    for s in specs:
        if s['kind'] == 'elastic':
            loaded[s['name']] = load_nue_elastic_prediction(s['era'], s['beam'].upper(),
                                            sample_name=s['key'], compatibility_loe_edges=loe)
            validate_payload(s, loaded[s['name']], n_universes)
    obj = StitchedHistogram('sample')
    obj.SetNFluxUniverses(n_universes)
    for s in specs:
        name, payload = s['name'], loaded[s['name']]
        obj.titles[name] = s['title']
        if s['kind'] == 'elastic':
            obj.AddScatteringFlavors('electron_'+name, payload['electron'])
            obj.AddScatteringFlavors('muon_'+name, payload['muon'])
        obj.AddHistograms(name, payload['mc'], payload['data'])
        if s['kind'] == 'muon':
            obj.AddTemplates(name, numu=payload['template_numu'])
        elif s['kind'] == 'electron':
            obj.AddJointStatistics(name, payload['joint_stats'])
            obj.AddSwappedSample(name, payload['swap'])
            obj.AddTemplates(name, nue=payload['template_nue'], swap=payload['template_swap'])
        else:
            obj.AddTemplates(name, nue=payload['template_electron'], numu=payload['template_muon'], swap=payload['template_muon'])
            if payload.get('flux_model') is not None:
                obj.AddElasticFluxModel(name, payload['flux_model'])
    obj.CleanErrorBands(removals)
    add_measurement_covariances(obj, specs, loaded)
    for pair in pairs:
        obj.MakeRatio(pair['beam'], era=pair['era'])
    # Exclusions remove output blocks; sources remain available for ratio/Jacobian use.
    excluded = getattr(AnalysisConfig, 'exclude', []) or []
    obj.stitchKeys = [name for name in order if not (
        exclude_has(excluded, name) or
        any(exclude_has(excluded, token) and token in name for token in ('fhc', 'rhc', 'numu', 'nue', 'elastic', 'ratio'))
    )]
    if not obj.stitchKeys:
        raise ValueError('No output samples remain after exclusions')
    obj.GetCommonLEBinEdges()  # Check all template L/E axes before any output.
    obj.sample_metadata = dict(version=1, input_set=input_set, n_flux_universes=n_universes,
        samples=[{k:v for k,v in s.items() if k != 'config'} for s in specs],
        ratio_pairs=pairs, input_paths={s['key']:s['config'] for s in specs},
        keys=list(obj.keys), stitch_keys=list(obj.stitchKeys), titles=dict(obj.titles))
    print('Output sample order:', obj.stitchKeys)
    if _stitch_args.check_only:
        print('PASS input loading, spectra, templates, systematics and ratio assembly. No stitched files written.')
        return
    rootpath.parent.mkdir(parents=True, exist_ok=True)
    obj.Stitch()
    shutil.copyfile('HIST_CONFIG.json', histpath)
    obj.Write(str(rootpath))
    report = dict(obj.sample_metadata, output=str(rootpath), hist_config=str(histpath),
                  stitched_bins=obj.mc_hist.GetNbinsX(), n_flux_universes=n_universes)
    with reportpath.open('x') as f:
        json.dump(report, f, indent=2, allow_nan=False); f.write('\n')
    print('Wrote:', rootpath)
    print('Histogram config:', histpath)
    print('Sample manifest:', reportpath)


if __name__ == '__main__':
    main_generalized()
