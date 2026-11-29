#!/usr/bin/env python3
"""Compare merged MC histograms for no FSI, all-process FSI, and QE-only FSI."""
import argparse
import csv
import math
from pathlib import Path

import ROOT
import PlotUtils  # Register MnvH1D and POTCounter.

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
ROOT.gStyle.SetOptStat(0)

LABELS = ["v4.3.0: FSI off", "Old v4.3.1: all-process FSI",
          "Updated v4.3.1: QE-only FSI"]
COLORS = [ROOT.kBlack, ROOT.kRed + 1, ROOT.kBlue + 1]
BASES = ["EN4", "Eel", "Eavail", "E_avail",
         "Lepton_Pt", "Lepton_Ppar", "Lep_Angle", "Q3"]

def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--beam", choices=["both", "FHC", "RHC"], default="both")
    p.add_argument("--fhc-dir", default="/exp/minerva/data/users/qvuong/nu_mu")
    p.add_argument("--rhc-dir", default="/exp/minerva/data/users/qvuong/antinu_mu")
    for beam in ["fhc", "rhc"]:
        p.add_argument("--" + beam + "-files", nargs=3,
                       metavar=("V430", "OLD_V431", "QEONLY_V431"))
        p.add_argument("--" + beam + "-pots", nargs=3, type=float,
                       help="Override MC POT, in the same order as files.")
    p.add_argument("--same-pot", action="store_true",
                   help="Explicitly assert identical exposure; do not read POT.")
    p.add_argument("--hist", nargs="+",
                   help="Exact ROOT histogram names; otherwise use common "
                        "kinematic distributions and their category variants.")
    p.add_argument("--list", action="store_true",
                   help="List common 1D histogram names without plotting.")
    p.add_argument("--output", default="fsi_three_case_plots")
    p.add_argument("--bin-width", action="store_true",
                   help="Divide upper-panel contents by bin width.")
    p.add_argument("--ratio-range", nargs=2, type=float, default=[0.5, 1.7])
    return p.parse_args()

def resolve_files(args, beam):
    explicit = getattr(args, beam.lower() + "_files")
    if explicit:
        return explicit
    channel = "CCnumu" if beam == "FHC" else "CCnumubar"
    tags = [
        channel + "_FullCuts_v4p3p0",
        "ME_" + channel + "_FullCuts_sameOffset_v4p3p1",
        channel + "_FullCuts_v4p3p1_QEonly_FSI_CV",
    ]
    directory = Path(getattr(args, beam.lower() + "_dir"))
    paths = []
    for tag in tags:
        # Require merged files, rather than individual *_MAD_0.root jobs.
        matches = sorted({
            *directory.glob("kin_dist_mcme" + beam + "_" + tag + "_MAD.root"),
            *directory.glob("kin_dist_mcme" + beam + "_p8_" + tag + "_MAD.root"),
        })
        if len(matches) != 1:
            raise RuntimeError(
                f"{beam}: expected one merged file for {tag} in {directory}; "
                f"found {len(matches)}: {[str(x) for x in matches]}. "
                f"Use --{beam.lower()}-files to specify the three paths.")
        paths.append(str(matches[0]))
    return paths

def open_file(path):
    f = ROOT.TFile.Open(path)
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError("Cannot use missing, damaged, or recovered file: " + path)
    return f

def names_1d(f):
    result = set()
    for key in f.GetListOfKeys():
        cls = ROOT.TClass.GetClass(key.GetClassName())
        if cls and cls.InheritsFrom("TH1") and not cls.InheritsFrom("TH2") \
                and not cls.InheritsFrom("TH3"):
            result.add(key.GetName())
    return result

def read_pot(path):
    chain = ROOT.TChain("Meta")
    chain.Add(path)
    if chain.GetEntries() == 0:
        raise RuntimeError(f"No Meta entries in {path}; supply explicit POT "
                           "with --fhc-pots/--rhc-pots, or --same-pot "
                           "after confirming identical input coverage.")
    pot = float(ROOT.PlotUtils.POTCounter().getPOTfromTChain(chain))
    if not math.isfinite(pot) or pot <= 0:
        raise RuntimeError("Invalid POT in " + path)
    return pot

def cv_hist(f, name, scale, index):
    obj = f.Get(name)
    if not obj or obj.GetDimension() != 1:
        raise RuntimeError("Missing/non-1D histogram: " + name)
    h = (obj.GetCVHistoWithStatError() if
         hasattr(obj, "GetCVHistoWithStatError") else obj).Clone(
             f"comparison_{index}_{name}")
    h.SetDirectory(0)
    h.Scale(scale)
    for b in range(h.GetNbinsX() + 2):
        if not math.isfinite(h.GetBinContent(b)):
            raise RuntimeError(f"Nonfinite content: {name}, bin {b}")
    return h

def edges(h):
    return [h.GetXaxis().GetBinLowEdge(i)
            for i in range(1, h.GetNbinsX() + 2)]

def draw(hists, name, beam, args, outdir):
    c = ROOT.TCanvas("comparison", "", 1000, 850)
    top = ROOT.TPad("top", "", 0, 0.30, 1, 1)
    bottom = ROOT.TPad("bottom", "", 0, 0, 1, 0.30)
    top.SetBottomMargin(0.025)
    bottom.SetTopMargin(0.035)
    bottom.SetBottomMargin(0.30)
    for pad in [top, bottom]:
        pad.SetLeftMargin(0.14)
        pad.SetRightMargin(0.04)
        pad.Draw()

    top.cd()
    legend = ROOT.TLegend(0.40, 0.69, 0.94, 0.89)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    maximum = max(h.GetMaximum() for h in hists)
    minimum = min(h.GetMinimum() for h in hists)
    for i, h in enumerate(hists):
        h.SetTitle("")
        h.SetLineColor(COLORS[i])
        h.SetLineWidth(3)
        h.GetXaxis().SetLabelSize(0)
        h.GetXaxis().SetTitleSize(0)
        h.GetYaxis().SetTitle(
            "Events / bin width (common POT)" if args.bin_width
            else "Events (common POT)")
        h.GetYaxis().SetTitleOffset(1.5)
        h.SetMaximum(maximum * 1.45 if maximum > 0 else 1)
        h.SetMinimum(min(0, minimum * 1.2))
        h.Draw("HIST" if i == 0 else "HIST SAME")
        legend.AddEntry(h, LABELS[i], "l")
    legend.Draw()
    title = ROOT.TLatex()
    title.SetNDC(True)
    title.SetTextSize(0.035)
    title.DrawLatex(0.15, 0.94, beam + "  |  " + name)

    bottom.cd()
    axis = hists[0].Clone("ratio_axis")
    axis.Reset()
    axis.GetYaxis().SetTitle("MC / v4.3.0")
    axis.GetYaxis().SetNdivisions(505)
    axis.GetYaxis().SetTitleSize(0.095)
    axis.GetYaxis().SetLabelSize(0.085)
    axis.GetYaxis().SetTitleOffset(0.65)
    axis.GetXaxis().SetTitle(hists[0].GetXaxis().GetTitle() or name)
    axis.GetXaxis().SetTitleSize(0.105)
    axis.GetXaxis().SetLabelSize(0.09)
    axis.SetMinimum(args.ratio_range[0])
    axis.SetMaximum(args.ratio_range[1])
    axis.Draw("AXIS")
    unity = ROOT.TLine(edges(axis)[0], 1, edges(axis)[-1], 1)
    unity.SetLineStyle(2)
    unity.Draw()

    # Common events: do not use independent-sample ratio error propagation.
    # Omit bins whose baseline is zero rather than drawing a spurious zero.
    graphs = []
    for i in [1, 2]:
        graph = ROOT.TGraph()
        for b in range(1, axis.GetNbinsX() + 1):
            denominator = hists[0].GetBinContent(b)
            if denominator != 0:
                graph.SetPoint(graph.GetN(), axis.GetBinCenter(b),
                               hists[i].GetBinContent(b) / denominator)
        graph.SetMarkerColor(COLORS[i])
        graph.SetLineColor(COLORS[i])
        graph.SetMarkerStyle(20 if i == 1 else 24)
        graph.SetMarkerSize(0.8)
        if graph.GetN() > 0:
            graph.Draw("P SAME")
        graphs.append(graph)
    bottom.RedrawAxis()
    safe = "".join(x if x.isalnum() or x in "_-" else "_" for x in name)
    for extension in ["png", "pdf"]:
        c.SaveAs(str(outdir / f"{beam}_{safe}.{extension}"))
    c.Close()

def main():
    args = arguments()
    if args.ratio_range[0] >= args.ratio_range[1]:
        raise RuntimeError("--ratio-range must be increasing")
    outdir = Path(args.output)
    outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    beams = ["FHC", "RHC"] if args.beam == "both" else [args.beam]
    for beam in beams:
        paths = resolve_files(args, beam)
        files = [open_file(path) for path in paths]
        try:
            inventories = [names_1d(f) for f in files]
            common = set.intersection(*inventories)
            if args.list:
                print(f"\n{beam}: common 1D histogram names")
                print("\n".join(sorted(common)))
                continue
            chosen = args.hist or sorted(
                n for n in common
                if any(n == base or n.startswith(base + "_") for base in BASES))
            if not chosen:
                raise RuntimeError(f"{beam}: no matching histograms; use --list")
            for name in sorted(set.union(*inventories) - common):
                if any(name == b or name.startswith(b + "_") for b in BASES):
                    print(f"WARNING {beam}: missing in at least one case: {name}")
            pots = getattr(args, beam.lower() + "_pots")
            if pots is None:
                pots = [1.0] * 3 if args.same_pot else [read_pot(p) for p in paths]
            if any(not math.isfinite(p) or p <= 0 for p in pots):
                raise RuntimeError("POT values must be finite and positive")
            for label, path, pot in zip(LABELS, paths, pots):
                print(f"{beam}: {label}\n  {path}\n  POT={pot:g}")
            for name in chosen:
                hs = [cv_hist(f, name, pots[0] / pots[i], i)
                      for i, f in enumerate(files)]
                reference = edges(hs[0])
                for h in hs[1:]:
                    other = edges(h)
                    if len(reference) != len(other) or any(
                            not math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-12)
                            for a, b in zip(reference, other)):
                        raise RuntimeError("Binning mismatch: " + name)
                yields = [h.Integral(1, h.GetNbinsX()) for h in hs]
                for i, value in enumerate(yields):
                    rows.append([beam, name, LABELS[i], paths[i], pots[i],
                                 value, value / yields[0] if yields[0] else ""])
                print(f"{beam} {name}: common-POT yields = {yields}")
                if args.bin_width:
                    for h in hs:
                        h.Scale(1.0, "width")
                draw(hs, name, beam, args, outdir)
        finally:
            for f in files:
                f.Close()
    if rows:
        with (outdir / "yields.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["beam", "histogram", "case", "file", "input_POT",
                             "yield_at_v430_POT", "yield_ratio_to_v430"])
            writer.writerows(rows)

if __name__ == "__main__":
    main()
