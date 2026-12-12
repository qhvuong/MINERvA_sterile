import os
import copy
from collections import OrderedDict
import json
import ROOT
import PlotUtils
import numpy as np
from array import array

from itertools import compress
from config.SystematicsConfig import CONSOLIDATED_ERROR_GROUPS, ERROR_GROUPS_CONFIG
ccnueroot = os.environ.get('CCNUEROOT')

from tools.Helper import *
from config.AnalysisConfig import AnalysisConfig

minBinCont = 1
errorbandDict = { #keys are the errorbands that need to be renamed, values are what to rename them to
        "GENIE_D2_MaRES":"GENIE_MaRES",
        "GENIE_D2_NormCCRES":"GENIE_NormCCRES",
        "EnergyScale":"ElectronScale",
        "HCALScale":"elE_HCAL",
        "Other_Response":"response_other",
        "Pion_Response":"response_meson",
        "Proton_Response":"response_p",
        "Crosstalk":"response_xtalk",
        "Numu Coh Scale 1":"numucoh1",
        "Numu Coh Scale 2":"numucoh2",
        "Numu Coh Scale 3":"numucoh3",
        "Numu Coh Scale 4":"numucoh4",
        "Numu Coh Scale 5":"numucoh5",
        "Numu Coh Scale 6":"numucoh6",
        "Numu Scale":"Numu CC Scale",
        "RPAHigh":"RPA_HighQ2",
        "RPALow":"RPA_LowQ2",
        "Target_Mass":"Target_Mass_CH",
        }
sample_pdgs = ["numu","nue","anumu","anue"]

from tools.NuEElasticFluxModel import ElasticFluxMixin
from tools.StitchSamples import ratio_sources


class StitchedHistogram(ElasticFluxMixin):
    ME_ELASTIC_JOINT_COVARIANCE_SUPPORTED = True

    def __init__(self,name,dirty=False,*,include_shared_ratio_stats=False):
        self.name = name
        self.dirty = dirty
        self.include_shared_ratio_stats = include_shared_ratio_stats

        self.keys = ["fhc_elastic","fhc_imd","fhc_numu_selection","fhc_nue_selection","rhc_elastic","rhc_imd","rhc_numu_selection","rhc_nue_selection"]
        self.titles = {"fhc_elastic":"FHC #nu+e","fhc_imd":"FHC IMD","fhc_numu_selection":"FHC CC #nu_{#mu}","fhc_nue_selection":"FHC CC #nu_{e}",
                "rhc_elastic":"RHC #nu+e","rhc_imd":"RHC IMD","rhc_numu_selection":"RHC CC anti #nu_{#mu}","rhc_nue_selection":"RHC CC anti #nu_{e}"}

        self.keys.extend(["fhc_elastic_me", "rhc_elastic_me"])
        self.titles.update({
            "fhc_elastic_me": "ME FHC #nu+e",
            "rhc_elastic_me": "ME RHC #nu+e",
        })
        self.stitchKeys = self.keys.copy()

        self.data_hists = OrderedDict()
        self.mc_hists = OrderedDict()

        self.bin_dictionary = {}

        self.nue_hists = {}
        self.numu_hists = {}
        self.swap_hists = {}
        
        self.beam_ids = {}
        self.elastic_ids = {}
        self.ratio_ids = {}

        self.nueel_flavors = {}
        self.elastic_flux_models = {}
        self._elastic_flux_bins = {}

        self.nue_templates = {}
        self.numu_templates = {}
        self.swap_templates = {}

        self.preservation_hist_container = {}
        self.preservation_hists = {}

        self.mc_flux_universes = []
        self.A = None # matrix of universes - MC CV

        self.inv_covariance = None
        self.inv_covariance_sans_flux = None
        self.covariance = None
        self.covariance_sans_flux = None
        self.external_covariances = {}
        # Per-bin joint statistics from the SR/sideband background solve.
        # Saved independently of histogram errors so Cov(data_sub, MC) survives I/O.
        self.joint_stat_inputs = {}

        self.mc_hist = None
        self.data_hist = None
        self.pseudo_hist = None

        self.nue_template = None
        self.numu_template = None
        self.swap_template = None
        
        self.nue_hist = None # nue flavor component
        self.numu_hist = None # numu flavor component
        self.swap_hist = None # flavor swapped numu -> nue sample

        self.osc_hist = None # histogram with an oscillation hypothesis

        self.beam_id = None # 1 for FHC, 0 for RHC
        self.elastic_id = None # 1 for scattering, 0 otherwise
        self.ratio_id = None # 1 for ratio, 0 otherwise

        self.is_processed = False

        self.n_flux_universes = 1000

        self.hist_config = "HIST_CONFIG.json"
        self.sample_metadata = None

        # self.use_1000_flux_universes = True

    def __del__(self):
        self.data_hists = {}
        self.mc_hists = {}
        self.nueel_flavors = {}
        self.nue_hists = {}
        self.numu_hists = {}
        self.swap_hists = {}
        self.numu_templates = {}
        self.nue_templates = {}
        self.swap_templates = {}
        self.mc_hist = None
        self.data_hist = None
        self.pseudo_hist = None

    def SetHistConfig(self, hist_config):
        self.hist_config = hist_config

    def SetNFluxUniverses(self,n):
        self.n_flux_universes = n

    def AddTemplates(self,name,nue=None,numu=None,swap=None):
        if name not in self.keys:
            raise ValueError("{} does not correspond to a histogram in this object".format(name))
        l = [nue,numu,swap]
        filt = [temp is not None for temp in l]
        if any(filt):
            holder = list(compress(l,filt))[0].Clone()
        else:
            raise ValueError("No templates passed to AddTemplates")
        holder.Reset()
        self.nue_templates[name] = nue.Clone() if nue is not None else holder.Clone()
        self.numu_templates[name] = numu.Clone() if numu is not None else holder.Clone()
        self.swap_templates[name] = swap.Clone() if swap is not None else holder.Clone()

    def AddPreservationHists(self,sample,nuPdg,hist_dict):
        # Store preservation hists keyed by plotName:
        # hist_dict = {"plot name": hist}
        # preservation_hist_container["plot name"] = { "fhc_numu_selection": {"numu" : hist}}
        for plotName in hist_dict.keys():
            if plotName in self.preservation_hist_container.keys():
                self.preservation_hist_container[plotName][sample] = {nuPdg:hist_dict[plotName].Clone()}
            else:
                self.preservation_hist_container[plotName] = {sample:{nuPdg:hist_dict[plotName].Clone()}}
                
    def AddScatteringPreservationHists(self,sample,hist_dict):
        # Store preservation hists keyed by plotName:
        # hist_dict = {"plot name": {"numu":hist1,"nue":hist2,"anumu":hist3,"anue":hist4}
        # preservation_hist_container["plot name"] = { "fhc_elastic": {"numu" : hist1,...}}
        for plotName in hist_dict.keys():
            if plotName in self.preservation_hist_container.keys():
                self.preservation_hist_container[plotName][sample] = hist_dict[plotName]
            else:
                self.preservation_hist_container[plotName] = {sample:hist_dict[plotName]}

    def AddScatteringFlavors(self,name,hist):
        if name in self.nueel_flavors.keys():
            print("{} has already been added to scattering sample dictionary. Doing nothing.".format(name))
        else:
            self.nueel_flavors[name] = hist.Clone()

    # def AddSwappedSample(self, name, hist):
    #     if name in self.swap_hists.keys():
    #         print("{} has already been added to swapped sample dictionary. Doing nothing.".format(name))
    #         return

    #     beam = name[:3]
    #     numu_key = beam + "_numu_selection"

    #     if numu_key not in self.numu_hists:
    #         raise KeyError(
    #             "Cannot add swapped sample {} before {} exists in self.numu_hists. "
    #             "Call AddHistograms('{}', ...) before AddSwappedSample('{}', ...)."
    #             .format(name, numu_key, numu_key, name)
    #         )

    #     scaleIntegral = self.numu_hists[numu_key].Integral()
    #     swapIntegral = hist.Integral()

    #     if swapIntegral == 0 or not np.isfinite(swapIntegral):
    #         raise ValueError(
    #             "Bad swapped-sample integral for {}: {}".format(name, swapIntegral)
    #         )

    #     if not np.isfinite(scaleIntegral):
    #         raise ValueError(
    #             "Bad numu scale integral for {}: {}".format(numu_key, scaleIntegral)
    #         )

    #     print("\n===== AddSwappedSample diagnostic =====")
    #     print("sample                 =", name)
    #     print("numu reference         =", numu_key)
    #     print("numu integral          =", scaleIntegral)
    #     print("raw swap integral      =", swapIntegral)
    #     print("applied scale          =", scaleIntegral / swapIntegral)

    #     for i in range(1, min(hist.GetNbinsX(), 12) + 1):
    #         print(
    #             "bin {:2d}: numu={:12.6g} rawSwap={:12.6g} scaledSwap={:12.6g}".format(
    #                 i,
    #                 self.numu_hists[numu_key].GetBinContent(i),
    #                 hist.GetBinContent(i),
    #                 hist.GetBinContent(i) * scaleIntegral / swapIntegral,
    #             )
    #         )

    #     h = hist.Clone()
    #     h.Scale(scaleIntegral / swapIntegral)
    #     self.swap_hists[name] = h
    def AddSwappedSample(self, name, hist):
        if name in self.swap_hists:
            print(
                "{} has already been added to swapped sample dictionary. "
                "Doing nothing.".format(name)
            )
            return

        swap_integral = hist.Integral()

        if swap_integral == 0 or not np.isfinite(swap_integral):
            raise ValueError(
                "Bad swapped-sample integral for {}: {}".format(
                    name,
                    swap_integral,
                )
            )

        # The swapped sample has already been normalized to the analysis POT
        # in stitch.py. Preserve that normalization.
        h = hist.Clone()
        h.SetDirectory(0)

        self.swap_hists[name] = h

        print("\n===== AddSwappedSample =====")
        print("sample             =", name)
        print("stored swap integral =", h.Integral())
        print("additional scale     = none")
    # def AddSwappedSample(self,name,hist):
    #     if name in self.swap_hists.keys():
    #         print("{} has already been added to swapped sample dictionary. Doing nothing.".format(name))
    #     else:
    #         beam = name[:3]
    #         scaleIntegral = self.numu_hists[beam+"_numu_selection"].Integral()
    #         swapIntegral = hist.Integral()
    #         hist.Scale(scaleIntegral/swapIntegral)
    #         self.swap_hists[name] = hist.Clone()

    def SetDataHistogram(self,hist):
        self.data_hist = hist.Clone()

    def SetPseudoHistogram(self,hist):
        self.pseudo_hist = hist.Clone()

    def SetMCHistogram(self,hist):
        self.mc_hist = hist.Clone()
        self.SetAMatrix()

    def SetAMatrix(self):
        ##### Store flux universes for marginalization procedure #####
        if "Flux" in self.mc_hist.GetVertErrorBandNames():
            band = self.mc_hist.GetVertErrorBand("Flux")
            nhists = band.GetNHists()
            self.mc_flux_universes = np.array([np.array(band.GetHist(i))[1:-1] for i in range(nhists)])

            cv = np.array(self.mc_hist)[1:-1]
            self.A = self.mc_flux_universes - np.array([cv for i in range(nhists)])

    def LoadExternalCovariances(self, root_file):
        """Restore independent LE and joint ME measurement covariance blocks."""
        self.external_covariances = {}
        for name in ("fhc_elastic", "rhc_elastic", "me_elastic"):
            covariance = root_file.Get(name + "_paper_covariance_matrix")
            if covariance:
                self.external_covariances[name] = covariance.Clone(
                    name + "_paper_covariance_matrix_loaded"
                )
                print("Loaded external covariance:", name)

    def GetExternalCovarianceSelection(self, sample_name, hist_config=None):
        """Return stitched indices and corresponding original covariance indices.

        The joint ME matrix is ordered FHC[0:6], RHC[6:12]. In BOTH
        mode these refer to the *_elastic_me samples, not LE fhc_elastic.
        Honor the existing minBinCont selection without shifting matrix rows.
        """
        hist_config = self.hist_config if hist_config is None else hist_config
        if sample_name == "me_elastic":
            suffix = "_me" if any(n in self.mc_hists for n in ("fhc_elastic_me", "rhc_elastic_me")) else ""
            samples = [("fhc_elastic" + suffix, 0), ("rhc_elastic" + suffix, 6)]
        else:
            samples = [(sample_name, 0)]

        global_indices, covariance_indices = [], []
        for name, offset in samples:
            # Excluded samples have no stitched bins.
            if name not in self.stitchKeys:
                continue
            indices = GetSliceIndices(hist_config, "", [name])
            hist = self.mc_hists[name]
            if sample_name == "me_elastic" and hist.GetNbinsX() != 6:
                raise RuntimeError("Joint ME covariance requires six bins per polarity")
            kept = [i for i in range(1, hist.GetNbinsX() + 1)
                    if hist.GetBinContent(i) > minBinCont]
            if len(indices) != len(kept):
                raise RuntimeError(
                    "External covariance mapping mismatch for {}: {} indices, {} bins".format(
                        name, len(indices), len(kept)
                    )
                )
            global_indices.extend(indices)
            covariance_indices.extend(offset + i - 1 for i in kept)
        return global_indices, covariance_indices

    def GetExternalCovarianceBinIndices(self, sample_name, hist_config=None):
        return self.GetExternalCovarianceSelection(sample_name, hist_config)[0]

    def ApplyExternalCovariances(self, covariance, label="covariance"):
        """
        Replace selected blocks of the stitched covariance matrix with
        externally supplied covariance matrices.

        Important: this REPLACES the existing block, not adds to it,
        to avoid double-counting the paper uncertainties.
        """
        cov_out = np.array(covariance, copy=True)

        for sample_name, root_cov in self.external_covariances.items():
            inds, original_bins = self.GetExternalCovarianceSelection(sample_name)

            if len(inds) == 0:
                print("WARNING: no stitched bins found for external covariance sample:", sample_name)
                continue

            ext_cov = TMatrix_to_Numpy(root_cov)
            ext_cov = ext_cov[np.ix_(original_bins, original_bins)]

            if ext_cov.shape[0] != len(inds) or ext_cov.shape[1] != len(inds):
                raise RuntimeError(
                    "External covariance shape {} does not match stitched bins {} for sample {}".format(
                        ext_cov.shape, len(inds), sample_name
                    )
                )

            print("\nApplying external covariance to", label)
            print("  sample      =", sample_name)
            print("  global bins =", [i + 1 for i in inds])
            print("  shape       =", ext_cov.shape)

            for a, ia in enumerate(inds):
                for b, ib in enumerate(inds):
                    cov_out[ia, ib] = ext_cov[a, b]

            print("  external covariance block:")
            print(ext_cov)

        return cov_out

    def ApplyExternalCovarianceErrorsToHist(self, hist, fractional=False):
        """
        For plotting only.

        Overwrite the displayed bin errors for bins covered by external
        covariance matrices using sqrt(diag(cov)).

        If fractional=True, set bin errors to sqrt(cov_ii)/CV_i and
        bin contents to 1, suitable for Data/MC ratio error bands.
        """
        h_out = hist.Clone(hist.GetName() + "_external_cov_errors")
        h_out.SetDirectory(0)

        for sample_name, root_cov in self.external_covariances.items():
            inds, original_bins = self.GetExternalCovarianceSelection(sample_name)
            if len(inds) == 0:
                continue

            cov = TMatrix_to_Numpy(root_cov)
            cov = cov[np.ix_(original_bins, original_bins)]

            if cov.shape[0] != len(inds):
                raise RuntimeError(
                    "External covariance shape {} does not match {} bins for {}".format(
                        cov.shape, len(inds), sample_name
                    )
                )

            for a, idx0 in enumerate(inds):
                # numpy idx0 is zero-based, ROOT bin is one-based
                ibin = idx0 + 1
                sigma = np.sqrt(max(cov[a, a], 0.0))

                if fractional:
                    cv = self.mc_hist.GetBinContent(ibin)
                    frac = sigma / cv if cv != 0 else 0.0
                    h_out.SetBinContent(ibin, 1.0)
                    h_out.SetBinError(ibin, frac)
                else:
                    h_out.SetBinError(ibin, sigma)

        return h_out


    def AddJointStatistics(self, sample, inputs):
        """Register per-bin (data_sub, signal_MC) statistics, in events^2.

        These are linearized diagnostics from independent per-bin SR/SB solves;
        they do not describe non-Gaussian tails or an unprovided inter-bin fit.
        """
        if sample not in self.mc_hists or sample not in self.data_hists:
            raise ValueError("Joint statistics require source histograms for " + sample)
        data, mc = self.data_hists[sample], self.mc_hists[sample]
        n = mc.GetNbinsX()
        clean = copy.deepcopy(inputs)
        edges = np.asarray(clean["edges"], dtype=float)
        expected = np.array([mc.GetBinLowEdge(i) for i in range(1, n + 2)])
        data_edges = np.array([data.GetBinLowEdge(i) for i in range(1, n + 2)])
        if (edges.shape != (n + 1,) or data.GetNbinsX() != n
                or not np.allclose(edges, expected, rtol=0, atol=1e-9)
                or not np.allclose(edges, data_edges, rtol=0, atol=1e-9)):
            raise ValueError("Joint-stat bin edges do not match " + sample)
        for key in ("var_data", "var_mc", "cov_data_mc", "var_residual"):
            arr = np.asarray(clean[key], dtype=float)
            if arr.shape != (n,) or not np.all(np.isfinite(arr)):
                raise ValueError("Invalid joint-stat " + key + " for " + sample)
            if key != "cov_data_mc" and np.any(arr < 0):
                raise ValueError("Negative joint-stat variance for " + sample)
            clean[key] = arr.tolist()
        vd, vm, cross, residual = (
            np.asarray(clean[key]) for key in
            ("var_data", "var_mc", "cov_data_mc", "var_residual")
        )
        if not np.allclose(residual, vd + vm - 2 * cross, rtol=1e-7, atol=1e-8):
            raise ValueError("Joint-stat residual identity failed for " + sample)
        if np.any(cross**2 > vd * vm + 1e-7 * np.maximum(1., vd * vm)):
            raise ValueError("Non-positive-semidefinite joint statistics for " + sample)
        for hist, variance in ((data, vd), (mc, vm)):
            errors2 = np.array([hist.GetBinError(i)**2 for i in range(1, n + 1)])
            if not np.allclose(errors2, variance, rtol=1e-7, atol=1e-8):
                raise ValueError("Histogram marginal errors disagree with joint statistics: " + sample)
        clean["edges"] = edges.tolist()
        self.joint_stat_inputs[sample] = clean

    def WriteJointStatistics(self):
        payload = {"version": 1, "samples": self.joint_stat_inputs}
        ROOT.TObjString(json.dumps(payload, allow_nan=False)).Write(
            "joint_stat_inputs_json", ROOT.TObject.kOverwrite
        )

    def LoadJointStatistics(self, root_file):
        self.joint_stat_inputs = {}
        obj = root_file.Get("joint_stat_inputs_json")
        if not obj:
            print("WARNING: legacy stitched file has no joint data/MC statistical inputs; "
                  "electron data-prediction covariance is not available.")
            return
        payload = json.loads(str(obj.GetString().Data()))
        if payload.get("version") != 1 or not isinstance(payload.get("samples"), dict):
            raise ValueError("Unsupported joint-stat metadata")
        for sample, inputs in payload["samples"].items():
            self.AddJointStatistics(sample, inputs)
        print("Loaded joint statistical inputs:", sorted(self.joint_stat_inputs))

    def StatisticalResidualCovariance(self):
        """Propagate source statistics into the stitched residual with one Jacobian.

        Includes electron Cov(D_sub, M), ratio denominator derivatives, and the
        covariance of a ratio with a separately retained numerator (or denominator).
        Applied at the nominal CV, consistently with the fixed fit covariance.
        """
        size = self.mc_hist.GetNbinsX()
        derivatives, variances = {}, {}
        sample_bins = {}
        for sample in self.mc_hists:
            indices = GetSliceIndices(self.hist_config, "", [sample])
            if not indices:
                continue
            local = self.mc_hists[sample]
            kept = [i for i in range(1, local.GetNbinsX() + 1)
                    if local.GetBinContent(i) > minBinCont]
            if len(indices) != len(kept):
                raise ValueError("Cannot map statistical bins for " + sample)
            sample_bins[sample] = dict(zip(kept, indices))

        def add_source(side, sample, local_bin, row, derivative):
            hist = (self.data_hists if side == "data" else self.mc_hists)[sample]
            key = (side, sample, local_bin)
            if key not in derivatives:
                derivatives[key] = np.zeros(size)
                variance = float(hist.GetBinError(local_bin)**2)
                if not np.isfinite(variance) or variance < 0:
                    raise ValueError("Invalid marginal statistical variance: " + str(key))
                variances[key] = variance
            derivatives[key][row] += derivative

        for sample, mapping in sample_bins.items():
            if ratio_sources(sample) is not None:
                numerator, denominator = ratio_sources(sample)
                if numerator not in self.mc_hists or denominator not in self.mc_hists:
                    raise ValueError("Missing source histograms for " + sample)
                for i, row in mapping.items():
                    for side, sign, hists, stitched in (
                        ("data", 1., self.data_hists, self.data_hist),
                        ("mc", -1., self.mc_hists, self.mc_hist),
                    ):
                        hn, hd, hr = hists[numerator], hists[denominator], hists[sample]
                        for source in (hn, hd):
                            if (source.GetNbinsX() != hr.GetNbinsX()
                                    or not np.allclose(
                                        [source.GetBinLowEdge(i), source.GetBinLowEdge(i + 1)],
                                        [hr.GetBinLowEdge(i), hr.GetBinLowEdge(i + 1)],
                                        rtol=0, atol=1e-9)):
                                raise ValueError("Ratio source binning differs for " + sample)
                        n, d = hn.GetBinContent(i), hd.GetBinContent(i)
                        if d == 0 or not np.isfinite(n) or not np.isfinite(d):
                            raise ValueError("Invalid ratio source in " + sample)
                        if not np.allclose(
                            [hr.GetBinContent(i), stitched.GetBinContent(row + 1)],
                            n / d, rtol=1e-8, atol=1e-10
                        ):
                            raise ValueError("Ratio CV/source mismatch for " + sample)
                        add_source(side, numerator, i, row, sign / d)
                        add_source(side, denominator, i, row, -sign * n / d**2)
            else:
                for i, row in mapping.items():
                    for side, sign, hists, stitched in (
                        ("data", 1., self.data_hists, self.data_hist),
                        ("mc", -1., self.mc_hists, self.mc_hist),
                    ):
                        if not np.isclose(hists[sample].GetBinContent(i),
                                          stitched.GetBinContent(row + 1),
                                          rtol=1e-8, atol=1e-10):
                            raise ValueError("Stitched statistical source mismatch for " + sample)
                        add_source(side, sample, i, row, sign)

        covered = np.zeros(size, dtype=bool)
        covariance = np.zeros((size, size))
        for key, derivative in derivatives.items():
            covariance += variances[key] * np.outer(derivative, derivative)
            covered |= derivative != 0
        if not np.all(covered):
            raise ValueError("Some stitched bins have no statistical source mapping")
        for sample, inputs in self.joint_stat_inputs.items():
            for i, cross in enumerate(inputs["cov_data_mc"], start=1):
                jd = derivatives.get(("data", sample, i))
                jm = derivatives.get(("mc", sample, i))
                if jd is not None and jm is not None:
                    covariance += cross * (np.outer(jd, jm) + np.outer(jm, jd))
        return covariance

    def SharedRatioStatCorrection(self):
        """Missing statistical cross terms for a ratio and its reused numerator.

        The ratio variance is already propagated by Divide. At the fixed CV,
        d(N/D)/dN = 1/D = R/N, with numerator and denominator counting
        statistics treated as independent.
        """
        size = self.mc_hist.GetNbinsX()
        correction = np.zeros((size, size))
        for ratio in self.mc_hists:
            pair = ratio_sources(ratio)
            if pair is None:
                continue
            beam = ratio
            muon = pair[0]
            if ratio not in self.mc_hists or muon not in self.mc_hists:
                continue
            pairs = []
            for name in (ratio, muon):
                local = self.mc_hists[name]
                kept = [i for i in range(1, local.GetNbinsX() + 1)
                        if local.GetBinContent(i) > minBinCont]
                global_bins = GetSliceIndices(self.hist_config, "", [name])
                if not global_bins:
                    pairs.append({})
                    continue
                if len(global_bins) != len(kept):
                    raise ValueError(f"Cannot match stitched and local bins for {name}")
                pairs.append(dict(zip(kept, global_bins)))
            rmap, nmap = pairs
            shared = sorted(rmap.keys() & nmap.keys())
            if not shared:
                continue
            for stitched, local_hists in ((self.data_hist, self.data_hists),
                                          (self.mc_hist, self.mc_hists)):
                stat = stitched.GetStatErrorMatrix()
                hr, hn = local_hists[ratio], local_hists[muon]
                for i in shared:
                    if not np.allclose([hr.GetBinLowEdge(i), hr.GetBinLowEdge(i + 1)],
                                       [hn.GetBinLowEdge(i), hn.GetBinLowEdge(i + 1)],
                                       rtol=0, atol=1e-9):
                        raise ValueError(f"Shared numerator bin edges differ for {beam} bin {i}")
                    a, b = rmap[i], nmap[i]
                    r, n = hr.GetBinContent(i), hn.GetBinContent(i)
                    if not np.allclose([r, n], [stitched.GetBinContent(a + 1),
                                               stitched.GetBinContent(b + 1)], rtol=1e-8, atol=1e-10):
                        raise ValueError(f"Shared numerator does not match stitched {beam} bin {i}")
                    variance = float(stat(b + 1, b + 1))
                    if variance == 0:
                        continue
                    if n == 0 or r == 0:
                        raise ValueError(f"Undefined ratio derivative for {beam} bin {i}")
                    expected = variance * r / n
                    stored = float(stat(a + 1, b + 1))
                    if np.isclose(stored, expected, rtol=1e-8, atol=1e-10):
                        continue
                    if not np.isclose(stored, 0, rtol=0, atol=1e-10):
                        raise ValueError(f"Unexpected existing ratio statistical covariance for {beam} bin {i}")
                    correction[a, b] += expected
                    correction[b, a] += expected
        return correction

    def SetCovarianceMatrices(self):
        if (
            type(self.mc_hist) == type(self.data_hist)
            and type(self.mc_hist) == type(self.pseudo_hist)
            and type(self.mc_hist) == PlotUtils.MnvH1D
        ):
            h_test = self.data_hist.Clone()
            h_test.Add(self.mc_hist, -1)

            # Full covariance from all error bands before any external replacement.
            covariance_raw = TMatrix_to_Numpy(
                h_test.GetTotalErrorMatrix(True, False, False)
            )[1:-1, 1:-1]

            # Global flux covariance, including:
            #   elastic-elastic
            #   elastic-other
            #   other-elastic
            #   other-other
            flux_covariance = TMatrix_to_Numpy(
                h_test.GetSysErrorMatrix("Flux")
            )[1:-1, 1:-1]

            # Remove the internally generated flux covariance.
            cov_sans_flux = covariance_raw - flux_covariance
            if self.joint_stat_inputs:
                # ROOT's D-M Add assumes independent marginal statistics. Replace
                # only that statistical component; keep every systematic band.
                independent_stat = TMatrix_to_Numpy(
                    h_test.GetStatErrorMatrix()
                )[1:-1, 1:-1]
                joint_stat = self.StatisticalResidualCovariance()
                cov_sans_flux += joint_stat - independent_stat
                print("Applied joint residual statistics (including ratio Jacobians):",
                      sorted(self.joint_stat_inputs))
            elif self.include_shared_ratio_stats:
                correction = self.SharedRatioStatCorrection()
                cov_sans_flux += correction
                if np.any(correction):
                    print("Restored shared numerator statistics for {} ratio/muon bin pairs.".format(
                        np.count_nonzero(np.triu(correction, k=1))
                    ))

            # -------------------------------------------------
            # External covariance treatment
            # -------------------------------------------------
            #
            # The published nu+e covariance is NON-FLUX covariance.
            #
            # Replace the corresponding block only in cov_sans_flux.
            # Do NOT replace the block in the full covariance, because
            # doing so would erase the elastic-elastic P8 flux covariance.
            #
            cov_sans_flux = self.ApplyExternalCovariances(
                cov_sans_flux,
                label="sans-flux covariance",
            )

            # Reconstruct the full covariance:
            #
            #   V_full = V_nonflux(corrected) + V_flux(global)
            #
            # This preserves the complete P8 flux covariance, including
            # correlations between nu+e and the other samples.
            covariance = cov_sans_flux + flux_covariance

            # -------------------------------------------------
            # Consistency diagnostic
            # -------------------------------------------------
            residual = covariance - cov_sans_flux - flux_covariance

            tolerance = 1e-8 + 16 * np.finfo(float).eps * (
                np.abs(covariance)
                + np.abs(cov_sans_flux)
                + np.abs(flux_covariance)
            )
            if (
                not np.all(np.isfinite(residual))
                or np.any(np.abs(residual) > tolerance)
            ):
                raise RuntimeError(
                    "Covariance decomposition failed: "
                    "max |full - sansFlux - flux| = {}".format(
                        np.max(np.abs(residual))
                    )
                )

            self.covariance = covariance
            self.covariance_sans_flux = cov_sans_flux

            self.inv_covariance = np.linalg.inv(covariance)
            self.inv_covariance_sans_flux = np.linalg.inv(cov_sans_flux)

        else:
            raise ValueError(
                "MC and Data histograms must be defined before "
                "setting inv_covariance matrix"
            )


    def GetInverseCovarianceMatrix(self,sansFlux=False):
        if sansFlux:
            return(np.copy(self.inv_covariance_sans_flux))
        else:
            return(np.copy(self.inv_covariance))

    def GetCovarianceMatrix(self,sansFlux=False):
        if sansFlux:
            return(np.copy(self.covariance_sans_flux))
        else:
            return(np.copy(self.covariance))

    def SetOscHistogram(self,hist):
        self.osc_hist = hist.Clone()

    def GetMCHistogram(self):
        return(self.mc_hist.Clone())

    def GetDataHistogram(self):
        return(self.data_hist.Clone())

    def GetPseudoHistogram(self):
        return(self.pseudo_hist.Clone())

    def GetOscillatedHistogram(self):
        if self.osc_hist is not None:
            return(self.osc_hist.Clone())
        else:
            raise ValueError("Oscillation histogram not set.")

    def GetFluxUniverses(self):
        return(np.copy(self.mc_flux_universes))

    def GetAMatrix(self):
        return(np.copy(self.A))

    def EmptyHist(self,h):
        h_ret = h.Clone()
        if type(h_ret) == ROOT.TH1D or type(h_ret) == PlotUtils.MnvH1D:
            for i in range(0,h.GetNbinsX()+1):
                h_ret.SetBinContent(i,0)
                h_ret.SetBinError(i,0)
                for name in h_ret.GetVertErrorBandNames():
                    h_ret.GetVertErrorBand(name).SetBinContent(i,0)
                    for univ in range(h_ret.GetVertErrorBand(name).GetNHists()):
                        h_ret.GetVertErrorBand(name).GetHist(univ).SetBinContent(i,0)
        elif type(h_ret) == ROOT.TH2D or type(h_ret) == PlotUtils.MnvH2D:
            for i in range(0,h.GetNbinsX()+1):
                for j in range(0,h.GetNbinsY()+1):
                    h_ret.SetBinContent(i,j,0)
                    h_ret.SetBinError(i,j,0)
                    for name in h_ret.GetVertErrorBandNames():
                        h_ret.GetVertErrorBand(name).SetBinContent(i,j,0)
                        for univ in range(h_ret.GetVertErrorBand(name).GetNHists()):
                            h_ret.GetVertErrorBand(name).GetHist(univ).SetBinContent(i,j,0)

        return(h_ret)

    def UnityHist(self,h):
        h_ret = h.Clone()
        for i in range(0,h.GetNbinsX()+1):
            h_ret.SetBinContent(i,1)
            h_ret.SetBinError(i,0)
            for name in h_ret.GetVertErrorBandNames():
                h_ret.GetVertErrorBand(name).SetBinContent(i,1)
                for univ in range(h_ret.GetVertErrorBand(name).GetNHists()):
                    h_ret.GetVertErrorBand(name).GetHist(univ).SetBinContent(i,1)
        return(h_ret)

    def AddHistograms(self,name,mc_hist,data_hist):
        if len(self.data_hists.keys()) > 0 and type(data_hist) != type(list(self.data_hists.values())[0]):
            raise ValueError("Cannot add {} to data histogram dictionary of {}".format(type(data_hist),type(list(self.data_hists.values())[0])))
        if len(self.mc_hists.keys()) > 0 and type(mc_hist) != type(list(self.mc_hists.values())[0]):
            raise ValueError("Cannot add {} to mc histogram dictionary of {}".format(type(mc_hist),type(list(self.mc_hists.values())[0])))

        self.data_hists[name] = data_hist.Clone()
        self.mc_hists[name] = mc_hist.Clone()

        if not self.dirty:
            beam = name[:4]
            pair = ratio_sources(name)
            electron_source = pair[1] if pair else beam+"nue_selection"
            muon_source = pair[0] if pair else beam+"numu_selection"
            # ----- Set Electron Neutrino Histograms ----- #
            if "nue_selection" in name:
                self.nue_hists[name] = mc_hist.Clone()
            elif "elastic" in name:
                if 'electron_'+name not in self.nueel_flavors.keys():
                    raise ValueError("{} has not been added to nueel flavor dictionary. Do this before AddingHistogram()".format('electron_'+name))
                self.nue_hists[name] = self.nueel_flavors['electron_'+name].Clone()
            elif "ratio" in name:
                if electron_source in self.nue_hists.keys():
                    self.nue_hists[name] = self.nue_hists[electron_source].Clone()
            else:
                self.nue_hists[name] = self.EmptyHist(mc_hist)

            # ----- Set Muon Neutrino Histograms ----- #
            if "numu_selection" in name or "imd" in name:
                self.numu_hists[name] = mc_hist.Clone()
            elif "elastic" in name:
                if 'muon_'+name not in self.nueel_flavors.keys():
                    raise ValueError("{} has not been added to nueel flavor dictionary. Do this before AddingHistogram()".format('muon_'+name))
                self.numu_hists[name] = self.nueel_flavors['muon_'+name].Clone()
            elif "ratio" in name:
                if muon_source in self.numu_hists.keys():
                    self.numu_hists[name] = self.numu_hists[muon_source].Clone()
            else:
                self.numu_hists[name] = self.EmptyHist(mc_hist)

            # ----- Set Flavor Swapped Neutrino Histograms ----- #
            if "nue_selection" in name:
                if name in self.swap_hists.keys():
                    self.swap_hists[name] = self.swap_hists[name]
            elif "ratio" in name:
                if electron_source in self.swap_hists.keys():
                    self.swap_hists[name] = self.swap_hists[electron_source].Clone()
            elif "elastic" in name:
                self.swap_hists[name] = self.nueel_flavors['muon_'+name].Clone()
            else:
                self.swap_hists[name] = self.EmptyHist(mc_hist)

            # ----- Set ID Histograms ----- #
            if "elastic" in name or "imd" in name:
                self.elastic_ids[name] = self.UnityHist(mc_hist)
            else:
                self.elastic_ids[name] = self.EmptyHist(mc_hist)
            if "ratio" in name:
                self.ratio_ids[name] = self.UnityHist(mc_hist)
            else:
                self.ratio_ids[name] = self.EmptyHist(mc_hist)
            if "fhc" in name:
                self.beam_ids[name] = self.UnityHist(mc_hist)
            else:
                self.beam_ids[name] = self.EmptyHist(mc_hist)

        self.UpdateKeys()
        self.is_processed = False

    def RemoveHistograms(self,name):
        if name not in list(self.data_hists.keys()):
            raise ValueError("{} not in data histogram dictionary".format(name))
        if name not in list(self.mc_hists.keys()):
            raise ValueError("{} not in mc histogram dictionary".format(name))

        self.stitchKeys.remove(name)

    def UpdateKeys(self):
        self.keys = list(self.mc_hists.keys())
        self.stitchKeys = self.keys.copy()
        if self.keys != list(self.data_hists.keys()):
            raise ValueError("MC dictionary incompatable with data dictionary")

        if not self.dirty:
            if self.keys != list(self.nue_hists.keys()):
                raise ValueError("MC dictionary incompatable with nue hists")
            if self.keys != list(self.numu_hists.keys()):
                raise ValueError("MC dictionary incompatable with numu hists")

    def CheckRatioFluxUniverses(self, beam, ratio_hist, numu_hist, nue_hist, bins_to_check=[1, 9, 10], universes_to_check=[0, 1, 2, 10]):
        print("\n===== CHECK RATIO FLUX UNIVERSES: {} =====".format(beam))

        if not ratio_hist.HasVertErrorBand("Flux"):
            print("ratio_hist has no Flux band")
            return
        if not numu_hist.HasVertErrorBand("Flux"):
            print("numu_hist has no Flux band")
            return
        if not nue_hist.HasVertErrorBand("Flux"):
            print("nue_hist has no Flux band")
            return

        ratio_band = ratio_hist.GetVertErrorBand("Flux")
        numu_band = numu_hist.GetVertErrorBand("Flux")
        nue_band = nue_hist.GetVertErrorBand("Flux")

        print("NHists ratio =", ratio_band.GetNHists())
        print("NHists numu  =", numu_band.GetNHists())
        print("NHists nue   =", nue_band.GetNHists())

        for b in bins_to_check:
            cv_ratio_hist = ratio_hist.GetBinContent(b)
            cv_numu = numu_hist.GetBinContent(b)
            cv_nue = nue_hist.GetBinContent(b)
            cv_ratio_manual = cv_numu / cv_nue if cv_nue != 0 else 0.0

            print("\nBin", b)
            print("  CV ratio hist   =", cv_ratio_hist)
            print("  CV numu/nue     =", cv_ratio_manual)
            print("  CV diff         =", cv_ratio_hist - cv_ratio_manual)

            for u in universes_to_check:
                if u >= ratio_band.GetNHists():
                    continue

                ru = ratio_band.GetHist(u).GetBinContent(b)
                mu = numu_band.GetHist(u).GetBinContent(b)
                eu = nue_band.GetHist(u).GetBinContent(b)
                manual = mu / eu if eu != 0 else 0.0

                print(
                    "  univ {:3d}: ratio_hist={:12.6g}  manual={:12.6g}  diff={:12.6g}  A={:12.6g}".format(
                        u,
                        ru,
                        manual,
                        ru - manual,
                        ru - cv_ratio_hist
                    )
                )

    def MakeRatio(self, beam, era="LE"):
        beam = beam.lower()
        if beam not in ("fhc", "rhc") or era.upper() not in ("LE", "ME"):
            raise ValueError("Invalid ratio beam or era")
        suffix = "_me" if era.upper() == "ME" else ""
        ratio_name = beam + "_ratio" + suffix
        numuname, elecname = ratio_sources(ratio_name)

        if numuname in self.keys and elecname in self.keys:
            for hists in (self.mc_hists, self.data_hists):
                n, d = hists[numuname], hists[elecname]
                ne = [n.GetBinLowEdge(i) for i in range(1, n.GetNbinsX()+2)]
                de = [d.GetBinLowEdge(i) for i in range(1, d.GetNbinsX()+2)]
                if len(ne) != len(de) or not np.allclose(ne, de, rtol=0, atol=1e-9):
                    raise ValueError("Ratio source energy binning differs: "+ratio_name)
            mc_clone = self.mc_hists[numuname].Clone()
            mc_clone.Divide(mc_clone, self.mc_hists[elecname])

            data_clone = self.data_hists[numuname].Clone()
            data_clone.Divide(data_clone, self.data_hists[elecname])

            self.CheckRatioFluxUniverses(
                beam,
                mc_clone,
                self.mc_hists[numuname],
                self.mc_hists[elecname],
                bins_to_check=[i for i in (1, 9, 10) if i <= mc_clone.GetNbinsX()],
                universes_to_check=[0, 1, 2, 10]
            )

            self.AddHistograms(ratio_name, mc_clone, data_clone)

            if numuname in self.numu_templates:
                self.AddTemplates(
                    ratio_name,
                    numu=self.numu_templates[numuname].Clone(),
                    nue=self.nue_templates[elecname].Clone(),
                    swap=self.swap_templates[elecname].Clone()
                )

                self.titles[ratio_name] = "%s CC #nu_{#mu}/#nu_{e} Ratio" % (
                    (era.upper()+" "+beam.upper())
                )

        else:
            print("WARNING: cannot make {} ratio.".format(beam))
            print("  missing numu sample?", numuname not in self.keys)
            print("  missing nue sample? ", elecname not in self.keys)

        self.CleanErrorBands()

    def Copy(self):
        return(copy.deepcopy(self))

    def ApplyExclusion(self,exclude):
        for h in self.keys:
            if "fhc" in exclude:
                if "fhc" in h and "selection" in h:
                    self.RemoveHistograms(h)
            if "rhc" in exclude:
                if "rhc" in h and "selection" in h:
                    self.RemoveHistograms(h)
            if "numu" in exclude and "numu" in h:
                self.RemoveHistograms(h)
            if "nue" in exclude and "nue" in h:
                self.RemoveHistograms(h)
            if "elastic" in exclude and "elastic" in h:
                self.RemoveHistograms(h)
            if "imd" in exclude:
                self.RemoveHistograms(h)

    def CleanErrorBands(self,names=[]):
        self.LateralToVertical()
        self.SeparateBeamAngle()
        self.SyncErrorBands()

        for errname in names:
            for h in self.keys:
                if errname in self.data_hists[h].GetVertErrorBandNames():
                    self.data_hists[h].PopVertErrorBand(errname)
                if errname in self.mc_hists[h].GetVertErrorBandNames():
                    self.mc_hists[h].PopVertErrorBand(errname)
                if errname in self.nue_hists[h].GetVertErrorBandNames():
                    self.nue_hists[h].PopVertErrorBand(errname)
                if errname in self.numu_hists[h].GetVertErrorBandNames():
                    self.numu_hists[h].PopVertErrorBand(errname)
                if errname in self.swap_hists[h].GetVertErrorBandNames():
                    self.swap_hists[h].PopVertErrorBand(errname)

        # Share ElectronScale variations only within the same era, and only
        # when those data bands exist. Published measurement histograms carry
        # their uncertainties through external covariance matrices instead.
        for fhc_name, rhc_name in (
            ("fhc_elastic", "rhc_elastic"),
            ("fhc_elastic_me", "rhc_elastic_me"),
        ):
            if fhc_name not in self.keys or rhc_name not in self.keys:
                continue
            h_fix, h_temp = self.data_hists[fhc_name], self.data_hists[rhc_name]
            if any("ElectronScale" not in [str(x) for x in h.GetVertErrorBandNames()]
                   for h in (h_fix, h_temp)):
                continue
            source = h_temp.GetVertErrorBand("ElectronScale")
            target = h_fix.GetVertErrorBand("ElectronScale")
            if (source.GetNHists() != target.GetNHists()
                    or h_fix.GetNbinsX() != h_temp.GetNbinsX()):
                raise RuntimeError("Incompatible elastic ElectronScale bands")
            for i in range(h_fix.GetNbinsX() + 2):
                denominator = h_temp.GetBinContent(i) or 1.0
                for universe in range(source.GetNHists()):
                    ratio = source.GetHist(universe).GetBinContent(i) / denominator
                    target.GetHist(universe).SetBinContent(
                        i, h_fix.GetBinContent(i) * ratio
                    )

    def SeparateBeamAngle(self):
        def separate(hist):
            if "beam_angle" in hist.GetVertErrorBandNames():
                univ_hist = hist.GetVertErrorBand("beam_angle").GetHists()
                hist.PopVertErrorBand("beam_angle")

                if "BeamAngleX" not in hist.GetVertErrorBandNames():
                    xuniv_hist = univ_hist[:2]
                    hist.AddVertErrorBand("BeamAngleX",xuniv_hist)
                if "BeamAngleY" not in hist.GetVertErrorBandNames():
                    yuniv_hist = univ_hist[2:]
                    hist.AddVertErrorBand("BeamAngleY",yuniv_hist)

        for h in self.keys:
            separate(self.data_hists[h])
            separate(self.mc_hists[h])
            if not self.dirty:
                separate(self.nue_hists[h])
                separate(self.numu_hists[h])
                separate(self.swap_hists[h])

    def LateralToVertical(self):
        def lateral(hist):
            for name in hist.GetLatErrorBandNames():
                universe_hists = hist.GetLatErrorBand(name).GetHists()
                hist.PopLatErrorBand(name)
                if name not in hist.GetVertErrorBandNames(): 
                    hist.AddVertErrorBand(name,universe_hists)

        for h in self.keys:
            lateral(self.data_hists[h])
            lateral(self.mc_hists[h])
            if not self.dirty:
                lateral(self.nue_hists[h])
                lateral(self.numu_hists[h])
                lateral(self.swap_hists[h])

    def TranslateBins(self):
        histogram_config = {}
        n_bins_new = 0

        for h in self.stitchKeys:
            histogram_config[h] = {"start" : n_bins_new}
            for i in range(1,self.mc_hists[h].GetNbinsX()+1): # skip under and overflow bins
                if self.mc_hists[h].GetBinContent(i) > minBinCont:
                    #print(h,i,self.mc_hists[h].GetBinLowEdge(i),self.mc_hists[h].GetBinLowEdge(i)+self.mc_hists[h].GetBinWidth(i))
                    n_bins_new+=1
                    bin_width = self.mc_hists[h].GetBinWidth(i)
                    if "elastic" in h:
                        bin_norm = 2
                    else:
                        bin_norm = self.mc_hists[h].GetBinWidth(i)

                    bin_center = self.mc_hists[h].GetBinCenter(i)
                    self.bin_dictionary[n_bins_new] = {"sample":h,"bin":i}

            histogram_config[h]["end"] = n_bins_new-1

        with open("HIST_CONFIG.json","w") as file:
            json.dump(histogram_config,file,indent=4)

        return(n_bins_new)




    def GetCommonLEBinEdges(self):
        reference = None
        reference_name = None

        template_groups = [
            ("nue", self.nue_templates),
            ("numu", self.numu_templates),
            ("swap", self.swap_templates),
        ]

        for component_name, template_dict in template_groups:
            for sample_name, template in template_dict.items():
                if template is None:
                    continue

                # Unstitched templates use:
                # x = L/E
                # y = reconstructed bin.
                xaxis = template.GetXaxis()
                nbins = template.GetNbinsX()

                edges = [
                    float(xaxis.GetBinLowEdge(i))
                    for i in range(1, nbins + 1)
                ]
                edges.append(float(xaxis.GetBinUpEdge(nbins)))

                edges = np.asarray(edges, dtype=float)

                if reference is None:
                    reference = edges
                    reference_name = "{}:{}".format(
                        component_name,
                        sample_name,
                    )
                    continue

                if len(edges) != len(reference) or not np.allclose(
                    edges,
                    reference,
                    rtol=0.0,
                    atol=1e-12,
                ):
                    raise RuntimeError(
                        "Inconsistent L/E template axes: {} differs from {}".format(
                            "{}:{}".format(component_name, sample_name),
                            reference_name,
                        )
                    )

        if reference is None:
            raise RuntimeError("No L/E templates were found")

        return reference




    def Stitch(self):
        # ----- Create empty ROOT histograms to fill with stitched content ----- #
        n_bins_new = self.TranslateBins()

        self.mc_hist   = ROOT.TH1D(self.name+"_mc",self.name+"_mc",n_bins_new,0,n_bins_new)
        self.data_hist = ROOT.TH1D(self.name+"_data",self.name+"_data",n_bins_new,0,n_bins_new)
        self.pseudo_hist = ROOT.TH1D(self.name+"_pseudo",self.name+"_pseudo",n_bins_new,0,n_bins_new)
        
        self.nue_hist = ROOT.TH1D(self.name+"_nue",self.name+"_nue",n_bins_new,0,n_bins_new)
        self.numu_hist = ROOT.TH1D(self.name+"_numu",self.name+"_numu",n_bins_new,0,n_bins_new)
        self.swap_hist = ROOT.TH1D(self.name+"_swap",self.name+"_swap",n_bins_new,0,n_bins_new)

        self.beam_id = ROOT.TH1D(self.name+"_beamID",self.name+"_beamID",n_bins_new,0,n_bins_new)
        self.elastic_id = ROOT.TH1D(self.name+"_nueelID",self.name+"_nueelID",n_bins_new,0,n_bins_new)
        self.ratio_id = ROOT.TH1D(self.name+"_ratioID",self.name+"_ratioID",n_bins_new,0,n_bins_new)

        # self.nue_template  = ROOT.TH2D(self.name+"_nue_template",self.name+"_nue_template",n_bins_new,0,n_bins_new,34,0,0.495)
        # self.numu_template  = ROOT.TH2D(self.name+"_numu_template",self.name+"_numu_template",n_bins_new,0,n_bins_new,34,0,0.495)
        # self.swap_template  = ROOT.TH2D(self.name+"_swap_template",self.name+"_swap_template",n_bins_new,0,n_bins_new,34,0,0.495)
        le_edges = self.GetCommonLEBinEdges()
        le_edges_root = array("d", le_edges.tolist())
        n_le_bins = len(le_edges) - 1

        self.nue_template = ROOT.TH2D(
            self.name + "_nue_template",
            self.name + "_nue_template",
            n_bins_new,
            0,
            n_bins_new,
            n_le_bins,
            le_edges_root,
        )

        self.numu_template = ROOT.TH2D(
            self.name + "_numu_template",
            self.name + "_numu_template",
            n_bins_new,
            0,
            n_bins_new,
            n_le_bins,
            le_edges_root,
        )

        self.swap_template = ROOT.TH2D(
            self.name + "_swap_template",
            self.name + "_swap_template",
            n_bins_new,
            0,
            n_bins_new,
            n_le_bins,
            le_edges_root,
        )


        # ----- Combine samples to one histogram ----- #
        print("Filling CV content in stitched histogram...")
        self.StitchThis()   # combine 1D histograms
        if len(list(self.nue_templates.keys())) > 0:
            self.StitchThis2D() # combine 2D templates

        if len(list(self.preservation_hist_container.keys())) > 0:
            # Construct one empty stitched hist for each plot name in preservation hists
            for plotName in self.preservation_hist_container.keys():
                histDict = self.preservation_hist_container[plotName]
                self.preservation_hists[plotName] = {}
                for sample in histDict.keys():
                    refKey = list(histDict[sample].keys())[0]
                    refHist = histDict[sample][refKey]
                    if type(refHist) == PlotUtils.MnvH2D:
                        nBinsY = refHist.GetNbinsY()
                        yLow = refHist.GetYaxis().GetBinLowEdge(1)
                        yUp = refHist.GetYaxis().GetBinLowEdge(nBinsY + 1)
                        stitched_hist = ROOT.TH2D(plotName,plotName,n_bins_new,0,n_bins_new,nBinsY,yLow,yUp)
                        for pdg in ["numu","nue","anumu","anue"]:
                            self.preservation_hists[plotName][pdg] = stitched_hist.Clone()
                        break
                    elif type(refHist) == PlotUtils.MnvH1D:
                        stitched_hist = ROOT.TH1D(plotName,plotName,n_bins_new,0,n_bins_new)
                        for pdg in ["numu","nue","anumu","anue"]:
                            self.preservation_hists[plotName][pdg] = stitched_hist.Clone()
                        break

            self.StitchPreservationHists() # combine histograms used for data preservation

        # ----- Do some errorband cleaning ----- #
        if not self.is_processed:
            print("Processing error systematics...")
            self.SeparateBeamAngle() # make beam angle systematics consistent across samples
            self.LateralToVertical() # convert lateral errorbands (deprecated) from old samples to vertical
            self.SyncErrorBands()  # make sure all samples have the same errorbands, reduce flux universes to 100
            self.is_processed = True

        # ----- Convert ROOT.TH1 to PlotUtils.Mnv1D and fill errorbands ----- #
        self.mc_hist = PlotUtils.MnvH1D(self.mc_hist)
        self.data_hist = PlotUtils.MnvH1D(self.data_hist)
        self.pseudo_hist = PlotUtils.MnvH1D(self.pseudo_hist)

        self.nue_hist = PlotUtils.MnvH1D(self.nue_hist)
        self.numu_hist = PlotUtils.MnvH1D(self.numu_hist)
        self.swap_hist = PlotUtils.MnvH1D(self.swap_hist)

        print("Filling error bands in stitched histogram...")
        self.mc_hist.AddMissingErrorBandsAndFillWithCV(self.mc_hists[self.stitchKeys[0]])
        self.data_hist.AddMissingErrorBandsAndFillWithCV(self.mc_hists[self.stitchKeys[0]])
        self.pseudo_hist.AddMissingErrorBandsAndFillWithCV(self.mc_hists[self.stitchKeys[0]])

        self.nue_hist.AddMissingErrorBandsAndFillWithCV(self.mc_hists[self.stitchKeys[0]])
        self.numu_hist.AddMissingErrorBandsAndFillWithCV(self.mc_hists[self.stitchKeys[0]])
        self.swap_hist.AddMissingErrorBandsAndFillWithCV(self.mc_hists[self.stitchKeys[0]])

        self.FillErrorBandsFromDict()
        self.SetCovarianceMatrices()
        self.SetAMatrix()

        self.SetPlottingStyle()
        if getattr(AnalysisConfig, "debug", False):
            self.DebugPlots()
        # if AnalysisConfig.debug:
        #     self.DebugPlots()

    def Write(self,filename):
        print("Writing histograms to {}...".format(filename))
        f = ROOT.TFile(filename,"RECREATE")
        if self.sample_metadata is not None:
            metadata = copy.deepcopy(self.sample_metadata)
            metadata["keys"] = list(self.keys)
            metadata["stitch_keys"] = list(self.stitchKeys)
            metadata["titles"] = dict(self.titles)
            ROOT.TObjString(json.dumps(metadata, allow_nan=False)).Write("stitch_samples_json")
        self.mc_hist.Write()
        self.data_hist.Write()
        self.pseudo_hist.Write()

        self.nue_hist.Write()
        self.numu_hist.Write()
        self.swap_hist.Write()

        self.beam_id.Write()
        self.ratio_id.Write()
        self.elastic_id.Write()

        self.nue_template.Write()
        self.numu_template.Write()
        self.swap_template.Write()

        for h in self.mc_hists:
            self.data_hists[h].SetName("data_"+h)
            self.mc_hists[h].SetName("mc_"+h)

            self.data_hists[h].Write()
            self.mc_hists[h].Write()

        for h in self.keys:
            self.nue_hists[h].SetName("nue_"+h)
            self.numu_hists[h].SetName("numu_"+h)
            self.swap_hists[h].SetName("swap_"+h)
            self.nue_templates[h].SetName("nue_temp_"+h)
            self.numu_templates[h].SetName("numu_temp_"+h)
            self.swap_templates[h].SetName("swap_temp_"+h)

            self.nue_hists[h].Write()
            self.numu_hists[h].Write()
            self.swap_hists[h].Write()
            self.nue_templates[h].Write()
            self.numu_templates[h].Write()
            self.swap_templates[h].Write()

        for name, cov in self.external_covariances.items():
            cov.Write("{}_paper_covariance_matrix".format(name), ROOT.TObject.kOverwrite)

        self.WriteJointStatistics()
        self.WriteElasticFluxModels()

        f.Close()

    # def Load(self,filename):
    #     f = ROOT.TFile.Open(filename)

    #     name = "sample"

    #     hist = f.Get(name+"_mc")
    #     self.SetMCHistogram(hist)

    #     hist = f.Get(name+"_data")
    #     self.SetDataHistogram(hist)

    #     self.pseudo_hist = f.Get(name+"_pseudo")
        
    #     self.nue_hist = f.Get(name+"_nue")
    #     self.numu_hist = f.Get(name+"_numu")
    #     self.swap_hist = f.Get(name+"_swap")

    #     self.beam_id = f.Get(name+"_beamID")
    #     self.elastic_id = f.Get(name+"_nueelID")
    #     self.ratio_id = f.Get(name+"_ratioID")

    #     self.nue_template   = f.Get(name+"_nue_template")
    #     self.numu_template  = f.Get(name+"_numu_template")
    #     self.swap_template  = f.Get(name+"_swap_template")

    #     for h in self.keys:
    #         self.data_hists[h] = f.Get("data_"+h)
    #         self.mc_hists[h] = f.Get("mc_"+h)
    #         if type(self.data_hists[h]) != PlotUtils.MnvH1D:
    #             del self.data_hists[h]
    #             del self.mc_hists[h]

    #         self.nue_hists[h] = f.Get("nue_"+h)
    #         self.numu_hists[h] = f.Get("numu_"+h)
    #         self.swap_hists[h] = f.Get("swap_"+h)
    #         self.nue_templates[h] = f.Get("nue_temp_"+h)
    #         self.numu_templates[h] = f.Get("numu_temp_"+h)
    #         self.swap_templates[h] = f.Get("swap_temp_"+h)

    #     test_hist = f.Get("mc_fhc_ratio")
    #     if type(test_hist) == PlotUtils.MnvH1D:
    #         self.mc_hists["fhc_ratio"] = test_hist
    #         self.mc_hists["rhc_ratio"] = f.Get("mc_rhc_ratio")
    #         self.data_hists["fhc_ratio"] = f.Get("data_fhc_ratio")
    #         self.data_hists["rhc_ratio"] = f.Get("data_rhc_ratio")
    #         self.keys.extend(["fhc_ratio","rhc_ratio"])
    #         self.stitchKeys = self.keys.copy()
    #         self.titles["fhc_ratio"] = "FHC Ratio"
    #         self.titles["rhc_ratio"] = "RHC Ratio"

    #     f.Close()

    #     for h1 in self.nue_hists:
    #         self.nue_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hist)
    #         self.numu_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hist)
    #         self.swap_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hist)
    #         self.data_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hist)
    #         self.nue_hists[h1].AddMissingErrorBandsAndFillWithCV(self.data_hist)
    #         self.numu_hists[h1].AddMissingErrorBandsAndFillWithCV(self.data_hist)
    #         self.swap_hists[h1].AddMissingErrorBandsAndFillWithCV(self.data_hist)
    #         self.data_hists[h1].AddMissingErrorBandsAndFillWithCV(self.data_hist)

    #     self.SetCovarianceMatrices()
    def Load(self, filename):
        f = ROOT.TFile.Open(filename)

        if not f or f.IsZombie():
            raise RuntimeError("Could not open stitched file: {}".format(filename))

        name = "sample"

        hist = f.Get(name + "_mc")
        if not hist or type(hist) != PlotUtils.MnvH1D:
            raise RuntimeError("Could not load {}_mc as MnvH1D".format(name))
        self.SetMCHistogram(hist)

        hist = f.Get(name + "_data")
        if not hist or type(hist) != PlotUtils.MnvH1D:
            raise RuntimeError("Could not load {}_data as MnvH1D".format(name))
        self.SetDataHistogram(hist)

        self.pseudo_hist = f.Get(name + "_pseudo")

        self.nue_hist = f.Get(name + "_nue")
        self.numu_hist = f.Get(name + "_numu")
        self.swap_hist = f.Get(name + "_swap")

        self.beam_id = f.Get(name + "_beamID")
        self.elastic_id = f.Get(name + "_nueelID")
        self.ratio_id = f.Get(name + "_ratioID")

        self.nue_template = f.Get(name + "_nue_template")
        self.numu_template = f.Get(name + "_numu_template")
        self.swap_template = f.Get(name + "_swap_template")

        metadata_obj = f.Get("stitch_samples_json")
        self.sample_metadata = None
        if metadata_obj:
            metadata = json.loads(str(metadata_obj.GetString().Data()))
            if metadata.get("version") != 1 or not isinstance(metadata.get("keys"), list):
                raise ValueError("Invalid generalized stitching metadata")
            keys, active = metadata["keys"], metadata.get("stitch_keys")
            if (not keys or not all(isinstance(k, str) for k in keys)
                    or len(set(keys)) != len(keys) or not isinstance(active, list)
                    or not active or not all(isinstance(k, str) for k in active)
                    or len(set(active)) != len(active) or not set(active).issubset(keys)):
                raise ValueError("Invalid generalized sample list/order")
            n_flux = metadata.get("n_flux_universes")
            if type(n_flux) is not int or n_flux <= 0:
                raise ValueError("Invalid generalized Flux universe count")
            self.SetNFluxUniverses(n_flux)
            self.sample_metadata = metadata
            self.keys = list(keys)
            self.titles.update(metadata.get("titles", {}))

        # Only load sample keys that actually exist in the ROOT file.
        loaded_keys = []

        for h in self.keys:
            data_h = f.Get("data_" + h)
            mc_h = f.Get("mc_" + h)

            if type(data_h) != PlotUtils.MnvH1D or type(mc_h) != PlotUtils.MnvH1D:
                # print("Skipping missing/non-MnvH1D sample:", h)
                continue

            self.data_hists[h] = data_h
            self.mc_hists[h] = mc_h

            nue_h = f.Get("nue_" + h)
            numu_h = f.Get("numu_" + h)
            swap_h = f.Get("swap_" + h)

            if self.sample_metadata is not None and any(
                type(hist) != PlotUtils.MnvH1D for hist in (nue_h, numu_h, swap_h)
            ):
                raise RuntimeError("Missing generalized sample components: "+h)

            if type(nue_h) != PlotUtils.MnvH1D:
                print("  WARNING: missing nue_{}; using empty hist".format(h))
                nue_h = self.EmptyHist(mc_h)

            if type(numu_h) != PlotUtils.MnvH1D:
                print("  WARNING: missing numu_{}; using empty hist".format(h))
                numu_h = self.EmptyHist(mc_h)

            if type(swap_h) != PlotUtils.MnvH1D:
                print("  WARNING: missing swap_{}; using empty hist".format(h))
                swap_h = self.EmptyHist(mc_h)

            self.nue_hists[h] = nue_h
            self.numu_hists[h] = numu_h
            self.swap_hists[h] = swap_h

            self.nue_templates[h] = f.Get("nue_temp_" + h)
            self.numu_templates[h] = f.Get("numu_temp_" + h)
            self.swap_templates[h] = f.Get("swap_temp_" + h)

            if self.sample_metadata is not None and any(
                not mapping[h] for mapping in (self.nue_templates, self.numu_templates, self.swap_templates)
            ):
                raise RuntimeError("Missing generalized sample templates: "+h)
            loaded_keys.append(h)

        self.keys = loaded_keys
        self.stitchKeys = loaded_keys.copy()

        for ratio_name in ([] if self.sample_metadata is not None else ["fhc_ratio", "rhc_ratio"]):
            mc_ratio = f.Get("mc_" + ratio_name)
            data_ratio = f.Get("data_" + ratio_name)

            if (
                type(mc_ratio) != PlotUtils.MnvH1D
                or type(data_ratio) != PlotUtils.MnvH1D
            ):
                continue

            self.mc_hists[ratio_name] = mc_ratio
            self.data_hists[ratio_name] = data_ratio

            # Flavor components used by OscillateSubHistogram().
            nue_h = f.Get("nue_" + ratio_name)
            numu_h = f.Get("numu_" + ratio_name)
            swap_h = f.Get("swap_" + ratio_name)

            if self.sample_metadata is not None and any(
                type(hist) != PlotUtils.MnvH1D for hist in (nue_h, numu_h, swap_h)
            ):
                raise RuntimeError("Missing generalized sample components: "+h)

            if type(nue_h) != PlotUtils.MnvH1D:
                raise RuntimeError(
                    "Missing nue_{} in stitched file".format(ratio_name)
                )

            if type(numu_h) != PlotUtils.MnvH1D:
                raise RuntimeError(
                    "Missing numu_{} in stitched file".format(ratio_name)
                )

            if type(swap_h) != PlotUtils.MnvH1D:
                raise RuntimeError(
                    "Missing swap_{} in stitched file".format(ratio_name)
                )

            self.nue_hists[ratio_name] = nue_h
            self.numu_hists[ratio_name] = numu_h
            self.swap_hists[ratio_name] = swap_h

            # L/E templates used to recompute the oscillated ratio.
            nue_temp = f.Get("nue_temp_" + ratio_name)
            numu_temp = f.Get("numu_temp_" + ratio_name)
            swap_temp = f.Get("swap_temp_" + ratio_name)

            if not nue_temp:
                raise RuntimeError(
                    "Missing nue_temp_{} in stitched file".format(ratio_name)
                )

            if not numu_temp:
                raise RuntimeError(
                    "Missing numu_temp_{} in stitched file".format(ratio_name)
                )

            if not swap_temp:
                raise RuntimeError(
                    "Missing swap_temp_{} in stitched file".format(ratio_name)
                )

            self.nue_templates[ratio_name] = nue_temp
            self.numu_templates[ratio_name] = numu_temp
            self.swap_templates[ratio_name] = swap_temp

            self.keys.append(ratio_name)

            self.titles[ratio_name] = "{} Ratio".format(
                ratio_name[:3].upper()
            )

        self.stitchKeys = self.keys.copy()

        # print("Loaded stitched samples:")
        # for h in self.keys:
        #     print("  ", h)

        if self.sample_metadata is not None:
            expected_keys = self.sample_metadata["keys"]
            if set(self.keys) != set(expected_keys):
                raise RuntimeError("Generalized stitched file is missing configured samples")
            self.stitchKeys = list(self.sample_metadata["stitch_keys"])
            if not set(self.stitchKeys).issubset(self.keys):
                raise RuntimeError("Invalid saved stitched order")

        self.LoadExternalCovariances(f)
        self.LoadJointStatistics(f)
        self.LoadElasticFluxModels(f)
        # Keep loaded objects valid independently of ROOT's directory policy.
        for attribute in ("pseudo_hist", "nue_hist", "numu_hist", "swap_hist",
                          "beam_id", "elastic_id", "ratio_id", "nue_template",
                          "numu_template", "swap_template"):
            hist = getattr(self, attribute, None)
            if hist:
                hist.SetDirectory(0)
        for mapping in (self.data_hists, self.mc_hists, self.nue_hists,
                        self.numu_hists, self.swap_hists, self.nue_templates,
                        self.numu_templates, self.swap_templates):
            for hist in mapping.values():
                if hist:
                    hist.SetDirectory(0)
        f.Close()

        for h1 in self.keys:
            if h1 not in self.nue_hists:
                continue

            self.nue_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hist)
            self.numu_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hist)
            self.swap_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hist)
            self.data_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hist)

            self.nue_hists[h1].AddMissingErrorBandsAndFillWithCV(self.data_hist)
            self.numu_hists[h1].AddMissingErrorBandsAndFillWithCV(self.data_hist)
            self.swap_hists[h1].AddMissingErrorBandsAndFillWithCV(self.data_hist)
            self.data_hists[h1].AddMissingErrorBandsAndFillWithCV(self.data_hist)

        self.SetCovarianceMatrices()


    def SetPlottingStyle(self):
        MNVPLOTTER = PlotUtils.MnvPlotter()

        for i,name in enumerate(self.data_hists):
            self.data_hists[name].SetLineColor(ROOT.kBlack)
            self.data_hists[name].SetMarkerStyle(20)
            self.data_hists[name].SetMarkerSize(1)
            self.data_hists[name].SetTitle(self.titles[name])
            self.data_hists[name].SetTitleFont(62)
            self.data_hists[name].SetTitleSize(0.06)
            MNVPLOTTER.ApplyAxisStyle(self.data_hists[name])
            self.data_hists[name].GetXaxis().SetNdivisions(510) #5 minor divisions between 9 major divisions.  I'm trying to match a specific paper here.

            if "elastic" in name:
                self.data_hists[name].GetXaxis().SetTitle("Electron Energy [ GeV ]")
                self.data_hists[name].GetYaxis().SetTitle("NEvents / 2 GeV")
            elif "imd" in name:
                self.data_hists[name].GetXaxis().SetTitle("Muon Energy [ GeV ]")
                self.data_hists[name].GetYaxis().SetTitle("NEvents / GeV")
            else:
                self.data_hists[name].GetXaxis().SetTitle("Neutrino Energy Estimator [ GeV ]")
                self.data_hists[name].GetYaxis().SetTitle("NEvents / GeV")

            self.mc_hists[name].SetLineColor(ROOT.kRed)
            self.mc_hists[name].SetLineWidth(2)
            self.mc_hists[name].SetMarkerStyle(0)
            self.mc_hists[name].SetLineStyle(1)
            self.mc_hists[name].SetTitle(self.titles[name])
            MNVPLOTTER.ApplyAxisStyle(self.mc_hists[name])
            self.mc_hists[name].GetXaxis().SetNdivisions(510) #5 minor divisions between 9 major divisions.  I'm trying to match a specific paper here.

            if "elastic" in name:
                self.mc_hists[name].GetXaxis().SetTitle("Electron Energy [ GeV ]")
                self.mc_hists[name].GetYaxis().SetTitle("NEvents / 2 GeV")
            elif "imd" in name:
                self.mc_hists[name].GetXaxis().SetTitle("Muon Energy [ GeV ]")
                self.mc_hists[name].GetYaxis().SetTitle("NEvents / GeV")
            else:
                self.mc_hists[name].GetXaxis().SetTitle("Neutrino Energy Estimator [ GeV ]")
                self.mc_hists[name].GetYaxis().SetTitle("NEvents / GeV")

        for i,name in enumerate(self.mc_hists):
            self.mc_hists[name].SetLineColor(ROOT.kRed)
            self.mc_hists[name].SetLineWidth(2)
            self.mc_hists[name].SetMarkerStyle(0)
            self.mc_hists[name].SetLineStyle(1)
            self.mc_hists[name].SetTitle(self.titles[name])
            MNVPLOTTER.ApplyAxisStyle(self.mc_hists[name])
            self.mc_hists[name].GetXaxis().SetNdivisions(510) #5 minor divisions between 9 major divisions.  I'm trying to match a specific paper here.
            
            if "elastic" in name:
                self.mc_hists[name].GetXaxis().SetTitle("Electron Energy [ GeV ]")
                self.mc_hists[name].GetYaxis().SetTitle("NEvents / 2 GeV")
            elif "imd" in name:
                self.mc_hists[name].GetXaxis().SetTitle("Muon Energy [ GeV ]")
                self.mc_hists[name].GetYaxis().SetTitle("NEvents / GeV")
            else:
                self.mc_hists[name].GetXaxis().SetTitle("Neutrino Energy Estimator [ GeV ]")
                self.mc_hists[name].GetYaxis().SetTitle("NEvents / GeV")

            self.data_hists[name].SetLineColor(ROOT.kBlack)
            self.data_hists[name].SetMarkerStyle(20)
            self.data_hists[name].SetMarkerSize(1)
            self.data_hists[name].SetTitle(self.titles[name])
            MNVPLOTTER.ApplyAxisStyle(self.data_hists[name])
            self.data_hists[name].GetXaxis().SetNdivisions(510) #5 minor divisions between 9 major divisions.  I'm trying to match a specific paper here.

            if "elastic" in name:
                self.data_hists[name].GetXaxis().SetTitle("Electron Energy [ GeV ]")
                self.data_hists[name].GetYaxis().SetTitle("NEvents / 2 GeV")
            elif "imd" in name:
                self.data_hists[name].GetXaxis().SetTitle("Muon Energy [ GeV ]")
                self.data_hists[name].GetYaxis().SetTitle("NEvents / GeV")
            else:
                self.data_hists[name].GetXaxis().SetTitle("Neutrino Energy Estimator [ GeV ]")
                self.data_hists[name].GetYaxis().SetTitle("NEvents / GeV")

        if type(self.mc_hist) == PlotUtils.MnvH1D:
            self.mc_hist.SetLineColor(ROOT.kRed)
            self.mc_hist.SetLineWidth(2)
            self.mc_hist.SetMarkerStyle(0)
            self.mc_hist.SetLineStyle(1)
            self.mc_hist.GetXaxis().SetTitle("Bin Number")
            self.mc_hist.GetYaxis().SetTitle("Entries")
            MNVPLOTTER.ApplyAxisStyle(self.mc_hist)
            self.mc_hist.GetXaxis().SetNdivisions(510) #5 minor divisions between 9 major divisions.  I'm trying to match a specific paper here.

        if type(self.osc_hist) == PlotUtils.MnvH1D:
            self.osc_hist.SetLineColor(ROOT.kBlue)
            self.osc_hist.SetLineWidth(2)
            self.osc_hist.SetMarkerStyle(0)
            self.osc_hist.SetLineStyle(1)
            self.osc_hist.GetXaxis().SetTitle("Bin number")
            self.osc_hist.GetYaxis().SetTitle("Entries")
            MNVPLOTTER.ApplyAxisStyle(self.osc_hist)
            self.osc_hist.GetXaxis().SetNdivisions(510) #5 minor divisions between 9 major divisions.  I'm trying to match a specific paper here.

        if type(self.data_hist) == PlotUtils.MnvH1D:
            self.data_hist.SetMarkerStyle(20)
            self.data_hist.SetMarkerSize(1)
            self.data_hist.SetMarkerColor(ROOT.kBlack)
            self.data_hist.SetLineColor(ROOT.kBlack)
            self.data_hist.GetXaxis().SetTitle("Bin number")
            self.data_hist.GetYaxis().SetTitle("Entries")
            MNVPLOTTER.ApplyAxisStyle(self.data_hist)
            self.data_hist.GetXaxis().SetNdivisions(510) #5 minor divisions between 9 major divisions.  I'm trying to match a specific paper here.

    # def StitchThis2D(self):
    #     for i in range(1, self.mc_hist.GetNbinsX()+1):
    #         h = self.bin_dictionary[i]['sample']
    #         sample_i = self.bin_dictionary[i]['bin']

    #         h_nue = self.nue_templates[h].Clone()
    #         h_numu = self.numu_templates[h].Clone()
    #         h_swap = self.swap_templates[h].Clone()

    #         # ----- nu_e sample L/E templates ----- #
    #         colInt = 0

    #         # Get integrated column content to normalize
    #         for c in range(1,h_nue.GetNbinsX()+1):
    #             if isinstance(h_nue,ROOT.TH1D):
    #                 colInt+=h_nue.GetBinContent(c)
    #             else:
    #                 colInt+=h_nue.GetBinContent(c,sample_i)

    #         # Set each bin in stiched histogram with fractional column content
    #         for c in range(1,h_nue.GetNbinsX()+1):
    #             if isinstance(h_nue,ROOT.TH1D):
    #                 bin_c = h_nue.GetBinContent(c)
    #             else:
    #                 bin_c = h_nue.GetBinContent(c,sample_i)
    #             self.nue_template.SetBinContent(i, c, bin_c/colInt if colInt > 0 else 0)

    #         # ----- nu_mu sample L/E templates ----- #
    #         colInt = 0

    #         # Get integrated column content to normalize
    #         for c in range(1,h_numu.GetNbinsX()+1):
    #             if isinstance(h_numu,ROOT.TH1D):
    #                 colInt+=h_numu.GetBinContent(c)
    #             else:
    #                 colInt+=h_numu.GetBinContent(c,sample_i)

    #         # Set each bin in stiched histogram with fractional column content
    #         for c in range(1,h_numu.GetNbinsX()+1):
    #             if isinstance(h_numu,ROOT.TH1D):
    #                 bin_c = h_numu.GetBinContent(c)
    #             else:
    #                 bin_c = h_numu.GetBinContent(c,sample_i)
    #             self.numu_template.SetBinContent(i, c, bin_c/colInt if colInt > 0 else 0)

    #         # ----- nu_mu->nu_e sample L/E templates ----- #
    #         colInt = 0

    #         # Get integrated column content to normalize
    #         for c in range(1,h_swap.GetNbinsX()+1):
    #             if isinstance(h_swap,ROOT.TH1D):
    #                 colInt+=h_swap.GetBinContent(c)
    #             else:
    #                 colInt+=h_swap.GetBinContent(c,sample_i)

    #         # Set each bin in stiched histogram with fractional column content
    #         for c in range(1,h_swap.GetNbinsX()+1):
    #             if isinstance(h_swap,ROOT.TH1D):
    #                 bin_c = h_swap.GetBinContent(c)
    #             else:
    #                 bin_c = h_swap.GetBinContent(c,sample_i)
    #             self.swap_template.SetBinContent(i, c, bin_c/colInt if colInt > 0 else 0)
    def StitchThis2D(self):
        def copy_normalized_slice(
            source,
            destination,
            stitched_bin,
            source_reco_bin,
            label,
            sample_name,
        ):
            if source is None:
                raise RuntimeError(
                    "Missing {} template for {}".format(
                        label,
                        sample_name,
                    )
                )

            if source.InheritsFrom("TH2"):
                if source_reco_bin < 1 or source_reco_bin > source.GetNbinsY():
                    raise RuntimeError(
                        "{} reconstructed bin {} is outside template y range "
                        "1..{} for {}".format(
                            label,
                            source_reco_bin,
                            source.GetNbinsY(),
                            sample_name,
                        )
                    )

                n_le_bins = source.GetNbinsX()

                if n_le_bins != destination.GetNbinsY():
                    raise RuntimeError(
                        "{} L/E bin count mismatch for {}: source={}, stitched={}".format(
                            label,
                            sample_name,
                            n_le_bins,
                            destination.GetNbinsY(),
                        )
                    )

                contents = np.asarray(
                    [
                        source.GetBinContent(le_bin, source_reco_bin)
                        for le_bin in range(1, n_le_bins + 1)
                    ],
                    dtype=float,
                )

            elif source.InheritsFrom("TH1"):
                n_le_bins = source.GetNbinsX()

                if n_le_bins != destination.GetNbinsY():
                    raise RuntimeError(
                        "{} 1D L/E bin count mismatch for {}: source={}, stitched={}".format(
                            label,
                            sample_name,
                            n_le_bins,
                            destination.GetNbinsY(),
                        )
                    )

                contents = np.asarray(
                    [
                        source.GetBinContent(le_bin)
                        for le_bin in range(1, n_le_bins + 1)
                    ],
                    dtype=float,
                )

            else:
                raise TypeError(
                    "Unsupported {} template type for {}: {}".format(
                        label,
                        sample_name,
                        type(source),
                    )
                )

            if not np.all(np.isfinite(contents)):
                raise RuntimeError(
                    "Nonfinite {} template content for {}, reco bin {}".format(
                        label,
                        sample_name,
                        source_reco_bin,
                    )
                )

            if np.any(contents < 0):
                raise RuntimeError(
                    "Negative {} template content for {}, reco bin {}".format(
                        label,
                        sample_name,
                        source_reco_bin,
                    )
                )

            normalization = float(np.sum(contents))

            if normalization <= 0:
                # An empty physical component is allowed.
                for le_bin in range(1, destination.GetNbinsY() + 1):
                    destination.SetBinContent(
                        stitched_bin,
                        le_bin,
                        0.0,
                    )
                return

            fractions = contents / normalization

            for le_bin, value in enumerate(fractions, start=1):
                destination.SetBinContent(
                    stitched_bin,
                    le_bin,
                    float(value),
                )

            check = sum(
                destination.GetBinContent(stitched_bin, le_bin)
                for le_bin in range(1, destination.GetNbinsY() + 1)
            )

            if abs(check - 1.0) > 1e-10:
                raise RuntimeError(
                    "{} stitched-template normalization failed for {}, "
                    "stitched bin {}: sum={}".format(
                        label,
                        sample_name,
                        stitched_bin,
                        check,
                    )
                )

        for stitched_bin in range(1, self.mc_hist.GetNbinsX() + 1):
            sample_name = self.bin_dictionary[stitched_bin]["sample"]
            source_reco_bin = self.bin_dictionary[stitched_bin]["bin"]

            copy_normalized_slice(
                self.nue_templates[sample_name],
                self.nue_template,
                stitched_bin,
                source_reco_bin,
                "nue",
                sample_name,
            )

            copy_normalized_slice(
                self.numu_templates[sample_name],
                self.numu_template,
                stitched_bin,
                source_reco_bin,
                "numu",
                sample_name,
            )

            copy_normalized_slice(
                self.swap_templates[sample_name],
                self.swap_template,
                stitched_bin,
                source_reco_bin,
                "swap",
                sample_name,
            )



    def RemoveSystematics(self, exclude):
        for name in self.mc_hist.GetVertErrorBandNames():
            if name in list(ERROR_GROUPS_CONFIG[exclude.upper()].values())[0]:
                print("removing {} from systematics".format(name))
                self.mc_hist.PopVertErrorBand(name)
                self.data_hist.PopVertErrorBand(name)
                self.pseudo_hist.PopVertErrorBand(name)
                for h in self.stitchKeys:
                    self.mc_hists[h].PopVertErrorBand(name)
                    self.data_hists[h].PopVertErrorBand(name)
                    if h in self.nue_hists:
                        self.nue_hists[h].PopVertErrorBand(name)
                        self.numu_hists[h].PopVertErrorBand(name)
                        self.swap_hists[h].PopVertErrorBand(name)
        self.SetCovarianceMatrices()
        self.SetAMatrix()

    def StitchThis(self):
        for i in range(1,self.mc_hist.GetNbinsX()+1):
            h = self.bin_dictionary[i]['sample']
            sample_i = self.bin_dictionary[i]['bin']

            h_mc = self.mc_hists[h].Clone()
            h_data = self.data_hists[h].Clone()


            # ----- do MC stitching ----- #
            bin_mc = h_mc.GetBinContent(sample_i)
            err_mc = h_mc.GetBinError(sample_i)

            self.mc_hist.SetBinContent(i,bin_mc)
            self.pseudo_hist.SetBinContent(i,bin_mc)
            
            self.mc_hist.SetBinError(i,err_mc)
            self.pseudo_hist.SetBinError(i,err_mc)

            # # no statistical error on elastic scattering special production
            # if 'elastic' in h or 'imd' in h:# or "nue" in h:
            #     self.mc_hists[h].SetBinError(sample_i,0)
            #     self.mc_hist.SetBinError(i,0)
            #     self.nue_hist.SetBinError(i,0)
            #     self.numu_hist.SetBinError(i,0)

            # ----- do data stitching ----- #
            bin_data = h_data.GetBinContent(sample_i)
            err_data = h_data.GetBinError(sample_i)

            self.data_hist.SetBinContent(i,bin_data)
            self.data_hist.SetBinError(i,err_data)

            # ----- do other stitching ----- #
            if not self.dirty:
                self.nue_hist.SetBinContent(i,self.nue_hists[h].GetBinContent(sample_i))
                self.numu_hist.SetBinContent(i,self.numu_hists[h].GetBinContent(sample_i))
                self.swap_hist.SetBinContent(i,self.swap_hists[h].GetBinContent(sample_i))

                self.nue_hist.SetBinError(i,self.nue_hists[h].GetBinError(sample_i))
                self.numu_hist.SetBinError(i,self.numu_hists[h].GetBinError(sample_i))
                self.swap_hist.SetBinError(i,self.swap_hists[h].GetBinError(sample_i))

                self.beam_id.SetBinContent(i,self.beam_ids[h].GetBinContent(sample_i))
                self.ratio_id.SetBinContent(i,self.ratio_ids[h].GetBinContent(sample_i))
                self.elastic_id.SetBinContent(i,self.elastic_ids[h].GetBinContent(sample_i))

                self.beam_id.SetBinError(i,self.beam_ids[h].GetBinError(sample_i))
                self.ratio_id.SetBinError(i,self.ratio_ids[h].GetBinError(sample_i))
                self.elastic_id.SetBinError(i,self.elastic_ids[h].GetBinError(sample_i))

    def StitchPreservationHists(self):
        # preservation_hist_container["plot name"] = { "fhc_numu_selection": {"numu" : hist, ...}, ...}
        # preservation_hists = {"plot name": {"numu" : hist1,
        #                                     "nue"  : hist2,
        #                                     "anumu": hist3,
        #                                     "anue" : hist4 }, ...}
        for plotName in self.preservation_hists.keys():
            for pdgKey in self.preservation_hists[plotName].keys():
                stitched_hist = self.preservation_hists[plotName][pdgKey]
                histDict = self.preservation_hist_container[plotName]
                for i in range(1,stitched_hist.GetNbinsX()+1):
                    h = self.bin_dictionary[i]['sample']
                    sample_i = self.bin_dictionary[i]['bin'] 

                    emptyHist = False
                    if h in histDict.keys() and pdgKey in histDict[h].keys():
                        hist = histDict[h][pdgKey]
                    elif 'ratio' in h:
                        beam = h[:3]
                        flavor = pdgKey.replace("a","")
                        newH = beam+"_"+flavor+"_selection"
                        if (newH in histDict.keys() and pdgKey in histDict[newH].keys()):
                            hist = histDict[newH][pdgKey]
                        else:
                            hist = self.EmptyHist(self.mc_hists[h])
                            emptyHist = True
                    else:
                        hist = self.EmptyHist(self.mc_hists[h])
                        emptyHist = True

                    # ----- do stitching ----- #
                    if type(stitched_hist) == ROOT.TH2D:
                        for j in range(1,hist.GetNbinsY()+1):
                            if emptyHist:
                                stitched_hist.SetBinContent(i,j,0)
                            else:
                                bin_mc = hist.GetBinContent(sample_i,j)
                                stitched_hist.SetBinContent(i,j,bin_mc)
                    elif type(stitched_hist) == ROOT.TH1D:
                        bin_mc = hist.GetBinContent(sample_i)
                        stitched_hist.SetBinContent(i,bin_mc)    

            
    def FillErrorBandsFromDict(self):
        for i in range(1,self.mc_hist.GetNbinsX()+1):
            h = self.bin_dictionary[i]['sample']
            sample_i = self.bin_dictionary[i]['bin']
            #print("filling bin {} in stitched histogram with bin {} from {}".format(i,sample_i,h))
            h_mc = self.mc_hists[h]
            h_data = self.data_hists[h]

            if not self.is_processed:
                raise ValueError("Histograms have not been synced")

            errorband_names_vert = h_mc.GetVertErrorBandNames()
            for error_band in errorband_names_vert:
                self.mc_hist.GetVertErrorBand(error_band).SetUseSpreadError(h_mc.GetVertErrorBand(error_band).GetUseSpreadError())
                self.pseudo_hist.GetVertErrorBand(error_band).SetUseSpreadError(h_mc.GetVertErrorBand(error_band).GetUseSpreadError())
                self.data_hist.GetVertErrorBand(error_band).SetUseSpreadError(h_data.GetVertErrorBand(error_band).GetUseSpreadError())

                self.nue_hist.GetVertErrorBand(error_band).SetUseSpreadError(h_mc.GetVertErrorBand(error_band).GetUseSpreadError())
                self.numu_hist.GetVertErrorBand(error_band).SetUseSpreadError(h_mc.GetVertErrorBand(error_band).GetUseSpreadError())
                self.swap_hist.GetVertErrorBand(error_band).SetUseSpreadError(h_mc.GetVertErrorBand(error_band).GetUseSpreadError())

                n_univ = h_mc.GetVertErrorBand(error_band).GetNHists()
                if not self.mc_hist.HasVertErrorBand(error_band) and h_mc.HasVertErrorBand(error_band):
                    raise ValueError("MC histograms were not properly synchronized")
                if not self.data_hist.HasVertErrorBand(error_band) and h_data.HasVertErrorBand(error_band):
                    raise ValueError("Data histograms were not properly synchronized")

                for universe in range(0, n_univ):
                    bin_mc = h_mc.GetBinContent(sample_i)
                    bin_data = h_data.GetBinContent(sample_i)

                    sys_mc = h_mc.GetVertErrorBand(error_band).GetHist(universe).GetBinContent(sample_i)
                    sys_data = h_data.GetVertErrorBand(error_band).GetHist(universe).GetBinContent(sample_i)

                    if not self.dirty:
                        sys_nue = self.nue_hists[h].GetVertErrorBand(error_band).GetHist(universe).GetBinContent(sample_i)
                        sys_numu = self.numu_hists[h].GetVertErrorBand(error_band).GetHist(universe).GetBinContent(sample_i)
                        sys_swap = self.swap_hists[h].GetVertErrorBand(error_band).GetHist(universe).GetBinContent(sample_i)

                    ratio = sys_data/bin_data if bin_data != 0 else 0
                    sys_pseudo = bin_mc*ratio

                    self.mc_hist.GetVertErrorBand(error_band).GetHist(universe).SetBinContent(i,sys_mc)
                    self.data_hist.GetVertErrorBand(error_band).GetHist(universe).SetBinContent(i,sys_data)
                    self.pseudo_hist.GetVertErrorBand(error_band).GetHist(universe).SetBinContent(i,sys_pseudo)

                    if not self.dirty:
                        self.nue_hist.GetVertErrorBand(error_band).GetHist(universe).SetBinContent(i,sys_nue)
                        self.numu_hist.GetVertErrorBand(error_band).GetHist(universe).SetBinContent(i,sys_numu)
                        self.swap_hist.GetVertErrorBand(error_band).GetHist(universe).SetBinContent(i,sys_swap)

    def SyncErrorBands(self,rename_bands=True):
        if len(self.mc_hists) > 0:
            if rename_bands:
                for h in self.keys:
                    self.RenameBands(self.data_hists[h])
                    self.RenameBands(self.mc_hists[h])
                    self.RenameBands(self.nue_hists[h])
                    self.RenameBands(self.numu_hists[h])
                    self.RenameBands(self.swap_hists[h])
            for h1 in self.keys:
                # A JSON setup may contain only one sample. Synchronize its
                # own data/components even when no second sample exists.
                self.mc_hists[h1].AddMissingErrorBandsAndFillWithCV(self.data_hists[h1])
                self.data_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hists[h1])
                if not self.dirty:
                    for components in (self.nue_hists, self.numu_hists, self.swap_hists):
                        components[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hists[h1])
                for h2 in self.keys:
                    if h1 != h2:
                        self.mc_hists[h1].AddMissingErrorBandsAndFillWithCV(self.data_hists[h1])
                        self.mc_hists[h1].AddMissingErrorBandsAndFillWithCV(self.data_hists[h2])
                        self.mc_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hists[h2])
                        self.data_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hists[h1])
                        if not self.dirty:
                            self.nue_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hists[h1])
                            self.numu_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hists[h1])
                            self.swap_hists[h1].AddMissingErrorBandsAndFillWithCV(self.mc_hists[h1])

                self.FillOutFlux(self.mc_hists[h1])
                self.FillOutFlux(self.data_hists[h1])
                if not self.dirty:
                    self.FillOutFlux(self.nue_hists[h1])
                    self.FillOutFlux(self.numu_hists[h1])
                    self.FillOutFlux(self.swap_hists[h1])

        if type(self.mc_hist) == PlotUtils.MnvH1D:
            if type(self.mc_hist) == type(self.data_hist) and type(self.mc_hist) == type(self.pseudo_hist):
                self.mc_hist.AddMissingErrorBandsAndFillWithCV(self.data_hist)
                self.data_hist.AddMissingErrorBandsAndFillWithCV(self.mc_hist)
                self.pseudo_hist.AddMissingErrorBandsAndFillWithCV(self.data_hist)
                self.data_hist.AddMissingErrorBandsAndFillWithCV(self.pseudo_hist)
                self.mc_hist.AddMissingErrorBandsAndFillWithCV(self.data_hist)
            else:
                raise ValueError("Histograms are not all set when trying to sync error bands")

    def FillOutFlux(self,h):
        name = "Flux"
        if h.GetVertErrorBand(name).GetNHists() > self.n_flux_universes:
            self.ShortFlux(h)
        elif h.GetVertErrorBand(name).GetNHists() < self.n_flux_universes:
            self.LongFlux(h)

    def ShortFlux(self,h):
        name = "Flux"
        h_hists = h.GetVertErrorBand(name).GetHists()
        h_hists = [h_hists[i] for i in range(self.n_flux_universes)]
        useSpread = h.GetVertErrorBand(name).GetUseSpreadError()
        errband = h.GetVertErrorBand(name)
        h.PopVertErrorBand(name)
        h.AddVertErrorBand(name,h_hists)
        h.GetVertErrorBand(name).SetUseSpreadError(useSpread)
        for i in range(h.GetNbinsX()+1):
            h.GetVertErrorBand(name).SetBinContent(i,errband.GetBinContent(i))


    def LongFlux(self,h):
        name = "Flux"
        cvClone = h.GetCVHistoWithStatError()
        h_hists = h.GetVertErrorBand(name).GetHists()
        h_hists = [h_hists[i] for i in range(h.GetVertErrorBand(name).GetNHists())]
        h_hists.extend([cvClone.Clone() for i in range(self.n_flux_universes-h.GetVertErrorBand(name).GetNHists())])
        useSpread = h.GetVertErrorBand(name).GetUseSpreadError()
        errband = h.GetVertErrorBand(name)
        h.PopVertErrorBand(name)
        h.AddVertErrorBand(name,h_hists)
        h.GetVertErrorBand(name).SetUseSpreadError(useSpread)
        for i in range(h.GetNbinsX()+1):
            h.GetVertErrorBand(name).SetBinContent(i,errband.GetBinContent(i))

    def ReweightCV(self,histogram,fluxSolution,cv=None,mc=None):
        if cv is None:
            cv = np.array(histogram)[1:-1]
        
        band = histogram.GetVertErrorBand("Flux")
        nhists = band.GetNHists()
        universes = np.array([np.array(band.GetHist(l))[1:-1] for l in range(nhists)])
        cv_table = np.array([cv for l in range(len(universes))])
        A = universes - cv_table

        if mc is None:
            mc = cv

        new_cv = mc + fluxSolution @ A

        weights = histogram.GetCVHistoWithStatError()
        for j in range(1,weights.GetNbinsX()+1):
            weight = weights.GetBinContent(j) / new_cv[j-1] if new_cv[j-1] != 0 else weights.GetBinContent(j)
            weights.SetBinContent(j,weight)
            weights.SetBinError(j,0)

        histogram.DivideSingle(histogram,weights)
        return(weights)

    def RenameBands(self,hist):
        for name in hist.GetVertErrorBandNames():
            if str(name) in errorbandDict.keys():
                universes = hist.GetVertErrorBand(name).GetHists()
                useSpread = hist.GetVertErrorBand(name).GetUseSpreadError()
                hist.AddVertErrorBand(errorbandDict[str(name)],universes)
                hist.GetVertErrorBand(errorbandDict[str(name)]).SetUseSpreadError(useSpread)
                for i in range(hist.GetNbinsX()+1):
                    hist.GetVertErrorBand(errorbandDict[str(name)]).SetBinContent(i,hist.GetVertErrorBand(name).GetBinContent(i))
                hist.PopVertErrorBand(name)

    def ReweightFluxToCV(self,name):
        def reweight(name,hist):
            weights = np.loadtxt(name)
            cv = np.array(hist.GetCVHistoWithError())[1:-1]
            summed_dev = np.zeros(cv.shape)
            for i in range(0,100):
                weight = weights[i]
                flux_univ = np.array(hist.GetVertErrorBand("Flux").GetHist(i))[1:-1]
                dev = flux_univ - cv
                dev*= weight
                summed_dev+=dev

            for i in range(hist.GetNbinsX()):
                hist.SetBinContent(i,hist.GetBinContent(i)+summed_dev[i])

            hist.PopVertErrorBand("Flux")

        reweight(name,self.mc_hist)
        reweight(name,self.data_hist)

    def WriteCSVs(self):
        dataprint = np.array(self.data_hist)[1:-1] # store MC bin contents excluding over/underflow bins
        mcprint = np.array(self.mc_hist)[1:-1]
        
        np.savetxt("csvs/mc_cv.csv",mcprint,delimiter=',')
        np.savetxt("csvs/data_cv.csv",dataprint,delimiter=',')
        np.savetxt("csvs/ryan_Cov.csv",self.covariance,delimiter=',')
        np.savetxt("csvs/ryan_CovSansFlux.csv",self.covariance_sans_flux,delimiter=',')
        np.savetxt("csvs/ryan_InvCov.csv",self.inv_covariance,delimiter=',')
        np.savetxt("csvs/ryan_InvCovSansFlux.csv",self.inv_covariance_sans_flux,delimiter=',')
        np.savetxt("csvs/ryan_Amatrix.csv",self.A,delimiter=',')
        print("Finished writing CV files")
        for plotName in self.preservation_hists.keys():
            for pdgKey in self.preservation_hists[plotName].keys():
                hist = self.preservation_hists[plotName][pdgKey]
                x_bins = hist.GetNbinsX()
                y_bins = hist.GetNbinsY()
                bins = np.zeros((x_bins,y_bins))
                for y_bin in range(y_bins):
                    for x_bin in range(x_bins): 
                        bins[x_bin,y_bin] = hist.GetBinContent(x_bin + 1,y_bin + 1)

                fileExt = plotName.replace(" ","_")
                fileExt = fileExt.replace("/","_")
                fileExt+= "_"+pdgKey
                filename = "csvs/"+fileExt+".csv"
                np.savetxt(filename,bins,delimiter=',')

                c1 = ROOT.TCanvas()
                option = "hist"
                if type(hist) == ROOT.TH2D:
                    option = "colz"
                hist.Draw()
                c1.Print("plots/debug_{}.png".format(fileExt))

        print("Finished writing Preservation files")

    def GetSampleGrid(self,fluxSolution,ratio=False):
        if ratio:
            columns = ["elastic","imd","numu_selection","ratio"]
        else:
            columns = ["elastic","imd","numu_selection","nue_selection"]

        rows = ["fhc","rhc"]

        mc_hists = []
        mc_errs = []
        data_hists = []
        ticks = []

        for column in columns:
            row_mc_hists = []
            row_mc_errs = []
            row_data_hists = []
            row_ticks = []

            for row in rows:
                histKey = row+"_"+column
                h_mc = self.mc_hists[histKey].Clone()
                h_data = self.data_hists[histKey].Clone()

                mc = np.array(h_mc)[1:-1]
                band = h_mc.GetVertErrorBand("Flux")
                nhists = band.GetNHists()
                universes = np.array([np.array(band.GetHist(i))[1:-1] for i in range(nhists)])
                cv_table = np.array([mc for i in range(len(universes))])
                A = universes - cv_table

                new_cv = mc + fluxSolution @ A
                weights = h_mc.GetCVHistoWithStatError()
                for i in range(1,weights.GetNbinsX()+1):
                    weight = weights.GetBinContent(i) / new_cv[i-1] if new_cv[i-1] != 0 else weights.GetBinContent(i)
                    weights.SetBinContent(i,weight)
                    weights.SetBinError(i,0)

                h_mc.DivideSingle(h_mc,weights)
                h_mc.PopVertErrorBand("Flux")
                h_mc.AddMissingErrorBandsAndFillWithCV(h_data)

                mc_temp = self.mc_hists[histKey].Clone()
                weights = self.ReweightCV(mc_temp,fluxSolution=fluxSolution)
                mc_temp.PopVertErrorBand("Flux")

                mc_errs_temp = mc_temp.GetCVHistoWithError()
                data_temp = self.data_hists[histKey].Clone()

                if "elastic" in column:
                    mc_temp.Scale(2,"width")
                    mc_errs_temp.Scale(2,"width")
                    data_temp.Scale(2,"width")
                    ticks.append([0,5,10,15,20])
                elif "ratio" not in column:
                    mc_temp.Scale(1,"width")
                    mc_errs_temp.Scale(1,"width")
                    data_temp.Scale(1,"width")
                    if "imd" in column:
                        ticks.append([0,5,50])
                    else:
                        ticks.append([0,5,50,15,20])
                else:
                    ticks.append([0,5,10,15,20])

                row_mc_hists.append(mc_temp)
                row_mc_errs.append(mc_errs_temp)
                row_data_hists.append(data_temp)
                row_ticks.append(ticks)

                if row == "fhc":
                    mc_temp.GetYaxis().SetTitle("#nu-mode    Events/GeV")
                else:
                    mc_temp.GetYaxis().SetTitle("#bar{#nu}-mode    Events/GeV")

                newTitle = mc_temp.GetTitle()
                newTitle = newTitle[4:]
                mc_temp.SetTitle(newTitle)

            mc_hists.append(row_mc_hists)
            mc_errs.append(row_mc_errs)
            data_hists.append(row_data_hists)
            ticks.append(row_ticks)

        return(mc_hists,mc_errs,data_hists,ticks)

    def PlotStitchedHistogram(self,fluxSolution,plotName="sample",chi2=0,penalty=0):
        margin = .12
        bottomFraction = .2
        MNVPLOTTER = PlotUtils.MnvPlotter()
        MNVPLOTTER.draw_normalized_to_bin_width=False
        MNVPLOTTER.error_summary_group_map.clear();
        for k,v in CONSOLIDATED_ERROR_GROUPS.items():
            vec = ROOT.vector("std::string")()
            for vs in v :
                vec.push_back(vs)
            MNVPLOTTER.error_summary_group_map[k]= vec

        h_mc = self.mc_hist.Clone()
        h_data = self.data_hist.Clone()
           
        mc_hists,mc_errs,data_hists,ticks = self.GetSampleGrid(fluxSolution,ratio=False)
        canvas = plot_side_by_side(mc_hists,mc_errs,data_hists,narrow_pads=[1,4],chi2=chi2,penalty=penalty,cName="c1")
        canvas.Print("plots/sample_{}.png".format(plotName))
        err_canvas = plot_errs_side_by_side(mc_hists,[1,4],0.5,MNVPLOTTER,"c2")
        err_canvas.Print("plots/sample_{}_errors.png".format(plotName))

        mc_hists,mc_errs,data_hists,ticks = self.GetSampleGrid(fluxSolution,ratio=True)
        canvas = plot_side_by_side(mc_hists,mc_errs,data_hists,narrow_pads=[1,4],chi2=chi2,penalty=penalty,cName="c3")
        canvas.Print("plots/ratio_{}.png".format(plotName))
        err_canvas = plot_errs_side_by_side(mc_hists,[1,4],0.5,MNVPLOTTER,"c4")
        err_canvas.Print("plots/ratio_{}_errors.png".format(plotName))

    def DebugPlots(self,name=""):
        c1 = ROOT.TCanvas()
        dirname = 'plots/'
        self.nue_hist.Draw("hist")
        c1.Print(dirname+"nue_hist"+name+".png")
        self.numu_hist.Draw("hist")
        c1.Print(dirname+"numu_hist"+name+".png")
        self.swap_hist.Draw("hist")
        c1.Print(dirname+"swap_hist"+name+".png")
        self.beam_id.Draw("hist")
        c1.Print(dirname+"beam_id"+name+".png")
        self.ratio_id.Draw("hist")
        c1.Print(dirname+"ratio_id"+name+".png")
        self.elastic_id.Draw("hist")
        c1.Print(dirname+"elastic_id"+name+".png")
        self.nue_template.Draw("colz")
        c1.Print(dirname+"nue_template"+name+".png")
        self.numu_template.Draw("colz")
        c1.Print(dirname+"numu_template"+name+".png")
        self.swap_template.Draw("colz")
        c1.Print(dirname+"swap_template"+name+".png")

        for plot in self.preservation_hists.keys():
            for pdg in self.preservation_hists[plot].keys():
                hist = self.preservation_hists[plot][pdg]
                if type(hist) == ROOT.TH2D:
                    option = "colz"
                else:
                    option = "hist"

                c1 = ROOT.TCanvas()
                hist.Draw(option)
                c1.Print(dirname+plot.replace("/","")+"_"+pdg+".png")

        MNVPLOTTER = PlotUtils.MnvPlotter()
        MNVPLOTTER.axis_maximum = 1
        MNVPLOTTER.error_summary_group_map.clear();
        for k,v in CONSOLIDATED_ERROR_GROUPS.items():
            vec = ROOT.vector("std::string")()
            for vs in v :
                vec.push_back(vs)
            MNVPLOTTER.error_summary_group_map[k]= vec

        MNVPLOTTER.DrawErrorSummary(self.data_hist,"TR",True,True,0)
        c1.Print(dirname+"data_errsummary.png")
        MNVPLOTTER.DrawErrorSummary(self.mc_hist,"TR",True,True,0)
        c1.Print(dirname+"mc_errsummary.png")

        for key in self.mc_hists:
            MNVPLOTTER.DrawErrorSummary(self.mc_hists[key],"TR",True,True,0)
            c1.Print(dirname+key+"mc_errsummary.png")
            MNVPLOTTER.DrawErrorSummary(self.data_hists[key],"TR",True,True,0)
            c1.Print(dirname+key+"data_errsummary.png")


    def OscillateHistogram(self,m,U_e4,U_mu4,U_tau4,fitPseudodata=False,fitFluxUniverses=False):
        # elastic_id is 1 only for the nueel samples
        # ratio_id is 1 only for the ratio samples
        # if 0 is False, if 1 is True
        hist_nue_energy = self.nue_hist.Clone()
        hist_numu_energy = self.numu_hist.Clone()
        hist_swap_energy = self.swap_hist.Clone()
        hist_nutau_id = self.elastic_id.Clone()
        hist_ratio_id = self.ratio_id.Clone()
        hist_inv_ratio_id = hist_ratio_id.Clone()

        InvertID(hist_inv_ratio_id)

        if fitPseudodata:
            hist = self.GetPseudoHistogram()
        else:
            hist = self.GetMCHistogram()

        nue_weights = hist.GetCVHistoWithStatError().Clone()
        numu_weights = hist.GetCVHistoWithStatError().Clone()
        nuenutau_weights = hist.GetCVHistoWithStatError().Clone()
        numunue_weights = hist.GetCVHistoWithStatError().Clone()
        numunutau_weights = hist.GetCVHistoWithStatError().Clone()

        for weight_hist in [
            nue_weights,
            numu_weights,
            nuenutau_weights,
            numunue_weights,
            numunutau_weights,
        ]:
            weight_hist.Reset()

        # for i in range(0,hist.GetNbinsX() + 1):
        for i in range(1,hist.GetNbinsX() + 1):
            nue_sin = sin_average(i,m,self.nue_template)
            numu_sin = sin_average(i,m,self.numu_template)
            swap_sin = sin_average(i,m,self.swap_template)

            P_ee = float(1 - 4*U_e4*(1-U_e4)*nue_sin)

            P_mue = float(4*(U_e4)*(U_mu4)*swap_sin)

            P_mumu = float(1 - 4*U_mu4*(1-U_mu4)*numu_sin)

            P_mutau = float(4*U_tau4*U_mu4*numu_sin)

            P_etau = float(4*U_e4*U_tau4*nue_sin)

            nue_weights.SetBinContent(i,P_ee)
            numu_weights.SetBinContent(i,P_mumu)
            nuenutau_weights.SetBinContent(i,P_etau)
            numunue_weights.SetBinContent(i,P_mue)
            numunutau_weights.SetBinContent(i,P_mutau)

            nue_weights.SetBinError(i,0)
            numu_weights.SetBinError(i,0)
            nuenutau_weights.SetBinError(i,0)
            numunue_weights.SetBinError(i,0)
            numunutau_weights.SetBinError(i,0)
            hist_ratio_id.SetBinError(i,0)
            hist_nutau_id.SetBinError(i,0)

        numu = hist_numu_energy.Clone()
        numu.MultiplySingle(numu,numu_weights)

        nue = hist_nue_energy.Clone()
        nue.MultiplySingle(nue,nue_weights)

        numunue = hist_swap_energy.Clone()
        numunue.MultiplySingle(numunue,numunue_weights)
        nue.Add(numunue)

        numunutau = hist_numu_energy.Clone()
        numunutau.MultiplySingle(numunutau,numunutau_weights)

        nuenutau  = hist_nue_energy.Clone()
        nuenutau.MultiplySingle(nuenutau,nuenutau_weights)
        nutau = numunutau.Clone()
        nutau.Add(nuenutau)
        nutau.MultiplySingle(nutau,hist_nutau_id)

        ratio = numu.Clone()
        ratio.Divide(ratio,nue)
        ratio.MultiplySingle(ratio,hist_ratio_id)

        nue.MultiplySingle(nue,hist_inv_ratio_id)
        numu.MultiplySingle(numu,hist_inv_ratio_id)

        osc = numu.Clone()
        osc.Add(nue)
        osc.Add(ratio)
        if nutau.Integral() > 0:
            osc.Add(nutau)

        self.ApplyElasticFluxOscillation(osc, m, U_e4, U_mu4, U_tau4)
        self.SetOscHistogram(osc)


    def OscillateSubHistogram(self,name,m,U_e4,U_mu4,U_tau4):
        if name in self.elastic_flux_models:
            return self.OscillateElasticFluxSubHistogram(name, m, U_e4, U_mu4, U_tau4)
        # elastic_id is 1 only for the nueel samples
        # ratio_id is 1 only for the ratio samples
        # if 0 is False, if 1 is True
        hist_nueTemp = self.nue_templates[name]
        hist_numuTemp = self.numu_templates[name]
        hist_swapTemp = self.swap_templates[name]

        hist_nue_energy = self.nue_hists[name].Clone()
        hist_numu_energy = self.numu_hists[name].Clone()
        hist_swap_energy = self.swap_hists[name].Clone()

        hist = self.nue_hists[name].Clone()

        nue_weights = hist.GetCVHistoWithStatError().Clone()
        numu_weights = hist.GetCVHistoWithStatError().Clone()
        nuenutau_weights = hist.GetCVHistoWithStatError().Clone()
        numunue_weights = hist.GetCVHistoWithStatError().Clone()
        numunutau_weights = hist.GetCVHistoWithStatError().Clone()

        for weight_hist in [
            nue_weights,
            numu_weights,
            nuenutau_weights,
            numunue_weights,
            numunutau_weights,
        ]:
            weight_hist.Reset()

        # for i in range(0,hist.GetNbinsX() + 1):
        for i in range(1,hist.GetNbinsX() + 1):
            nue_sin = sin_average(i,m,hist_nueTemp,False)
            numu_sin = sin_average(i,m,hist_numuTemp,False)
            swap_sin = sin_average(i,m,hist_swapTemp,False)

            P_ee = float(1 - 4*U_e4*(1-U_e4)*nue_sin)
            
            if ('elastic' in name):
                scale = 1
                P_mue = float(4*(U_e4)*(U_mu4)*swap_sin) * scale
            else:
                P_mue = float(4*(U_e4)*(U_mu4)*swap_sin)

            P_mumu = float(1 - 4*U_mu4*(1-U_mu4)*numu_sin)

            P_mutau = float(4*U_tau4*U_mu4*numu_sin)

            P_etau = float(4*U_e4*U_tau4*nue_sin)

            nue_weights.SetBinContent(i,P_ee)
            numu_weights.SetBinContent(i,P_mumu)
            nuenutau_weights.SetBinContent(i,P_etau)
            numunue_weights.SetBinContent(i,P_mue)
            numunutau_weights.SetBinContent(i,P_mutau)

            nue_weights.SetBinError(i,0)
            numu_weights.SetBinError(i,0)
            nuenutau_weights.SetBinError(i,0)
            numunue_weights.SetBinError(i,0)
            numunutau_weights.SetBinError(i,0)

        numu = hist_numu_energy.Clone()
        numu.MultiplySingle(numu,numu_weights)

        nue = hist_nue_energy.Clone()
        nue.MultiplySingle(nue,nue_weights)

        numunue = hist_swap_energy.Clone()
        numunue.MultiplySingle(numunue,numunue_weights)

        numunutau = hist_numu_energy.Clone()
        numunutau.MultiplySingle(numunutau,numunutau_weights)

        nuenutau  = hist_nue_energy.Clone()
        nuenutau.MultiplySingle(nuenutau,nuenutau_weights)
        nutau = numunutau.Clone()
        nutau.Add(nuenutau)

        total = nue.Clone()
        total.Reset()

        nue.SetFillColor(ROOT.kRed)
        numu.SetFillColor(ROOT.kBlue)
        numunue.SetFillColor(ROOT.kBlue)
        nutau.SetFillColor(ROOT.kGray)

        nue.SetLineColor(ROOT.kRed)
        numu.SetLineColor(ROOT.kBlue)
        numunue.SetLineColor(ROOT.kBlue)
        nutau.SetLineColor(ROOT.kGray)

        nue.SetLineWidth(0)
        numu.SetLineWidth(0)
        numunue.SetLineWidth(0)
        nutau.SetLineWidth(0)
        self.data_hists[name].SetLineWidth(1)

        nue.SetFillStyle(3244)
        numu.SetFillStyle(3744)
        numunue.SetFillStyle(3244)
        nutau.SetFillStyle(3409)

        oscHists = []
        nue.SetTitle("#nu_{e}")
        numu.SetTitle("#nu_{#mu}")
        numunue.SetTitle("#nu_{#mu}#rightarrow #nu_{e}")
        nutau.SetTitle("#nu_{#mu}#rightarrow #nu_{#tau}")
        self.data_hists[name].SetTitle("Oscillated {}".format(name))

        if 'elastic' in name:
            oscHists.append(nue)
            oscHists.append(numunue)
            oscHists.append(numu)
            oscHists.append(nutau)
            total.Add(numu)
            total.Add(numunue)
            total.Add(nutau)
            total.Add(nue)
        elif 'imd' in name or 'numu' in name:
            oscHists.append(numu)
            total.Add(numu)
        # elif 'ratio' in name:
        #     oscHists.append(nue)
        #     oscHists.append(numunue)
        #     oscHists.append(numu)
        #     total.Add(nue)
        #     total.Add(numunue)
        #     total.Add(numu)
        elif 'ratio' in name:
            denominator = nue.Clone(name + "_osc_ratio_denominator")
            denominator.Add(numunue)

            ratio = numu.Clone(name + "_osc_ratio")
            ratio.Reset()

            for i in range(1, ratio.GetNbinsX() + 1):
                numerator_value = numu.GetBinContent(i)
                denominator_value = denominator.GetBinContent(i)

                if denominator_value <= 0:
                    ratio.SetBinContent(i, 0.0)
                    ratio.SetBinError(i, 0.0)
                    continue

                ratio.SetBinContent(
                    i,
                    numerator_value / denominator_value,
                )
                ratio.SetBinError(i, 0.0)

            ratio.SetTitle("CC #nu_{#mu}/#nu_{e}")

            oscHists.append(ratio)
            total.Add(ratio)
        elif 'nue' in name:
            oscHists.append(nue)
            oscHists.append(numunue)
            total.Add(nue)
            total.Add(numunue)
        else:
            print("No self added for {}".format(name))

        return(oscHists,total)


