#!/bin/env python
"""
  compute_flux.py:
   Calculate the flux for a variety of beam configurations.
   
   For an example of how to extend this work
   and make other flux-related plots, see
   Ana/CCNuE/macros/flux/nue_flux_LE.py.
  
   Original author: J. Wolcott (jwolcott@fnal.gov)
                    November 2012
"""
import sys
import array
import numbers
import os.path
import optparse
import csv
import math
import ROOT

# import PyCintex
import PlotUtils.LoadPlotUtilsLib
# Own the generated histograms in Python; keep them out of the open input
# cross-section TFile's directory to avoid file/Python cleanup collisions.
ROOT.TH1.AddDirectory(False)
import json
from pathlib import Path
import hashlib

# Use the original compiled loop from this directory, not another library on
# LD_LIBRARY_PATH. Rebuild with `make -B libFluxLoop.so` after updating C++.
_FLUX_HERE = Path(__file__).resolve().parent
if ROOT.gSystem.Load(str(_FLUX_HERE / "libFluxLoop.so")) < 0:
        raise RuntimeError("Build flux_studies/libFluxLoop.so with make -B libFluxLoop.so")
if not hasattr(ROOT.FluxCalculatorLoop, "POTCorrectionVersion"):
        raise RuntimeError("Stale libFluxLoop.so: run make -B libFluxLoop.so in flux_studies")

# POT-factor replacement diagnosed and validated in Quinn Vuong's flux studies.
# Keep the tested calculation here so the production driver has no studies dependency.
def read_pulls(path, column, n_universes):
    path = Path(path)
    if n_universes <= 0:
        raise ValueError('n_universes must be positive')
    result = [None] * n_universes
    with path.open(newline='') as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames or not {'universe', column}.issubset(reader.fieldnames):
            raise ValueError(f'{path}: require exact columns universe and {column}')
        if len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f'{path}: duplicate column names')
        for row in reader:
            u = int(row['universe'])
            if not 0 <= u < n_universes:
                raise ValueError(f'{path}: universe {u} outside requested range')
            if result[u] is not None:
                raise ValueError(f'{path}: duplicate universe {u}')
            value = float(row[column])
            if not math.isfinite(value):
                raise ValueError(f'{path}: nonfinite pull at universe {u}')
            result[u] = value
    missing = [u for u, value in enumerate(result) if value is None]
    if missing:
        raise ValueError(f'{path}: missing universes {missing[:10]}')
    return result


def pot_factors(pulls, response):
    if not math.isfinite(response):
        raise ValueError('Response must be finite')
    factors = [1.0 + response * z for z in pulls]
    if any(not math.isfinite(x) or x <= 1.e-12 for x in factors):
        raise ValueError('POT factors must be finite and positive; inspect response/CSV')
    return factors


def replacement_factors(source_pulls, target_pulls, offset,
                        source_response, target_response):
    """Return p_target[u]/p_source[(u+offset)%N], INCLUDING offset zero.

    The source table must describe the POT factor actually embedded in the
    BeamFocus source. Target pulls are the common ME sequence. This does not
    change the non-POT BeamFocus ordering or the PPFX ordering.
    """
    n = len(source_pulls)
    if not n or len(target_pulls) != n:
        raise ValueError('Source and target tables must have equal nonzero length')
    source = pot_factors(source_pulls, source_response)
    target = pot_factors(target_pulls, target_response)
    return [target[u] / source[(u + offset) % n] for u in range(n)]


def csv_record(path, column, response):
    path = Path(path).resolve()
    return dict(path=str(path), column=column, response=response,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest())

# import PlotUtils.MinervaStyle
class EnumeratorType(object):
        """ A helper class that makes closed enumerations easy """
        def __init__(self, enumeration={}, capitalization="standard"):
                self._capitalization = capitalization
                self._attrs = {}
                self._attrs_reversed = {}
        
                # dictionary-like things
                if hasattr(enumeration, "keys"):
                        self._attrs = enumeration.copy()
                # list-like things (values auto-assigned)
                elif hasattr(enumeration, "__iter__"):
                        self._attrs = dict( [ (k, i) for i, k in enumerate(enumeration) ] )
                        
                # enforce capitalization, key-value type consistency
                for key, val in self._attrs.items():
                        if self._capitalize_key(key) != key:
                                del self._attrs[key]
                                key = self._capitalize_key(key)
                                self._attrs[key] = val
                        if isinstance(key, int):
                                raise AttributeError("Can't use integers for enumeration keys!")
                        elif not isinstance(val, int):
                                raise AttributeError("Invalid enumeration value: '%s'.  Values must be integers." % val)
                
                        if val in self._attrs_reversed:
                                raise AttributeError("Enumeration values must be unique: got value %d multiple times." % val)
                        self._attrs_reversed[val] = key
                
        
        def __getattr__(self, key):
                key = self._capitalize_key(key)
                
                if key in self._attrs:
                        return self._attrs[key]
                elif key in self._attrs_reversed:
                        return self._attrs_reversed[key]
                
                raise AttributeError("Key '%s' not found in enumeration" % key)
                
        def __getitem__(self, key):
                return self.__getattr__(key)
                
        def __contains__(self, key):
                key = self._capitalize_key(key)
                
                return (key in self._attrs) or (key in self._attrs_reversed)
        
        def _capitalize_key(self, key):
                if not hasattr(key, "capitalize"):
                        return key
        
                if self._capitalization == "standard":
                        return key.capitalize()
                elif self._capitalization == "all_upper":
                        return key.upper()
                elif self._capitalization == "all_lower":
                        return key.lower()
                else:
                        return key
                
        def keys(self):
                return list(self._attrs.keys())
        
        def values(self):
                return list(self._attrs.values())
                
        def iterkeys(self):
                for key in self._attrs:
                        yield key
        
        def itervalues(self):
                for val in self._attrs.values():
                        yield val
        
        def iteritems(self):
                for key, val in self._attrs.items():
                        yield key, val
HornCurrent = EnumeratorType( ['FHC', 'RHC'], capitalization="all_upper" )
# note that DIS and Res are disabled because GENIE doesn't spit out
# cross-sections per nucleon for those channels...
InteractionChannel = EnumeratorType( ['Tot', 'QEl' ], capitalization=None ) 
#InteractionChannel = EnumeratorType( ['Tot', 'QEl', 'Res', 'DIS', ], capitalization=None )
InteractionCurrent = EnumeratorType( {'CC':1, 'NC':2}, capitalization="all" )
TargetNucleon = EnumeratorType( {'n': 2112, 'p': 2212}, capitalization="all_lower" )
# note that for now, since the flux calculation depends on the number of scattering centers
# (i.e., nuclei), and we only have a calculation of this for C12, C12 is currently
# the only option available...
TargetNucleus = EnumeratorType( ['C12',], capitalization=None )
TargetZ = EnumeratorType( {'C': 6,} )
#TargetNucleus = EnumeratorType( ['n', 'H1', 'H2', 'He4', 'C12', 'N14', 'O16', 'Al27', 'Si28', 'Cl35', 'Ar40', 'Ti48', 'Fe56', 'Pb207'], capitalization=None )
#TargetZ = EnumeratorType( {'H': 1, 'He': 2, 'C': 6, 'N': 7, 'O': 8, 'Al': 13, 'Si': 14, 'Cl': 17, 'Ar': 18, 'Ti': 22, 'Fe': 26, 'Pb': 82} )
NeutrinoFlavor = EnumeratorType( {'e': 12, 'mu': 14, 'tau': 16}, capitalization="all_lower" )
NeutrinoHelicity = EnumeratorType( {'PARTICLE': -1, 'ANTIPARTICLE': 1}, capitalization="all_upper" )
# use most recent official CCInclusive Ana processing
DefaultFileList = { \
    'FHC' : "/minerva/data/users/minervapro/New_CCInclusiveReco_POTbugFixed/playlist_summary/MC_minerva1_CCInclusiveReco.txt", \
    'RHC' : "/minerva/data/users/minervapro/New_CCInclusiveReco_POTbugFixed/playlist_summary/MC_minerva5_CCInclusiveReco.txt" \
    }
DefaultMeanPOTPerFile = { "FHC" : 2.192000E+20 / 440 , "RHC" : 8.975000E+20 / 1800 }


# This is LE flux binning
LE_FLUX_BINNING = [
    0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5,
    5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5,
    10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0,
    20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 90.0, 100.0,
]

# This is ME flux binning
ME_FLUX_BINNING = [
    0.0, 0.5, 1.0, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.1, 
    2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9, 3.0, 3.1, 
    3.2, 3.3, 3.4, 3.5, 3.6, 3.7, 3.8, 3.9, 4.0, 4.1, 
    4.2, 4.3, 4.4, 4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.1, 
    5.2, 5.3, 5.4, 5.5, 5.6, 5.7, 5.8, 5.9, 6.0, 6.1, 
    6.2, 6.3, 6.4, 6.5, 6.6, 6.7, 6.8, 6.9, 7.0, 7.1, 
    7.2, 7.3, 7.4, 7.5, 7.6, 7.7, 7.8, 7.9, 8.0, 8.1, 
    8.2, 8.3, 8.4, 8.5, 8.6, 8.7, 8.8, 8.9, 9.0, 9.1, 
    9.2, 9.3, 9.4, 9.5, 9.6, 9.7, 9.8, 9.9, 10.0, 10.5, 
    11.0, 11.5, 12.0, 12.5, 13.0, 13.5, 14.0, 14.5, 15.0, 15.5, 
    16.0, 16.5, 17.0, 17.5, 18.0, 18.5, 19.0, 19.5, 20.0, 21.0, 
    22.0, 23.0, 24.0, 25.0, 26.0, 27.0, 28.0, 29.0, 30.0, 35.0, 
    40.0, 45.0, 50.0, 55.0, 60.0, 70.0, 80.0, 90.0, 100.0 
]

XSEC_FILES = {
    "LE": "$MPARAMFILES/GENIE/spline_files/gxspl-nuclear-MINERVA_Full_v284.root",
    "ME": "$MPARAMFILES/GENIE/spline_files/gxspl-nuclear-MINERVA_Full_v2126.root",
}



FLAT_BEAMFOCUS_COLUMNS = {
        14: "nu_mu",
        -14: "nubar_mu",
        12: "nu_e",
        -12: "nubar_e",
}

BEAMFOCUS_TUPLE = 0
BEAMFOCUS_FLAT = 1
BEAMFOCUS_RESPONSE = 2

def load_flat_beamfocus_weights(filename, pdg, n_universes):
        if pdg not in FLAT_BEAMFOCUS_COLUMNS:
                raise ValueError(
                        "No flat BeamFocus CSV column is defined for PDG {}".format(
                                pdg
                        )
                )

        column = FLAT_BEAMFOCUS_COLUMNS[pdg]
        weights = [None] * n_universes

        with open(filename) as csvfile:
                reader = csv.DictReader(csvfile)

                required_columns = {
                        "universe",
                        "nu_mu",
                        "nubar_mu",
                        "nu_e",
                        "nubar_e",
                }

                if reader.fieldnames is None:
                        raise ValueError(
                                "Flat BeamFocus CSV has no header: {}".format(
                                        filename
                                )
                        )

                missing = required_columns - set(reader.fieldnames)

                if missing:
                        raise ValueError(
                                "Flat BeamFocus CSV is missing columns: {}".format(
                                        ", ".join(sorted(missing))
                                )
                        )

                for row in reader:
                        universe = int(row["universe"])

                        if universe < 0 or universe >= n_universes:
                                raise ValueError(
                                        "Invalid universe {} in {}".format(
                                                universe,
                                                filename
                                        )
                                )

                        if weights[universe] is not None:
                                raise ValueError(
                                        "Duplicate universe {} in {}".format(
                                                universe,
                                                filename
                                        )
                                )

                        weight = float(row[column])

                        if not math.isfinite(weight) or weight <= 0.0:
                                raise ValueError(
                                        "Invalid {} weight for universe {}: {}".format(
                                                column,
                                                universe,
                                                weight
                                        )
                                )

                        weights[universe] = weight

        missing_universes = [
                u for u, weight in enumerate(weights)
                if weight is None
        ]

        if missing_universes:
                raise ValueError(
                        "Flat BeamFocus CSV is missing {} universes; first missing: {}".format(
                                len(missing_universes),
                                missing_universes[0]
                        )
                )

        print(
                "Loaded {} flat BeamFocus weights for {} from {}".format(
                        n_universes,
                        column,
                        filename
                )
        )

        result = ROOT.std.vector("double")()
        for weight in weights:
                result.push_back(weight)
        return result


def load_beamfocus_response(filename, n_universes):
        """
        Load the precomputed energy-dependent BeamFocus universe weights.

        Expected ROOT object:
            BeamFocusWeights

        Convention:
            x axis = neutrino energy
            y axis = universe
            content = relative BeamFocus weight
        """

        filename = os.path.expandvars(filename)

        f = ROOT.TFile.Open(
                filename,
                "READ"
        )

        if not f or f.IsZombie():
                raise OSError(
                        "Could not open BeamFocus response file: {}".format(
                                filename
                        )
                )

        h = f.Get("BeamFocusWeights")

        if not h:
                f.Close()

                raise ValueError(
                        "Could not find TH2 'BeamFocusWeights' in {}".format(
                                filename
                        )
                )

        n_energy_bins = h.GetNbinsX()
        n_response_universes = h.GetNbinsY()

        if n_response_universes != n_universes:
                f.Close()

                raise ValueError(
                        "BeamFocus response contains {} universes, "
                        "but {} were requested".format(
                                n_response_universes,
                                n_universes
                        )
                )


        # ------------------------------------------------------------
        # Energy-bin edges
        # ------------------------------------------------------------

        energy_edges = ROOT.std.vector("double")()

        for ibin in range(
                1,
                n_energy_bins + 1
        ):
                energy_edges.push_back(
                        h.GetXaxis().GetBinLowEdge(
                                ibin
                        )
                )

        energy_edges.push_back(
                h.GetXaxis().GetBinUpEdge(
                        n_energy_bins
                )
        )


        # ------------------------------------------------------------
        # Flatten response as:
        #
        #   [energy bin][universe]
        #
        # index =
        #
        #   energy_bin * n_universes + universe
        #
        # ------------------------------------------------------------

        response_weights = ROOT.std.vector("double")()

        for ibin in range(
                1,
                n_energy_bins + 1
        ):

                for universe in range(
                        n_universes
                ):

                        weight = float(
                                h.GetBinContent(
                                        ibin,
                                        universe + 1
                                )
                        )

                        if (
                                not math.isfinite(weight)
                                or weight <= 0.0
                        ):
                                f.Close()

                                raise ValueError(
                                        "Invalid BeamFocus response weight "
                                        "at energy bin {}, universe {}: {}".format(
                                                ibin,
                                                universe,
                                                weight
                                        )
                                )

                        response_weights.push_back(
                                weight
                        )


        print(
                "Loaded energy-dependent BeamFocus response:"
        )

        print(
                "  file      = {}".format(
                        filename
                )
        )

        print(
                "  E bins    = {}".format(
                        n_energy_bins
                )
        )

        print(
                "  universes = {}".format(
                        n_universes
                )
        )

        print(
                "  edges     = {}".format(
                        list(energy_edges)
                )
        )

        f.Close()

        return (
                energy_edges,
                response_weights
        )



def infer_beam_era(filelist):
    name = os.path.basename(filelist).lower()

    if "mcle" in name or "datale" in name:
        return "LE"

    if "mcme" in name or "datame" in name:
        return "ME"

    raise ValueError(
        "Could not infer beam era from filelist name: {}".format(filelist)
    )




class FluxCalculator(object):
        
        def __init__(
                self,
                hc=HornCurrent.FHC,
                curr=InteractionCurrent.CC,
                chan=InteractionChannel.Tot,
                nucleus=TargetNucleus.C12,
                nucleon=None,
                nu_flavor=NeutrinoFlavor.mu,
                nu_helicity=None,
                qgsp=False,
                testing=False,
                xsec_file=None,
                filelist=None,
                pot_per_file=None,
                use_meta_tree=False,
                max_pot_testing=1e19,
                calc_errors=False,
                n_universes=None,
                use_ppfx=False,
                beam_universe_offset=0,
                flat_beamfocus_csv=None,
                beamfocus_response_file=None,
                source_pot_csv=None,
                common_me_pot_csv=None,
                source_pot_response=None,
                target_pot_response=None,
                pot_test_baseline=False,
        ):
                self._horn_current = hc
                self._int_current = curr
                self._int_channel = chan
                self._target_nucleus = nucleus
                self._target_nucleon = nucleon
                self._nu_flavor = nu_flavor
                self._nu_helicity = nu_helicity

                self._fiducial_apothem_mm = 881.25
                
                self._qgsp = qgsp
                self._testing = testing

                self._ntuple_filelist = filelist

                if self._ntuple_filelist is None:
                        raise ValueError(
                                "A filelist is required so that the LE/ME beam era "
                                "can be inferred."
                        )

                self._era = infer_beam_era(self._ntuple_filelist)

                if self._era == "LE":
                        self._flux_binning = LE_FLUX_BINNING
                elif self._era == "ME":
                        self._flux_binning = ME_FLUX_BINNING
                else:
                        raise ValueError(
                                "Unsupported beam era: {}".format(self._era)
                        )

                if xsec_file is None:
                        self._xsec_filename = XSEC_FILES[self._era]
                else:
                        self._xsec_filename = xsec_file

                self._xsec_file = None
                
                self._ntuple_filelist = filelist
                self._ntuple_chain = ROOT.TChain("Truth", "Truth")
                self._meta_chain = ROOT.TChain("Meta", "Meta")
                self._chain_is_loaded = False
                self._pot_per_file = pot_per_file
                self._use_meta_tree = use_meta_tree
                self._max_pot_testing = max_pot_testing
                
                self._calc_errors = calc_errors
                self._n_universes = n_universes
                if self._calc_errors and self._n_universes is None:
                        self._n_universes = 1000
                self._use_ppfx = use_ppfx
                self._beam_universe_offset = beam_universe_offset
                self._flat_beamfocus_csv = flat_beamfocus_csv
                self._beamfocus_response_file = beamfocus_response_file
                self._source_pot_csv = source_pot_csv
                self._common_me_pot_csv = common_me_pot_csv
                self._source_pot_response = source_pot_response
                self._target_pot_response = target_pot_response
                self._pot_report = None
                self._pot_test_baseline = pot_test_baseline
                
                self._params = {}
                
                self.histos = {}
                
                self._additional_branches = []  # additional MC branches to enable
                
                # the event loop is written in C++ to make it faster...
                self._loop_obj = ROOT.FluxCalculatorLoop()
                
                self.Validate()
        
        def GetIncomingPDG(self):
                sign = -1 if self._nu_helicity == NeutrinoHelicity.ANTIPARTICLE else 1
                return sign * self._nu_flavor

        def CalculateFlux(self):
                """ Actually calculates the flux.
                
                There are basically three steps:
                 (1) Convert the GENIE cross-section TGraph to a binned histogram
                     with the same binning as the event rate plots we'll make in (2).
                 (2) Plot the number of events (both unweighted and using CV reweighting)
                     using the true event classification from the MC truth.
                     Scale the number of events by the fiducial volume, the target
                     nucleus density, and the POT to get an event rate.
                 (3) Divide the event rates from (2) by the cross-section from (1)
                     to get both unweighted and CV-reweighted fluxes.
                
                """
                
                if not self.LoadChain():
                        return
                        
                if not self.LoadGENIEXsec():
                        return
                        
                self.CalculateParameters()
                print("Using flux binning:")
                print("  n_E_bins =", self._params["n_E_bins"])
                print("  E_min    =", self._params["E_min"])
                print("  E_max    =", self._params["E_max"])
                print("  first edges =", list(self._params["E_bin_edges"][:10]))
                print("  last edges  =", list(self._params["E_bin_edges"][-10:]))

                # step 1: convert the relevant GENIE TGraph
                # to a histogram with the correct binning.
                # (this is just for the convenience of division
                # later on.)
                self.histos["x_sect_E"] = ROOT.TH1D(
                        "x_sect_E",
                        self.histos["xsec"].GetTitle().split(";")[0]
                        + ";E_{#nu} (GeV);#frac{d#sigma}{dE} (cm^{2} / %s)" % TargetNucleus[self._target_nucleus],
                        self._params["n_E_bins"],
                        self._params["E_bin_edges"]
                )

                for i in range(1, self._params["n_E_bins"] + 1):
                        # get the value of the cross-section graph at the actual variable-bin center
                        ecenter = self.histos["x_sect_E"].GetXaxis().GetBinCenter(i)
                        self.histos["x_sect_E"].SetBinContent(i, self.histos["xsec"].Eval(ecenter))

                        # note that the cross-section graph contains no errors.
                        self.histos["x_sect_E"].SetBinError(i, 0)
                        
                # GENIE reports cross-sections in units of (x10^{-38})
                # which means we need to add the 10^{-38} here manually.
                self.histos["x_sect_E"].Scale(1e-38)
                # get the selection cuts and store them in the parameters
                # in case later review is necessary
                selection_cuts = self.GetSelectionCuts()
                self._params.update(selection_cuts)

                incoming_pdg = self.GetIncomingPDG()

                right_sign_muon_pdg = (
                        14
                        if self._horn_current == HornCurrent.FHC
                        else -14
                )

                right_sign_electron_pdg = (
                        12
                        if self._horn_current == HornCurrent.FHC
                        else -12
                )

                # ============================================================
                # BeamFocus source selection
                # ============================================================

                beamfocus_mode = None

                flat_beamfocus_weights = ROOT.std.vector("double")()

                beamfocus_energy_edges = ROOT.std.vector("double")()
                beamfocus_response_weights = ROOT.std.vector("double")()


                if self._era == "ME":

                        # Keep current ME behavior unchanged.
                        beamfocus_mode = BEAMFOCUS_TUPLE

                        print(
                                "Using tuple BeamFocus weights for ME PDG {}".format(
                                        incoming_pdg
                                )
                        )


                elif incoming_pdg == right_sign_muon_pdg:

                        # LE right-sign muon:
                        #
                        #   FHC -> numu
                        #   RHC -> numubar
                        #
                        # Use the native tuple BeamFocus weights.
                        beamfocus_mode = BEAMFOCUS_TUPLE

                        print(
                                "Using tuple BeamFocus weights for LE right-sign muon "
                                "PDG {}".format(
                                        incoming_pdg
                                )
                        )


                elif incoming_pdg == right_sign_electron_pdg:

                        # LE right-sign electron:
                        #
                        #   FHC -> nue
                        #   RHC -> nuebar
                        #
                        # Use the regenerated energy-dependent BeamFocus response.
                        if self._beamfocus_response_file is None:
                                raise ValueError(
                                        "LE right-sign electron PDG {} requires "
                                        "--beamfocus_response_file".format(
                                                incoming_pdg
                                        )
                                )

                        beamfocus_mode = BEAMFOCUS_RESPONSE

                        (
                                beamfocus_energy_edges,
                                beamfocus_response_weights,
                        ) = load_beamfocus_response(
                                self._beamfocus_response_file,
                                self._n_universes
                        )

                        print(
                                "Using regenerated energy-dependent BeamFocus response "
                                "for LE right-sign electron PDG {}".format(
                                        incoming_pdg
                                )
                        )


                else:

                        # LE wrong-sign species only:
                        #
                        # FHC -> numubar, nuebar
                        # RHC -> numu, nue
                        #
                        # Keep the existing flat BeamFocus treatment.
                        if self._flat_beamfocus_csv is None:
                                raise ValueError(
                                        "LE wrong-sign PDG {} requires "
                                        "--flat_beamfocus_csv".format(
                                                incoming_pdg
                                        )
                                )

                        beamfocus_mode = BEAMFOCUS_FLAT

                        flat_beamfocus_weights = load_flat_beamfocus_weights(
                                self._flat_beamfocus_csv,
                                incoming_pdg,
                                self._n_universes
                        )

                        print(
                                "Using flat BeamFocus weights for LE wrong-sign "
                                "PDG {}".format(
                                        incoming_pdg
                                )
                        )
                
                # FLAT_SOURCE_NATIVE_ME: the reviewed flat generator averages
                # native ME tuple weights at u; it does not reorder universes.
                # Therefore LE flat inputs must use the ME POT pull table.
                if not self._source_pot_csv or not self._common_me_pot_csv:
                        raise ValueError("Require --source-pot-csv and --common-me-pot-csv")
                if self._source_pot_response is None or self._target_pot_response is None:
                        raise ValueError("Require explicit --source-pot-response and --target-pot-response")
                if not self._use_ppfx or not self._calc_errors:
                        raise ValueError("POT correlation requires --use_ppfx and --calc_errors")
                source_column = "POT" if self._era == "LE" and beamfocus_mode != BEAMFOCUS_FLAT else "POTcounting"
                source_pulls = read_pulls(self._source_pot_csv, source_column, self._n_universes)
                target_pulls = read_pulls(self._common_me_pot_csv, "POTcounting", self._n_universes)
                corrections = replacement_factors(source_pulls, target_pulls,
                        self._beam_universe_offset, self._source_pot_response,
                        self._target_pot_response)
                if beamfocus_mode == BEAMFOCUS_RESPONSE:
                        rf = ROOT.TFile.Open(self._beamfocus_response_file, "READ")
                        try:
                                rh = rf.Get("responses/POT")
                                if not rh:
                                        raise ValueError("Response file must retain responses/POT")
                                if any(abs(float(rh.GetBinContent(i))-self._source_pot_response)>1.e-12
                                       for i in range(1, rh.GetNbinsX()+1)):
                                        raise ValueError("Saved POT response is not the requested constant source response")
                        finally:
                                rf.Close()
                if self._pot_test_baseline:
                        corrections = [1.0] * self._n_universes
                pot_corrections = ROOT.std.vector("double")()
                for correction in corrections:
                        pot_corrections.push_back(correction)
                self._pot_report = dict(
                        version=2, input_state="original_shifted_beamfocus",
                        baseline=self._pot_test_baseline,
                        filelist_path=str(Path(self._ntuple_filelist).resolve()),
                        filelist_sha256=__import__("hashlib").sha256(Path(self._ntuple_filelist).read_bytes()).hexdigest(),
                        factor_model="1 + response * Gaussian_pull",
                        source=csv_record(self._source_pot_csv, source_column, self._source_pot_response),
                        target=csv_record(self._common_me_pot_csv, "POTcounting", self._target_pot_response),
                        offset=self._beam_universe_offset % self._n_universes,
                        n_universes=self._n_universes, era=self._era,
                        beamfocus_mode=beamfocus_mode, incoming_pdg=incoming_pdg,
                        correction_min=min(corrections), correction_max=max(corrections),
                        corrections=corrections,
                        qualification="Validated replacement under the recorded linear source response; native ME response model remains an external assumption")
                if beamfocus_mode == BEAMFOCUS_FLAT:
                        flat_path = Path(self._flat_beamfocus_csv).resolve()
                        self._pot_report["flat_source"] = dict(
                                path=str(flat_path),
                                sha256=__import__("hashlib").sha256(flat_path.read_bytes()).hexdigest(),
                                column=FLAT_BEAMFOCUS_COLUMNS[incoming_pdg],
                                source_index="native_ME_unshifted",
                                generator_sha="34d15057cfc09ec5efa622ade2215aa7a7de3274",
                                merger_sha="923e47edea50343e6e8359fd437094df9335fa6c")
                print("POT correction audit:", json.dumps({k:v for k,v in self._pot_report.items()
                        if k != "corrections"}, sort_keys=True))

                # step 2: loop over the events to calculate the event rates and error bands.
                # preparatory work: create histograms and error bands.
                # (use the MnvH1D machinery so we can do uncertainties properly.)
                error_bands = set([ "ppfx1_Total", "Flux_BeamFocus"]) if self._use_ppfx else set([ "Flux_Tertiary", "Flux_BeamFocus", "Flux_NA49", ])
#                for err in error_bands:
#                        self._ntuple_chain.SetBranchStatus("mc_wgt_%s" % err, 1)
                        
                for cut_name, cut in selection_cuts.items():
                        event_histo_name = "eventcount_E_%s" % cut_name
                        # histogram = PlotUtils.MnvH1D(event_histo_name, "Event count (%s);E_{#nu} (GeV);Events / GeV" % cut_name, self._params["n_E_bins"], self._params["E_min"], self._params["E_max"])
                        histogram = PlotUtils.MnvH1D(
                                event_histo_name,
                                "Event count (%s);E_{#nu} (GeV);Events / GeV" % cut_name,
                                self._params["n_E_bins"],
                                self._params["E_bin_edges"]
                        )
                        self.histos[event_histo_name] = histogram
                        
                        hist_error_bands = set(histogram.GetErrorBandNames())
                        for band in error_bands - hist_error_bands:
                                histogram.AddVertErrorBand(band, self._n_universes)
                        # now, count the raw number of true events
                        # that are found within the fiducial volume...
                        print(("Calculating the flux for selection '%s'..." % cut_name))
                        print((" using selection cut:", cut))
                        self._ntuple_chain.Draw(">>evt_list_%s" % cut_name, cut)
                        evt_list = ROOT.gDirectory.Get("evt_list_%s" % cut_name)
                        evt_list.SetReapplyCut(True)
                        # call the event loop function from the C++ library
                        # (assume CV weighted unless specifically told otherwise?)
                        cvweighted = not("unweighted" in cut_name)
                        # self._loop_obj.EventLoop(self._ntuple_chain, evt_list, histogram, "mc_incomingE", 0.001, cvweighted,)
                        self._loop_obj.EventLoop(
                                self._ntuple_chain,
                                evt_list,
                                histogram,
                                "mc_incomingE",
                                0.001,
                                cvweighted,
                                self._beam_universe_offset,
                                beamfocus_mode,
                                flat_beamfocus_weights,
                                beamfocus_energy_edges,
                                beamfocus_response_weights,
                                pot_corrections,
                        )
                        # ... we'd like the event rate to be a true histogram,
                        # in which the bin size is irrelevant.
                        # to do that, we divide out the bin size.
                        # histogram.Scale(1./self._params["E_bin_width"])
                        histogram.Scale(1.0, "width")
                                                
                        # ... then clone the event count histograms and scale them to get event rate
                        rate_histo_name = event_histo_name.replace("eventcount", "rate")
                        self.histos[rate_histo_name] = self.histos[event_histo_name].Clone(rate_histo_name)
                        self.histos[rate_histo_name].SetTitle("Event rate (%s);E_{#nu} (GeV);Events / %s / P.O.T. / GeV" % (cut_name,TargetNucleus[self._target_nucleus]))
                        
                        # the scale factor is (n_planes x targets per plane = # of target nuclei in fiducial volume) x (P.O.T.) x 1/1e4 (we store flux in units of m^2)
                        scale_factor = self._params["n_planes"] * self._params["n_scattering_centers"] * self._params["total_POT"] * 1e-4
                        self.histos[rate_histo_name].Scale( 1./(scale_factor) )
                
                        # step 3: divide the event rate by the cross-section to get the flux.
                        flux_histo_name = rate_histo_name.replace("rate", "flux")
                        flux_histo = self.histos[rate_histo_name].Clone(flux_histo_name)
                        if hasattr(flux_histo, "DivideSingle"):
#                                print "calling 'DivideSingle' on histogram", flux_histo.GetName()
                                flux_histo.DivideSingle(self.histos[rate_histo_name], self.histos["x_sect_E"])
                        else:
                                flux_histo.Divide(self.histos["x_sect_E"])
                        
                        nu_text = "#nu_{%s}" % NeutrinoFlavor[self._nu_flavor]
                        if self._nu_helicity == NeutrinoHelicity.ANTIPARTICLE:
                                nu_text = "#overbar{%s}" % nu_text
                        # note that the answer is ALWAYS in "/ GeV",
                        # no matter what the bin size is,
                        # because we already divided it out when creating
                        # the event rate histogram.
                        # (of course, if you rebin the result histogram, you'll still have to
                        #  scale it by whatever factor you changed the bins by.)
                        flux_histo.SetTitle("Flux (%s);Energy (GeV);%ss / m^{2} / P.O.T. / GeV" % (cut_name, nu_text))
                        
                        self.histos["flux_E_%s" % cut_name] = flux_histo
                        
#                        self.histos["cv_weights_%s" % cut_name] = ROOT.TH1D("cv_weights_%s" % cut_name, "CV weights", 40, 0.8, 1.2)
#                        self.histos["cv_weights_%s" % cut_name].SetDirectory(ROOT.gDirectory)
#                        self._ntuple_chain.Draw("mc_cvweight_total>>cv_weights_%s" % cut_name)
#                        self.histos["cv_weights_%s" % cut_name].SetDirectory(None)
        def FillErrorBands(self, histogram):
                """ Computes the flux/GENIE error bands on histogram 'histogram'. 
                
                Pretty slow since the event loop has to be done on the Python side.  
                This is alleviated as much as possible by leaving unnecessary branches
                disabled and using an event list.
                
                Please note that the errors are only correct for CV-reweighted samples! """
                
                if evt_list.GetN() < 1:
                        return
                        
                # only works for MnvH1Ds...
                if not hasattr(histogram, "GetErrorBandNames"):
                        return
                
                
        def _FillDefaultOptions(self):
                """ Applies the correct default options if the user hasn't specified them. """
                if self._nu_helicity is None:
                        if self._nu_flavor in (NeutrinoFlavor.mu, NeutrinoFlavor.e):
                                self._nu_helicity = NeutrinoHelicity.PARTICLE if self._horn_current == HornCurrent.FHC else NeutrinoHelicity.ANTIPARTICLE
                        else:
                                self._nu_helicity = NeutrinoHelicity.PARTICLE
                
                if self._target_nucleon is None and self._int_channel != InteractionChannel.Tot:
                        if self._int_current == InteractionCurrent.CC:
                                self._target_nucleon = TargetNucleon.n if self._nu_helicity == NeutrinoHelicity.PARTICLE else TargetNucleon.p
                        else:
                                self._target_nucleon = TargetNucleon.p
                
        def GetFiducialCut(self):
                """ Fiducial volume cut.  You can override this in a subclass if you like.
                    This version corresponds to the frozen detector CCQE one. """
                upstream_z_cut = "mc_vtx[2]>6117"    #this is just US of module 30
                downstream_z_cut = "mc_vtx[2]<8193"  #this is just DS of module 75
                # hexagon_cut = "(TMath::Abs(mc_vtx[0])<850.0) && ((TMath::Abs(mc_vtx[1])<850.0/TMath::Sqrt(3.0))||TMath::Abs(mc_vtx[1]) < 850.0*2/TMath::Sqrt(3.0) - TMath::Abs(mc_vtx[0]/TMath::Sqrt(3.0)))"
                a = self._fiducial_apothem_mm
                hexagon_cut = (
                "(TMath::Abs(mc_vtx[0]) < {a}) && "
                "(TMath::Abs(mc_vtx[1]) < "
                "(2*{a} - TMath::Abs(mc_vtx[0]))/TMath::Sqrt(3.0))"
                ).format(a=a)
                
                return "(%s)" % ") && (".join([upstream_z_cut, downstream_z_cut, hexagon_cut])
        def GetSelectionCuts(self):
                """ Event selection cuts.  You can override this in a subclass if you like.
                
                    By default, you get:
                      - fiducial volume cut (see GetFiducialCut())
                      - incoming neutrino cut (flavor and helicity)
                      - interaction channel and current cuts
                      - target nucleus (and, if applicable, nucleon) cuts
                    
                    The default returns two selections: CV-reweighted and unweighted.
                """
                #nan_cut = "mc_cvweight_total == mc_cvweight_total"
                
                interaction_cut = "mc_current == %d && mc_intType!=8" % self._int_current
                if self._int_channel != InteractionChannel.Tot:
                        interaction_cut += " && mc_intType == %d" % self._int_channel
                
                particle_cut = "mc_incoming == %d" % ( (-1 if self._nu_helicity == NeutrinoHelicity.ANTIPARTICLE else 1) * self._nu_flavor )
                
                # nucleus_cut = "mc_targetZ == %d" % TargetZ[[x for x in TargetNucleus[self._target_nucleus] if not x.isdigit()]]
                nucleus = ''.join([x for x in TargetNucleus[self._target_nucleus] if not x.isdigit()])
                nucleus_cut = "mc_targetZ == %d" % TargetZ[nucleus]

                if self._target_nucleon is not None:
                        nucleon_cut = "mc_targetNucleon == %d" % self._target_nucleon
#                else:
                nucleon_cut = None
                
                #cuts = [nan_cut, self.GetFiducialCut(), interaction_cut, particle_cut, nucleus_cut]
                cuts = [self.GetFiducialCut(), interaction_cut, particle_cut, nucleus_cut]
                if nucleon_cut is not None:
                        cuts.append(nucleon_cut)
                basic_cut = "(%s)" % ") && (".join(cuts)
                
                return { "unweighted": ROOT.TCut(basic_cut), "cvweighted": ROOT.TCut("mc_cvweight_total") * ROOT.TCut(basic_cut) }
                
        def CalculateParameters(self):
                """ Calculate some parameters needed in the plotting. """
                
                # note that self._params["total_POT"] is calculated in LoadChain()...

                # Use the standard 1D flux binning.
                # This should match flux-gen2thin-pdg12-minervame1D.root
                # and flux-gen2thin-pdg14-minervame1D.root.
                self._params["n_E_bins"] = len(self._flux_binning) - 1
                self._params["E_min"] = self._flux_binning[0]
                self._params["E_max"] = self._flux_binning[-1]
                self._params["E_bin_edges"] = array.array("d", self._flux_binning)

                # These parameters must match the fiducial region used in GetFiducialCut.
                #self._params["area"] = 2.503   # area (in m^2) of hexagon apothem 0.85 m
                #self._params["area"] = 2.562   # area (in m^2) of hexagon apothem 0.86 m
                # self._params["n_scattering_centers"] = 2.20722e+27  # scattering centers/(cm^2) for 1 plane, Carbon only

                apothem_mm = self._fiducial_apothem_mm

                self._params["fiducial_apothem_mm"] = apothem_mm
                self._params["area"] = (
                2.0 * math.sqrt(3.0) * (apothem_mm / 1000.0)**2
                )

                # Carbon atoms per plane; preserve the existing composition convention.
                self._params["n_scattering_centers"] = float(
                ROOT.PlotUtils.TargetUtils().GetTrackerNCarbonAtoms(
                        1.0, False, apothem_mm
                )
                )

                self._params["n_planes"] = (75-30+1)*2  # module 30-75 inclusive

                # Variable-width binning: do NOT use one global bin width.
                # Keep this only as a sentinel/debug value.
                self._params["E_bin_width"] = -1.0

                # Optional but useful for debugging/printing.
                self._params["E_bin_widths"] = [
                        self._params["E_bin_edges"][i+1] - self._params["E_bin_edges"][i]
                        for i in range(self._params["n_E_bins"])
                ]
                
                        
        def LoadChain(self, filelist=None, testing=None):
                """ Loads the ntuples to be used for calculating the flux
                from a file containing the list of ntuples. 
                
                Returns True if it does so successfully; otherwise, returns False. """
                if self._chain_is_loaded:
                        return
                filelist = filelist or self._ntuple_filelist
                testing = testing if testing is not None else self._testing
                
                self._ntuple_chain.Reset()
                # self._meta_chain.Reset()
                
                # by default (if nothing else is specified),
                # we attempt to find the appropriate file list
                # for the secondary interaction model and
                # horn current in the configuration.
                if filelist is None:
                        
                        if self._qgsp:
                                filelist = "$FLUXROOT/file_lists/%s_%s_filelist.txt" % ("QGSP" if self._qgsp else "FTFP", HornCurrent[self._horn_current])
                                # these are due to the GENIE ray-tracing bug.
                                # the FHC sample is full detector and the RHC one is frozen
                                # (so they have different masses & volumes and the 
                                self._pot_per_file = 9.809e16 if self._horn_current == HornCurrent.FHC else 9.488e16
                        else:
                                self._pot_per_file = DefaultMeanPOTPerFile[ HornCurrent[self._horn_current] ]
                                filelist = DefaultFileList[ HornCurrent[self._horn_current] ]
                        print(("Selected default file list: '%s'" % filelist))
                        print(("POT per file:", self._pot_per_file))
                filelist = os.path.expandvars(filelist)
                try:
                        with open(filelist) as f:
                                i = 0
                                for line in f:
                                        line = line.strip()
                                        if len(line) == 0 or line[0] == '#':
                                                continue
                                        self._ntuple_chain.Add(line)
                                        if self._use_meta_tree:
                                                self._meta_chain.Add(line)
                                
                                        i += 1
                                        if self._testing:
                                                # If using meta tree, defer POT check until later
                                                if not self._use_meta_tree and self._pot_per_file is not None:
                                                        if i * self._pot_per_file >= self._max_pot_testing:
                                                                break
                                        # if self._testing and i*self._pot_per_file >= self._max_pot_testing:
                                        #         break
                except IOError:
                        print("Couldn't open filelist: '%s'.  No flux will be made." % filelist, file=sys.stderr)
                        return False
                        
                if self._use_meta_tree:
                        self._params["total_POT"] = self.GetPOTFromMetaTree()
                elif self._pot_per_file is not None:
                        self._params["total_POT"] = i * self._pot_per_file
                else:
                        raise ValueError("POT per file is None. Either set --mean_pot_per_file or use --use_meta_tree.")
                # else:
                #         self._params["total_POT"] = i*self._pot_per_file
                print(("Loaded %d ntuples (for a total of %g POT)." % (i, self._params["total_POT"])))
                
                # disable all but the branches of interest...
                self._ntuple_chain.SetBranchStatus("*", 0)
                
                branches_to_enable = set([ "mc_incomingE", "mc_intType", "mc_current", "mc_incoming", "mc_targetZ", "mc_targetNucleon", "mc_vtx*", "mc_cvweight_total", "mc_ppfx1_cvweight", "mc_hornCurrent_cvweight"]) | set(self._additional_branches)
                list(map(self._ntuple_chain.SetBranchStatus, branches_to_enable, [1,]*len(branches_to_enable)))
                
                self._chain_is_loaded = True
                return True
                
        def LoadGENIEXsec(self, xsec_file=None):
                """ Loads the GENIE cross-section from the specified ROOT file. """
                xsec_filename = xsec_file or self._xsec_filename
                
                self._xsec_file = ROOT.TFile(os.path.expandvars(xsec_filename))
                if not self._xsec_file.IsOpen():
                        raise OSError("Can't open file: '%s'" % xsec_filename)
                        
                # the GENIE cross-sections file is structured as follows:
                # + nutype_target  (<--- folder)
                #     +----> chan_curr_nucleon  (<--- histogram)
                #     +----> chan_curr_nucleon
                # + nutype_target
                #     +----> chan_curr_nucleon
                #     +----> chan_curr_nucleon
                # etc.
                xsec_folder_name = "nu_%s%s_%s".lower() % (NeutrinoFlavor[self._nu_flavor], "_bar" if self._nu_helicity == NeutrinoHelicity.ANTIPARTICLE else "", TargetNucleus[self._target_nucleus])
                xsec_folder = self._xsec_file.Get(xsec_folder_name)
                if not xsec_folder:
                        print("Couldn't find any cross-sections for this combination of neutrino flavor+helicity and target nucleus.  I looked for: '%s'" % xsec_folder_name, file=sys.stderr)
                        return False
                
                # for total cross-section, we don't want to restrict
                # to one particular nucleon (p or n).
                # the others are sorted that way in the GENIE file.
                if self._int_channel != InteractionChannel.Tot:
                        xsec_name = "%s_%s_%s" % (InteractionChannel[self._int_channel], InteractionCurrent[self._int_current], TargetNucleon[self._target_nucleon])
                else:
                        xsec_name = "%s_%s" % (InteractionChannel[self._int_channel], InteractionCurrent[self._int_current])
                xsec_name = xsec_name.lower()
                
                self.histos["xsec"] = xsec_folder.Get(xsec_name)
                if self.histos["xsec"]:
                        # Borrowed input graph: the cross-section file owns it.
                        ROOT.SetOwnership(self.histos["xsec"], False)
                if not self.histos["xsec"]:
                        print("Couldn't find the cross-sections for this process and nucleon.  I looked for: '%s' (in folder: '%s')" % (xsec_name, xsec_folder_name.GetName()), file=sys.stderr)
                        return False
                else:
                        print(("Loaded cross-section: %s / %s" % (xsec_folder.GetName(), xsec_name)))
                
                # reformat to give a bit more information
                self.histos["xsec"].SetTitle( "GENIE cross-section: %s / %s;E_{#nu} (GeV);#frac{d#sigma}{dE} (10^{-38} cm^{2} / GeV / %s" % (xsec_folder.GetName(), xsec_name, TargetNucleus[self._target_nucleus]) )
                self.histos["xsec"].SetName("GENIE_xsec")
                
                return True
        def GetPOTFromMetaTree(self):
                total_pot = 0.0
                for oneFile in self._meta_chain:
                        # total_pot += oneFile.POT_Total
                        total_pot += oneFile.POT_Used
                return total_pot
        # def GetPOTFromMetaTree(self):
        #         total_pot = 0.0
        #         nfiles = 0

        #         filelist = os.path.expandvars(self._ntuple_filelist)
        #         with open(filelist) as f:
        #                 for line in f:
        #                         line = line.strip()
        #                         if len(line) == 0 or line[0] == '#':
        #                                 continue

        #                         tf = ROOT.TFile.Open(line)
        #                         if not tf or tf.IsZombie():
        #                                 print("WARNING: couldn't open file for POT:", line)
        #                                 continue

        #                         meta = tf.Get("Meta")
        #                         if not meta:
        #                                 print("WARNING: no Meta tree in file:", line)
        #                                 tf.Close()
        #                                 continue

        #                         # Re-get the leaf from this tree/file only
        #                         nentries = meta.GetEntries()
        #                         file_pot = 0.0

        #                         for i in range(nentries):
        #                                 got = meta.GetEntry(i)
        #                                 if got <= 0:
        #                                         continue

        #                                 leaf = meta.GetLeaf("POT_Total")
        #                                 if not leaf:
        #                                         raise RuntimeError("Meta tree in file '%s' has no leaf 'POT_Total'" % line)

        #                                 file_pot += leaf.GetValue()

        #                         total_pot += file_pot
        #                         nfiles += 1
        #                         tf.Close()

        #         if nfiles == 0:
        #                 raise RuntimeError("No valid files with Meta tree/POT_Total were found")

        #         print("Summed POT from %d files" % nfiles)
        #         return total_pot
        def PrintConfig(self):
                print(("  Source POT pull table:", self._source_pot_csv))
                print(("  Common ME POT pull table:", self._common_me_pot_csv))
                print(("  Source/target POT responses:", self._source_pot_response, self._target_pot_response))
                print(("  Baseline control (no replacement):", self._pot_test_baseline))
                print(("  Horn current mode:", HornCurrent[self._horn_current]))
                print(("  Beam era:", self._era))
                print(("  Flux binning:", "{} bins".format( len(self._flux_binning) - 1 )))
                print(("  Interaction current:", InteractionCurrent[self._int_current]))
                print(("  Interaction channel:", InteractionChannel[self._int_channel]))
                print(("  Target nucleus:", TargetNucleus[self._target_nucleus]))
                print(("  Target nucleon:", TargetNucleon[self._target_nucleon] if self._target_nucleon is not None else "auto-selected"))
                print(("  Neutrino flavor:", NeutrinoFlavor[self._nu_flavor]))
                print(("  Neutrino helicity:", NeutrinoHelicity[self._nu_helicity] if self._nu_helicity is not None else "auto-selected"))
                print(("  Secondary interaction model:", ("QGSP" if self._qgsp else "FTFP")))
                print(("  GENIE cross-section file:", self._xsec_filename))
                print(("  Ntuple file list:", self._ntuple_filelist if self._ntuple_filelist is not None else "auto-selected"))
                print(("  POT per file:", self._pot_per_file if self._pot_per_file is not None else "auto-selected"))
                print(("  Calculate errors:", self._calc_errors))
                print(("  BeamFocus universe offset:", self._beam_universe_offset))
                print(("  Flat BeamFocus CSV:", self._flat_beamfocus_csv if self._flat_beamfocus_csv is not None else "none"))
                print(("  BeamFocus response file:", self._beamfocus_response_file if self._beamfocus_response_file is not None else "none"))
                if self._calc_errors:
                        print(("  Number of universes for 'many universes' flux errors calculation:", self._n_universes))
                print()
        def SaveHistosToDisk(self, filename, save_mnvh1ds=False):
                """ Saves the output flux histograms to the specified file.
                
                Be sure to call CalculateFlux() (or put something else in
                the 'histos' attribute of the FluxCalculator) before calling this
                or you'll wind up with an empty ROOT file..."""
                if os.path.exists(filename):
                        raise FileExistsError("Refusing to overwrite existing output: " + filename)
                outfile = ROOT.TFile(filename, "RECREATE")
                if not outfile.IsOpen():
                        print("ERROR: couldn't open the output file ('%s').  Histograms won't be saved..." % filename, file=sys.stderr)
                        return
                print ("Saving plots...")
                for i, histo in enumerate(self.histos.values()):
                        print(("  saving histogram %d/%d with name:" % (i+1, len(self.histos)), histo.GetName()))
                        if hasattr(histo, "GetCVHistoWithError"):
                                if save_mnvh1ds:
                                        histo.Write()
                        
                                have_bands = len(histo.GetErrorBandNames()) > 0
                                if have_bands:
                                        print(("   (computing the errors... "), end=' ')
                                        sys.stdout.flush()
                                histo = histo.GetCVHistoWithError()
                                ROOT.SetOwnership(histo, False)        # the MnvH1D puts this into ROOT's garbage collector.  don't let it get deleted when my reference to it expires or we'll get double deletes.
                                if have_bands:
                                        print (" ... done.)")
                        histo.Write()
                
                for p, val in self._params.items():
                        if isinstance(val, numbers.Number):
                                param = ROOT.TParameter("double")(p, val)
                        else:
                                param = ROOT.TObjString(str(val))
                        param.Write()
                
                if self._pot_report is not None:
                        ROOT.TObjString(json.dumps(self._pot_report, sort_keys=True)).Write(
                                "pot_baseline_metadata_json" if self._pot_test_baseline else "pot_correlation_metadata_json")
                outfile.Write()
                outfile.Close()
                
                print ("... saving done.")
        def Validate(self):
                self._FillDefaultOptions()
        
                attrs_to_validate = {
                        "_horn_current": HornCurrent,
                        "_int_current": InteractionCurrent,
                        "_int_channel": InteractionChannel,
                        "_target_nucleus": TargetNucleus,
                        "_nu_flavor": NeutrinoFlavor,
                }
                
                for attr, enum in attrs_to_validate.items():
                        val = getattr(self, attr)
                        if val not in enum:
#                                print enum._attrs
#                                print enum._attrs_reversed
                                raise TypeError("Invalid value for attribute '%s': %s" % (attr, val))
                # for now, we can only handle C12...
                if self._target_nucleus != TargetNucleus.C12:
                        raise ValueError("For now, this tool can only calculate the flux using C12 as the target nucleus...")
                        
                if self._ntuple_filelist is not None and self._pot_per_file is None and not self._use_meta_tree:
                        raise ValueError("If you manually specify the ntuple filelist, you must also specify the POT per file!")
                        
                if self._nu_helicity is not None and self._nu_helicity not in NeutrinoHelicity:
                        raise TypeError("Invalid value for attribute '_nu_helicity': %s" % self._nu_helicity)
                if self._xsec_file is None:
                        self.LoadGENIEXsec()
                        
# if this is invoked from the command line,
# try to parse the arguments
def Bootstrap():
        parser = optparse.OptionParser(usage="usage: %prog [options]")
        parser.add_option("--RHC",
                dest="use_rhc",
                action="store_true",
                help="Use reverse horn current mode (RHC) instead of forward horn current (FHC).  FHC is the default.  If you supply both --FHC and --RHC, the trailing argument is the one that takes precedence.", 
                default=False
        )
        
        parser.add_option("--FHC",
                dest="use_rhc",
                action="store_false",
                help="Use forward horn current (FHC) mode.  This is on by default; the option is supported in case you wish to be explicit.  If you supply both --FHC and --RHC, the trailing argument is the one that takes precedence.")
        
        parser.add_option("--qgsp_flux",
                dest="use_qgsp",
                action="store_true",
                help="Use the older QGSP flux instead of FTFP.  FTFP is the default.",
                default=False
        )
        
        parser.add_option(
                "-t",
                "--test",
                dest="test",
                action="store_true",
                help="Use a smaller sample for testing purposes.  Default: %default.",
                default=False
        )
        
        parser.add_option("--channel",
                dest="channel",
                help="The interaction channel to use.  Choices: " + ", ".join(list(InteractionChannel.keys())) + ".  Note that not every channel has a cross-section for every flux.  Default: %default.  (Note that you will rarely want to use anything besides 'Tot' unless you know what you're doing.)",
                default="Tot"
        )
        
        parser.add_option("--current",
                dest="current",
                help="The interaction current to use.  Choices: " + ", ".join(list(InteractionCurrent.keys())) + ".  Default: %default.",
                default='CC'
        )
        parser.add_option("--nu_flavor",
                dest="flavor",
                help="Flavor of the neutrino you want the flux for.  Choices: " + ", ".join(list(NeutrinoFlavor.keys())) + ".  Default: '%default'.",
                default="mu",
        )
        parser.add_option("--nu_helicity",
                dest="helicity",
                action="store",
                type=int,
                help="Neutrino helicity.  Choices: +1 = right-handed = 'antineutrino', -1 = left-handed = 'neutrino'.  Default: 'right sign' according to horn current for nu_mu, nu_e; -1 for nu_tau.",
                default=None,
        )
        
        parser.add_option("--target_nucleus",
                dest="target_nucleus",
                help="Target nucleus to use.  Choices: " + ", ".join(list(TargetNucleus.keys())) + ".  (Note that not every nucleus has a cross-section for every flux.)  Default: '%default'.",
                default="C12",
        )
        
        parser.add_option("--target_nucleon",
                dest="target_nucleon",
                help="Target nucleon within the nucleus.  Choices: " + ", ".join(list(TargetNucleon.keys())) + ".  (Note that both choices will not make sense for certain combinations of horn current, process, and sign selection: e.g., neutrino CCQE on p is nonexistent.)  The default is to use both types of nucleons for the inclusive channel, and to select the 'typical' charge-current nucleon for CC events (e.g., 'n' for CCQE neutrino) and p for NC events when using a specific channel.  (See --channel, --current, --nu_helicity.)",
                default=None,
        )
        
        parser.add_option(
                "-f",
                "--xsec_file",
                dest="xsec_file",
                help=(
                        "Input ROOT file containing GENIE cross-sections. "
                        "If omitted, select automatically from the inferred "
                        "LE/ME beam era."
                ),
                default=None
        )
        
        parser.add_option(
                "--filelist",
                dest="filelist",
                help="The file containing the list of MINERvA MC analysis ntuples you wish to use to get the flux.  The default is to choose the appropriate one from the file_list/ directory based on the horn current and flux model you gave as options.",
                default=None,
        )
        
        parser.add_option(
                "--mean_pot_per_file",
                dest="pot",
                help="Mean number of POT in one file. It is better to get this from the Meta tree than to specify it here. If you use an automatically selected filelist, this value will be automatically calculated.",
                type=float,
                default=None
        )
        parser.add_option(
                "--use_meta_tree",
                dest="meta",
                help="Use the Meta TTree to calculate the total POT based on a file list. Will ignore the --mean_pot_per_file",
                action="store_true",
                default=False
        )
        parser.add_option(
                "--max_pot_testing",
                dest="max_pot_testing",
                help="Maximum POT exposure to use in testing mode (if --pot_per_file is more than this, only 1 file will be used).  Default: %default.",
                type=float,
                default=1e19
        )
        
        parser.add_option(
                "--calc_errors",
                dest="do_errors",
                help="Calculate the flux errors.  THIS WILL TAKE A LONG TIME (though the time scales with '--n_universes').  Default: %default.",
                action="store_true",
                default=False,
        )
        
        parser.add_option(
                "--n_universes",
                dest="n_universes",
                help="Number of universes to use in flux error calculation (see '--calc_errors').  Default: %default.",
                type=int,
                default=1000,
        )

        parser.add_option(
                "--beam_universe_offset",
                dest="beam_universe_offset",
                help=(
                        "Cyclic offset applied to the BeamFocus universe ordering. "
                        "Default: %default."
                ),
                type=int,
                default=0,
        )

        parser.add_option(
                "--flat_beamfocus_csv",
                dest="flat_beamfocus_csv",
                help=(
                        "CSV containing flat species-dependent BeamFocus weights. "
                        "Used only for LE wrong-sign species. Default: %default."
                ),
                default=None,
        )

        parser.add_option("--pot-test-baseline", dest="pot_test_baseline", action="store_true", default=False,
                          help="Test control: use unit replacement factors to reproduce original shifted weights")
        parser.add_option("--source-pot-csv", dest="source_pot_csv", default=None,
                          help="Original POT pull table embedded in the BeamFocus source")
        parser.add_option("--common-me-pot-csv", dest="common_me_pot_csv", default=None,
                          help="ME pull table whose POTcounting sequence is shared at output index u")
        parser.add_option("--source-pot-response", dest="source_pot_response", type=float, default=None)
        parser.add_option("--target-pot-response", dest="target_pot_response", type=float, default=None)

        parser.add_option(
                "--beamfocus_response_file",
                dest="beamfocus_response_file",
                help=(
                        "ROOT file containing energy-dependent BeamFocus "
                        "weights for the LE right-sign electron species. "
                        "Expected object: BeamFocusWeights. "
                        "Default: %default."
                ),
                default=None,
        )

        parser.add_option(
                "--use_ppfx",
                dest="use_ppfx",
                help="Use ppfx flux instead of NA49, Tertiary. BeamFocus used in either case.  Default: %default.",
                action="store_true",
                default=True,
        )
        
        parser.add_option(
                "-o",
                "--output_file",
                dest="output_file",
                help="The path where you want to save the ROOT file containing the output flux histograms.  Default: '%default'.",
                default="$PWD/flux_histos.root",
        )
        
        parser.add_option(
                "-n",
                "--no_action",
                dest="nop",
                action="store_true",
                help="Don't actually do anything; just print a summary of the configuration you chose.",
                default=False
        )
        (options, arguments) = parser.parse_args()
        
        # the FluxCalculator instance actually does the work
        try:
                calculator = FluxCalculator(
                        hc=HornCurrent.RHC if options.use_rhc else HornCurrent.FHC,
                        curr=InteractionCurrent[options.current],
                        chan=InteractionChannel[options.channel],
                        nucleus=TargetNucleus[options.target_nucleus],
                        nucleon=options.target_nucleon,
                        nu_flavor=NeutrinoFlavor[options.flavor],
                        nu_helicity=options.helicity,
                        qgsp=options.use_qgsp,
                        testing=options.test,
                        xsec_file=options.xsec_file,
                        filelist=options.filelist,
                        pot_per_file=options.pot,
                        use_meta_tree=options.meta,
                        max_pot_testing=options.max_pot_testing,                        
                        calc_errors=options.do_errors,
                        n_universes=options.n_universes,
                        use_ppfx=options.use_ppfx,
                        beam_universe_offset=options.beam_universe_offset,
                        flat_beamfocus_csv=options.flat_beamfocus_csv,
                        beamfocus_response_file=options.beamfocus_response_file,
                        source_pot_csv=options.source_pot_csv,
                        common_me_pot_csv=options.common_me_pot_csv,
                        source_pot_response=options.source_pot_response,
                        target_pot_response=options.target_pot_response,
                        pot_test_baseline=options.pot_test_baseline,
                )
        except OSError as e:
                print("Couldn't open your cross-section file: '%s'" % options.xsec_file, file=sys.stderr)
                sys.exit(1)
        except (AttributeError, TypeError, ValueError) as e:
                print("There was an error trying to process your options: '%s'" % e, file=sys.stderr)
                parser.print_help()
                sys.exit(1)
                
        if options.nop:
                calculator.PrintConfig()
                sys.exit(0)
                
        return calculator, options.output_file
                
if __name__ == "__main__":
        print("test")
        calculator, output_file = Bootstrap()
        ROOT.gROOT.SetBatch(True)
        print ("\nCalculating the flux with the following options:")
        calculator.PrintConfig()
        if calculator._testing:
                print ("Note: using testing mode (max of 1e19 POT or 1 file with >1e19 POT)...")
        calculator.CalculateFlux()
        calculator.SaveHistosToDisk(filename=output_file, save_mnvh1ds=True)
        print ("\nAll done.  Bye.")