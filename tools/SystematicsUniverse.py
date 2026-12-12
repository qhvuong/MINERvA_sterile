"""
    SystematicsUniverse.py:
    Define systematics shift universe. 
"""

import math
import os,sys
import random
import itertools
import operator
import re
import numpy as np
import ROOT
import PlotUtils
import ctypes

from config import SystematicsConfig
from tools import Utilities
from collections import OrderedDict
from tools import pcweight
#from .pcweight import GetModelWeight,MyWeighter
from tools import AvailableECorrection
from tools.SwappedFlux import get_swapped_flux_ratio


OneSigmaShift = [-1.0,1.0]
M_e = 0.511 # MeV
M_mu =  105.658 #MeV
M_e_sqr = M_e**2
M_mu_sqr = M_mu**2

USE_MNVTUNE_V1 = False
USE_MNVTUNE_V4P3P0 = False
USE_MNVTUNE_V4P3P1 = True
USE_MNVTUNE_V4P4P1 = False


V1_ADD_DEUTERIUM = False
V1_ADD_ZEXP = False

V1_ADD_LOWQ2PI = False
V1_LOWQ2PI_CHANNEL = None

V1_ADD_COH = False          # ME coherent tune implementation
V1_ADD_LE_COH = False        # LE coherent tune implementation
V1_ADD_DIFFCOH = False


# MnvTune v4.3.0 and analysis-specific variants
V4P3P0_ADD_LOWQ2PI = True
V4P3P0_LOWQ2PI_CHANNEL = "MENU1PI"

V4P3P0_ADD_ME_COH = True
V4P3P0_ADD_LE_COH = False
V4P3P0_ADD_DIFFRACTIVE = True

V4P3P0_ADD_GEANT_HADRON = True
V4P3P0_ADD_MINOS_EFFICIENCY = True


# v4.4.1 generator corrections
V4P4P1_ADD_ZEXP = True
V4P4P1_ADD_LE_COH = False
V4P4P1_ADD_ME_COH = False
V4P4P1_ADD_DIFFRACTIVE = False
V4P4P1_ADD_ELASTIC_FSI = True


TEST_TAG = "v4p3p1"



#Alias:
#ROOT.PythonMinervaUniverse = PlotUtils.DefaultCVPythonUniverse

#MethodName: UpperCaseCamel
#universeShortName: lower_case_underscore

def _clamp(x, lo=-1.0, hi=1.0):
    return lo if x < lo else hi if x > hi else x

def _hex_edge_distance_mm(x, y, apothem_mm=881.25):
    """
    Distance (mm) from point (x,y) to the nearest side of a regular hexagon centered at (0,0) with given apothem.
    Positive inside, 0 on boundary, negative outside.
    """
    sqrt3 = math.sqrt(3.0)
    u1 = x
    u2 = 0.5*x + 0.5*sqrt3*y
    u3 = -0.5*x + 0.5*sqrt3*y
    umax = max(abs(u1), abs(u2), abs(u3))
    return apothem_mm - umax



def apply_theta_bias_correction_det(
    p3_det,
    vtxX_mm: float,
    vtxY_mm: float,
    t0x: float,
    t1x: float,
    t0y: float,
    t1y: float,
    *,
    clamp_vtx: bool = True,
    vtx_min_mm: float = -1200.0,
    vtx_max_mm: float = 1200.0,
    keep_pmag: bool = True,
    max_abs_angle_rad = None,
    make_vec=None,
):
    """
    Correct direction using angular biases (projected angles):
      <dThetaX>(vtxX) = t0x + t1x*vtxX_mm
      <dThetaY>(vtxY) = t0y + t1y*vtxY_mm

    Definitions:
      thetaX = atan2(px, pz)
      thetaY = atan2(py, pz)

    After correcting thetaX/thetaY, reconstruct a UNIT direction using:
      tx = tan(thetaX_corr), ty = tan(thetaY_corr)
      u  ∝ (tx, ty, 1), then normalize.

    Returns:
      (p3_corr, thetaX_corr, thetaY_corr, theta_corr)
    where theta_corr is the 3D polar angle: atan2(sqrt(px^2+py^2), pz).
    """
    if p3_det is None:
        return None, None, None, None

    px, py, pz = float(p3_det.X()), float(p3_det.Y()), float(p3_det.Z())
    pmag = float(p3_det.R())
    if pmag <= 0:
        return p3_det, None, None, None

    if clamp_vtx:
        vtxX_mm = max(vtx_min_mm, min(vtx_max_mm, vtxX_mm))
        vtxY_mm = max(vtx_min_mm, min(vtx_max_mm, vtxY_mm))

    # Current projected angles (radians)
    thetaX = math.atan2(px, pz)
    thetaY = math.atan2(py, pz)

    # Bias models (radians)
    bx = t0x + t1x * vtxX_mm
    by = t0y + t1y * vtxY_mm

    # Apply correction (subtract mean bias)
    thetaX_corr = thetaX - bx
    thetaY_corr = thetaY - by

    # Optional safety clamp on corrected angles
    if max_abs_angle_rad is not None:
        thetaX_corr = max(-max_abs_angle_rad, min(max_abs_angle_rad, thetaX_corr))
        thetaY_corr = max(-max_abs_angle_rad, min(max_abs_angle_rad, thetaY_corr))

    # Rebuild a UNIT direction from corrected projected angles
    tx = math.tan(thetaX_corr)
    ty = math.tan(thetaY_corr)

    inv_norm = 1.0 / math.sqrt(1.0 + tx*tx + ty*ty)
    ux = tx * inv_norm
    uy = ty * inv_norm
    uz = 1.0 * inv_norm

    # 3D polar angle from corrected direction
    theta_corr = math.atan2(math.sqrt(ux*ux + uy*uy), uz)

    # Scale to momentum magnitude (or not)
    scale = pmag if keep_pmag else 1.0
    px_c, py_c, pz_c = scale * ux, scale * uy, scale * uz

    if make_vec is None:
        try:
            p3_corr = p3_det.__class__(px_c, py_c, pz_c)
        except Exception:
            raise RuntimeError("apply_theta_bias_correction_det: please pass make_vec (e.g. ROOT.Math.XYZVector)")
    else:
        p3_corr = make_vec(px_c, py_c, pz_c)

    return p3_corr, thetaX_corr, thetaY_corr, theta_corr



def apply_pmag_frac_correction_det(
    p3_det,
    vtxY_mm: float,
    a0: float,
    a1: float,
    *,
    clamp_vtx: bool = True,
    vtx_min_mm: float = -1200.0,
    vtx_max_mm: float = 1200.0,
    max_abs_frac: float = 0.2,   # safety clamp: 20% by default
    make_vec=None,
):
    """
    Correct |p| bias using a linear model in vtxY:
      <dPmagFrac>(vtxY) = a0 + a1*vtxY_mm
    where dPmagFrac = (|p|reco - |p|true)/|p|true

    We correct reco magnitude:
      |p|corr = |p|reco / (1 + bias)

    Direction is preserved.
    """
    if p3_det is None:
        return None

    pmag = p3_det.R()
    if pmag <= 0:
        return p3_det

    if clamp_vtx:
        vtxY_mm = max(vtx_min_mm, min(vtx_max_mm, vtxY_mm))

    bias = a0 + a1 * vtxY_mm  # dimensionless
    # optional clamp to avoid crazy corrections
    if max_abs_frac is not None:
        bias = max(-max_abs_frac, min(max_abs_frac, bias))

    denom = 1.0 + bias
    if denom <= 0:
        return p3_det

    scale = 1.0 / denom
    px_c = p3_det.X() * scale
    py_c = p3_det.Y() * scale
    pz_c = p3_det.Z() * scale

    if make_vec is None:
        try:
            return p3_det.__class__(px_c, py_c, pz_c)
        except Exception:
            raise RuntimeError("apply_pmag_frac_correction_det: pass make_vec (e.g. ROOT.Math.XYZVector)")
    return make_vec(px_c, py_c, pz_c)


_flux_cache = {}

def _get_flux_hist(path, hname="flux_E_cvweighted"):
    key = (path, hname)
    if key not in _flux_cache:
        f = ROOT.TFile.Open(path)
        if not f or f.IsZombie():
            raise RuntimeError(f"Could not open flux file: {path}")
        h = f.Get(hname)
        if not h:
            raise RuntimeError(f"Could not find histogram {hname} in {path}")
        h = h.Clone(f"{h.GetName()}_{len(_flux_cache)}")
        h.SetDirectory(0)
        _flux_cache[key] = (f, h)
    return _flux_cache[key][1]

def get_flux_ratio_me_to_le(enu_gev, pdg, me_flux_tag,
                            flux_dir="/exp/minerva/app/users/qvuong/MAT_AL9/CC-NuE-XSec/custom_plotutils/data/flux",
                            min_den=1e-12,
                            max_ratio=10.0):
    pdg = int(pdg)

    h_le = _get_flux_hist(
        f"{flux_dir}/flux-gen2thin-pdg{pdg}-minerva1.root",
        "flux_E_cvweighted"
    )
    h_me = _get_flux_hist(
        f"{flux_dir}/flux-gen2thin-pdg{pdg}-minervame{me_flux_tag}.root",
        "flux_E_cvweighted"
    )

    x_le = h_le.GetXaxis()
    x_me = h_me.GetXaxis()

    # Reject energies outside histogram range instead of clamping
    if enu_gev < x_le.GetXmin() or enu_gev > x_le.GetXmax():
        return 0.0
    if enu_gev < x_me.GetXmin() or enu_gev > x_me.GetXmax():
        return 0.0

    b_le = x_le.FindBin(enu_gev)
    b_me = x_me.FindBin(enu_gev)

    if b_le < 1 or b_le > h_le.GetNbinsX():
        return 0.0
    if b_me < 1 or b_me > h_me.GetNbinsX():
        return 0.0

    le_val = h_le.GetBinContent(b_le)
    me_val = h_me.GetBinContent(b_me)

    if me_val <= min_den:
        return 0.0

    ratio = le_val / me_val

    if max_ratio is not None:
        ratio = min(ratio, max_ratio)

    return ratio

_trueEL_cache = {}
_trueEL_pdf_cache = {}

def _get_trueEL_hist(path, hname="ETrue_Length_CCNuE"):
    key = (path, hname)
    if key not in _trueEL_cache:
        f = ROOT.TFile.Open(path)
        if not f or f.IsZombie():
            raise RuntimeError(f"Could not open trueE-trueL file: {path}")
        h = f.Get(hname)
        if not h:
            raise RuntimeError(f"Could not find histogram {hname} in {path}")
        h = h.Clone(f"{h.GetName()}_{len(_trueEL_cache)}")
        h.SetDirectory(0)
        _trueEL_cache[key] = (f, h)
    return _trueEL_cache[key][1]

def GetNeutrinoTravelledLengthPDF(
    enu_gev,
    pdg,
    nue_file=f"/exp/minerva/data/users/qvuong/nu_e/kin_dist_mcleFHC_CCnue_trueEL_{TEST_TAG}_MAD.root",
    numu_file=f"/exp/minerva/data/users/qvuong/nu_mu/kin_dist_mcleFHC_CCnumu_trueEL_{TEST_TAG}_MAD.root",
    nue_hname="ETrue_Length_CCNuE",
    nuebar_hname="ETrue_Length_CCNuEWrongSign",
    numu_hname="ETrue_Length_CCNuMu",
    numubar_hname="ETrue_Length_CCNuMuWrongSign",
):
    """
    Return a normalized TH1 of P(L | Enu, pdg).

    Uses separate files for particles and antiparticles:
      pdg =  12  -> nue_file,     nue_hname
      pdg = -12  -> nue_file,     nuebar_hname
      pdg =  14  -> numu_file,    numu_hname
      pdg = -14  -> numu_file,    numubar_hname

    The returned histogram is cached by file, hist name, signed PDG, and E bin.
    Treat the returned histogram as read-only.
    """

    pdg = int(pdg)

    if pdg == 12:
        this_file = nue_file
        this_hname = nue_hname
    elif pdg == -12:
        this_file = nue_file
        this_hname = nuebar_hname
    elif pdg == 14:
        this_file = numu_file
        this_hname = numu_hname
    elif pdg == -14:
        this_file = numu_file
        this_hname = numubar_hname
    else:
        raise ValueError(
            "Unsupported PDG for GetNeutrinoTravelledLengthPDF: {}".format(pdg)
        )

    h2 = _get_trueEL_hist(this_file, this_hname)

    by = h2.GetYaxis().FindBin(enu_gev)
    by = max(1, min(by, h2.GetNbinsY()))

    cache_key = (this_file, this_hname, pdg, by)

    if cache_key in _trueEL_pdf_cache:
        return _trueEL_pdf_cache[cache_key]

    hL = h2.ProjectionX(
        "hL_pdf_{}_{}_{}".format(pdg, by, ROOT.TUUID().AsString()),
        by,
        by,
    )
    hL.SetDirectory(0)

    if hL.Integral() <= 0:
        hL.Delete()

        by1 = max(1, by - 1)
        by2 = min(h2.GetNbinsY(), by + 1)

        hL = h2.ProjectionX(
            "hL_pdf_wide_{}_{}_{}_{}".format(
                pdg,
                by1,
                by2,
                ROOT.TUUID().AsString(),
            ),
            by1,
            by2,
        )
        hL.SetDirectory(0)

    if hL.Integral() <= 0:
        hL.Delete()

        hL = h2.ProjectionX(
            "hL_pdf_all_{}_{}".format(pdg, ROOT.TUUID().AsString()),
            1,
            h2.GetNbinsY(),
        )
        hL.SetDirectory(0)

    integ = hL.Integral()
    if integ <= 0:
        hL.Delete()
        raise RuntimeError(
            "No valid L PDF found for pdg={}, Enu={}, file={}, hist={}".format(
                pdg,
                enu_gev,
                this_file,
                this_hname,
            )
        )

    hL.Scale(1.0 / integ)
    _trueEL_pdf_cache[cache_key] = hL

    return hL



# The base universe, define functions to be used for all universes.
# Construct XYZVector values in C++; repeated Python construction grows
# native memory in the ROOT 6.28.12 environment used for this selection.
if not ROOT.gInterpreter.Declare(r"""
#ifndef MINERVA_SELECTION_MATH_V1
#define MINERVA_SELECTION_MATH_V1
#include "Math/Vector3D.h"
namespace MinervaSelectionMathV1 {
    ROOT::Math::XYZVector MakeXYZVector(double x, double y, double z) {
        return ROOT::Math::XYZVector(x, y, z);
    }
}
#endif
"""):
    raise RuntimeError("Could not declare the selection XYZVector factory")
_make_xyzvector = ROOT.MinervaSelectionMathV1.MakeXYZVector


# Reuse the nominal beam rotation instead of constructing it per call.
_nominal_beam_rotation = None
_nominal_beam_rotation_angle = None

def _get_nominal_beam_rotation():
    global _nominal_beam_rotation, _nominal_beam_rotation_angle
    angle = float(SystematicsConfig.BEAM_ANGLE)
    if _nominal_beam_rotation is None:
        _nominal_beam_rotation = ROOT.Math.RotationX(angle)
        _nominal_beam_rotation_angle = angle
    elif angle != _nominal_beam_rotation_angle:
        _nominal_beam_rotation.SetAngle(angle)
        _nominal_beam_rotation_angle = angle
    return _nominal_beam_rotation


class CVPythonUniverse():
    is_pc = False
    def __init__(self, chain, nsigma = None): #nsigma is None for data because we don't shift data
        self.weight = None
        self.tuning_weight = None
        self.InitWithoutSuper(chain,nsigma)

    def InitWithoutSuper(self,chain,nsigma):
        self.weight = None
        self.tuning_weight = None
        self.nEntries = chain.GetEntries()
        self.mc = nsigma is not None
        self.chain=chain
        self.pcweighter = pcweight.MyWeighter

    def ResetWeight(self):
        self.weight = None

    def _is_truth_mode(self):
        """Truth ntuples lack reco branches (e.g. HasNoBackExitingTracks)."""
        try:
            if self.IsTruth():
                return True
        except Exception:
            pass
        try:
            tree = self.chain.GetTree()
            return tree is not None and tree.GetName() == "Truth"
        except Exception:
            return False

    def HasInclusiveMINOSMatch(self):
        """
        Inclusive CC MINOS matching definition.
        Matches MINERvA-101-Cross-Section:
            IsMinosMatchMuon()
            -> GetIsMinosMatchTrack()
            -> isMinosMatchTrack == 1
        """
        return self.GetInt("isMinosMatchTrack") == 1

    # magic function that allow direct access to TBranch by Universe.TBranch, but prohibit any python magic variable being generated.
    def __getattr__(self,attrName):
        def makelist(x):
            return list(makelist(_) for _ in x) if hasattr(x, "__getitem__") else x

        if attrName == "kin_cal" or attrName == "classifier":
            #the two attrs can't be in chainwrapper 
            raise AttributeError()

        if attrName ==  "pcweighter":
            print (self.ShortName())

        # determine the dimension of leaf.
        try:
            return makelist(self.LeafGetters[attrName](attrName))
        except KeyError:
            #havn't see this function. Got to figure out how to get it.
            i = ctypes.c_int(1)
            leaf = self.chain.GetLeaf(attrName,-1)
            type = leaf.GetTypeName()
            if leaf.GetLeafCounter(i) or i.value > 1:
                dimension=1
            else:
                dimension=type.count("vector")
            # Assuming type names are Double_t,Int_t,Bool_t,vector<vector<Double_t>>, use regex to match the type
            regex="(<|^)([A-Za-z]+)(_t|>|$)"
            type = re.search(regex,type).group(2).capitalize()

            self.LeafGetters[attrName] = getattr(self, "Get{}{}".format("" if dimension==0 else ("Vec" if dimension==1 else "VecOfVec"),type))

        return makelist(self.LeafGetters[attrName](attrName))

    # return text when you print this class object. must reimplement or __getattr__ will hijack the method resolution
    def __repr__(self):
        return self.LatexName()+" Universe at sigma: "+ str(self.GetSigma())

    @property
    def n_prongs(self):
        return self.GetInt("n_prongs")

    # keep a reference to kinematicsCalulator and eventClassifier such that other function can pull info from universe
    def LoadTools(self,kinematicCalculator,eventClassifier):
        self.kin_cal = kinematicCalculator
        self.classifier = eventClassifier

    def SetLeptonType(self):
        if abs(SystematicsConfig.AnaNuPDG) == 12: 
            self.LeptonTheta       = self.ElectronTheta ## <===== fixed beam 3D angle
            self.LeptonEnergy      = self.ElectronEnergy
            self.LeptonP3D_det     = self.ElectronP3D_det
            self.LeptonP3D         = self.ElectronP3D
            self.M_lep_sqr         =  M_e_sqr
            self.GetCorrection     = self.GetLeakageCorrection
            return True
        else:
            self.LeptonTheta       = self.GetThetamu        # angle in BEAM coord
            self.LeptonEnergy      = self.GetEmu
            self.LeptonP3D_det     = self.MuonP3D_det
            self.LeptonP3D         = self.MuonP3D_beam
            self.M_lep_sqr         =  M_mu_sqr
            self.GetCorrection     = self.GetNuEFuzz
            return False

    def New_True_L_Over_E(self):
        if "_cached_new_true_l_over_e" in self.__dict__:
            return self.__dict__["_cached_new_true_l_over_e"]

        enu_gev = self.mc_incomingE * 1e-3
        L = GetNeutrinoTravelledLength(enu_gev, self.mc_incoming)
        val = L / enu_gev if enu_gev > 0 else 0.0
        self.__dict__["_cached_new_true_l_over_e"] = val
        return val

    @property
    def nsigma(self):
        return self.GetSigma() if self.mc else None

    def GetWeight(self,bkgtuning=True):
        if self.weight is None:
            if self.nsigma is None:
                self.weight = 1
            else:
                self.weight = self.GetModelWeight() if self.is_pc else self.GetStandardWeight()
        if bkgtuning and self.nsigma is None:
            if self.tuning_weight is None:
                self.tuning_weight = self.pcweighter.GetWeight(self)
            return self.weight *self.tuning_weight
        else:
            return self.weight

    def GetStandardWeight(self):

        active_tunes = [
            USE_MNVTUNE_V1,
            USE_MNVTUNE_V4P3P0,
            USE_MNVTUNE_V4P3P1,
            USE_MNVTUNE_V4P4P1,
        ]

        if sum(active_tunes) != 1:
            raise RuntimeError("Exactly one MINERvA tune must be active.")

        if USE_MNVTUNE_V1:
            return self.GetStandardWeightV1()

        if USE_MNVTUNE_V4P3P0:
            return self.GetStandardWeightV4p3p0()

        if USE_MNVTUNE_V4P3P1:
            return self.GetStandardWeightV4p3p1()

        if USE_MNVTUNE_V4P4P1:
            return self.GetStandardWeightV4p4p1()

        # Leave existing legacy v4 implementation below.
        weight = 1.0
        weight *= self.GetGenieWeight()

        # --------------------------------------------------
        # Flux CV
        # --------------------------------------------------
        pdg = self.mc_incoming

        if SystematicsConfig.USE_SWAPPED:
            if pdg == 12:
                pdg = 14
            elif pdg == -12:
                pdg = -14
            elif pdg == 14:
                pdg = 12
            elif pdg == -14:
                pdg = -12
            else:
                raise ValueError(
                    "Unexpected incoming neutrino PDG: {}".format(pdg)
                )

        weight *= self.GetFluxAndCVWeight(self.mc_incomingE * 1e-3, pdg)
        # weight *= get_flux_ratio_me_to_le(self.mc_incomingE * 1e-3, self.mc_incoming, "1N")

        if SystematicsConfig.USE_SWAPPED:
            weight *= get_swapped_flux_ratio(self)

        # ------------------------------------------------------------
        # Low-recoil 2p2h CV correction: invalid truth-kinematics guard
        # ------------------------------------------------------------
        #
        # Motivation (October 2026):
        # During validation of the MINERvA LE p8 CCnumubar selection,
        # several MC files contained NaN histogram bins, which propagated
        # through madd and caused the merged distributions to become
        # unusable.
        #
        # Event-level debugging traced the problem to the MAT
        # GetLowRecoil2p2hWeight() calculation. An example was a
        # CC antineutrino-electron MEC event (mc_intType == 8) on carbon
        # with:
        #
        #   true Enu = 40.07 GeV
        #   mc_Q2    = -99999 GeV^2 (invalid sentinel)
        #   mc_w     =  99999 GeV   (invalid sentinel)
        #   q0       = 13.46 GeV
        #   q3       = NaN
        #
        # Inspection of MAT-MINERvA showed that Getq3True() derives q3
        # from the truth kinematics, while the 2p2h reweighter directly
        # evaluates a 2D Gaussian in (q0, q3), without checking whether
        # these inputs are finite. Consequently, invalid truth kinematics
        # can produce a NaN 2p2h weight and contaminate the entire CV
        # histogram bin.
        #
        # Safeguard:
        # For eligible MEC events on nuclear targets, evaluate the MAT
        # correction only when both q0 and q3 are finite. Otherwise,
        # assign a unity 2p2h correction while retaining the event and
        # all other CV-weight components.
        #
        # This avoids passing invalid inputs into MAT and preserves
        # valid events without introducing arbitrary Q2 or W cutoffs.
        # The unity fallback is an analysis-level numerical safeguard,
        # not a fallback explicitly prescribed by MAT.
        #
        # IMPORTANT:
        # Monitor the number and properties of affected events. The
        # fallback should be validated for the physics analysis, and
        # 2p2h systematic universes must be checked separately because
        # their weight ratios can encounter the same invalid kinematics.
        # ------------------------------------------------------------
        # Undefined MAT 2p2h correction due to nonfinite q0/q3:
        # use unity for this component only; do not discard the event.
        w_2p2h = 1.0

        if self._low_recoil_2p2h_applies():

            q0 = self.Getq0True() * 1e-3
            q3 = self.Getq3True() * 1e-3

            if math.isfinite(q0) and math.isfinite(q3):
                w_2p2h = self.GetLowRecoil2p2hWeight()

                if not math.isfinite(w_2p2h):
                    raise RuntimeError(
                        "Nonfinite 2p2h weight with finite q0/q3"
                    )

            else:
                if not hasattr(CVPythonUniverse, "_invalid_2p2h_count"):
                    CVPythonUniverse._invalid_2p2h_count = 0

                CVPythonUniverse._invalid_2p2h_count += 1

                if CVPythonUniverse._invalid_2p2h_count <= 20:
                    print(
                        "[INVALID 2P2H KINEMATICS]",
                        "count =", CVPythonUniverse._invalid_2p2h_count,
                        "q0 =", q0,
                        "q3 =", q3,
                        "mc_Q2 =", self.mc_Q2,
                        "mc_intType =", self.mc_intType,
                        "targetZ =", self.mc_targetZ,
                        "fallback_weight = 1.0",
                        flush=True,
                    )

        weight *= w_2p2h



        weight *= self.GetRPAWeight()
        weight *= self.GetMyLowQ2PiWeight() # using MENU1PI for Aaron's result
        weight *= self.GetGeantHadronWeight()
        weight *= self.GetMyMinosEfficiencyWeight()

        ### MnvTune v4.3.1 block below ###
        #weight *= self.GetTargetMassWeight() # 
        # weight *= self.GetCOHPionWeight() # Alejandro Ramirez's Result
        if V1_ADD_COH and V1_ADD_LE_COH:
            raise RuntimeError(
                "Choose either ME coherent weighting or LE coherent weighting, not both."
            )

        if V1_ADD_COH:
            # ME theta_pi x E_pi coherent correction
            weight *= self.GetCOHPionWeight()

        if V1_ADD_LE_COH:
            # LE prescription
            weight *= self.GetLECOHPionWeight()



        if self.mc_intType == 4:
            weight *= 1.4368 # diffractive coherent reweight from Aaron Mislivec

        return weight

    def _low_recoil_2p2h_applies(self):
        # Nominal low-recoil correction: MEC on nuclear targets only.
        return self.mc_intType == 8 and self.mc_targetZ >= 2

    def GetStandardWeightV4p3p0(self):
        """
        MINERvA Tune v4.3.0 central-value event weight.

        Generator corrections:
        - NonResPi reduction
        - Full deuterium bubble-chamber fit
        - Valencia QE RPA
        - LE low-recoil Valencia 2p2h fit
        - MENU1PI low-Q2 pion correction
        - ME coherent pion correction
        - Diffractive correction (hydrogen only)

        No QE z-expansion or elastic-FSI bug-fix weight.

        Detector corrections are controlled separately.
        """

        weight = 1.0

        # --------------------------------------------------
        # GENIE CV: NonResPi + full deuterium fit
        # --------------------------------------------------
        # Configured through SetNonResPiReweight(True),
        # SetDeuteriumGeniePiTune(True), and
        # SetZExpansionFaReweight(False).
        weight *= self.GetGenieWeight()

        # --------------------------------------------------
        # Flux CV
        # --------------------------------------------------
        pdg = self.mc_incoming

        if SystematicsConfig.USE_SWAPPED:
            if pdg == 12:
                pdg = 14
            elif pdg == -12:
                pdg = -14
            elif pdg == 14:
                pdg = 12
            elif pdg == -14:
                pdg = -12
            else:
                raise ValueError(
                    "Unexpected incoming neutrino PDG: {}".format(pdg)
                )

        weight *= self.GetFluxAndCVWeight(self.mc_incomingE * 1e-3, pdg)
        # weight *= get_flux_ratio_me_to_le(self.mc_incomingE * 1e-3, self.mc_incoming, "1N")

        if SystematicsConfig.USE_SWAPPED:
            weight *= get_swapped_flux_ratio(self)


        # ------------------------------------------------------------
        # Low-recoil 2p2h CV correction: invalid truth-kinematics guard
        # ------------------------------------------------------------
        #
        # Motivation (October 2026):
        # During validation of the MINERvA LE p8 CCnumubar selection,
        # several MC files contained NaN histogram bins, which propagated
        # through madd and caused the merged distributions to become
        # unusable.
        #
        # Event-level debugging traced the problem to the MAT
        # GetLowRecoil2p2hWeight() calculation. An example was a
        # CC antineutrino-electron MEC event (mc_intType == 8) on carbon
        # with:
        #
        #   true Enu = 40.07 GeV
        #   mc_Q2    = -99999 GeV^2 (invalid sentinel)
        #   mc_w     =  99999 GeV   (invalid sentinel)
        #   q0       = 13.46 GeV
        #   q3       = NaN
        #
        # Inspection of MAT-MINERvA showed that Getq3True() derives q3
        # from the truth kinematics, while the 2p2h reweighter directly
        # evaluates a 2D Gaussian in (q0, q3), without checking whether
        # these inputs are finite. Consequently, invalid truth kinematics
        # can produce a NaN 2p2h weight and contaminate the entire CV
        # histogram bin.
        #
        # Safeguard:
        # For eligible MEC events on nuclear targets, evaluate the MAT
        # correction only when both q0 and q3 are finite. Otherwise,
        # assign a unity 2p2h correction while retaining the event and
        # all other CV-weight components.
        #
        # This avoids passing invalid inputs into MAT and preserves
        # valid events without introducing arbitrary Q2 or W cutoffs.
        # The unity fallback is an analysis-level numerical safeguard,
        # not a fallback explicitly prescribed by MAT.
        #
        # IMPORTANT:
        # Monitor the number and properties of affected events. The
        # fallback should be validated for the physics analysis, and
        # 2p2h systematic universes must be checked separately because
        # their weight ratios can encounter the same invalid kinematics.
        # ------------------------------------------------------------
        # Undefined MAT 2p2h correction due to nonfinite q0/q3:
        # use unity for this component only; do not discard the event.
        w_2p2h = 1.0

        if self._low_recoil_2p2h_applies():

            q0 = self.Getq0True() * 1e-3
            q3 = self.Getq3True() * 1e-3

            if math.isfinite(q0) and math.isfinite(q3):
                w_2p2h = self.GetLowRecoil2p2hWeight()

                if not math.isfinite(w_2p2h):
                    raise RuntimeError(
                        "Nonfinite 2p2h weight with finite q0/q3"
                    )

            else:
                if not hasattr(CVPythonUniverse, "_invalid_2p2h_count"):
                    CVPythonUniverse._invalid_2p2h_count = 0

                CVPythonUniverse._invalid_2p2h_count += 1

                if CVPythonUniverse._invalid_2p2h_count <= 20:
                    print(
                        "[INVALID 2P2H KINEMATICS]",
                        "count =", CVPythonUniverse._invalid_2p2h_count,
                        "q0 =", q0,
                        "q3 =", q3,
                        "mc_Q2 =", self.mc_Q2,
                        "mc_intType =", self.mc_intType,
                        "targetZ =", self.mc_targetZ,
                        "fallback_weight = 1.0",
                        flush=True,
                    )

        weight *= w_2p2h

        # --------------------------------------------------
        # Valencia QE RPA
        # --------------------------------------------------
        weight *= self.GetRPAWeight()

        # --------------------------------------------------
        # Low-Q2 pion correction: Aaron / MENU1PI
        # --------------------------------------------------
        if V4P3P0_ADD_LOWQ2PI:
            weight *= self.GetMyLowQ2PiWeight(
                V4P3P0_LOWQ2PI_CHANNEL
            )

        # --------------------------------------------------
        # Coherent-pion correction: LE or ME prescription
        # --------------------------------------------------
        if V4P3P0_ADD_LE_COH and V4P3P0_ADD_ME_COH:
            raise RuntimeError(
                "Choose either LE or ME coherent weighting, not both."
            )

        if V4P3P0_ADD_LE_COH:
            weight *= self.GetLECOHPionWeight()

        if V4P3P0_ADD_ME_COH:
            weight *= self.GetCOHPionWeight()

        # --------------------------------------------------
        # Diffractive coherent correction
        # Hydrogen only
        # --------------------------------------------------
        if (
            V4P3P0_ADD_DIFFRACTIVE
            and self.mc_intType == 4
            and self.mc_targetZ == 1
        ):
            weight *= 1.4368

        # --------------------------------------------------
        # Detector / reconstruction corrections
        # --------------------------------------------------
        if V4P3P0_ADD_GEANT_HADRON:
            weight *= self.GetGeantHadronWeight()

        if V4P3P0_ADD_MINOS_EFFICIENCY:
            weight *= self.GetMyMinosEfficiencyWeight()

        return weight


    def GetStandardWeightV4p3p1(self):
        """
        MINERvA Tune v4.3.1 central-value event weight.

        v4.3.1 = v4.3.0 + GENIE elastic-FSI bug fix.

        Retains:
        - NonResPi and full deuterium bubble-chamber fit
        - Flux CV
        - Valencia 2p2h, with invalid-kinematics safeguard
        - Valencia RPA
        - MENU1PI low-Q2 pion correction
        - ME coherent pion correction
        - Hydrogen diffractive correction
        - Configured GEANT neutron CV and MINOS corrections

        Adds:
        - GENIE elastic-FSI correction
        """

        weight = self.GetStandardWeightV4p3p0()

        # # GENIE elastic-FSI bug fix
        # # OLD FSI IMPLEMENTATION
        # weight *= self.GetFSIWeight(1)

        # CORRECT FSI IMPLEMENTATION
        if self.mc_intType in (1, 2, 8):
            weight *= self.GetFSIWeight(1)

        return weight


    def GetStandardWeightV4p4p1(self):
        """
        MINERvA Tune v4.4.1 central-value weight.

        Core corrections:
        - NonResPi reduction
        - Full deuterium bubble-chamber tune
        - QE axial form factor z-expansion
        - GENIE elastic-FSI bug fix
        - Valencia RPA
        - LE low-recoil Valencia 2p2h fit

        Optional corrections are controlled by the
        V4P4P1_ADD_* configuration flags.
        """

        weight = 1.0

        # --------------------------------------------------
        # GENIE CV
        # NonResPi + deuterium + z-expansion
        # --------------------------------------------------
        # Switches configured in GetAllSystematicsUniverses().
        weight *= self.GetGenieWeight()

        # # GENIE elastic-FSI bug fix
        # # OLD FSI IMPLEMENTATION
        # weight *= self.GetFSIWeight(1)

        # CORRECT FSI IMPLEMENTATION
        if self.mc_intType in (1, 2, 8):
            weight *= self.GetFSIWeight(1)

        # --------------------------------------------------
        # Flux CV
        # --------------------------------------------------
        pdg = self.mc_incoming

        if SystematicsConfig.USE_SWAPPED:
            if pdg == 12:
                pdg = 14
            elif pdg == -12:
                pdg = -14
            elif pdg == 14:
                pdg = 12
            elif pdg == -14:
                pdg = -12
            else:
                raise ValueError(
                    "Unexpected incoming neutrino PDG: {}".format(pdg)
                )

        weight *= self.GetFluxAndCVWeight(self.mc_incomingE * 1e-3, pdg)
        # weight *= get_flux_ratio_me_to_le(self.mc_incomingE * 1e-3, self.mc_incoming, "1N")

        if SystematicsConfig.USE_SWAPPED:
            weight *= get_swapped_flux_ratio(self)


        # ------------------------------------------------------------
        # Low-recoil 2p2h CV correction: invalid truth-kinematics guard
        # ------------------------------------------------------------
        #
        # Motivation (October 2026):
        # During validation of the MINERvA LE p8 CCnumubar selection,
        # several MC files contained NaN histogram bins, which propagated
        # through madd and caused the merged distributions to become
        # unusable.
        #
        # Event-level debugging traced the problem to the MAT
        # GetLowRecoil2p2hWeight() calculation. An example was a
        # CC antineutrino-electron MEC event (mc_intType == 8) on carbon
        # with:
        #
        #   true Enu = 40.07 GeV
        #   mc_Q2    = -99999 GeV^2 (invalid sentinel)
        #   mc_w     =  99999 GeV   (invalid sentinel)
        #   q0       = 13.46 GeV
        #   q3       = NaN
        #
        # Inspection of MAT-MINERvA showed that Getq3True() derives q3
        # from the truth kinematics, while the 2p2h reweighter directly
        # evaluates a 2D Gaussian in (q0, q3), without checking whether
        # these inputs are finite. Consequently, invalid truth kinematics
        # can produce a NaN 2p2h weight and contaminate the entire CV
        # histogram bin.
        #
        # Safeguard:
        # For eligible MEC events on nuclear targets, evaluate the MAT
        # correction only when both q0 and q3 are finite. Otherwise,
        # assign a unity 2p2h correction while retaining the event and
        # all other CV-weight components.
        #
        # This avoids passing invalid inputs into MAT and preserves
        # valid events without introducing arbitrary Q2 or W cutoffs.
        # The unity fallback is an analysis-level numerical safeguard,
        # not a fallback explicitly prescribed by MAT.
        #
        # IMPORTANT:
        # Monitor the number and properties of affected events. The
        # fallback should be validated for the physics analysis, and
        # 2p2h systematic universes must be checked separately because
        # their weight ratios can encounter the same invalid kinematics.
        # ------------------------------------------------------------
        # Undefined MAT 2p2h correction due to nonfinite q0/q3:
        # use unity for this component only; do not discard the event.
        w_2p2h = 1.0

        if self._low_recoil_2p2h_applies():

            q0 = self.Getq0True() * 1e-3
            q3 = self.Getq3True() * 1e-3

            if math.isfinite(q0) and math.isfinite(q3):
                w_2p2h = self.GetLowRecoil2p2hWeight()

                if not math.isfinite(w_2p2h):
                    raise RuntimeError(
                        "Nonfinite 2p2h weight with finite q0/q3"
                    )

            else:
                if not hasattr(CVPythonUniverse, "_invalid_2p2h_count"):
                    CVPythonUniverse._invalid_2p2h_count = 0

                CVPythonUniverse._invalid_2p2h_count += 1

                if CVPythonUniverse._invalid_2p2h_count <= 20:
                    print(
                        "[INVALID 2P2H KINEMATICS]",
                        "count =", CVPythonUniverse._invalid_2p2h_count,
                        "q0 =", q0,
                        "q3 =", q3,
                        "mc_Q2 =", self.mc_Q2,
                        "mc_intType =", self.mc_intType,
                        "targetZ =", self.mc_targetZ,
                        "fallback_weight = 1.0",
                        flush=True,
                    )

        weight *= w_2p2h

        # --------------------------------------------------
        # Valencia RPA
        # --------------------------------------------------
        weight *= self.GetRPAWeight()

        # --------------------------------------------------
        # Optional coherent pion corrections
        # --------------------------------------------------
        if V4P4P1_ADD_LE_COH and V4P4P1_ADD_ME_COH:
            raise RuntimeError(
                "Choose either LE or ME coherent weighting, not both."
            )

        if V4P4P1_ADD_LE_COH:
            weight *= self.GetLECOHPionWeight()

        if V4P4P1_ADD_ME_COH:
            weight *= self.GetCOHPionWeight()

        # --------------------------------------------------
        # Optional diffractive correction
        # Hydrogen only
        # --------------------------------------------------
        if (
            V4P4P1_ADD_DIFFRACTIVE
            and self.mc_intType == 4
            and self.mc_targetZ == 1
        ):
            weight *= 1.4368

        # --------------------------------------------------
        # Detector / reconstruction corrections
        # --------------------------------------------------
        weight *= self.GetGeantHadronWeight()
        weight *= self.GetMyMinosEfficiencyWeight()

        return weight

    def GetStandardWeightV1(self):

        weight = 1.0

        # ------------------------------------------------------------
        # GENIE / V1 pion tune
        # ------------------------------------------------------------

        if V1_ADD_DEUTERIUM:
            # With:
            #   NonResPi = ON
            #   Deuterium = ON
            #   z-exp = OFF
            #
            # GetGenieWeight() is exactly:
            #   NonResPi * Deuterium
            weight *= self.GetGenieWeight()

        else:
            # Original validated V1 baseline:
            # Non-resonant pion suppression only.
            rvn1pi = self.GetVecElem("truth_genie_wgt_Rvn1pi", 2)
            rvp1pi = self.GetVecElem("truth_genie_wgt_Rvp1pi", 2)

            is_nonrespi = (rvn1pi < 1.0) or (rvp1pi < 1.0)
            weight *= 0.43 if is_nonrespi else 1.0

        # --------------------------------------------------
        # Flux CV
        # --------------------------------------------------
        pdg = self.mc_incoming

        if SystematicsConfig.USE_SWAPPED:
            if pdg == 12:
                pdg = 14
            elif pdg == -12:
                pdg = -14
            elif pdg == 14:
                pdg = 12
            elif pdg == -14:
                pdg = -12
            else:
                raise ValueError(
                    "Unexpected incoming neutrino PDG: {}".format(pdg)
                )

        weight *= self.GetFluxAndCVWeight(self.mc_incomingE * 1e-3, pdg)
        # weight *= get_flux_ratio_me_to_le(self.mc_incomingE * 1e-3, self.mc_incoming, "1N")

        if SystematicsConfig.USE_SWAPPED:
            weight *= get_swapped_flux_ratio(self)


        # ------------------------------------------------------------
        # Low-recoil 2p2h CV correction: invalid truth-kinematics guard
        # ------------------------------------------------------------
        #
        # Motivation (October 2026):
        # During validation of the MINERvA LE p8 CCnumubar selection,
        # several MC files contained NaN histogram bins, which propagated
        # through madd and caused the merged distributions to become
        # unusable.
        #
        # Event-level debugging traced the problem to the MAT
        # GetLowRecoil2p2hWeight() calculation. An example was a
        # CC antineutrino-electron MEC event (mc_intType == 8) on carbon
        # with:
        #
        #   true Enu = 40.07 GeV
        #   mc_Q2    = -99999 GeV^2 (invalid sentinel)
        #   mc_w     =  99999 GeV   (invalid sentinel)
        #   q0       = 13.46 GeV
        #   q3       = NaN
        #
        # Inspection of MAT-MINERvA showed that Getq3True() derives q3
        # from the truth kinematics, while the 2p2h reweighter directly
        # evaluates a 2D Gaussian in (q0, q3), without checking whether
        # these inputs are finite. Consequently, invalid truth kinematics
        # can produce a NaN 2p2h weight and contaminate the entire CV
        # histogram bin.
        #
        # Safeguard:
        # For eligible MEC events on nuclear targets, evaluate the MAT
        # correction only when both q0 and q3 are finite. Otherwise,
        # assign a unity 2p2h correction while retaining the event and
        # all other CV-weight components.
        #
        # This avoids passing invalid inputs into MAT and preserves
        # valid events without introducing arbitrary Q2 or W cutoffs.
        # The unity fallback is an analysis-level numerical safeguard,
        # not a fallback explicitly prescribed by MAT.
        #
        # IMPORTANT:
        # Monitor the number and properties of affected events. The
        # fallback should be validated for the physics analysis, and
        # 2p2h systematic universes must be checked separately because
        # their weight ratios can encounter the same invalid kinematics.
        # ------------------------------------------------------------
        # Undefined MAT 2p2h correction due to nonfinite q0/q3:
        # use unity for this component only; do not discard the event.
        w_2p2h = 1.0

        if self._low_recoil_2p2h_applies():

            q0 = self.Getq0True() * 1e-3
            q3 = self.Getq3True() * 1e-3

            if math.isfinite(q0) and math.isfinite(q3):
                w_2p2h = self.GetLowRecoil2p2hWeight()

                if not math.isfinite(w_2p2h):
                    raise RuntimeError(
                        "Nonfinite 2p2h weight with finite q0/q3"
                    )

            else:
                if not hasattr(CVPythonUniverse, "_invalid_2p2h_count"):
                    CVPythonUniverse._invalid_2p2h_count = 0

                CVPythonUniverse._invalid_2p2h_count += 1

                if CVPythonUniverse._invalid_2p2h_count <= 20:
                    print(
                        "[INVALID 2P2H KINEMATICS]",
                        "count =", CVPythonUniverse._invalid_2p2h_count,
                        "q0 =", q0,
                        "q3 =", q3,
                        "mc_Q2 =", self.mc_Q2,
                        "mc_intType =", self.mc_intType,
                        "targetZ =", self.mc_targetZ,
                        "fallback_weight = 1.0",
                        flush=True,
                    )

        weight *= w_2p2h



        # ------------------------------------------------------------
        # RPA
        # ------------------------------------------------------------
        weight *= self.GetRPAWeight()

        # ------------------------------------------------------------
        # Optional later tune components
        # ------------------------------------------------------------
        if V1_ADD_LOWQ2PI:
            weight *= self.GetMyLowQ2PiWeight(
                V1_LOWQ2PI_CHANNEL
            )

        if V1_ADD_COH and V1_ADD_LE_COH:
            raise RuntimeError(
                "Choose either ME coherent weighting or LE coherent weighting, not both."
            )

        if V1_ADD_COH:
            # ME theta_pi x E_pi coherent correction
            weight *= self.GetCOHPionWeight()

        if V1_ADD_LE_COH:
            # LE prescription
            weight *= self.GetLECOHPionWeight()

        if V1_ADD_DIFFCOH and self.mc_intType == 4:
            weight *= 1.4368

        # ------------------------------------------------------------
        # Detector / reconstruction corrections
        # ------------------------------------------------------------
        weight *= self.GetGeantHadronWeight()
        weight *= self.GetMyMinosEfficiencyWeight()

        return weight


    def GetMyMinosEfficiencyWeight(self):
        if self._is_truth_mode():
            return 1.0

        w_raw = self.GetMinosEfficiencyWeight()

        if self.HasNoBackExitingTracks:
            return 1.0
        else:
            return w_raw


    def GetMyLowQ2PiWeight(self, channel=None):
        if channel is None:
            channel = SystematicsConfig.LowQ2PiWeightChannel

        if channel is None:
            return 1.0

        return self.GetLowQ2PiWeight(channel.upper())

    def GetOldBroadMENU1PIWeight(self):
        if self.mc_current != 1 or self.mc_intType != 2:
            return 1.0

        return ROOT.PlotUtils.weight_lowq2pi().getWeight(
            self.mc_Q2 * 1e-6,
            "MENU1PI",
            0
        )


    def GetModelWeight(self):
        w = GetModelWeight(self, 'Eel',"Pi0") # (Ee, Theta, ETh), (PCElectron, PCPhoton, PCPi0) 
        return w

    def GetLECOHPionWeight(self):
        """
        LE coherent-pion prescription from the MINERvA tune documentation:

        coherent event with true E_pi < 0.5 GeV -> weight 0.5
        otherwise                              -> weight 1.0

        E_pi is the true final-state pion total energy.
        """

        # Only coherent interactions
        if self.mc_intType != 4:
            return 1.0

        # Find the charged final-state pion
        for i in range(self.mc_nFSPart):
            try:
                pdg = self.mc_FSPartPDG[i]
            except Exception:
                continue

            if abs(pdg) != 211:
                continue

            true_epi_gev = self.mc_FSPartE[i] / 1000.0

            if true_epi_gev < 0.5:
                return 0.5

            return 1.0

        # No charged pion found
        return 1.0

    def GetCOHPionWeight(self):
        def GetTrueHighEpi():
            nFSpi = self.mc_nFSPart
            pionE = -1.0
            pionKE = -1.0
            for i in range(nFSpi):
                try:
                    pdg = self.mc_FSPartPDG[i]
                except:
                    continue

                if pdg != 211:
                    continue
                energy = self.mc_FSPartE[i]
                mass = 139.569
                tpi = energy - mass
                if tpi >= pionKE:
                    pionKE = tpi
                    pionE = energy
            return pionE

        def GetTrueAngleHighTpi():
            nFSpi = self.mc_nFSPart
            angle = -9999 #WRTbeam and in degrees
            pionKE = 0.0
            idk = -9999
            for i in range(nFSpi):
                try:
                    pdg = self.mc_FSPartPDG[i]
                except:
                    continue

                if pdg != 211:
                    continue
                energy = self.mc_FSPartE[i]
                mass = 139.569
                tpi = energy - mass
                if tpi >= pionKE:
                    pionKE = tpi
                    pimomentumvec = ROOT.TVector3(self.mc_FSPartPx[i], self.mc_FSPartPy[i],self.mc_FSPartPz[i])
                    r = _get_nominal_beam_rotation()
                    s=r(pimomentumvec)
                    deg_wrtb = s.Theta()
                    angle = deg_wrtb

            #Making sure angle is only between 0 and pi
            if angle < 0.0:
                angle = -1.0*angle
            if angle > math.pi:
                angle = 2.0*math.pi - angle
            return angle*180./math.pi # Degrees
       
        weight = 1.0
        if self.mc_intType != 4:
           return 1.0
        elif self.mc_intType == 4:
           npi = self.mc_FSPartPDG.count(211)
           if npi == 0:
               return 1.0
           angle = GetTrueAngleHighTpi()
           epi = GetTrueHighEpi()/1000. # This is supposed to be the energy of the pion!!!! 
           if epi < 0:
               return 1.0
           else:
               weight *= self.GetCoherentPiWeight(angle, epi) #Inputs are in Degrees and GeVi
               return weight
        else:
            return 1.0



    def IsCCNucleonPion(self):
        npion = 0

        for i in range(self.mc_nFSPart):
            pdg = self.mc_FSPartPDG[i]

            if self.mc_incoming == 14 and pdg == 211:
                npion += 1
            elif self.mc_incoming == -14 and pdg == -211:
                npion += 1

        return (
            self.mc_w < 1400.0
            and npion == 1
            and self.mc_current == 1
            and self.mc_intType in (2, 3)
        )

    def GetDiagnosticLowQ2PiWeight(self, channel):
        channel = channel.upper()

        if channel == "MENU1PI":
            if not self.IsCCNucleonPion():
                return 1.0
        else:
            if not (self.mc_current == 1 and self.mc_intType == 2):
                return 1.0

        return ROOT.PlotUtils.weight_lowq2pi().getWeight(
            self.mc_Q2 * 1e-6,
            channel,
            0,
            self.mc_targetNucleus
        )

    #################### functions to be overide in systematics shift universes #################
    # #### Electron reconstruction without angular-bias correction.
    # #### Retains the EM energy shift and detector-to-beam rotation.
    # def ElectronEnergyRaw(self):
    #     return self.GetVecElem("prong_part_E",0,3)

    # @Utilities.decorator_ReLU
    # def ElectronEnergy(self):
    #     return self.ElectronEnergyRaw() + self.GetEMEnergyShift() #+ self.GetLeakageCorrection()

    # ## ORIGINAL electron momentum calculation in DET coord, which assumes the momentum to be in DET coord
    # def ElectronP3D_det(self):
    #     electronp = self.GetVecOfVecDouble("prong_part_E")
    #     scale = self.GetEMEnergyShift()/electronp[0][3] if (electronp[0][3]>0) else 0
    #     p = ROOT.Math.XYZVector(*tuple(list(electronp[0])[:3]))*(1+scale)
    #     return p

    # def ElectronP3D(self):
    #     p_det = self.ElectronP3D_det()
    #     rotation = ROOT.Math.RotationX(SystematicsConfig.BEAM_ANGLE)
    #     return rotation(p_det)



    # #### Yes correction: angle only, no momentum-magnitude correction
    # def ElectronP3D_det(self):
    #     # ---- 0) build uncorrected p(det) from branches + existing EM energy shift ----
    #     electronp = self.GetVecOfVecDouble("prong_part_E")
    #     scale = self.GetEMEnergyShift()/electronp[0][3] if (electronp[0][3] > 0) else 0.0
    #     p_det = ROOT.Math.XYZVector(*tuple(list(electronp[0])[:3])) * (1.0 + scale)

    #     # ---- 1) get vertex (mm) ----
    #     vx = float(self.vtx[0])
    #     vy = float(self.vtx[1])

    #     make_vec = ROOT.Math.XYZVector

    #     # ---- 2) apply direction correction only; keep |p| unchanged ----
    #     p_det_corr, thetaX_corr, thetaY_corr, theta_corr = apply_theta_bias_correction_det(
    #         p_det,
    #         vx, vy,
    #         # This is nu+e fit parameters
    #         # We use nu+e angle correction coefficients for both nu+e and CCnue
    #         # # OLD p6 coefficients
    #         # t0x=0.0001289, t1x=1.402e-05,
    #         # t0y=0.001007,  t1y=1.87e-05,
    #         # # p8 coefficients before hadron reweights
    #         # t0x=0.000486, t1x=1.392e-05,
    #         # t0y=0.0008169,  t1y=1.969e-05,
    #         # # NEW p8 coefficients AFTER hadron reweight (ME FV)
    #         # t0x=0.0005425, t1x=1.389e-05,
    #         # t0y=0.0007356,  t1y=1.953e-05,
    #         # NEW p8 coefficients AFTER hadron reweight (inclusive FV)
    #         t0x=0.0005755, t1x=1.429e-05,
    #         t0y=0.0007915,  t1y=1.951e-05,
    #         clamp_vtx=True,
    #         vtx_min_mm=-1200.0,
    #         vtx_max_mm=1200.0,
    #         keep_pmag=True,
    #         make_vec=make_vec,
    #     )

    #     return p_det_corr


    # def ElectronP3D_det_noEMshift(self):
    #     # Build unshifted p(det) from branches, with NO EM energy shift scaling
    #     electronp = self.GetVecOfVecDouble("prong_part_E")
    #     p_det = ROOT.Math.XYZVector(*tuple(list(electronp[0])[:3]))

    #     vx = float(self.vtx[0])
    #     vy = float(self.vtx[1])

    #     make_vec = ROOT.Math.XYZVector

    #     # Direction correction only; keep |p| unchanged
    #     p_det_corr, _, _, _ = apply_theta_bias_correction_det(
    #         p_det,
    #         vx, vy,
    #         # This is nu+e fit parameters
    #         # We use nu+e angle correction coefficients for both nu+e and CCnue
    #         # # OLD p6 coefficients
    #         # t0x=0.0001289, t1x=1.402e-05,
    #         # t0y=0.001007,  t1y=1.87e-05,
    #         # # p8 coefficients before hadron reweights
    #         # t0x=0.000486, t1x=1.392e-05,
    #         # t0y=0.0008169,  t1y=1.969e-05,
    #         # # NEW p8 coefficients AFTER hadron reweight (ME FV)
    #         # t0x=0.0005425, t1x=1.389e-05,
    #         # t0y=0.0007356,  t1y=1.953e-05,
    #         # NEW p8 coefficients AFTER hadron reweight (inclusive FV)
    #         t0x=0.0005755, t1x=1.429e-05,
    #         t0y=0.0007915,  t1y=1.951e-05,
    #         clamp_vtx=True,
    #         vtx_min_mm=-1200.0,
    #         vtx_max_mm=1200.0,
    #         keep_pmag=True,
    #         make_vec=make_vec,
    #     )

    #     return p_det_corr


    # ## Electron momentum in BEAM coord:
    # ## - get angle-corrected momentum in DET coord
    # ## - rotate into beam coord
    # def ElectronP3D(self):
    #     p_det_corr = self.ElectronP3D_det()

    #     r = ROOT.Math.RotationX(SystematicsConfig.BEAM_ANGLE)
    #     p_beam = r(p_det_corr)

    #     if p_beam is None:
    #         print(p_det_corr, r)

    #     return p_beam


    # # Keep electron energy branch-based, since we are NOT applying
    # # a momentum-magnitude correction anymore.
    # def ElectronEnergyRaw(self):
    #     return self.GetVecElem("prong_part_E", 0, 3)


    # @Utilities.decorator_ReLU
    # def ElectronEnergy(self):
    #     return self.ElectronEnergyRaw() + self.GetEMEnergyShift()
    # #### Yes correction: angle only, no momentum-magnitude correction

    #### Angular-bias coefficients from true nu+e, FV-only, v4.3.1 fits.
    #### LE: standard sample; ME: dedicated high-statistics nu+e sample.
    #### Common coefficients across polarities and tunes;
    #### post-correction validation pending.
    def _ElectronAngleBiasCoefficients(self):
        from config.AnalysisConfig import AnalysisConfig

        playlist = str(AnalysisConfig.playlist).strip().lower()

        if playlist.startswith("le"):
            return {
                "t0x": 0.0005667,
                "t1x": 1.389e-5,
                "t0y": 0.0007554,
                "t1y": 1.951e-5,
            }

        if playlist.startswith("me"):
            return {
                # "t0x": 0.0003539,
                # "t1x": 1.490e-5,
                # "t0y": 0.0005995,
                # "t1y": 2.107e-5,
                "t0x": 2.279e-5,
                "t1x": 1.444e-5,
                "t0y": 0.0004039,
                "t1y": 2.209e-5,
            }

        raise ValueError(
            "Cannot select electron angular-bias coefficients "
            "for playlist {!r}; expected an LE or ME playlist."
            .format(AnalysisConfig.playlist)
        )

    def _CorrectElectronDirection(self, p_det):
        coefficients = self._ElectronAngleBiasCoefficients()

        p_det_corr, _, _, _ = apply_theta_bias_correction_det(
            p_det,
            float(self.vtx[0]),
            float(self.vtx[1]),
            **coefficients,
            clamp_vtx=True,
            vtx_min_mm=-1200.0,
            vtx_max_mm=1200.0,
            keep_pmag=True,
            make_vec=_make_xyzvector,
        )

        return p_det_corr

    # Detector-coordinate momentum with the existing EM energy shift
    # and angular-bias correction.
    def ElectronP3D_det(self):
        electronp = self.GetVecOfVecDouble("prong_part_E")
        energy = electronp[0][3]

        scale = (
            self.GetEMEnergyShift() / energy
            if energy > 0
            else 0.0
        )

        p_det = _make_xyzvector(
            *tuple(list(electronp[0])[:3])
        ) * (1.0 + scale)

        return self._CorrectElectronDirection(p_det)

    # Angular-bias correction retained; EM energy shift omitted.
    def ElectronP3D_det_noEMshift(self):
        electronp = self.GetVecOfVecDouble("prong_part_E")
        p_det = _make_xyzvector(
            *tuple(list(electronp[0])[:3])
        )

        return self._CorrectElectronDirection(p_det)

    # Rotate corrected detector-coordinate momentum into beam coordinates.
    def ElectronP3D(self):
        p_det = self.ElectronP3D_det()
        rotation = _get_nominal_beam_rotation()
        return rotation(p_det)

    # Direction correction preserves momentum magnitude.
    # Electron energy remains branch-based with the existing EM shift.
    def ElectronEnergyRaw(self):
        return self.GetVecElem("prong_part_E", 0, 3)

    @Utilities.decorator_ReLU
    def ElectronEnergy(self):
        return self.ElectronEnergyRaw() + self.GetEMEnergyShift()






    # #### Yes correction both angle and magnitude
    # def ElectronP3D_det(self):
    #     # ---- 0) build uncorrected p(det) from branches + existing EM energy shift ----
    #     electronp = self.GetVecOfVecDouble("prong_part_E")
    #     scale = self.GetEMEnergyShift()/electronp[0][3] if (electronp[0][3] > 0) else 0.0
    #     p_det = ROOT.Math.XYZVector(*tuple(list(electronp[0])[:3])) * (1.0 + scale)

    #     # ---- 1) get vertex (mm) ----
    #     # If you already have self.vtx like event.vtx, use it:
    #     vx = float(self.vtx[0])
    #     vy = float(self.vtx[1])

    #     # If you *don’t* have self.vtx, replace the two lines above with however you access vtx:
    #     # vtx = self.GetVecDouble("vtx")  # example
    #     # vx, vy = float(vtx[0]), float(vtx[1])

    #     make_vec = ROOT.Math.XYZVector

    #     # ---- 2) apply direction correction (keep |p|) ----
    #     p_det_corr, thetaX_corr, thetaY_corr, theta_corr = apply_theta_bias_correction_det(
    #         p_det,
    #         vx, vy,
    #         # This is nu+e fit parameters
    #         # We use nu+e angle correction coefficients for both nu+e and CCnue
    #         t0x=0.0001289, t1x=1.402e-05,
    #         t0y=0.001007,  t1y=1.87e-05,
    #         clamp_vtx=True,
    #         vtx_min_mm=-1200.0,
    #         vtx_max_mm=1200.0,
    #         keep_pmag=True,
    #         make_vec=make_vec,
    #     )
        
    #     # print("SystematicsConfig.ELASTIC_MODE: ", SystematicsConfig.ELASTIC_MODE)
    #     # ---- 3) choose magnitude correction by analysis mode ----
    #     if SystematicsConfig.ELASTIC_MODE:
    #         # nu+e coefficients
    #         a0 = -0.01189
    #         a1 = 1.06e-04
    #     else:
    #         # CCnue coefficients
    #         a0 = 0.01914
    #         a1 = 6.03e-05


    #     # a0 = -0.01189
    #     # a1 = 1.06e-04
    #     # ---- 4) apply magnitude correction ----
    #     p_det_corr = apply_pmag_frac_correction_det(
    #         p_det_corr,
    #         vy,
    #         a0=a0,
    #         a1=a1,
    #         make_vec=make_vec
    #     )

    #     return p_det_corr

    # def ElectronP3D_det_noEMshift(self):
    #     # Build unshifted p(det) from branches (NO EM energy shift scaling here)
    #     electronp = self.GetVecOfVecDouble("prong_part_E")
    #     p_det = ROOT.Math.XYZVector(*tuple(list(electronp[0])[:3]))

    #     vx = float(self.vtx[0])
    #     vy = float(self.vtx[1])

    #     make_vec = ROOT.Math.XYZVector

    #     # direction correction (keep |p|)
    #     p_det_corr, _, _, _ = apply_theta_bias_correction_det(
    #         p_det,
    #         vx, vy,
    #         # This is nu+e fit parameters
    #         # We use nu+e angle correction coefficients for both nu+e and CCnue
    #         t0x=0.0001289, t1x=1.402e-05,
    #         t0y=0.001007,  t1y=1.87e-05,
    #         clamp_vtx=True,
    #         vtx_min_mm=-1200.0,
    #         vtx_max_mm=1200.0,
    #         keep_pmag=True,
    #         make_vec=make_vec,
    #     )

    #     # choose magnitude correction by analysis mode ----
    #     if SystematicsConfig.ELASTIC_MODE:
    #         # nu+e coefficients
    #         a0 = -0.01189
    #         a1 = 1.06e-04
    #     else:
    #         # CCnue coefficients
    #         a0 = 0.01914
    #         a1 = 6.03e-05

    #     # magnitude correction
    #     p_det_corr = apply_pmag_frac_correction_det(
    #         p_det_corr,
    #         vy,
    #         a0=a0,
    #         a1=a1,
    #         make_vec=make_vec
    #     )

    #     return p_det_corr

    # ## Electron momentum in BEAM coord:
    # ## - get corrected momentum in DET coord
    # ## - rotate into beam coord
    # def ElectronP3D(self):
    #     # corrected det-coordinate momentum (XYZqVector)
    #     p_det_corr = self.ElectronP3D_det()

    #     r = ROOT.Math.RotationX(SystematicsConfig.BEAM_ANGLE)
    #     p_beam = r(p_det_corr)

    #     if p_beam is None:
    #         print(p_det_corr, r)

    #     return p_beam

    # # Recalculate electron energy using corrected momentum
    # def ElectronEnergy(self):
    #     # Use corrected det momentum (or beam — magnitude is the same either way)
    #     p = self.ElectronP3D_det().R()   # |p| from corrected momentum
    #     return math.sqrt(p*p + M_e_sqr)

    # def ElectronEnergyRaw(self):
    #     p = self.ElectronP3D_det_noEMshift().R()   # |p| from corrected momentum
    #     return math.sqrt(p*p + M_e_sqr)
    # #### Yes correction both angle and magnitude







    def ElectronTheta(self):
        return self.ElectronP3D().Theta()



    def ElectronProtonAngle(self):
        electronp = self.GetVecOfVecDouble("prong_part_E")
        scale = self.GetEMEnergyShift()/electronp[0][3] if (electronp[0][3]>0) else 0
        electron_p = ROOT.TVector3(*tuple(list(electronp[0])[:3]))*(1+scale)
        
        protonX = self.MasterAnaDev_proton_Px_fromdEdx
        protonY = self.MasterAnaDev_proton_Py_fromdEdx
        protonZ = self.MasterAnaDev_proton_Pz_fromdEdx
        proton_p = ROOT.TVector3(*tuple([protonX,protonY,protonZ]))
        dotprod = proton_p.Dot(electron_p)
        mag = proton_p.Mag() * electron_p.Mag()
        if mag > 0:
            dotprod /= mag
        if protonX > -9998 and protonY > -9998 and protonZ > -9998:
            return math.degrees(math.acos(dotprod))
        else:
            return -5


    # --- NEW: vertex-based incident neutrino direction unit vector ---
    def NuDirUnitFromVertex(self, Lmm=900000.0):
        """
        Estimate incident neutrino direction at this event using the reconstructed vertex.

        Returns a unit vector in the SAME coordinate system as ElectronP3D()
        (i.e. after RotationX(BEAM_ANGLE) is applied).

        Lmm is the effective upstream distance to the source point (mm),
        interpreted along the NOMINAL BEAM axis (beam-coordinate -z).
        """
        # Reco vertex in detector coordinates (mm)
        vx = self.GetVecElem("vtx", 0)
        vy = self.GetVecElem("vtx", 1)
        vz = self.GetVecElem("vtx", 2)

        v_det = _make_xyzvector(vx, vy, vz)

        # Rotate vertex into the "beam" coordinate convention, matching ElectronP3D()
        r = _get_nominal_beam_rotation()
        v_beam = r(v_det)

        # Effective source point upstream along -z in BEAM coordinates
        # source_beam = (0, 0, -Lmm)
        # dir_beam    = v_beam - source_beam = (x, y, z + Lmm)
        nu = _make_xyzvector(v_beam.X(), v_beam.Y(), v_beam.Z() + Lmm)

        mag = nu.R()
        if mag <= 0:
            return _make_xyzvector(0, 0, 1)  # safe fallback (beam +z)
        return nu * (1.0 / mag)


    # --- NEW: build ν-aligned transverse basis (beam coords) ---
    def _NuAlignedBasis(self, Lmm=900000.0):
        """
        Construct an orthonormal basis (ex, ey, ez) in BEAM coordinates such that:
        ez = inferred neutrino direction at this vertex
        ex, ey span the plane transverse to ez

        This is used to define vertex-corrected thetaX/thetaY consistently.
        """
        ez = self.NuDirUnitFromVertex(Lmm=Lmm)  # unit vector in beam coords

        # Pick a reference axis not (nearly) parallel to ez
        yref = _make_xyzvector(0, 1, 0)
        if abs(ez.Dot(yref)) > 0.95:
            yref = _make_xyzvector(1, 0, 0)

        ex = yref.Cross(ez)
        ex_mag = ex.R()
        if ex_mag <= 0:
            # extreme fallback
            ex = _make_xyzvector(1, 0, 0)
            ex_mag = ex.R()
        ex = ex * (1.0 / ex_mag)

        ey = ez.Cross(ex)
        ey_mag = ey.R()
        if ey_mag > 0:
            ey = ey * (1.0 / ey_mag)

        return ex, ey, ez


    # --- NEW: theta using dot product with vertex-based ν direction ---
    def ElectronTheta_vtxcorr(self, prong=0, Lmm=900000.0):
        """
        Vertex-corrected electron theta: opening angle between reconstructed lepton direction
        and estimated incident ν direction at this vertex.
        """
        # Reco lepton momentum (already rotated into beam coords inside ElectronP3D)
        p = self.ElectronP3D()
        pmag = p.R()
        if pmag <= 0:
            return 0.0

        ulep = p * (1.0 / pmag)
        unu  = self.NuDirUnitFromVertex(Lmm=Lmm)

        cosang = _clamp(ulep.Dot(unu))
        return math.acos(cosang)


    def ElectronThetaX_vtxcorr(self, prong=0, Lmm=900000.0):
        """
        Vertex-corrected thetaX: lepton angular component in ν-aligned frame.
        Defined as atan2(u·ex, u·ez).
        """
        p = self.ElectronP3D()
        pmag = p.R()
        if pmag <= 0:
            return 0.0
        ulep = p * (1.0 / pmag)

        ex, ey, ez = self._NuAlignedBasis(Lmm=Lmm)
        ux = ulep.Dot(ex)
        uz = ulep.Dot(ez)

        return math.atan2(ux, uz)


    def ElectronThetaY_vtxcorr(self, prong=0, Lmm=900000.0):
        """
        Vertex-corrected thetaY: lepton angular component in ν-aligned frame.
        Defined as atan2(u·ey, u·ez).
        """
        p = self.ElectronP3D()
        pmag = p.R()
        if pmag <= 0:
            return 0.0
        ulep = p * (1.0 / pmag)

        ex, ey, ez = self._NuAlignedBasis(Lmm=Lmm)
        uy = ulep.Dot(ey)
        uz = ulep.Dot(ez)

        return math.atan2(uy, uz)


    def ElectronTheta2D_vtxcorr(self, prong=0, Lmm=900000.0):
        """
        Vertex-corrected 2D electron angle, consistent with the ν-aligned thetaX/thetaY:
            theta2D = sqrt(thetaX^2 + thetaY^2)
        """
        tx = self.ElectronThetaX_vtxcorr(prong=prong, Lmm=Lmm)
        ty = self.ElectronThetaY_vtxcorr(prong=prong, Lmm=Lmm)
        return math.sqrt(tx*tx + ty*ty)


    def ElectronPhi_vtxcorr(self, prong=0, Lmm=900000.0):
        """
        (Optional) Vertex-corrected azimuth phi of the lepton around the inferred ν axis.
        This is the angle in the ν-transverse plane: atan2(u·ey, u·ex).
        """
        p = self.ElectronP3D()
        pmag = p.R()
        if pmag <= 0:
            return 0.0
        ulep = p * (1.0 / pmag)

        ex, ey, ez = self._NuAlignedBasis(Lmm=Lmm)
        return math.atan2(ulep.Dot(ey), ulep.Dot(ex))

    def PrimaryProtonTheta(self):
        theta = self.MasterAnaDev_proton_theta
        return math.degrees(theta) if theta>=0 else -1

    def ConeInsideE(self): 
        e = self.GetVecElem("prong_TrimmedCaloEnergy",0)/1e3
        psi = self.GetVecElem("Psi",0)
        #print e, 'inside', psi, 'psi'
        return e*psi

    def ConeOutsideE(self):
        localVec = list(self.GetVecDouble("ExtraEnergyVis"))
        e = sum(localVec)
	#print e, 'out'
        return e 


    def NeighborhoodE(self, shell_thickness_mm=50.0, _debug=False):
        def dbg(*args):
            if _debug:
                print("[NeighborhoodE DEBUG]", *args)

        R0_mm = 40.0
        tan_alpha = math.tan(math.radians(10.0))
        ip = 0

        # clusters
        X  = list(self.GetVecDouble("ExtraEnergyClusters_X"))
        Y  = list(self.GetVecDouble("ExtraEnergyClusters_Y"))
        Z  = list(self.GetVecDouble("ExtraEnergyClusters_Z"))
        Ecl = list(self.GetVecDouble("ExtraEnergyClusters_energy"))
        if len(Ecl) == 0:
            dbg("RETURN 0: no clusters")
            return 0.0

        # cone start (mm)
        vtx_all = self.GetVecOfVecDouble("prong_axis_vertex")
        x0, y0, z0 = float(vtx_all[ip][0]), float(vtx_all[ip][1]), float(vtx_all[ip][2])

        # axis: use ElectronP3D (already beam-rotated)
        p3 = self.ElectronP3D()
        px, py, pz = float(p3.X()), float(p3.Y()), float(p3.Z())
        pnorm = math.sqrt(px*px + py*py + pz*pz)
        if pnorm == 0.0:
            dbg("RETURN 0: |p|==0")
            return 0.0
        ux, uy, uz = px/pnorm, py/pnorm, pz/pnorm

        neigh = 0.0
        pass_s = pass_delta = pass_shell = 0

        for j in range(len(Ecl)):
            dx = X[j] - x0
            dy = Y[j] - y0
            dz = Z[j] - z0

            s = dx*ux + dy*uy + dz*uz
            if s <= 0.0:
                continue
            pass_s += 1

            rperp2 = dx*dx + dy*dy + dz*dz - s*s
            if rperp2 < 0.0:
                rperp2 = 0.0
            rperp = math.sqrt(rperp2)

            rcone = R0_mm + s * tan_alpha
            delta = rperp - rcone

            if delta <= 0.0:
                continue
            pass_delta += 1

            if delta < shell_thickness_mm:
                pass_shell += 1
                neigh += Ecl[j]

        dbg("cutflow: s>0", pass_s, "delta>0", pass_delta,
            f"delta<{shell_thickness_mm}", pass_shell, "neigh", neigh)

        return neigh

    def DistToHexEdge(self, apothem_mm=881.25):
        x = self.GetVecElem("vtx", 0)
        y = self.GetVecElem("vtx", 1)
        return _hex_edge_distance_mm(x, y, apothem_mm)

    def MuonP3D_det(self):
        """
        Reconstructed muon momentum in detector coordinates (MeV).

        The AnaTuple lepton four-vector provides the reconstructed
        muon direction.

        Use MAT GetPmu() for the momentum magnitude so that
        MINERvA/MINOS muon-energy and resolution systematics
        propagate consistently to the reconstructed momentum vector.

        This preserves the nominal direction and does not apply
        any beam-coordinate rotation here.
        """
        lepton_branch = self.GetAnaToolName() + "_leptonE"

        px = self.GetVecElem(lepton_branch, 0)
        py = self.GetVecElem(lepton_branch, 1)
        pz = self.GetVecElem(lepton_branch, 2)

        p_det = _make_xyzvector(px, py, pz)

        p_raw = p_det.R()

        if p_raw <= 0:
            return p_det

        # MAT GetPmu() includes the active muon momentum systematics.
        p_syst = self.GetPmu()

        return p_det * (p_syst / p_raw)

    def MuonP3D_beam(self):
        """
        Reconstructed muon momentum in beam coordinates (MeV).

        Uses the same detector-to-beam rotation as
        MinervaCoordSysTool::thetaWRTBeam().
        """
        p_det = self.MuonP3D_det()
        rotation = _get_nominal_beam_rotation()
        return rotation(p_det)

    def MuonTheta(self):
        """Muon polar angle in beam coordinates (radians)."""
        return self.MuonP3D_beam().Theta()


    def MuonPhi(self):
        """
        Muon azimuth in beam coordinates (radians).

        Match MAT's phi3D convention, including backward-going tracks.
        """
        p = self.MuonP3D_beam()

        if p.R() == 0:
            return 0.0

        sign = -1.0 if p.Z() < 0 else 1.0

        return math.atan2(
            sign * p.Y(),
            sign * p.X()
        )


    @staticmethod
    def Scale4VectorMomentum(vet,scale):
        return vet


    def PrimaryProtonScore(self):
        score = self.MasterAnaDev_proton_score 
        return score if score>=0 else -1

    def PrimaryProtonTheta(self):
        theta = self.MasterAnaDev_proton_theta
        return math.degrees(theta) if theta>=0 else -1


    # =============== collection of all recoil energy stuff.========
    def GetEAvail(self):
        if self.GetAnaToolName() == "MasterAnaDev" or self.GetAnaToolName() == "CCQENu":
            return self.blob_recoil_E_tracker+self.blob_recoil_E_ecal 
        else:
            correction = AvailableECorrection.GetSmoothVisECorrection(self)*1e3 #Eavail correction 
            #return self.recoile_passive_tracker+self.recoile_passive_ecal
            return self.recoile_passive_tracker+self.recoile_passive_ecal+correction

    def GetNuEFuzz(self):
        try:
            fuzz = self.blob_nuefuzz_E_tracker+self.blob_nuefuzz_E_ecal
        except:
            fuzz = 0
        #return 0
        return max(0,fuzz) * SystematicsConfig.AVAILABLE_E_CORRECTION


    def GetLeakageCorrection(self): 
        return SystematicsConfig.LEAKAGE_CORRECTION(self.ElectronEnergyRaw()) + (SystematicsConfig.LEAKAGE_BIAS if self.nsigma is None else 0) 

    def Pi0_Additional_Leakage(self):
        return random.uniform(0,20) if self.mc and (self.mc_intType == 4 or (self.mc_current==2 and self.mc_intType==10)) else 0

    # A function wrapper that maps negative values to zero
    # returning MeV
    @Utilities.decorator_ReLU
    def AvailableEnergy(self):
        #return self.GetEAvail()* SystematicsConfig.AVAILABLE_E_CORRECTION
        if abs(SystematicsConfig.AnaNuPDG) == 12:
            return self.GetEAvail()* SystematicsConfig.AVAILABLE_E_CORRECTION -self.GetCorrection()
        else:
            return self.GetEAvail()

    @Utilities.decorator_ReLU
    def RecoilEnergy(self): 
        result = None
        if self.GetAnaToolName() == "MasterAnaDev" or self.GetAnaToolName() == "CCQENu":            
            return sum(self.__getattr__("blob_recoil_E_{}".format(i)) for i in ["tracker","ecal","hcal","od","nucl"])
        else:
            result = sum(self.__getattr__("recoile_passive_{}".format(i)) for i in ["tracker","ecal","hcal","odclus","nucl"])
        return result - self.GetCorrection() 

    def GetFuzzCorrection(self):
        return 0

    def GetEMEnergyShift(self):
        if self.nsigma is not None:
            return 0.0

        calib_e = self.GetVecElem("prong_ECALCalibE", 0)

        if not math.isfinite(calib_e) or calib_e < 0:
            return 0.0

        return (calib_e * SystematicsConfig.EM_ENERGY_SCALE_SHIFT_ECAL)

    def dedxDelta(self):
        dedx = self.GetVecDouble("dEdXs")
        dedx_dz  = self.GetVecDouble("dEdXs_dz")
        dedx_proj  = self.GetVecDouble("dEdXs_proj")
        total = 0
        outer = 0
        if dedx.size() == 0:
            return 0.9999
        for i in range(0,dedx.size()):
            if dedx_proj[i]>400:
                outer+=dedx[i]
            total+=dedx[i]
        return outer/total 

class CVSystematicUniverse(ROOT.PythonMinervaUniverse, CVPythonUniverse):
    def __init__(self,chain,nsigma):
        #self.weight = None
        #self.tuning_weight = None
        super(CVSystematicUniverse,self).__init__(chain,0 if nsigma is None else nsigma)
        super(ROOT.PythonMinervaUniverse,self).InitWithoutSuper(chain, 1 if nsigma is not None else None)

    def SetEntry(self,n_entry):
        #go to another event, discard weight calculated.
        self.weight = None
        self.tuning_weight = None
        CVPythonUniverse.LLR = None
        super(CVSystematicUniverse,self).SetEntry(n_entry)
        super(ROOT.PythonMinervaUniverse,self).ResetWeight()

    def __repr__(self):
        return self.LatexName()+" Universe at sigma: "+ str(self.GetSigma())

class FluxUniverse( ROOT.PlotUtils.FluxUniverse(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,universe_number):
        super(FluxUniverse,self).__init__(chain,1,universe_number)
        super(ROOT.PlotUtils.FluxUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,1)

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [FluxUniverse(chain,  i ) for i in range(0,SystematicsConfig.NUM_FLUX_UNIVERSE)]

class GenieUniverse(ROOT.PlotUtils.GenieUniverse(ROOT.PythonMinervaUniverse), CVPythonUniverse):
    def __init__(self,chain,nsigma,universe_name):
        super(GenieUniverse,self).__init__(chain,nsigma,universe_name)
        super(ROOT.PlotUtils.GenieUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [GenieUniverse(chain,i,j) for j in SystematicsConfig.GENIE_UNIVERSES for i in OneSigmaShift]

class GenieRvx1piUniverse(ROOT.PlotUtils.GenieRvx1piUniverse(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma,universe_name):
        super(GenieRvx1piUniverse,self).__init__(chain,nsigma,universe_name)
        super(ROOT.PlotUtils.GenieRvx1piUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [GenieRvx1piUniverse(chain,i,j) for j in ["Rvn1pi","Rvp1pi"] for i in OneSigmaShift]

class GenieFaCCQEUniverse(ROOT.PlotUtils.GenieFaCCQEUniverse(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma,universe_number):
        super(GenieFaCCQEUniverse,self).__init__(chain,nsigma,universe_number)
        super(ROOT.PlotUtils.GenieFaCCQEUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        if ROOT.PythonMinervaUniverse.UseZExpansionFaReweight():
            return [GenieFaCCQEUniverse(chain,1.0,i) for i in range(0,SystematicsConfig.NumZExpansionUniverses)]
        else:
            return [GenieFaCCQEUniverse(chain,i,-1) for i in OneSigmaShift]

class GenieNormCCResUniverse(ROOT.PlotUtils.GenieNormCCResUniverse(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma):
        super(GenieNormCCResUniverse,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.GenieNormCCResUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [GenieNormCCResUniverse(chain,i) for i in OneSigmaShift]

class GenieMaResUniverse(ROOT.PlotUtils.GenieMaResUniverse(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma):
        super(GenieMaResUniverse,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.GenieMaResUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [GenieMaResUniverse(chain,i) for i in OneSigmaShift]

class GenieMvResUniverse(ROOT.PlotUtils.GenieMvResUniverse(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma):
        super(GenieMvResUniverse,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.GenieMvResUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [GenieMvResUniverse(chain,i) for i in OneSigmaShift]

# I don't think nu_e analysis need minos shift
# class MinosUniverse(ROOT.PlotUtils.GenieUniverse(ROOT.PythonMinervaUniverse), CVPythonUniverse):

class Universe2p2h(ROOT.PlotUtils.Universe2p2h(ROOT.PythonMinervaUniverse), CVPythonUniverse):
    def _low_recoil_2p2h_applies(self):
        # MAT variation 3 enhances QE instead of MEC. Variations 1/2
        # enhance selected MEC pairs. Keep hydrogen excluded in both.
        if self.mc_targetZ < 2:
            return False
        if self.universe_number == 3:
            return self.mc_intType == 1
        return self.universe_number in (0, 1, 2) and self.mc_intType == 8

    def __init__(self,chain,universe_number):
        super(Universe2p2h,self).__init__(chain,1,universe_number)
        super(ROOT.PlotUtils.Universe2p2h(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,1)
        self.universe_number = universe_number

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [Universe2p2h(chain, i) for i in SystematicsConfig.UNIVERSES_2P2H]

class RPAUniverse(ROOT.PlotUtils.RPAUniverse(ROOT.PythonMinervaUniverse), CVPythonUniverse):
    def __init__(self,chain, universe_number,q2_region):
        super(RPAUniverse,self).__init__(chain,1,universe_number,q2_region)
        super(ROOT.PlotUtils.RPAUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain, 1)

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [RPAUniverse(chain, i,j) for j in SystematicsConfig.RPA_UNIVERSES for i in SystematicsConfig.RPA_UNIVERSES[j] ]

class ResponseUniverse(ROOT.PlotUtils.ResponseUniverse(ROOT.PythonMinervaUniverse), CVPythonUniverse):
    def __init__(self,chain,nsigma,name):
        super(ResponseUniverse,self).__init__(chain,nsigma,name)
        super(ROOT.PlotUtils.ResponseUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,1)
        self.re = "^blob_.*_E_(tracker|ecal|od|nucl|hcal)$"

    def __getattr__(self,attrName):
        if re.match(self.re,attrName) is None:
            return super(ResponseUniverse,self).__getattr__(attrName)
        else:
            r = super(ResponseUniverse,self).__getattr__(attrName)
            shift = super(ResponseUniverse,self).__getattr__("{}_{}".format(attrName,self.m_name))* self.m_frac_unc
            return r+self.nsigma*shift

    def RecoilClustersCalorimetry(self,splined):
        return super(ResponseUniverse,self).RecoilClustersCalorimetry(splined)+self.GetRecoilShift()

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [ResponseUniverse(chain,i,j) for j in SystematicsConfig.RESPONSE_BRANCHES for i in OneSigmaShift]

class LowQ2PionUniverse(ROOT.PlotUtils.LowQ2PionUniverse(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma,channel):
        super(LowQ2PionUniverse,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.LowQ2PionUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)
        self.channel = channel.upper() if channel is not None else None

    # def GetMyLowQ2PiWeight(self):
    #     if self.channel is None:
    #         return 1.0

    #     return super(LowQ2PionUniverse, self).GetLowQ2PiWeight(self.channel)
    def GetMyLowQ2PiWeight(self, channel=None):

        if channel is None:
            channel = self.channel

        if channel is None:
            return 1.0

        return super(LowQ2PionUniverse, self).GetLowQ2PiWeight(
            channel.upper()
        )

    @staticmethod
    def GetSystematicsUniverses(chain):

        # V1 and v4.4.1 do not use the low-Q2 pion tune.
        if USE_MNVTUNE_V1 or USE_MNVTUNE_V4P4P1:
            return []

        # v4.3.0 and v4.3.1 use MENU1PI.
        if USE_MNVTUNE_V4P3P0 or USE_MNVTUNE_V4P3P1:
            if not V4P3P0_ADD_LOWQ2PI:
                return []

            channel = V4P3P0_LOWQ2PI_CHANNEL

            if channel is None:
                raise RuntimeError(
                    "Low-Q2 pion tune enabled without a channel."
                )

            return [
                LowQ2PionUniverse(chain, i, channel)
                for i in OneSigmaShift
            ]

        return []


class LowQ2PionUniverseAlt(CVPythonUniverse):
    def __init__(self,chain,channel):
        super(LowQ2PionUniverseAlt,self).__init__(chain, 0)
        self.channel = channel

    def ShortName(self):
        return "LowQ2Pi_{}".format(self.channel)

    def LatexName(self):
        return "Low Q2 Pion Suppression Channel {}".format(self.channel)

    def GetMyLowQ2PiWeight(self):
        return super(LowQ2PionUniverseAlt,self).GetMyLowQ2PiWeight(self.channel)

    def IsVerticalOnly(self):
        return True

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [LowQ2PionUniverseAlt(chain,i) for i in SystematicsConfig.LowQ2PiWeightSysChannel]

class MuonAngleXResolutionUniverse(ROOT.PlotUtils.MuonAngleXResolutionUniverse(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma):
        super(MuonAngleXResolutionUniverse,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.MuonAngleXResolutionUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)


    @staticmethod
    def GetSystematicsUniverses(chain):
        return [MuonAngleXResolutionUniverse(chain,i) for i in OneSigmaShift]

class MuonResolutionUniverse(ROOT.PlotUtils.MuonResolutionUniverse(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma):
        super(MuonResolutionUniverse,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.MuonResolutionUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [MuonResolutionUniverse(chain,i) for i in OneSigmaShift]

class MuonAngleYResolutionUniverse(ROOT.PlotUtils.MuonAngleYResolutionUniverse(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma):
        super(MuonAngleYResolutionUniverse,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.MuonAngleYResolutionUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)


    @staticmethod
    def GetSystematicsUniverses(chain):
        return [MuonAngleYResolutionUniverse(chain,i) for i in OneSigmaShift]

class MuonUniverseMinerva(ROOT.PlotUtils.MuonUniverseMinerva(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma):
        super(MuonUniverseMinerva,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.MuonUniverseMinerva(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)


    @staticmethod
    def GetSystematicsUniverses(chain):
        return [MuonUniverseMinerva(chain,i) for i in OneSigmaShift]


class MuonUniverseMinos(ROOT.PlotUtils.MuonUniverseMinos(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma):
        super(MuonUniverseMinos,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.MuonUniverseMinos(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)


    @staticmethod
    def GetSystematicsUniverses(chain):
        return [MuonUniverseMinos(chain,i) for i in OneSigmaShift]

class MinosEfficiencyUniverse(ROOT.PlotUtils.MinosEfficiencyUniverse(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma):
        super(MinosEfficiencyUniverse,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.MinosEfficiencyUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    def GetMyMinosEfficiencyWeight(self):
         if self._is_truth_mode():
             return 1.0
         if self.HasNoBackExitingTracks:
             return 1
         else:
             return super(MinosEfficiencyUniverse,self).GetMinosEfficiencyWeight()


    @staticmethod
    def GetSystematicsUniverses(chain):
        return [MinosEfficiencyUniverse(chain,i) for i in OneSigmaShift]

###########################################################################
class ElectronEnergyShiftUniverse(CVSystematicUniverse):
    def __init__(self,chain, nsigma,region):
        super(ElectronEnergyShiftUniverse,self).__init__(chain, nsigma)
        self.region = region

    def GetEMEnergyShift(self):
        calib_e = self.GetVecElem("prong_" + self.region + "CalibE", 0)
        # Invalid or missing calibrated energy should not
        # contribute to a regional energy-scale uncertainty.
        if not math.isfinite(calib_e) or calib_e < 0:
            return 0.0
        return (self.nsigma * SystematicsConfig.EM_ENERGY_SCALE_UNCERTAINTY[self.region] * calib_e)

    def ShortName(self):
        return "elE_"+self.region

    def LatexName(self):
        return "EM Energy Scale in "+ self.region

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [ElectronEnergyShiftUniverse(chain, i,region) for region in SystematicsConfig.EM_ENERGY_SCALE_UNCERTAINTY for i in OneSigmaShift]

###########################################################################
class ElectronEnergyScaleUniverse(CVSystematicUniverse):
    """
    Global electron energy-scale systematic (±1 sigma).

    Based on Ryan Howell's original ElectronEnergyScaleUniverse,
    with corrections to ensure that:

      1. The shifted energy retains the nominal reconstructed energy.
         E_syst = E_CV * (1 + nsigma * delta)

      2. The scale is applied to the fully corrected electron energy,
         including the nominal EM energy correction.

      3. The electron momentum magnitude receives the same fractional
         shift, while its direction is preserved.

    This is distinct from ElectronEnergyShiftUniverse, which varies
    the region-dependent EM calorimetric correction.

    The CV prediction is unchanged; these shifts are applied only
    to the systematic universes.
    """

    def __init__(self, chain, nsigma):
        super(ElectronEnergyScaleUniverse, self).__init__(
            chain, nsigma
        )

    def _scale_factor(self):
        # Global fractional calibration uncertainty.
        # nsigma = -1 or +1.
        return 1.0 + self.nsigma * SystematicsConfig.ELECTRON_ENERGY_SCALE

    def ElectronEnergy(self):
        # ElectronEnergy() in CVPythonUniverse returns:
        #
        #   E_CV = ElectronEnergyRaw() + GetEMEnergyShift()
        #
        # Apply the global scale to the FULL corrected energy:
        #
        #   E_syst = E_CV * (1 + nsigma * delta)
        #
        # Do not override ElectronEnergyRaw() here. Scaling both
        # ElectronEnergyRaw() and ElectronEnergy() would double-count
        # the scale in the nominal energy component.
        e = super(ElectronEnergyScaleUniverse, self).ElectronEnergy()
        return e * self._scale_factor()

    def ElectronP3D_det(self):
        # Start from the CV detector-coordinate momentum, which
        # already includes the nominal EM correction and the
        # electron angular bias correction.
        #
        # Apply the same global scale to the momentum magnitude.
        # Multiplying the entire vector preserves its direction.
        #
        # ElectronP3D() subsequently rotates this vector into
        # beam coordinates, so the shift propagates automatically
        # to momentum- and angle-dependent observables.
        p = super(ElectronEnergyScaleUniverse, self).ElectronP3D_det()
        return p * self._scale_factor()

    def ElectronP3D_det_noEMshift(self):
        # Scale the alternate detector-coordinate momentum path
        # without the nominal EM energy correction.
        #
        # Keep this consistent with ElectronP3D_det() for any
        # calculation that explicitly uses the no-EM-shift momentum.
        p = super(
            ElectronEnergyScaleUniverse, self
        ).ElectronP3D_det_noEMshift()

        return p * self._scale_factor()

    def ShortName(self):
        return "electron_scale"

    def LatexName(self):
        return "Electron Energy Scale"

    @staticmethod
    def GetSystematicsUniverses(chain):
        # Two universes: -1 sigma and +1 sigma.
        return [
            ElectronEnergyScaleUniverse(chain, i)
            for i in OneSigmaShift
        ]


###########################################################################
class ElectronAngleShiftUniverse(CVSystematicUniverse):
    # def __init__(self,chain, nsigma):
    #     super(ElectronAngleShiftUniverse,self).__init__(chain, nsigma)
    #     self.axis_angle = random.random()*math.pi
    #     self.shift_angle = random.gauss(0,self.nsigma*SystematicsConfig.LEPTON_ANGLE_UNCERTAINTY)
    def __init__(self, chain, nsigma, universe_index):
        super().__init__(chain, nsigma)

        rng = random.Random(12345 + universe_index)

        self.axis_angle = rng.random() * math.pi
        self.shift_angle = rng.gauss(
            0.0,
            abs(nsigma) * SystematicsConfig.LEPTON_ANGLE_UNCERTAINTY,
        )
        
    def ShortName(self):
        return "eltheta"

    def LatexName(self):
        return "Electron Candidate Angle"

    def ElectronP3D(self):
        p = super(ElectronAngleShiftUniverse,self).ElectronP3D()
        unit_3_vector = p/p.R()
        normal_vector1 = p.Cross(_make_xyzvector(1.0,0,0))
        if normal_vector1.R() != 0:
            normal_vector1 *= 1.0/normal_vector1.R()
        r1 = self.__dict__.get('_electron_angle_rotation_r1')
        if r1 is None:
            r1 = ROOT.Math.AxisAngle()
            self._electron_angle_rotation_r1 = r1
        r1.SetComponents(unit_3_vector, self.axis_angle)
        rotation_axis = r1(normal_vector1)
        r2 = self.__dict__.get('_electron_angle_rotation_r2')
        if r2 is None:
            r2 = ROOT.Math.AxisAngle()
            self._electron_angle_rotation_r2 = r2
        r2.SetComponents(rotation_axis, self.shift_angle)
        return r2(p)

    def ElectronTheta2(self):
        theta = super(ElectronAngleShiftUniverse,self).ElectronTheta()
        return theta+self.shift_angle

    # @staticmethod
    # def GetSystematicsUniverses(chain ):
    #     return [ElectronAngleShiftUniverse(chain,  1) for i in range(SystematicsConfig.NUM_UNIVERSE)]
    @staticmethod
    def GetSystematicsUniverses(chain):
        return [
            ElectronAngleShiftUniverse(chain, 1, i)
            for i in range(SystematicsConfig.NUM_UNIVERSE)
        ]
    

###########################################################################
class BirksShiftUniverse(CVSystematicUniverse):
    def __init__(self,chain, nsigma):
        super(BirksShiftUniverse,self).__init__(chain, nsigma)

    @property
    def prong_part_score(self):
        return self.prong_part_score_BirkUP if self.nsigma>0 else self.prong_part_score_BirkDOWN

    @property
    def prong_dEdXMeanFrontTracker(self):
        return self.prong_dEdXMeanFrontTracker_BirkUP if self.nsigma>0 else self.prong_dEdXMeanFrontTracker_BirkDOWN

    @property
    def prong_NonMIPClusFrac(self):
        return self.prong_NonMIPClusFrac_BirkUP if self.nsigma>0 else self.prong_NonMIPClusFrac_BirkDOWN

    def ShortName(self):
        return "birks"

    def LatexName(self):
        return "Birk's Constant"

    @staticmethod
    def GetSystematicsUniverses(chain ):
        return [BirksShiftUniverse(chain, i) for i in OneSigmaShift]

###########################################################################

class BeamAngleShiftUniverse(CVSystematicUniverse):

    def __init__(self, chain, nsigma, x):
        super().__init__(chain, nsigma)

        self.axis = "X" if x else "Y"
        uncertainty = (
            SystematicsConfig.BEAM_XANGLE_UNCERTAINTY
            if x else SystematicsConfig.BEAM_YANGLE_UNCERTAINTY
        )

        angle = uncertainty * nsigma
        self.rotation = (
            ROOT.Math.RotationX(angle)
            if x else ROOT.Math.RotationY(angle)
        )

    def ShortName(self):
        return "beam_angle"

    def LatexName(self):
        return "Beam Angle"

    def ElectronP3D(self):
        p = super().ElectronP3D()
        return self.rotation(p)

    def MuonP3D_beam(self):
        p = super().MuonP3D_beam()
        return self.rotation(p)

    def GetThetamu(self):
        # MAT projected muon angles, in radians.
        theta_x = self.GetThetaXmu()
        theta_y = self.GetThetaYmu()

        # Reproduce MAT's theta3D(thetaX, thetaY).
        sec_x = 1.0 / math.cos(theta_x)
        sec_y = 1.0 / math.cos(theta_y)

        denom = sec_x**2 + sec_y**2 - 1.0
        theta_mat = math.acos(
            min(1.0, max(-1.0, 1.0 / math.sqrt(denom)))
        )

        if theta_x > math.pi / 2 or theta_y > math.pi / 2:
            theta_mat = math.pi - theta_mat

        # Apply the additional beam-angle rotation.
        p_nom = CVPythonUniverse.MuonP3D_beam(self)
        p_var = self.rotation(p_nom)

        if p_nom.R() <= 0:
            return theta_mat

        return theta_mat + p_var.Theta() - p_nom.Theta()


    @staticmethod
    def GetSystematicsUniverses(chain):
        return [
            BeamAngleShiftUniverse(chain, sigma, x)
            for x in (True, False)
            for sigma in OneSigmaShift
        ]


class GeantHadronUniverse(ROOT.PlotUtils.GeantHadronUniverse(ROOT.PythonMinervaUniverse), CVPythonUniverse):
    def __init__(self,chain,nsigma,pdg):
        super(GeantHadronUniverse,self).__init__(chain,nsigma,pdg)
        super(ROOT.PlotUtils.GeantHadronUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [GeantHadronUniverse(chain,i,j) for j in SystematicsConfig.GEANT_PARTICLES for i in OneSigmaShift]

class TargetMassUniverse(ROOT.PlotUtils.TargetMassScintillatorUniverse(ROOT.PythonMinervaUniverse),CVPythonUniverse):
    def __init__(self,chain,nsigma):
        super(TargetMassUniverse,self).__init__(chain,nsigma)
        super(ROOT.PlotUtils.TargetMassScintillatorUniverse(ROOT.PythonMinervaUniverse),self).InitWithoutSuper(chain,nsigma)
    def GetStandardWeight(self):
        weight = super(TargetMassUniverse,self).GetStandardWeight()
        weight*= self.GetWeightRatioToCV()
        return weight

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [TargetMassUniverse(chain, i) for i in OneSigmaShift]

class MKModelUniverse(CVSystematicUniverse):
    def __init__(self,chain,nsigma):
        super(MKModelUniverse,self).__init__(chain,nsigma)
        self.reweighter = ROOT.PlotUtils.MKReweighter(ROOT.PythonMinervaUniverse,ROOT.PlotUtils.detail.empty)()

    def IsVerticalOnly(self):
        return True

    def GetStandardWeight(self):
        weight = super(MKModelUniverse,self).GetStandardWeight()
        weight*= self.reweighter.GetWeight(self,ROOT.PlotUtils.detail.empty())
        return weight

    def ShortName(self):
        return "MK_model"

    def LatexName(self):
        return "MK Model"

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [MKModelUniverse(chain,1)]


class FSIWeightUniverse(CVSystematicUniverse):
    def __init__(self,chain,nsigma,iweight):
        super(FSIWeightUniverse,self).__init__(chain,nsigma)
        self.iweight = iweight
        self.reweighter = ROOT.PlotUtils.FSIReweighter(ROOT.PythonMinervaUniverse,ROOT.PlotUtils.detail.empty)((iweight+1)//2,(iweight+1)%2)

    def IsVerticalOnly(self):
        return True

    def GetStandardWeight(self):
        weight = super(FSIWeightUniverse,self).GetStandardWeight()
        weight*= self.reweighter.GetWeight(self,ROOT.PlotUtils.detail.empty())
        return weight

    def DebugExtraWeight(self, label=""):
        base = super(FSIWeightUniverse, self).GetStandardWeight()
        extra = self.reweighter.GetWeight(self, ROOT.PlotUtils.detail.empty())
        total = self.GetStandardWeight()

        print(
            "[FSI_EXTRA] {} iweight={} "
            "intType={} current={} Ev={:.6g} Q2={:.6g} W={:.6g} "
            "base={:.8g} extra={:.8g} total={:.8g} total/base={:.8g}".format(
                label,
                self.__dict__.get("iweight", "NA"),
                self.mc_intType,
                self.mc_current,
                self.mc_incomingE * 1e-3,
                self.mc_Q2 / 1e6,
                self.mc_w / 1e3,
                base,
                extra,
                total,
                total / base if base else -999,
            )
        )

    def ShortName(self):
        return "fsi_weight"

    def LatexName(self):
        return "FSI weight"

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [FSIWeightUniverse(chain,1,i) for i in range(3)]

class SusaValenciaUniverse(CVSystematicUniverse):
    def __init__(self,chain,nsigma):
        super(SusaValenciaUniverse,self).__init__(chain,nsigma)
        self.reweighter = ROOT.PlotUtils.SuSAFromValencia2p2hReweighter(ROOT.PythonMinervaUniverse,ROOT.PlotUtils.detail.empty)()

    def IsVerticalOnly(self):
        return True

    def GetLowRecoil2p2hWeight(self):
        return 1.0

    def GetRPAWeight(self):
        return 1.0

    def ShortName(self):
        return "SuSA_Valencia_Weight"

    def LatexName(self):
        return "SuSA Valencia Weight"

    def GetStandardWeight(self):
        weight = super(SusaValenciaUniverse,self).GetStandardWeight()
        weight*= self.reweighter.GetWeight(self,ROOT.PlotUtils.detail.empty())
        return weight

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [SusaValenciaUniverse(chain,1)]

class LeakageUniverse(CVSystematicUniverse):
    def __init__(self,chain,nsigma):
        super(LeakageUniverse,self).__init__(chain,nsigma)

    def GetLeakageCorrection(self): 
        return super(LeakageUniverse,self).GetLeakageCorrection() + ( self.nsigma*SystematicsConfig.LEAKAGE_SYSTEMATICS if abs(self.mc_primaryLepton) ==11 else 0)

    def ShortName(self):
        return "Leakage_Uncertainty"

    def LatexName(self):
        return "Leakage Uncertainty"

    @staticmethod
    def GetSystematicsUniverses(chain):
        return [LeakageUniverse(chain,i) for i in OneSigmaShift]


def GetAllSystematicsUniverses(chain,is_data,is_pc =False,exclude=None,playlist=None):
    #use list because I want to control the order, process cv first, then vertical shifts, then lateral shifts
    universes = []
    CVPythonUniverse.is_pc = is_pc
    CVPythonUniverse.LeafGetters= {}
    if is_data:
        #data has only cv universe
        universes.append(CVSystematicUniverse(chain, None))
    else:
        #Set Playlist, only MC cares about playlist
        if playlist is None:
            #attempt guess playlist from the chain
            playlist = Utilities.PlaylistLookup(chain.GetValue("mc_run",0))

        if not is_pc:
            CVSystematicUniverse.SetPlaylist(playlist)
            #Set NuE constraint
            CVSystematicUniverse.SetNuEConstraint(SystematicsConfig.USE_NUE_CONSTRAINT)
        else:
            CVSystematicUniverse.SetPlaylist("dummy")
            CVSystematicUniverse.SetNuEConstraint(False)

        #Set nu_type
        CVSystematicUniverse.SetAnalysisNuPDG(SystematicsConfig.AnaNuPDG)


        # ------------------------------------------------------------
        # GENIE CV tune configuration
        # ------------------------------------------------------------
        active_tunes = [
            USE_MNVTUNE_V1,
            USE_MNVTUNE_V4P3P0,
            USE_MNVTUNE_V4P3P1,
            USE_MNVTUNE_V4P4P1,
        ]

        if sum(active_tunes) != 1:
            raise RuntimeError(
                "Exactly one MINERvA tune must be active."
            )

        CVSystematicUniverse.SetNonResPiReweight(True)

        if USE_MNVTUNE_V1:
            tune_name = "v1"
            use_deuterium = V1_ADD_DEUTERIUM
            use_zexp = V1_ADD_ZEXP

        elif USE_MNVTUNE_V4P3P0:
            tune_name = "v4.3.0"
            use_deuterium = True
            use_zexp = False

        elif USE_MNVTUNE_V4P3P1:
            tune_name = "v4.3.1"
            use_deuterium = True
            use_zexp = False

        elif USE_MNVTUNE_V4P4P1:
            tune_name = "v4.4.1"
            use_deuterium = True
            use_zexp = V4P4P1_ADD_ZEXP

        else:
            tune_name = "legacy_v4"
            use_deuterium = True
            use_zexp = V1_ADD_ZEXP

        CVSystematicUniverse.SetDeuteriumGeniePiTune(
            use_deuterium
        )
        CVSystematicUniverse.SetZExpansionFaReweight(
            use_zexp
        )


        CVSystematicUniverse.SetNFluxUniverses(
            SystematicsConfig.NUM_FLUX_UNIVERSE
        )

        CVSystematicUniverse.RPAMaterials(True)

        # # MHRW renorm directory
        # if not hasattr(CVPythonUniverse, "_mhrw_filename_set"):
        #     mhrw_dir = os.path.join(
        #         os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        #         "custom_mhrwKineRenorm",
        #     )

        #     CVSystematicUniverse.SetMHRWeightFilename(
        #         "Renorm_Kine_Truth",
        #         mhrw_dir,
        #     )

        #     CVPythonUniverse._mhrw_filename_set = True

        #     # print("[MHRW CONFIG] directory =", mhrw_dir)
        # Custom MHRW files for LE; standard PlotUtils files for ME.
        playlist_name = str(playlist).strip().lower()

        if playlist_name.startswith(("me", "minervame")):
            mhrw_era = "ME"
        elif (
            playlist_name.startswith("le")
            or playlist_name in {
                "minerva1", "minerva5", "minerva7",
                "minerva9", "minerva13c",
            }
        ):
            mhrw_era = "LE"
        else:
            raise RuntimeError(
                f"Cannot determine MHRW beam era from playlist {playlist!r}"
            )

        previous_era = getattr(CVPythonUniverse, "_mhrw_era", None)

        if previous_era is not None and previous_era != mhrw_era:
            raise RuntimeError(
                "LE and ME require separate Python processes for MHRW."
            )

        if not hasattr(CVPythonUniverse, "_mhrw_filename_set"):
            if mhrw_era == "LE":
                mhrw_dir = os.path.join(
                    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    "custom_mhrwKineRenorm",
                )
                configured = CVSystematicUniverse.SetMHRWeightFilename(
                    "Renorm_Kine_Truth", mhrw_dir
                )
            else:
                # Omit directory to use the standard C++ default:
                # $PLOTUTILSROOT/data/mhrwKineRenorm
                configured = CVSystematicUniverse.SetMHRWeightFilename(
                    "Renorm_Kine_Truth"
                )
                mhrw_dir = "$PLOTUTILSROOT/data/mhrwKineRenorm"

            if not configured:
                raise RuntimeError("Could not configure the MHRW filename.")

            CVPythonUniverse._mhrw_filename_set = True
            CVPythonUniverse._mhrw_era = mhrw_era
            print(f"[MHRW CONFIG] {mhrw_era}: {mhrw_dir}")



        # if chain.GetTree().GetName() == "Truth":
        #     CVSystematicUniverse.SetTruth(True)
        tree_name = chain.GetTree().GetName()
        is_truth_tree = (tree_name == "Truth")
        CVSystematicUniverse.SetTruth(is_truth_tree)
        # print(
        #     "[UNIVERSE MODE]",
        #     "tree =", tree_name,
        #     "SetTruth =", is_truth_tree,
        # )


        #append cv universe
        universes.append(CVSystematicUniverse(chain,0))

        if exclude is None or "all" not in exclude:
            # Vertical shift first to skip some cut calculation

            # #Electron momentum universe
            if abs(SystematicsConfig.AnaNuPDG)==12:
                universes.extend(ElectronEnergyShiftUniverse.GetSystematicsUniverses(chain ))
                universes.extend(ElectronAngleShiftUniverse.GetSystematicsUniverses(chain ))
                universes.extend(ElectronEnergyScaleUniverse.GetSystematicsUniverses(chain))

            elif abs(SystematicsConfig.AnaNuPDG)==14:
                universes.extend(MuonUniverseMinerva.GetSystematicsUniverses(chain ))
                universes.extend(MuonUniverseMinos.GetSystematicsUniverses(chain ))
                universes.extend(MuonResolutionUniverse.GetSystematicsUniverses(chain ))
                universes.extend(MuonAngleXResolutionUniverse.GetSystematicsUniverses(chain ))
                universes.extend(MuonAngleYResolutionUniverse.GetSystematicsUniverses(chain ))
                universes.extend(MinosEfficiencyUniverse.GetSystematicsUniverses(chain ))
            else:
                raise ValueError ("AnaNuPDG should be \pm 12 or 14, but you set {}".format(SystematicsConfig.AnaNuPDG))

            #Electron momentum universe
            #universes.extend(ElectronEnergyShiftUniverse.GetSystematicsUniverses(chain ))

            #beam angle shift universe
            universes.extend(BeamAngleShiftUniverse.GetSystematicsUniverses(chain ))

            #particle response shift universe
            universes.extend(ResponseUniverse.GetSystematicsUniverses(chain ))

            #Flux universe
            universes.extend(FluxUniverse.GetSystematicsUniverses(chain ))

            #Genie universe
            universes.extend(GenieUniverse.GetSystematicsUniverses(chain ))
            universes.extend(GenieRvx1piUniverse.GetSystematicsUniverses(chain ))
            universes.extend(GenieFaCCQEUniverse.GetSystematicsUniverses(chain ))
            universes.extend(GenieMaResUniverse.GetSystematicsUniverses(chain ))
            universes.extend(GenieMvResUniverse.GetSystematicsUniverses(chain ))
            universes.extend(GenieNormCCResUniverse.GetSystematicsUniverses(chain ))

            #2p2h universes
            universes.extend(Universe2p2h.GetSystematicsUniverses(chain ))

            #RPA universe:
            universes.extend(RPAUniverse.GetSystematicsUniverses(chain ))

            #Non resonant pion universe
            # #universes.extend(NonResonantPionUniverse.GetSystematicsUniverses(chain ))

            # Low-Q2 pion systematic:
            # enabled only for v4.3.0 and v4.3.1 when MENU1PI is active.
            universes.extend(
                LowQ2PionUniverse.GetSystematicsUniverses(chain)
            )

            # #birk shift universe
            ##universes.extend(BirksShiftUniverse.GetSystematicsUniverses(chain ))

            #MKModelUniverse
            universes.extend(MKModelUniverse.GetSystematicsUniverses(chain ))

            # FSI bug-fix model alternatives.
            #
            # The elastic-FSI correction is already included in the
            # v4.3.1 and v4.4.1 central-value predictions.
            #
            # Do not multiply absolute FSI corrections onto those
            # corrected nominal weights a second time.
            if USE_MNVTUNE_V1 or USE_MNVTUNE_V4P3P0:
                universes.extend(
                    FSIWeightUniverse.GetSystematicsUniverses(chain)
                )


            #SuSAValenciaUniverse
            universes.extend(SusaValenciaUniverse.GetSystematicsUniverses(chain ))

            #hadron reweight shifting universe
            universes.extend(GeantHadronUniverse.GetSystematicsUniverses(chain ))

            #leakage universe
            universes.extend(LeakageUniverse.GetSystematicsUniverses(chain ))

            #target mass universe
            universes.extend(TargetMassUniverse.GetSystematicsUniverses(chain ))


    # Keep CV kinematics and selection for weight-only universes.
    # Process lateral shifts only after all vertical universes.
    universes.sort(key=lambda u: (
        0 if u.ShortName() == "cv" else
        1 if u.IsVerticalOnly() else 2
    ))

    # Group universes in dict.
    univ_dict = OrderedDict()
    for univ in universes:
        univ_dict.setdefault(univ.ShortName(), []).append(univ)

    if exclude is not None and len(univ_dict)>1:
        for i in exclude:
            if i in univ_dict:
                del univ_dict[i]

    return univ_dict

#code for testing new cv universe.
if __name__ == "__main__":

    #path = "/exp/minerva/data/users/hsu/merged_files/merged-1558038217.root"
    #path = "/pnfs/minerva/persistent/users/jyhan/NuECCQE/v21r1p1_recoilE_final/mcme1A/grid/central_value/minerva/ana/v21r1p1/00/11/00/17/SIM_minerva_00110017_Subruns_0325_NuECCQE_Ana_Tuple_v21r1p1.root"
    path = "/pnfs/minerva/persistent/DataPreservation/p4/FullDetector/Merged_mc_ana_me1A_DualVertex_p4/MasterAnaDev_mc_AnaTuple_run00110011_Playlist.root"
    
    chainWrapper = PlotUtils.ChainWrapper("MasterAnaDev")
    chainWrapper.Add(path)
    chainWrapper.GetValue("prong_part_score",0)
    univs = GetAllSystematicsUniverses(chainWrapper,False)
    for u in univs.keys():
        print(u)
        for univ in univs[u]:
            univ.SetEntry(5)
            weight = univ.GetWeight(False)
            print(weight)
        print("")
