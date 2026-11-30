"""
  PlotLibrary.py:
   Define plots to be handled by MakePlotProcessors.
   Configure by PlotConfig

   Original author: J. Wolcott (jwolcott@fnal.gov)
                    May 2014
"""
import ROOT
import math
from config import PlotConfig,SignalDef,SystematicsConfig
from tools import TruthTools,Utilities


#tags are treated in MyHistograms.MakePlotProcessors
# sideband: make the plot in sideband sample as well. Default is only signal sample
# truth_class : make the plot for different truth_categroy seperately, only works for mc of course
# mc_only: only make this plot for mc sample
# signal_only: only make this plot for true signal, only works for mc of course.

#tags for histograms that will be used to produce cross section.
reco_tags={"sideband","truth_class"}
migration_tags={"mc_only","signal_only"} 
signal_tags={"sideband","mc_only","signal_only"} 
truth_signal_tags={"mc_only","signal_only","ignore_selection","truth_class"}

#tags for histograms for various study
resolution_tags={"sideband","mc_only"}
truth_tags={"sideband","truth_class","mc_only"}

skip_sys = lambda universe: universe.ShortName() == "cv"

"""
How to define a new plot:
1) add a entry to PLOT_SETTINGS. format:
"name of plot":
{
"name" : the name of mnvHXD,
"title": the title of mnvHXD, "title;x-axis-lable;y-axis-lable",
"binning": the binning(s) of mnvHXD. [ binning for x-axis, binning for y-axis if 2D histogram ]
           binning is a list of bin edges for example: [0,1,2,] means two bins, 0-1 and 1-2.
"value_getter" : the function to get variable(s) to be filled to mnvHXD. [lambda function for x-variable, lambda function for y-variable if 2D,]
"tags" : giving tags to plot such that it will be treated specially in MakePlotProcessors.
         available tags at the time of writing are:
         "sideband" : make this plot for sideband region ( default is for signal region only)
         "mc_only" : only make this plot for mc samples.
         "truth_class" : make variants of this plot for each truth_class defined in SignalDef.py
"cuts" : list of lambda functions decide if a entry will be fill per universe/event. can be used to make additional cut for individual plot rather all plots.
}

2) add the name of this plot to HIST_TO_MAKE in PlotConfig.py

"""



DecMap = {
    "low" : lambda func, binning: Utilities.decorator_ReLU(func,binning[0]),
    "high" : lambda func, binning: Utilities.decorator_Cap(func,binning[-2]),
}

def VariantPlotsNamingScheme(*args):
    return "_".join(args)

def TranslateSettings(key): 
    if isinstance(key,str):
        settings = PLOT_SETTINGS[key].copy()  
    elif isinstance(key,dict):
        #make a new settings out of the dict 
        settings = key.copy() 
        for _ in settings["variables"]:
            var = VARIABLE_DICT[_] 
            settings.setdefault("binning",[]).append(var["binning"])
            tmp = var["value_getter"]
            if "dec" in var:
                for key in var["dec"]:
                    tmp = DecMap[key](tmp,var["binning"])

            settings.setdefault("value_getter",[]).append(tmp)
        settings["title"] = ";"+";".join(VARIABLE_DICT[_]["title"] for _ in settings["variables"])
        settings["name"] = "_".join(VARIABLE_DICT[_]["name"] for _ in settings["variables"])
        del settings["variables"]

    return settings

def passHybridProtonNodeCut(event):
    means=[]
    means.append(31.302)
    means.append(11.418)
    means.append(9.769)
    means.append(8.675)
    means.append(7.949)
    sigmas=[]
    sigmas.append(8.997)
    sigmas.append(3.075)
    sigmas.append(2.554)
    sigmas.append(2.484)
    sigmas.append(2.232)

    nodeEnergyVal=0
    chi2=0
    n_nodes=event.MasterAnaDev_proton_nodes_nodesNormE_sz
    if n_nodes>5:
        for i in range(n_nodes):
            if i==6:
                break;
            if i==0:
                nodeEnergyVal+=event.MasterAnaDev_proton_nodes_nodesNormE[0]
            elif i==1:
                nodeEnergyVal+=event.MasterAnaDev_proton_nodes_nodesNormE[1]
            else:
                nodeEnergyVal=event.MasterAnaDev_proton_nodes_nodesNormE[i]
            if i>=1:
                chi2+=(nodeEnergyVal-means[i-1])*(nodeEnergyVal-means[i-1])/(sigmas[i-1]*sigmas[i-1])
    else:
        passes=passPrimaryProtonNodeCut(event)
        if passes:
            chi2=0;
        else:
            chi2=75
    return chi2

def passPrimaryProtonNodeCut(event):
    #CutValuesbasedon22302
    #Node0-1
    #Node2
    #Node3
    #Node4
    #Node5
    #Node6

    cutval1=19
    cutval2=10
    cutval3=9
    cutval4=8
    cutval5=5


    #Primaryproton
    vect_size=event.MasterAnaDev_proton_nodes_nodesNormE_sz

    if vect_size==0:
        return False#/nonodes
    if event.MasterAnaDev_proton_nodes_nodesNormE[0]+event.MasterAnaDev_proton_nodes_nodesNormE[1]<cutval1:
        return False
    if event.MasterAnaDev_proton_nodes_nodesNormE[2]<cutval2:
        return False
    if event.MasterAnaDev_proton_nodes_nodesNormE[3]<cutval3:
        return False
    if event.MasterAnaDev_proton_nodes_nodesNormE[4]<cutval4:
        return False
    if vect_size>5:
        if event.MasterAnaDev_proton_nodes_nodesNormE[5]<cutval5:
            return False

    #survivedloops?
    return True

def vertexDistance(event,n_prong=0):
    protonX = event.MasterAnaDev_proton_startPointX
    protonY = event.MasterAnaDev_proton_startPointY
    protonZ = event.MasterAnaDev_proton_startPointZ
    electronX = event.prong_axis_vertex[n_prong][0]
    electronY = event.prong_axis_vertex[n_prong][1]
    electronZ = event.prong_axis_vertex[n_prong][2]
    return(math.sqrt((protonX-electronX)**2 + (protonY-electronY)**2 + (protonZ-electronZ)**2))

def vertexDifference(event,n_prong=0):
    protonZ = event.MasterAnaDev_proton_startPointZ
    electronZ = event.prong_axis_vertex[n_prong][2]
    return(electronZ - protonZ)

def CalcApothem(x,y):
    x=abs(x)
    y=abs(y)
    if ( x == 0 or y/x > 1/math.sqrt(3)):
        return (y+x/math.sqrt(3))/2*math.sqrt(3)
    else:
        return x

def CalTheta2Hybrid(x,y):
    return x*x+y*y

def is_pion_parent(event):
    return abs(event.mc_fr_nuParentID) == 211

def is_kaon_parent(event):
    return abs(event.mc_fr_nuParentID) in [321, 130, 310]

def is_muon_parent(event):
    return abs(event.mc_fr_nuParentID) == 13


def CountFSPDG(event, pdg):
    n = event.GetInt("mc_nFSPart")
    return sum(
        1
        for i in range(n)
        if event.GetVecElem("mc_FSPartPDG", i) == pdg
    )


def CountBeamSignChargedPions(event):
    incoming = event.GetInt("mc_incoming")

    if incoming == 14:
        return CountFSPDG(event, 211)   # pi+
    elif incoming == -14:
        return CountFSPDG(event, -211)  # pi-

    return 0


def IsCCResDiagnostic(event):
    return (
        event.GetInt("mc_current") == 1
        and event.GetInt("mc_intType") == 2
    )


def IsCCNucleonPionDiagnostic(event):
    """
    Exact reproduction of PlotUtils::IsCCNucleonPion.
    """
    n_beam_sign_pions = CountBeamSignChargedPions(event)

    return (
        event.GetInt("mc_w") < 1400.0
        and n_beam_sign_pions == 1
        and event.GetInt("mc_current") == 1
        and event.GetInt("mc_intType") in (2, 3)
    )


def GetDiagnosticLowQ2Weight(event, channel):
    """
    Reproduce the official CV LowQ2 application independently of
    GetMyLowQ2PiWeight().
    """

    channel = channel.upper()

    if channel == "MENU1PI":
        if not IsCCNucleonPionDiagnostic(event):
            return 1.0
    else:
        if not IsCCResDiagnostic(event):
            return 1.0

    return ROOT.PlotUtils.weight_lowq2pi().getWeight(
        event.GetDouble("mc_Q2") * 1e-6,
        channel,
        0,
        event.GetInt("mc_targetNucleus"),
    )


VARIABLE_DICT = {
    "Biased Neutrino Energy":
    {
        "name" : "EN4",
        "title" : "E_{e}+E_{avail} (GeV)",
        #"binning" : PlotConfig.NEUTRINO_ENERGY_BINNING,
        "binning" : PlotConfig.NEUTRINO4_EE_BINNING,
        "value_getter" : lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE,
    },
    # "Biased Neutrino Energy Background Fit":
    # {
    #     "name" : "EN4_bkgFit",
    #     "title" : "E_{e}+E_{avail} (GeV)",
    #     #"binning" : PlotConfig.NEUTRINO_ENERGY_BINNING,
    #     "binning" : PlotConfig.NEUTRINO4_EE_BINNING_FIT,
    #     "value_getter" : lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE,
    # },
    "Neutrino Length Travelled":
    {
        "name" : "nu_length",
        "title" : "Length_{#nu} (km)",
        "binning" : PlotConfig.NEUTRINO4_LENGTH_BINNING,
        "value_getter" : lambda event: .9825+event.mc_vtx[2]/1e6 - event.mc_fr_nuParentDecVtx[2]/1e6,
        "tags": "mc_only"
    },
    "ME-LE Weighted Neutrino Length Travelled":
    {
        "name" : "weighted_nu_length",
        "title" : "Length_{#nu} (km)",
        "binning" : PlotConfig.NEUTRINO4_LENGTH_BINNING,
        "value_getter" : lambda event: event.New_True_L_Over_E(),
        "tags": "mc_only"
    },
    "Visible Energy":
    {
        "name" : "Eavail",
        "title" : "E_{avail} (GeV)",
        "binning" : PlotConfig.LOW_RECOIL_BIN_Q0,
        "value_getter" : lambda event: event.kin_cal.reco_visE,
    },
    "Lepton Energy":
    {
        "name" : "Eel",
        "title" : "Reconstructed E_lep (GeV)",
        "binning" : PlotConfig.NEUTRINO4_EE_BINNING,
        "value_getter" : lambda event: event.kin_cal.reco_E_lep,
    },
     "Q3" :
    {
        "name" : "Q3",
        "title": "q3 (GeV)",
        "binning" : PlotConfig.LOW_RECOIL_BIN_Q3,
        "value_getter" : lambda event: event.kin_cal.reco_q3,
    },
    "Lepton Pt":
    {
        "name" : "Lepton_Pt",
        "title" : "Pt_lepton (GeV); NEvents",
        "binning" : PlotConfig.NEUTRINO4_P_BINNING,
        "value_getter" : lambda event: event.kin_cal.reco_P_lep*math.sin(event.kin_cal.reco_theta_lep_rad),
    },
    "Nu Parent Energy":
    {
        "name" : "nuParent_energy",
        "title" : "Parent Energy (GeV); NEvents",
        "binning" : PlotConfig.NEUTRINO4_EE_BINNING,
        "value_getter" : lambda event: event.mc_fr_nuParentProdP[3]/1000,
    },

}

PLOT_SETTINGS= {
    "Biased Neutrino Energy":
    {
        "name" : "EN4",
        "title" : "E_{lep}+E_{avail} (GeV); Neutrino Energy Estimator (GeV); NEvents",
        #"binning" : PlotConfig.NEUTRINO_ENERGY_BINNING,
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE],
        "tags":reco_tags
    },
    "Biased Neutrino Energy Background Fit":
    {
        "name" : "EN4_bkgFit",
        "title" : "E_{e}+E_{avail} (GeV)",
        #"binning" : PlotConfig.NEUTRINO_ENERGY_BINNING,
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING_FIT],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE],
        "tags":reco_tags
    },
    "True Lepton Energy":
    {
        "name" : "true_Eel",
        "title" : "True E_lep (GeV)",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep],
        "tags":truth_tags
    },
    "Lepton Pt":
    {
        "name" : "Lepton_Pt",
        "title" : "Pt_lepton (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_P_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_P_lep*math.sin(event.kin_cal.reco_theta_lep_rad)],
        "tags":reco_tags
    },
    # "Lepton Pt":
    # {
    #     "name": "Lepton_Pt",
    #     "title": "Lepton Pt; p_{T}^{lep} (GeV/c); NEvents",
    #     "binning": [PlotConfig.PAPER_LEPTON_PT_BINS],
    #     "value_getter": [
    #         lambda event: event.kin_cal.reco_P_lep * math.sin(event.kin_cal.reco_theta_lep_rad)
    #     ],
    #     "tags": reco_tags
    # },
    "Lepton Ppar":
    {
        "name": "Lepton_Ppar",
        "title": "Lepton Longitudinal Momentum; p_{||}^{lep} (GeV/c); NEvents",
        "binning": [PlotConfig.PAPER_LEPTON_PPAR_BINS],
        "value_getter": [
            lambda event: event.kin_cal.reco_P_lep * math.cos(event.kin_cal.reco_theta_lep_rad)
        ],
        "tags": reco_tags
    },
    "Lepton Ppar vs Available Energy":
    {
        "name": "Lepton_Ppar_vs_Eavail",
        "title": "Lepton Ppar vs Available Energy; p_{||}^{lep} (GeV/c); E_{avail} (GeV); NEvents",
        "binning": [
            PlotConfig.PAPER_LEPTON_PPAR_BINS,
            PlotConfig.LOW_RECOIL_BIN_Q0
        ],
        "value_getter": [
            lambda event: event.kin_cal.reco_P_lep * math.cos(event.kin_cal.reco_theta_lep_rad),
            lambda event: event.kin_cal.reco_visE
        ],
        "tags": reco_tags
    },
    "Lepton Pt vs Available Energy":
    {
        "name": "Lepton_Pt_vs_Eavail",
        "title": "Lepton Pt vs Available Energy; p_{T}^{lep} (GeV/c); E_{avail} (GeV); NEvents",
        "binning": [
            PlotConfig.PAPER_LEPTON_PT_BINS,
            PlotConfig.LOW_RECOIL_BIN_Q0
        ],
        "value_getter": [
            lambda event: event.kin_cal.reco_P_lep * math.sin(event.kin_cal.reco_theta_lep_rad),
            lambda event: event.kin_cal.reco_visE
        ],
        "tags": reco_tags
    },

    "Available Energy vs Pt vs Ppar":
    {
        "name": "Eavail_Pt_Ppar_3D",
        "title": (
            "Available Energy vs Pt vs Ppar;"
            "E_{avail} (GeV);"
            "p_{T}^{lep} (GeV/c);"
            "p_{||}^{lep} (GeV/c);"
            "NEvents"
        ),
        "binning": [
            PlotConfig.DAN_EAVAIL_BINS,
            PlotConfig.PAPER_LEPTON_PT_BINS,
            PlotConfig.PAPER_LEPTON_PPAR_BINS,
        ],
        "value_getter": [
            lambda event: event.kin_cal.reco_visE,
            lambda event: (
                event.kin_cal.reco_P_lep
                * math.sin(event.kin_cal.reco_theta_lep_rad)
            ),
            lambda event: (
                event.kin_cal.reco_P_lep
                * math.cos(event.kin_cal.reco_theta_lep_rad)
            ),
        ],
        "tags": reco_tags,
    },

    "Lepton Pt vs Lepton Ppar": {
        "name": "Lepton_Pt_Ppar",
        "title": "Muon Transverse vs Longitudinal Momentum; p_{T}^{#mu} (GeV/c); p_{||}^{#mu} (GeV/c)",
        "binning": [
            PlotConfig.MARIA_PT_FINE_BINS,
            PlotConfig.MARIA_PPAR_BINS
        ],
        "value_getter": [
            lambda event: event.kin_cal.reco_P_lep * math.sin(event.kin_cal.reco_theta_lep_rad),
            lambda event: event.kin_cal.reco_P_lep * math.cos(event.kin_cal.reco_theta_lep_rad)
        ],
        "tags": reco_tags
    },

    "Lepton Ppar vs Lepton Pt": {
        "name": "Lepton_Ppar_Pt",
        "title": "Muon Longitudinal vs Transverse Momentum; p_{||}^{#mu} (GeV/c); p_{T}^{#mu} (GeV/c)",
        "binning": [
            PlotConfig.MARIA_PPAR_FINE_BINS,
            PlotConfig.MARIA_PT_BINS
        ],
        "value_getter": [
            lambda event: event.kin_cal.reco_P_lep * math.cos(event.kin_cal.reco_theta_lep_rad),
            lambda event: event.kin_cal.reco_P_lep * math.sin(event.kin_cal.reco_theta_lep_rad)
        ],
        "tags": reco_tags
    },

    "True Signal Biased Neutrino Energy":
    {
        "name" : "true_EN4_true_signal",
        "title" : "E_{e}+E_{avail} (GeV)",
       #"binning" : PlotConfig.NEUTRINO_ENERGY_BINNING,
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.mc_incomingE/1000],
        "tags" : truth_signal_tags
    },
    "Signal Biased Neutrino Energy":
    {
        "name" : "EN4_true_signal",
        "title" : "E_{e}+E_{avail} (GeV)",
        #"binning" : PlotConfig.NEUTRINO_ENERGY_BINNING,
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE],
        "tags" : signal_tags
    },
    "Cone Outside Energy":
    {
        "name" : "ConeOutsideE",
        "title" : "Outside cone energy (MeV)",
        "binning" : [PlotConfig.CONE_OUTSIDE_ENERGY_BINNING],
        "value_getter" : [lambda event: event.ConeOutsideE()],
        "tags": reco_tags
    },
    "Cone Outside Energy vs True Lepton Energy":
    {
        "name" : "ConeOutsideE_vs_Eel",
        "title" : "Outside cone energy vs True Lepton Energy; True Lepton Energy (GeV); Outside cone energy (MeV)",
        "binning" : [PlotConfig.TRUE_ELECTRON_ENERGY_BINNING, PlotConfig.CONE_OUTSIDE_ENERGY_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep, lambda event: event.ConeOutsideE()],
        "tags": reco_tags
    },
    "Neighborhood Energy":
    {
        "name" : "NeighborhoodE",
        "title" : "Neighborhood energy (MeV)",
        "binning" : [PlotConfig.NEIGHBORHOOD_ENERGY_BINNING],  # or define a dedicated NEIGHBORHOOD_E_BINNING
        "value_getter" : [lambda event: event.NeighborhoodE()],
        "tags": reco_tags
    },
    "Neighborhood Energy vs True Lepton Energy":
    {
        "name" : "NeighborhoodE_vs_Eel",
        "title" : "Neighborhood energy vs True Lepton Energy; True Lepton Energy (GeV); Neighborhood energy (MeV)",
        "binning" : [PlotConfig.TRUE_ELECTRON_ENERGY_BINNING, PlotConfig.NEIGHBORHOOD_ENERGY_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep, lambda event: event.NeighborhoodE()],
        "tags": reco_tags
    },
    "Lepton Energy":
    {
        "name" : "Eel",
        "title" : "Reconstructed E_lep (GeV)",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep],
    },
     "Front dEdX":
    {
        "name": "frontdedx",
        "title": "Mean front dE/dx; dEdX (MeV/cm); NEvents",
        "binning": [PlotConfig.DEDX_BINNING],
        "value_getter" : [lambda event: event.prong_dEdXMeanFrontTracker[0]],
        "tags":reco_tags
    },
    "True Signal Lepton Pt CCQE":
    {
        "name" : "Lepton_Pt_CCQE",

        "title": "Lepton Pt; Lepton Pt (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_P_BINNING],
        "value_getter" : [lambda event: TruthTools.TransverseMomentum(event,13,True)],
        "tags": truth_signal_tags
    },
    "True Signal Lepton Pt Aaron":
    {
        "name" : "Lepton_Pt_Aaron",

        "title": "Lepton Pt; Lepton Pt (GeV); NEvents",
        "binning" : [PlotConfig.PT_BINNING_AARON],
        "value_getter" : [lambda event: TruthTools.TransverseMomentum(event,13,True)],
        "tags": truth_signal_tags
    },
    "Delta Phi":
    {
        "name" : "dphi",
        "title" : "Muon Phi - Proton Phi",
        "binning" : [[i * 0.1 for i in range(-60,60)]],
        "value_getter" : [lambda event: event.muon_phi - event.MasterAnaDev_proton_phi],
        "tags": truth_tags
    },
    "Q2" :
    {
        "name" : "Q2",
        "title": "True q2 ; Q2 (GeV^{2}); dNEvents/dq2",
        "binning" : [[i/10 for i in range(21)]],
        "value_getter" : [lambda event: event.mc_Q2/1e6],
        "tags": truth_tags
    },
    "Q3" :
    {
        "name" : "Q3",
        "title": "q3 ; q3 (GeV); dNEvents/dq3",
        "binning" : [PlotConfig.LOW_RECOIL_BIN_Q3],
        "value_getter" : [lambda event: event.kin_cal.reco_q3],
        "tags": reco_tags
    },
    "Raw True W":
    {
        "name": "mc_w_raw",
        "title": "GENIE True W; W (GeV); NEvents",
        "binning": [[
            0.0, 0.2, 0.4, 0.6, 0.8,
            1.0, 1.1, 1.2, 1.3, 1.4,
            1.5, 1.6, 1.8, 2.0, 2.5,
            3.0, 4.0, 5.0
        ]],
        "value_getter": [lambda event: event.GetDouble("mc_w") / 1000.0],
        "tags": truth_tags
    },
    "True W":
    {
        "name" : "trueW",
        "title": "True W; True W (GeV); NEvents",
        "binning" : [PlotConfig.W_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_W],
        "tags": truth_tags,
    },
    "True W Exp":
    {
        "name" : "trueWExp",
        "title": "W_{exp}; W_{exp} (GeV); NEvents",
        "binning" : [PlotConfig.W_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_W_exp],
        "tags": truth_tags,
    },
    "True Pi Plus Multiplicity":
    {
        "name": "true_n_piplus",
        "title": "True #pi^{+} Multiplicity; N_{#pi^{+}}; NEvents",
        "binning": [[-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5]],
        "value_getter": [lambda event: CountFSPDG(event, 211)],
        "tags": truth_tags
    },

    "True Pi Minus Multiplicity":
    {
        "name": "true_n_piminus",
        "title": "True #pi^{-} Multiplicity; N_{#pi^{-}}; NEvents",
        "binning": [[-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5]],
        "value_getter": [lambda event: CountFSPDG(event, -211)],
        "tags": truth_tags
    },

    "True Pi0 Multiplicity":
    {
        "name": "true_n_pi0",
        "title": "True #pi^{0} Multiplicity; N_{#pi^{0}}; NEvents",
        "binning": [[-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5]],
        "value_getter": [lambda event: CountFSPDG(event, 111)],
        "tags": truth_tags
    },

    "True Total Pion Multiplicity":
    {
        "name": "true_n_pions",
        "title": "True Pion Multiplicity; N_{#pi}; NEvents",
        "binning": [[-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5]],
        "value_getter": [
            lambda event:
                CountFSPDG(event, 211)
                + CountFSPDG(event, -211)
                + CountFSPDG(event, 111)
        ],
        "tags": truth_tags
    },

    "Beam Sign Charged Pion Multiplicity":
    {
        "name": "true_n_beamsign_pion",
        "title": "Beam-Sign Charged Pion Multiplicity; N_{#pi^{beam-sign}}; NEvents",
        "binning": [[-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5]],
        "value_getter": [lambda event: CountBeamSignChargedPions(event)],
        "tags": truth_tags
    },
    "Interaction Type":
    {
        "name": "mc_intType",
        "title": "GENIE Interaction Type; mc_intType; NEvents",
        "binning": [[i - 0.5 for i in range(0, 12)]],
        "value_getter": [lambda event: event.GetInt("mc_intType")],
        "tags": truth_tags
    },
    "MENU1PI Eligible":
    {
        "name": "MENU1PI_eligible",
        "title": "MENU1PI Eligibility; IsCCNucleonPion; NEvents",
        "binning": [[-0.5, 0.5, 1.5]],
        "value_getter": [
            lambda event: 1 if IsCCNucleonPionDiagnostic(event) else 0
        ],
        "tags": truth_tags
    },

    "JOINT Eligible":
    {
        "name": "JOINT_eligible",
        "title": "JOINT Eligibility; IsCCRes; NEvents",
        "binning": [[-0.5, 0.5, 1.5]],
        "value_getter": [
            lambda event: 1 if IsCCResDiagnostic(event) else 0
        ],
        "tags": truth_tags
    },
    "MENU1PI CV Weight":
    {
        "name": "MENU1PI_cv_weight",
        "title": "MENU1PI CV Weight; w_{MENU1PI}; NEvents",
        "binning": [[i / 50.0 for i in range(0, 101)]],   # 0 -> 2
        "value_getter": [
            lambda event: GetDiagnosticLowQ2Weight(event, "MENU1PI")
        ],
        "tags": truth_tags
    },

    "JOINT CV Weight":
    {
        "name": "JOINT_cv_weight",
        "title": "JOINT CV Weight; w_{JOINT}; NEvents",
        "binning": [[i / 50.0 for i in range(0, 101)]],   # 0 -> 2
        "value_getter": [
            lambda event: GetDiagnosticLowQ2Weight(event, "JOINT")
        ],
        "tags": truth_tags
    },
    "True Enu vs True Q2":
    {
        "name": "trueEnu_trueQ2",
        "title": "True E_{#nu} vs True Q^{2}; True E_{#nu} (GeV); True Q^{2} (GeV^{2}); NEvents",
        "binning": [
            PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE,
            [
                0.0, 0.05, 0.10, 0.15, 0.20,
                0.25, 0.30, 0.35, 0.40, 0.45,
                0.50, 0.55, 0.60, 0.65, 0.70,
                0.80, 0.90, 1.00, 1.20, 1.50,
                2.0, 3.0, 5.0, 10.0
            ]
        ],
        "value_getter": [
            lambda event: event.GetDouble("mc_incomingE") / 1000.0,
            lambda event: event.GetDouble("mc_Q2") / 1e6
        ],
        "tags": truth_tags
    },
    "True W vs True Q2":
    {
        "name": "trueW_trueQ2",
        "title": "True W vs True Q^{2}; W (GeV); True Q^{2} (GeV^{2}); NEvents",
        "binning": [
            [
                0.0, 0.2, 0.4, 0.6, 0.8,
                1.0, 1.1, 1.2, 1.3, 1.4,
                1.5, 1.6, 1.8, 2.0, 2.5,
                3.0, 4.0, 5.0
            ],
            [
                0.0, 0.05, 0.10, 0.15, 0.20,
                0.25, 0.30, 0.35, 0.40, 0.45,
                0.50, 0.55, 0.60, 0.65, 0.70,
                0.80, 0.90, 1.00, 1.20, 1.50,
                2.0, 3.0, 5.0, 10.0
            ]
        ],
        "value_getter": [
            lambda event: event.GetDouble("mc_w") / 1000.0,
            lambda event: event.GetDouble("mc_Q2") / 1e6
        ],
        "tags": truth_tags
    },
    "MENU1PI Weight vs True Q2":
    {
        "name": "MENU1PIWeight_trueQ2",
        "title": "MENU1PI Weight vs True Q^{2}; True Q^{2} (GeV^{2}); w_{MENU1PI}; NEvents",
        "binning": [
            [
                0.0, 0.05, 0.10, 0.15, 0.20,
                0.25, 0.30, 0.35, 0.40, 0.45,
                0.50, 0.55, 0.60, 0.65, 0.70,
                0.80, 0.90, 1.00, 1.20, 1.50,
                2.0, 3.0, 5.0, 10.0
            ],
            [i / 50.0 for i in range(0, 101)]
        ],
        "value_getter": [
            lambda event: event.GetDouble("mc_Q2") / 1e6,
            lambda event: GetDiagnosticLowQ2Weight(event, "MENU1PI")
        ],
        "tags": truth_tags
    },
    "JOINT Weight vs True Q2":
    {
        "name": "JOINTWeight_trueQ2",
        "title": "JOINT Weight vs True Q^{2}; True Q^{2} (GeV^{2}); w_{JOINT}; NEvents",
        "binning": [
            [
                0.0, 0.05, 0.10, 0.15, 0.20,
                0.25, 0.30, 0.35, 0.40, 0.45,
                0.50, 0.55, 0.60, 0.65, 0.70,
                0.80, 0.90, 1.00, 1.20, 1.50,
                2.0
            ],
            [i / 50.0 for i in range(0, 101)]
        ],
        "value_getter": [
            lambda event: event.GetDouble("mc_Q2") / 1e6,
            lambda event: GetDiagnosticLowQ2Weight(event, "JOINT")
        ],
        "tags": truth_tags
    },
    "MENU1PI Weight vs True Enu":
    {
        "name": "MENU1PIWeight_trueEnu",
        "title": "MENU1PI Weight vs True E_{#nu}; True E_{#nu} (GeV); w_{MENU1PI}; NEvents",
        "binning": [
            PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE,
            [i / 50.0 for i in range(0, 101)]
        ],
        "value_getter": [
            lambda event: event.GetDouble("mc_incomingE") / 1000.0,
            lambda event: GetDiagnosticLowQ2Weight(event, "MENU1PI")
        ],
        "tags": truth_tags
    },
    "JOINT Weight vs True Enu":
    {
        "name": "JOINTWeight_trueEnu",
        "title": "JOINT Weight vs True E_{#nu}; True E_{#nu} (GeV); w_{JOINT}; NEvents",
        "binning": [
            PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE,
            [i / 50.0 for i in range(0, 101)]
        ],
        "value_getter": [
            lambda event: event.GetDouble("mc_incomingE") / 1000.0,
            lambda event: GetDiagnosticLowQ2Weight(event, "JOINT")
        ],
        "tags": truth_tags
    },
    "E Theta Squared":
    {
        "name" : "E_Theta_Squared",
        "title" : "E_{lepton} #theta^{2} ; E_{lepton} #theta^{2} (GeV) ; NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_THETA_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_Etheta2],
        # "value_getter" : [lambda event: event.kin_cal.reco_E_lep*(event.kin_cal.reco_theta_lep_rad)**2],
        # "value_getter" : [lambda event: event.kin_cal.reco_E_lep * CalTheta2Hybrid(event.kin_cal.reco_thetaX_lep_rad, event.kin_cal.true_thetaY_lep_rad)],
        "tags":reco_tags
    },
    "Lepton Angle":
    {
        "name" : "Lep_Angle",
        "title" : "Reconstructed Lepton Angle ; Lepton Angle (deg) ; NEvents",
        "binning" : [PlotConfig.LEPTON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_theta_lep],
        "tags":reco_tags
    },
    "Lepton Phi":
    {
        "name" : "Lep_Phi",
        "title" : "Reconstructed Lepton #phi; #phi (deg); NEvents",
        "binning" : [[-180 + 10*i for i in range(37)]],
        "value_getter" : [lambda event: event.kin_cal.reco_phi_lep_det],
        "tags" : reco_tags
    },
    "Lepton MINOS Projected X":
    {
        "name": "Lep_MINOSProjX",
        "title": "Projected Lepton Position at MINOS Front; x_{proj} (mm); NEvents",
        "binning": [[-2000 + 100*i for i in range(41)]],
        "value_getter": [lambda event: event.kin_cal.reco_minos_proj_x],
        "tags": reco_tags
    },

    "Lepton MINOS Projected Y":
    {
        "name": "Lep_MINOSProjY",
        "title": "Projected Lepton Position at MINOS Front; y_{proj} (mm); NEvents",
        "binning": [[-2000 + 100*i for i in range(41)]],
        "value_getter": [lambda event: event.kin_cal.reco_minos_proj_y],
        "tags": reco_tags
    },
     "Estimator vs Front dEdX":
    {
        "name" : "estimator_vs_frontdedx",
        "title" : "Energy Estimator vs dE/dx; Energy_{Estimator} (GeV); Mean Front dE/dx (MeV/cm); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,PlotConfig.DEDX_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE,lambda event: event.prong_dEdXMeanFrontTracker[0]],
        "tags":reco_tags
    },
     "Estimator vs Available Energy":
    {
        "name" : "estimator_vs_eavail",
        "title" : "Energy Estimator vs Available Energy; Energy_{Estimator} (GeV); Energy_{avail} (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,PlotConfig.LOW_RECOIL_BIN_Q0],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE,lambda event: event.kin_cal.reco_visE],
        "tags":reco_tags
    },
    "Biased Neutrino 4 Energy vs E Theta Squared":
    {
        "name" : "EN4_Ethetasquared",
        "title" : "Neutrino 4 Energy v.s. E #theta^2; E_{lep}+E_{avail} (GeV); E #theta^2 (GeV); d^{2}NEvents/dq3dE_{e}",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.NEUTRINO4_EE_THETA_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE,
                          lambda event: event.kin_cal.reco_E_lep*(event.kin_cal.reco_theta_lep_rad)**2],
        "tags":reco_tags
    },
    "Biased Neutrino 4 Energy vs q3":
    {
        "name" : "EN4_q3",
        "title" : "Neutrino 4 Energy v.s. q3; E_{lep}+E_{avail} (GeV); q3 (GeV); d^{2}NEvents/dq3dE_{e}",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.BACKGROUND_FIT_Q3_BIN],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE,
                          lambda event: event.kin_cal.reco_q3],
        "tags":reco_tags
    },
    "Estimator vs Lepton Pt":
    {
        "name" : "estimator_Lepton_Pt",

        "title": "Neutrino 4 Energy v.s. Lepton p_{t}; E_{lep}+E_{avail} (GeV); Lepton p_{t} (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.NEUTRINO4_P_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE,
                          lambda event: event.kin_cal.reco_P_lep*math.sin(event.kin_cal.reco_theta_lep_rad)],
        "tags": reco_tags   
    },
    "EN4 vs Lepton Pt":
    {
        "name" : "EN4_Lepton_Pt",

        "title": "Neutrino 4 Energy v.s. Lepton p_{t}; E_{lep}+E_{avail} (GeV); Lepton p_{t} (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.NEUTRINO4_P_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE,
                          lambda event: event.kin_cal.reco_P_lep*math.sin(event.kin_cal.reco_theta_lep_rad)],
        "tags": reco_tags   
    },
    "Lepton Pt vs Lepton Energy":
    {
        "name" : "Leton_Pt_Elepton",

        "title": "Lepton Pt v.s. Lepton Energy; Lepton Pt (GeV); E_{lepton} (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_P_BINNING,
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_P_lep*math.sin(event.kin_cal.reco_theta_lep_rad),
                          lambda event: event.kin_cal.reco_E_lep],
        "tags": reco_tags   
    },
    "Lepton Pt vs Available Energy (Legacy)":
    {
        "name" : "Leton_Pt_Eavail",

        "title": "Lepton Pt v.s. Available Energy; Lepton Pt (GeV); E_{avail} (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_P_BINNING,
                     PlotConfig.LOW_RECOIL_BIN_Q0],
        "value_getter" : [lambda event: event.kin_cal.reco_P_lep*math.sin(event.kin_cal.reco_theta_lep_rad),
                          lambda event: event.kin_cal.reco_visE],
        "tags": reco_tags   
    },
    "Lepton Energy vs Lepton Angle":
    {
        "name": "Elepton_LepAngle",

        "title": "Lepton Energy vs Lepton Angle; Reconstructed Lepton Energy (GeV); Reconstructed Lepton Angle (deg); NEvents",

        "binning": [
            PlotConfig.NEUTRINO4_EE_BINNING,
            PlotConfig.LEPTON_ANGLE_BINNING,
        ],

        "value_getter": [
            lambda event: event.kin_cal.reco_E_lep,
            lambda event: event.kin_cal.reco_theta_lep,
        ],

        "tags": reco_tags,
    },
    "Lepton Energy vs Available Energy":
    {
        "name" : "Elepton_Eavail",

        "title": "Lepton Energy v.s Available Energy; E_{lepton} (GeV); E_{avail} (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.LOW_RECOIL_BIN_Q0],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep,
                          lambda event: event.kin_cal.reco_visE],
        "tags": reco_tags   
    },
    "Available Energy vs Lepton Energy":
    {
        "name" : "Eavail_Elepton",

        "title": "Available Energy v.s. Lepton Energy; E_{avail} (GeV); E_{lepton} (GeV); NEvents",
        "binning" : [PlotConfig.LOW_RECOIL_BIN_Q0,
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_visE,
                          lambda event: event.kin_cal.reco_E_lep],
        "tags": reco_tags   
    },
    "Available Energy vs Lepton Pt":
    {
        "name" : "Eavail_Lepton_Pt",

        "title": "Available Energy v.s. Lepton Pt; E_{avail} (GeV); Lepton Pt (GeV); NEvents",
        "binning" : [PlotConfig.LOW_RECOIL_BIN_Q0,
                     PlotConfig.NEUTRINO4_P_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_visE,
                          lambda event: event.kin_cal.reco_P_lep*math.sin(event.kin_cal.reco_theta_lep_rad)],
        "tags": reco_tags   
    },
    "True Lepton Energy vs Available Energy":
    {
        "name" : "TrueELepton_Eavail",

        "title": "True Lepton Energy v.s. Available Energy; E_{lep} (GeV); E_{avail} (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.LOW_RECOIL_BIN_Q0],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep,
                          lambda event: event.kin_cal.reco_visE],
        "tags": reco_tags   
    },
    "True Energy vs Biased Neutrino Energy":
    {
        "name" : "ETrue_EReco",

        "title": "E_{l} + E_{avail} vs True E_{#nu}; E_{l} + E_{avail} (GeV); True E_{#nu} (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE,
                          lambda event: event.mc_incomingE/1000],
        "tags": truth_tags   
    },
    "Nu Parent Energy vs Length Travelled":
    {
        "name" : "nuParent_energy_vs_Length",
        "title": "True E v.s. True Length; Length (km); True E (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_LENGTH_BINNING,
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: .9825+event.mc_vtx[2]/1e6 - event.mc_fr_nuParentDecVtx[2]/1e6,
                          lambda event: event.mc_fr_nuParentProdP[3]/1000],
        "tags": truth_tags   
    },
    "Nu Parent Energy vs Nu Energy":
    {
        "name" : "nuParent_energy_vs_nuEnergy",
        "title": "True Parent Energy vs True Neutrino Energy; Nu Parent Energy (GeV); Nu Energy (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.mc_incomingE/1000,
                          lambda event: event.mc_fr_nuParentProdP[3]/1000],
        "tags": truth_tags   
    },
    "Reco Energy vs Longitudinal Distance":
    {
        "name" : "recoE_vs_longDist",
        "title": "Energy Estimator vs Longitudinal Distance; E_{avail}+E_{lep} (GeV); Distance (cm); NEvents",
        "binning" : [[i for i in range(0,500,500)],
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.vtx[2]/1e1,
                          lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE],
        "tags": truth_tags   
    },
    "Reco Energy vs Transverse Distance":
    {
        "name" : "recoE_vs_transDist",
        "title": "Energy Estimator vs Transverse Distance; E_{avail}+E_{lep} (GeV); Distance (cm); NEvents",
        "binning" : [[i for i in range(0,400,400)],
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: math.sqrt((event.vtx[0]/1e1)**2+(event.vtx[1]/1e1)**2),
                          lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE],
        "tags": truth_tags   
    },
    "Neutrino Length Travelled":
    {
        "name" : "nu_length",
        "title" : "Length_{#nu} (km)",
        "binning" : [PlotConfig.NEUTRINO4_LENGTH_BINNING],
        "value_getter" : [lambda event: .9825+event.mc_vtx[2]/1e6 - event.mc_fr_nuParentDecVtx[2]/1e6],
        "tags": truth_tags
    },
    "Drawn-L Neutrino Length Travelled":
    {
        "name" : "drawnL_nu_length",
        "title" : "Length_{#nu} (km)",
        "binning" : [PlotConfig.NEUTRINO4_LENGTH_BINNING],
        "value_getter" : [lambda event: event.New_True_L_Over_E() * event.mc_incomingE * 1e-3],
        "tags": truth_tags
    },
    "True Signal True Energy vs Neutrino Length Travelled":
    {
        "name" : "ETrue_Length",

        "title": "True E v.s. True Length; Length (km); True E (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_LENGTH_BINNING,
                     PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE],
        "value_getter" : [lambda event: .9825+event.mc_vtx[2]/1e6 - event.mc_fr_nuParentDecVtx[2]/1e6,
                          lambda event: event.mc_incomingE/1000],
        "tags": truth_signal_tags
    },
    "Reco Lepton Energy vs L/E":
    {
        "name" : "ElepReco_LE",

        "title": "Reco Elep v.s. True L/E; True L/E (km/GeV); E_{e} GeV; NEvents",
        "binning" : [PlotConfig.NEUTRINO4_LE_BINNING,
                    #  PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE],
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: (.9825+event.mc_vtx[2]/1e6 - event.mc_fr_nuParentDecVtx[2]/1e6)/(event.mc_incomingE/1000),
                          lambda event: event.kin_cal.reco_E_lep], 
        "tags": truth_tags   
    },
    "Drawn-L Reco Lepton Energy vs L/E":
    {
        "name" : "drawnL_ElepReco_LE",

        "title": "Drawn-L Reco Elep v.s. True L/E; True L/E (km/GeV); E_{e} GeV; NEvents",
        "binning" : [PlotConfig.NEUTRINO4_LE_BINNING,
                     PlotConfig.NEUTRINO4_EE_BINNING],
                    #  PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE],
        "value_getter" : [lambda event: event.New_True_L_Over_E(),
                          lambda event: event.kin_cal.reco_E_lep], 
        "tags": truth_tags   
    },

    "Drawn-L Reco Lepton Energy vs L/E from pion parent": {
        "name" : "drawnL_ElepReco_LE_pionParent",
        "title": "Drawn-L Reco Elep vs True L/E (pion parent); True L/E (km/GeV); E_{e} (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_LE_BINNING,
                    PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE],
        "value_getter" : [
            lambda event: event.New_True_L_Over_E() if is_pion_parent(event) else None,
            lambda event: event.kin_cal.reco_E_lep if is_pion_parent(event) else None,
        ],
        "tags": truth_tags
    },

    "Drawn-L Reco Lepton Energy vs L/E from muon parent": {
        "name" : "drawnL_ElepReco_LE_muonParent",
        "title": "Drawn-L Reco Elep vs True L/E (muon parent); True L/E (km/GeV); E_{e} (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_LE_BINNING,
                    PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE],
        "value_getter" : [
            lambda event: event.New_True_L_Over_E() if is_muon_parent(event) else None,
            lambda event: event.kin_cal.reco_E_lep if is_muon_parent(event) else None,
        ],
        "tags": truth_tags
    },

    "Drawn-L Reco Lepton Energy vs L/E from kaon parent": {
        "name" : "drawnL_ElepReco_LE_kaonParent",
        "title": "Drawn-L Reco Elep vs True L/E (kaon parent); True L/E (km/GeV); E_{e} (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_LE_BINNING,
                    PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE],
        "value_getter" : [
            lambda event: event.New_True_L_Over_E() if is_kaon_parent(event) else None,
            lambda event: event.kin_cal.reco_E_lep if is_kaon_parent(event) else None,
        ],
        "tags": truth_tags
    },



    "Reco Energy vs L/E":
    {
        "name" : "EReco_LE",

        "title": "Reco E v.s. True L/E; True L/E (km/GeV); E_{e} + E_{avail} GeV; NEvents",
        "binning" : [PlotConfig.NEUTRINO4_LE_BINNING,
                    #  PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE],
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: (.9825+event.mc_vtx[2]/1e6 - event.mc_fr_nuParentDecVtx[2]/1e6)/(event.mc_incomingE/1000),
                          lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE], 
        "tags": truth_tags   
    },
    "Drawn-L Reco Energy vs L/E":
    {
        "name" : "drawnL_EReco_LE",

        "title": "Drawn-L Reco E v.s. True L/E; True L/E (km/GeV); E_{e} + E_{avail} GeV; NEvents",
        "binning" : [PlotConfig.NEUTRINO4_LE_BINNING,
                     PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE],
        "value_getter" : [lambda event: event.New_True_L_Over_E(),
                          lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE], 
        "tags": truth_tags   
    },
    "True Energy vs L/E":
    {
        "name" : "E_LE",

        "title": "True E v.s. True L/E; True L/E (km/GeV); E_{e} + E_{avail} GeV; NEvents",
        "binning" : [PlotConfig.NEUTRINO4_LE_BINNING,
                     PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE],
        "value_getter" : [lambda event: (.9825+event.mc_vtx[2]/1e6 - event.mc_fr_nuParentDecVtx[2]/1e6)/(event.mc_incomingE/1000),
                          lambda event: event.mc_incomingE/1000], 
        "tags": truth_tags   
    },

    "True Signal True Energy vs L/E": {
        "name": "ETrue_LE_Inclusive",
        "title": (
            "Inclusive CC truth;"
            "True L/E_{#nu} (km/GeV);"
            "True E_{#nu} (GeV);Events"
        ),
        "binning": [
            # Fine L/E bins near zero; broader bins at larger L/E.
            [i / 2000.0 for i in range(201)]
            + [0.1 + i / 500.0 for i in range(1, 201)]
            + [0.5 + i / 100.0 for i in range(1, 151)],

            # True neutrino energy: 0–200 GeV.
            [i / 10.0 for i in range(201)]
            + [20.0 + i / 2.0 for i in range(1, 161)]
            + [100.0 + 2.0 * i for i in range(1, 51)],
        ],
        "value_getter": [
            lambda event: (
                0.9825
                + event.mc_vtx[2] / 1e6
                - event.mc_fr_nuParentDecVtx[2] / 1e6
            ) / (event.mc_incomingE / 1000.0),
            lambda event: event.mc_incomingE / 1000.0,
        ],
        "cuts": [
            lambda event: event.classifier.is_true_signal,
            lambda event: event.mc_current == 1,
            lambda event: SignalDef.IsFiducial(event),
            lambda event: (
                math.isfinite(event.mc_incomingE)
                and event.mc_incomingE > 0
            ),
        ],
        "weight_function": lambda event: 1.0,
        "tags": {"mc_only", "ignore_selection", "truth_class"},
    },

    "Signal Reco Energy vs L/E":
    {
        "name" : "true_EReco_LE",

        "title": "Reco E v.s. True L/E; True L/E (km/GeV); E_{e} + E_{avail} GeV; NEvents",
        "binning" : [PlotConfig.NEUTRINO4_LE_BINNING,
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: (.9825+event.mc_vtx[2]/1e6 - event.mc_fr_nuParentDecVtx[2]/1e6)/(event.mc_incomingE/1000),
                          lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE], 
        "tags": signal_tags
    },
    "Signal Reco Energy vs sin":
    {
        "name" : "true_EReco_SIN",

        "title": "Reco E v.s. sin^{2}(1.27 \Delta m^{2} L/E); True sin^{2}(1.27 \Delta m^{2} L/E); E_{e} + E_{avail} GeV; NEvents",
        "binning" : [PlotConfig.NEUTRINO4_P_BINNING,
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: math.sin(1.27 * 7.34 * (.9825+event.mc_vtx[2]/1e6 - event.mc_fr_nuParentDecVtx[2]/1e6)/(event.mc_incomingE/1000))**2,
                          lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE], 
        "tags": signal_tags
    },
    "Predicted MC":
    {
        "name" : "EN4_predicted_Signal",
        "title" : "E_{e}+E_{avail} (GeV)",
        #"binning" : PlotConfig.NEUTRINO_ENERGY_BINNING,
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE],
        "tags":reco_tags
    },
    "Background Subbed Data":
    {
        "name" : "EN4_ERROR_data_bkgSubbed",
        "title" : "E_{e}+E_{avail} (GeV)",
        #"binning" : PlotConfig.NEUTRINO_ENERGY_BINNING,
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE],
        "tags":reco_tags
    },
    "Proton Chi2":
    {
        "name" : "proton_chi2",
        "title" : "TKI Proton Chi2; chi2; NEvents",
        #"binning" : PlotConfig.NEUTRINO_ENERGY_BINNING,
        "binning" : [[i for i in range(50)]],
        "value_getter" : [lambda event: passHybridProtonNodeCut(event)],
        "tags":reco_tags
    },
    "Proton Chi2 vs Lepton Energy":
    {
        "name" : "protonchi2_ELepton",
        "title" : "chi2",
        #"binning" : PlotConfig.NEUTRINO_ENERGY_BINNING,
        "binning" : [[i for i in range(50)],
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: passHybridProtonNodeCut(event),
                          lambda event: event.kin_cal.reco_E_lep],
        "tags":reco_tags
    },
    "Electron Proton Distance vs Electron Vertex Distance":
    {
        "name" : "electron_proton_vs_electron_vertex",
        "title" : "Prong Vertex Distances; Z_{electron} - Z_{proton} [ 5 mm ]; Z_{electron} - Z_{reco vertex} [ 5 mm ]; NEvents",
        #"binning" : PlotConfig.NEUTRINO_ENERGY_BINNING,
        "binning" : [[i/10 for i in range(-500,305,5)],
                     [i/10 for i in range(-200,205,5)]],
        "value_getter" : [lambda event: vertexDifference(event),
                          lambda event: event.prong_axis_vertex[0][2] - event.vtx[2]],
        "tags":reco_tags
    },
    "Prong Distance":
    {
        "name" : "proton_electron_distance",
        "title" : "distance between proton and electron candidate; distance [ mm ]; NEvents",
        "binning" : [[i for i in range(300)]],
        "value_getter" : [lambda event: vertexDistance(event)],
        "tags":reco_tags
    },
    "Prong Z Difference":
    {
        "name" : "proton_electron_z_difference",
        "title" : "z-difference between proton and electron candidate; Z_{proton} - Z_{electron} [ mm ]; NEvents",
        "value_getter" : [lambda event: vertexDifference(event)],
        "tags":reco_tags
    },
    "Electron Vertex Z Difference":
    {
        "name" : "electron_vertex_z_difference",
        "title" : "z-difference between electron and vertex; Z_{electron} - Z_{vertex} [ mm ]; NEvents",
        "binning" : [[i for i in range(-300,300,10)]],
        "value_getter" : [lambda event: event.prong_axis_vertex[0][2] - event.vtx[2]],
        "tags":reco_tags
    },
    "True Electron Vertex Z Difference":
    {
        "name" : "true_electron_vertex_z_difference",
        "title" : "z-difference between electron and true vertex; Z_{electron} - Z_{true #nu vertex} [ mm ]; NEvents",
        "binning" : [[i for i in range(-300,300,10)]],
        "value_getter" : [lambda event: event.prong_axis_vertex[0][2] - event.mc_vtx[2]],
        "tags":truth_tags
    },
    "Proton Vertex Z Difference":
    {
        "name" : "proton_vertex_z_difference",
        "title" : "z-difference between proton and vertex; Z_{proton} - Z_{vertex} [ mm ]; NEvents",
        "binning" : [[i for i in range(-300,300,10)]],
        "value_getter" : [lambda event: event.MasterAnaDev_proton_startPointZ - event.vtx[2]],
        "tags":reco_tags
    },
    "Proton End Z":
    {
        "name" : "proton_end_z",
        "title" : "z-distribution of proton end; Z_{proton} [ mm ]; NEvents",
        "binning" : [[i for i in range(4000,10000,10)]],
        "value_getter" : [lambda event: event.MasterAnaDev_proton_endPointZ],
        "tags":reco_tags
     },
    "Proton Start Z":
    {
        "name" : "proton_start_z",
        "title" : "z-distribution of proton start; Z_{proton} [ mm ]; NEvents",
        "binning" : [[i for i in range(4000,10000,10)]],
        "value_getter" : [lambda event: event.MasterAnaDev_proton_startPointZ],
        "tags":reco_tags
    },
    "Estimator vs Proton Length":
    {
        "name" : "estimator_vs_proton_length",
        "title" : "Energy Estimator vs Proton Length; Energy_{Estimator} (GeV); L_{proton} [ 100 mm ]; NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,[i for i in range(0,4000,100)]],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE,lambda event: event.proton_track_length],
        "tags":reco_tags
    },
    "True Proton Vertex Z Difference":
    {
        "name" : "true_proton_vertex_z_difference",
        "title" : "z-difference between proton and true vertex; Z_{proton} - Z_{true #nu vertex} [ mm ]; NEvents",
        "binning" : [[i for i in range(-300,300,10)]],
        "value_getter" : [lambda event: event.MasterAnaDev_proton_startPointZ - event.mc_vtx[2]],
        "tags":truth_tags
    },
    "Proton Electron Angle":
    {
        "name" : "proton_electron_angle",
        "title" : "angle between proton and electron; #theta_{e,p} [ degrees ]; NEvents",
        "binning" : [[i for i in range(0,180,10)]],
        "value_getter" : [lambda event: event.ElectronProtonAngle()],
        "tags":reco_tags
    },
    "Neutrino Vertex Z":
    {
        "name" : "neutrino_vertex_z",
        "title" : "Reco Neutrino Z Vertex; Z [ 10 mm ]; NEvents",
        "binning" : [[i for i in range(4000,8500,10)]],
        "value_getter" : [lambda event: event.vtx[2]],
        "tags":reco_tags
    },
    "nue_EL":
    {
        "name" : "nue_scattering_template",
        "title" : "#nu + e Scattering; True L/E; Electron Energy; NEvents",
        "binning" : [PlotConfig.NEUTRINO4_LE_BINNING,PlotConfig.NUE_SCATTERING_BINNING],
        "value_getter" : [lambda event: (.9825+event.mc_vtx[2]/1e6 - event.mc_fr_nuParentDecVtx[2]/1e6)/(event.mc_incomingE/1000),
            lambda event: event.kin_cal.true_E_lep],
        "tags":reco_tags
    },
    "Available Energy vs True W":
    {
        "name" : "Eavail_trueW",
        "title": "Reco Available Energy v.s. True W; E_{avail} (GeV); True W (GeV); NEvents",
        "binning" : [PlotConfig.LOW_RECOIL_BIN_Q0,
                     PlotConfig.W_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_visE,
                          lambda event: event.mc_w/1e3],
        "tags": truth_tags,
    },
    "electron_energy":
    {
        "name" : "electron_energy",
        "title" : "#nu + e Scattering; Electron Energy; NEvents",
        "binning" : [PlotConfig.NUE_SCATTERING_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep],
        "tags":reco_tags
    },
    "electron_energy_nue":
    {
        "name" : "electron_energy_nue",
        "title" : "#nu + e Scattering; Electron Energy; NEvents",
        "binning" : [PlotConfig.NUE_SCATTERING_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep],
        "tags":reco_tags
    },
    "electron_energy_numu":
    {
        "name" : "electron_energy_numu",
        "title" : "#nu + e Scattering; Electron Energy; NEvents",
        "binning" : [PlotConfig.NUE_SCATTERING_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep],
        "tags":reco_tags
    },
    "electron_energy_anue":
    {
        "name" : "electron_energy_anue",
        "title" : "#nu + e Scattering; Electron Energy; NEvents",
        "binning" : [PlotConfig.NUE_SCATTERING_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep],
        "tags":reco_tags
    },
    "electron_energy_anumu":
    {
        "name" : "electron_energy_anumu",
        "title" : "#nu + e Scattering; Electron Energy; NEvents",
        "binning" : [PlotConfig.NUE_SCATTERING_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep],
        "tags":reco_tags
    },
    "True Neutrino Energy":
    {
        "name" : "Flux",
        "title" : "#nu Flux; True Neutrino Energy; NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING_EL_TEMPLATE],
        "value_getter" : [lambda event: event.mc_incomingE/1000],
        "tags":truth_tags
    },
    "Visible Energy":
    {
        "name" : "E_avail",
        "title" : "Available Energy; E_{avail} (GeV); NEvents",
        # "binning" : [PlotConfig.LOW_RECOIL_BIN_Q0],
        "binning" : [PlotConfig.E_AVAILABLE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_visE],
        "tags":reco_tags
    },
    "Lepton Energy":
    {
        "name" : "Eel",
        "title" : "Reconstructed E_lep (GeV)",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep],
        "tags":reco_tags
    },


    # ==========================================================================
    # Energy / momentum response diagnostics
    # ==========================================================================
    "True vs Reconstructed Lepton Energy":
    {
        "name" : "TrueVsRecoLeptonEnergy",

        "title": "True vs Reco Lepton Energy; True E_{lep} (GeV); Reco E_{lep} (GeV); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.NEUTRINO4_EE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep,
                          lambda event: event.kin_cal.reco_E_lep],
        "tags": reco_tags   
    },
    "True vs Reconstructed Lepton Momentum":
    {
        "name": "TrueVsRecoLeptonMomentum",
        "title": (
            "True vs Reconstructed Lepton Momentum;"
            "True p_{lep} (GeV);"
            "Reco p_{lep} (GeV);"
            "NEvents"
        ),
        "binning": [
            PlotConfig.LEPTON_MOMENTUM_RESPONSE_BINNING,
            PlotConfig.LEPTON_MOMENTUM_RESPONSE_BINNING
        ],
        "value_getter": [
            lambda event: event.kin_cal.true_LeptonP3D.Mag() / 1000.,
            lambda event: event.kin_cal.reco_P_lep
        ],
        "tags": truth_tags
    },

    "Lepton Momentum Fractional Resolution":
    {
        "name": "LeptonMomentumFracResolution",
        "title": (
            "Lepton Momentum Resolution;"
            "(p_{lep}^{reco}-p_{lep}^{true})/p_{lep}^{true};"
            "NEvents"
        ),
        "binning": [
            PlotConfig.LEPTON_MOMENTUM_FRAC_RESID_BINNING
        ],
        "value_getter": [
            lambda event: (
                (
                    event.kin_cal.reco_LeptonP3D.R()
                    - event.kin_cal.true_LeptonP3D.Mag()
                )
                / event.kin_cal.true_LeptonP3D.Mag()
                if (
                    event.kin_cal.reco_LeptonP3D is not None
                    and event.kin_cal.true_LeptonP3D is not None
                    and event.kin_cal.true_LeptonP3D.Mag() > 0
                )
                else None
            )
        ],
        "tags": truth_tags
    },

    "Lepton Energy Fractional Resolution":
    {
        "name": "LeptonEnergyFracResolution",
        "title": (
            "Lepton Energy Resolution;"
            "(E_{lep}^{reco}-E_{lep}^{true})/E_{lep}^{true};"
            "NEvents"
        ),
        "binning": [
            PlotConfig.LEPTON_ENERGY_FRAC_RESID_BINNING
        ],
        "value_getter": [
            lambda event: (
                (
                    event.kin_cal.reco_E_lep
                    - event.kin_cal.true_E_lep
                )
                / event.kin_cal.true_E_lep
                if event.kin_cal.true_E_lep > 0
                else None
            )
        ],
        "tags": truth_tags
    },

    "True vs Reconstructed Available Energy":
    {
        "name": "TrueVsRecoAvailableEnergy",
        "title": (
            "True vs Reconstructed Available Energy;"
            "True E_{avail} (GeV);"
            "Reco E_{avail} (GeV);"
            "NEvents"
        ),
        "binning": [
            PlotConfig.E_AVAILABLE_BINNING,
            PlotConfig.E_AVAILABLE_BINNING
        ],
        "value_getter": [
            lambda event: event.kin_cal.true_visE,
            lambda event: event.kin_cal.reco_visE
        ],
        "tags": truth_tags
    },

    "True q0 vs Reconstructed Available Energy":
    {
        "name": "TrueQ0VsRecoAvailableEnergy",
        "title": (
            "True Energy Transfer vs Reconstructed Available Energy;"
            "True q_{0} (GeV);"
            "Reco E_{avail} (GeV);"
            "NEvents"
        ),
        "binning": [
            PlotConfig.E_AVAILABLE_BINNING,
            PlotConfig.E_AVAILABLE_BINNING
        ],
        "value_getter": [
            lambda event: event.kin_cal.true_q0,
            lambda event: event.kin_cal.reco_visE
        ],
        "tags": truth_tags
    },


    #### These are angle diagnostics
    #### ========================================================================== ####

    # "True vs Reconstructed Lepton Theta In Det Coordinate":
    # {
    #     "name" : "TrueVsRecoLeptonThetaDet",

    #     "title": "True vs Reco Lepton Theta In Det Coordinate; True theta_{lep} (rad); Reco theta_{lep} (rad); NEvents",
    #     "binning" : [PlotConfig.ELECTRON_ANGLE_BINNING,
    #                  PlotConfig.ELECTRON_ANGLE_BINNING],
    #     "value_getter" : [lambda event: event.kin_cal.true_theta_lep_rad_det,
    #                       lambda event: event.kin_cal.reco_theta_lep_rad_det],
    #     "tags": reco_tags   
    # },
    # "True vs Reconstructed Lepton Theta In Beam Coordinate":
    # {
    #     "name" : "TrueVsRecoLeptonThetaBeam",

    #     "title": "True vs Reco Lepton Theta In Beam Coordinate; True theta_{lep} (rad); Reco theta_{lep} (rad); NEvents",
    #     "binning" : [PlotConfig.ELECTRON_ANGLE_BINNING,
    #                  PlotConfig.ELECTRON_ANGLE_BINNING],
    #     "value_getter" : [lambda event: event.kin_cal.true_theta_lep_rad,
    #                       lambda event: event.kin_cal.reco_theta_lep_rad],
    #     "tags": reco_tags   
    # },
    # "True vs Reconstructed Lepton Theta X In Det Coordinate":
    # {
    #     "name" : "TrueVsRecoLeptonThetaXDet",

    #     "title": "True vs Reco Lepton Theta X In Det Coordinate; True thetaX (rad); Reco thetaX (rad); NEvents",
    #     "binning" : [PlotConfig.ELECTRON_ANGLE_BINNING,
    #                  PlotConfig.ELECTRON_ANGLE_BINNING],
    #     "value_getter" : [lambda event: event.kin_cal.true_thetaX_lep_rad_det,
    #                       lambda event: event.kin_cal.reco_thetaX_lep_rad_det],
    #     "tags": reco_tags   
    # },
    # "True vs Reconstructed Lepton Theta X In Beam Coordinate":
    # {
    #     "name" : "TrueVsRecoLeptonThetaXBeam",

    #     "title": "True vs Reco Lepton Theta X In Beam Coordinate; True thetaX (rad); Reco thetaX (rad); NEvents",
    #     "binning" : [PlotConfig.ELECTRON_ANGLE_BINNING,
    #                  PlotConfig.ELECTRON_ANGLE_BINNING],
    #     "value_getter" : [lambda event: event.kin_cal.true_thetaX_lep_rad,
    #                       lambda event: event.kin_cal.reco_thetaX_lep_rad],
    #     "tags": reco_tags   
    # },
    # "True vs Reconstructed Lepton Theta Y In Det Coordinate":
    # {
    #     "name" : "TrueVsRecoLeptonThetaYDet",

    #     "title": "True vs Reco Lepton Theta Y In Det Coordinate; True thetaY (rad); Reco thetaY (rad); NEvents",
    #     "binning" : [PlotConfig.ELECTRON_ANGLE_BINNING,
    #                  PlotConfig.ELECTRON_ANGLE_BINNING],
    #     "value_getter" : [lambda event: event.kin_cal.true_thetaY_lep_rad_det,
    #                       lambda event: event.kin_cal.reco_thetaY_lep_rad_det],
    #     "tags": reco_tags   
    # },
    # "True vs Reconstructed Lepton Theta Y In Beam Coordinate":
    # {
    #     "name" : "TrueVsRecoLeptonThetaYBeam",

    #     "title": "True vs Reco Lepton Theta Y In Beam Coordinate; True thetaY (rad); Reco thetaY (rad); NEvents",
    #     "binning" : [PlotConfig.ELECTRON_ANGLE_BINNING,
    #                  PlotConfig.ELECTRON_ANGLE_BINNING],
    #     "value_getter" : [lambda event: event.kin_cal.true_thetaY_lep_rad,
    #                       lambda event: event.kin_cal.reco_thetaY_lep_rad],
    #     "tags": reco_tags   
    # },
    # "True vs Reconstructed Lepton Theta 2D":
    # {
    #     "name" : "TrueVsRecoLeptonTheta2D",

    #     "title": "True vs Reco Lepton Theta 2D; True theta2D (rad); Reco theta2D (rad); NEvents",
    #     "binning" : [PlotConfig.ELECTRON_ANGLE_BINNING,
    #                  PlotConfig.ELECTRON_ANGLE_BINNING],
    #     "value_getter" : [lambda event: event.kin_cal.true_theta2D_lep_rad,
    #                       lambda event: event.kin_cal.reco_theta2D_lep_rad],
    #     "tags": reco_tags   
    # },
    # "True vs Reconstructed Lepton Phi":
    # {
    #     "name" : "TrueVsRecoLeptonPhi",

    #     "title": "True vs Reco Lepton Phi; True phi (rad); Reco phi (rad); NEvents",
    #     "binning" : [PlotConfig.ELECTRON_PHI_BINNING,
    #                  PlotConfig.ELECTRON_PHI_BINNING],
    #     "value_getter" : [lambda event: event.kin_cal.true_phi_lep_rad,
    #                       lambda event: event.kin_cal.reco_phi_lep_rad],
    #     "tags": reco_tags   
    # },
    "Reco ThetaX vs Vertex X In Beam Coordinate":
    {
        "name" : "RecoThetaXVsVertexXBeam",

        "title": "Reco ThetaX vs Vertex X In Beam Coordinate; Vertex X (mm); Reco thetaX (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.vtx[0],
                          lambda event: event.kin_cal.reco_thetaX_lep_rad],
        "tags": reco_tags   
    },
    "Reco ThetaY vs Vertex Y In Beam Coordinate":
    {
        "name" : "RecoThetaYVsVertexYBeam",

        "title": "Reco ThetaY vs Vertex Y In Beam Coordinate; Vertex Y (mm); Reco thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.vtx[1],
                          lambda event: event.kin_cal.reco_thetaY_lep_rad],
        "tags": reco_tags   
    },
    "True ThetaX vs Vertex X In Beam Coordinate":
    {
        "name" : "TrueThetaXVsVertexXBeam",

        "title": "True ThetaX vs Vertex X In Beam Coordinate; Vertex X (mm); True thetaX (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.mc_vtx[0],
                          lambda event: event.kin_cal.true_thetaX_lep_rad],
        "tags": truth_tags   
    },
    "True ThetaY vs Vertex Y In Beam Coordinate":
    {
        "name" : "TrueThetaYVsVertexYBeam",

        "title": "True ThetaY vs Vertex Y In Beam Coordinate; Vertex Y (mm); True thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.mc_vtx[1],
                          lambda event: event.kin_cal.true_thetaY_lep_rad],
        "tags": truth_tags   
    },




    "True ThetaX vs Vertex X":
    {
        "name" : "TrueThetaXVsVertexXDet",
        "title": "True ThetaX vs True Vertex X; True Vertex X (mm); True thetaX (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.mc_vtx[0],
                          lambda event: event.kin_cal.true_thetaX_lep_rad_det],
        "tags": truth_tags   
    },
    "Reco ThetaX vs Vertex X":
    {
        "name" : "RecoThetaXVsVertexXDet",
        "title": "Reco ThetaX vs Vertex X; Vertex X (mm); Reco thetaX (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.vtx[0],
                          lambda event: event.kin_cal.reco_thetaX_lep_rad_det],
        "tags": reco_tags   
    },
    "True ThetaY vs Vertex Y":
    {
        "name" : "TrueThetaYVsVertexYDet",
        "title": "True ThetaY vs True Vertex Y; True Vertex Y (mm); True thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING_DET],
        "value_getter" : [lambda event: event.mc_vtx[1],
                          lambda event: event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "Reco ThetaY vs Vertex Y":
    {
        "name" : "RecoThetaYVsVertexYDet",
        "title": "Reco ThetaY vs Vertex Y; Vertex Y (mm); Reco thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING_DET],
        "value_getter" : [lambda event: event.vtx[1],
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det],
        "tags": reco_tags   
    },



    "dThetaY vs Vertex X":
    {
        "name" : "dThetaYVsVertexXDet",

        "title": "(Reco-True) ThetaY vs Vertex X; Vertex X (mm); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.vtx[0],
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaY vs Vertex Y":
    {
        "name" : "dThetaYVsVertexYDet",

        "title": "(Reco-True) ThetaY vs Vertex Y; Vertex Y (mm); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.vtx[1],
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaY vs Vertex Z":
    {
        "name" : "dThetaYVsVertexZDet",

        "title": "(Reco-True) ThetaY vs Vertex Z; Vertex Z (mm); (reco-true) thetaY (rad); NEvents",
        "binning" : [[i for i in range(5500,9000,70)],
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.vtx[2],
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaY vs Vertex R":
    {
        "name": "dThetaYVsVertexRDet",
        "title": "(Reco-True) ThetaY vs Vertex R; Vertex R (mm); (reco-true) thetaY (rad); NEvents",
        "binning": [PlotConfig.VERTEX_R_BINNING_DET, 
                    PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter": [
            lambda event: math.sqrt(event.vtx[0]**2 + event.vtx[1]**2),
            lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags
    },
    "dThetaY vs dVertex X":
    {
        "name" : "dThetaYVsdVertexXDet",

        "title": "(Reco-True) ThetaY vs (Reco-True) Vertex X; (reco-true) Vertex X (mm); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VTXRES_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.vtx[0] - event.mc_vtx[0],
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaY vs dVertex Y":
    {
        "name" : "dThetaYVsdVertexYDet",

        "title": "(Reco-True) ThetaY vs (Reco-True) Vertex Y; (reco-true) Vertex Y (mm); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VTXRES_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.vtx[1] - event.mc_vtx[1],
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaY vs dVertex Z":
    {
        "name" : "dThetaYVsdVertexZDet",

        "title": "(Reco-True) ThetaY vs (Reco-True) Vertex Z; (reco-true) Vertex Z (mm); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VTXRES_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.vtx[2] - event.mc_vtx[2],
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaY vs true pHatZ":
    {
        "name": "dThetaYVsTruePhatZDet",
        "title": "(Reco-True) ThetaY vs true #hat{p}_{Z}; true #hat{p}_{Z}; (reco-true) #theta_{y} (rad); NEvents",
        "binning": [PlotConfig.PHATZ_BINNING,
                    PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter": [
            lambda event: (
                (lambda p: (p.Z()/p.Mag()) if (p is not None and p.Mag() > 0) else None)
                (event.kin_cal.true_LeptonP3D_det)
            ),
            lambda event: event.kin_cal.reco_thetaY_lep_rad_det
                        - event.kin_cal.true_thetaY_lep_rad_det
        ],
        "tags": truth_tags
    },
    "dThetaY vs true Theta":
    {
        "name": "dThetaYVsTrueThetaDet",
        "title": "(Reco-True) ThetaY vs true #theta; true #theta (rad); (reco-true) #theta_{y} (rad); NEvents",
        "binning": [PlotConfig.TRUE_THETA_BINS,
                    PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter": [
            lambda event: event.kin_cal.true_LeptonP3D_det.Theta(),
            lambda event: event.kin_cal.reco_thetaY_lep_rad_det
                        - event.kin_cal.true_thetaY_lep_rad_det
        ],
        "tags": truth_tags
    },

    # "dThetaY vs Lepton Vertex Y":
    # {
    #     "name" : "dThetaYVsLeptonVertexYDet",

    #     "title": "(Reco-True) ThetaY vs Lepton Vertex Y In Det Coordinate; Vertex Y (mm); (reco-true) thetaY (rad); NEvents",
    #     "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
    #                  PlotConfig.ELECTRON_ANGLE_BINNING],
    #     # "value_getter" : [lambda event: event.vtx[1],
    #     "value_getter" : [lambda event: event.prong_axis_vertex[0][1],
    #                       lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
    #     "tags": reco_tags   
    # },



    "dThetaY vs Front dEdX":
    {
        "name" : "dThetaYVsFrontdEdXDet",

        "title": "(Reco-True) ThetaY vs Front dEdX; Mean Front dEdX (MeV/cm); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.DEDX_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.prong_dEdXMeanFrontTracker[0],
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaY vs ConeOutsideE":
    {
        "name" : "dThetaYVsConeOutsideEDet",

        "title": "(Reco-True) ThetaY vs ConeOutsideE; ConeOutsideE (GeV); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.CONE_OUTSIDE_ENERGY_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.ConeOutsideE(),
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaY vs NeighborhoodE":
    {
        "name" : "dThetaYVsNeighborhoodEDet",

        "title": "(Reco-True) ThetaY vs NeighborhoodE; NeighborhoodE (GeV); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.NEIGHBORHOOD_ENERGY_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.NeighborhoodE(),
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaY vs Lepton Energy":
    {
        "name" : "dThetaYVsLepEDet",

        "title": "(Reco-True) ThetaY vs Reco Lepton Energy; Reco Lepton Energy (GeV); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep,
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaY vs True Lepton Energy":
    {
        "name" : "dThetaYVsTrueLepEDet",

        "title": "(Reco-True) ThetaY vs True Lepton Energy; True Lepton Energy (GeV); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep,
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaY vs Available Energy":
    {
        "name" : "dThetaYVsEavailDet",

        "title": "(Reco-True) ThetaY vs Available Energy; Available Energy (GeV); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.LOW_RECOIL_BIN_Q0,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_visE,
                          lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaY vs Hex Edge Distance":
    {
        "name" : "dThetaYVsHexEdgeDistDet",
        "title": "(Reco-True) ThetaY vs Hex Edge Distance; d_{hex} to edge (mm); (reco-true) #theta_{y} (rad); NEvents",
        "binning" : [PlotConfig.HEX_EDGE_DIST_BINNING,
                    PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [
            lambda event: event.DistToHexEdge(),
            lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags
    },
    "dThetaY vs EMLikeTrackScore":
    {
        "name" : "dThetaYVsEMLikeTrackScoreDet",
        "title": "(Reco-True) ThetaY vs EMLikeTrackScore; EMLikeTrackScore; (reco-true) #theta_{y} (rad); NEvents",
        "binning" : [PlotConfig.EMLIKETRACKSCORE_BINNING,
                    PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [
            lambda event: event.prong_part_score[0],
            lambda event: event.kin_cal.reco_thetaY_lep_rad_det - event.kin_cal.true_thetaY_lep_rad_det],
        "tags": truth_tags
    },

    "dThetaY vs Lepton PX":
    {
        "name" : "dThetaYVsLeptonPX",

        "title": "(Reco-True) ThetaY vs Lepton PX; Lepton PX (MeV); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_PX_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.LeptonP3D().X(),
                          lambda event: event.kin_cal.reco_thetaY_lep_rad - event.kin_cal.true_thetaY_lep_rad],
        "tags": reco_tags   
    },
    "dThetaY vs Lepton PY":
    {
        "name" : "dThetaYVsLeptonPY",

        "title": "(Reco-True) ThetaY vs Lepton PY; Lepton PY (MeV); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_PY_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.LeptonP3D().Y(),
                          lambda event: event.kin_cal.reco_thetaY_lep_rad - event.kin_cal.true_thetaY_lep_rad],
        "tags": reco_tags   
    },
    "dThetaY vs Lepton PZ":
    {
        "name" : "dThetaYVsLeptonPZ",

        "title": "(Reco-True) ThetaY vs Lepton PZ; Lepton PZ (MeV); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_PZ_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.LeptonP3D().Z(),
                          lambda event: event.kin_cal.reco_thetaY_lep_rad - event.kin_cal.true_thetaY_lep_rad],
        "tags": reco_tags   
    },
    "dThetaY vs Lepton Pt":
    {
        "name" : "dThetaYVsLeptonPt",

        "title": "(Reco-True) ThetaY vs Lepton Pt; Lepton p_{T} (MeV); (reco-true) thetaY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_PT_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: (lambda p: math.sqrt(p.X()*p.X() + p.Y()*p.Y()))(event.LeptonP3D()),
                          lambda event: event.kin_cal.reco_thetaY_lep_rad - event.kin_cal.true_thetaY_lep_rad],
        "tags": reco_tags   
    },
    "True vs Reconstructed Vertex Y":
    {
        "name" : "TrueVsRecoVertexY",

        "title": "True vs Reco Vertex Y; True VertexY (rad); Reco VertexY (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_VERTEX_BINNING_DET],
        "value_getter" : [lambda event: event.mc_vtx[1],
                          lambda event: event.vtx[1]],
        "tags": reco_tags   
    },
    "dTanThetaY vs Vertex Y":
    {
        "name" : "dTanThetaYVsVertexY",

        "title": "(Reco-True) tan(#theta_{y}) vs Vertex Y; Vertex Y (mm); (reco-true) p_{y}/p_{z}; NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.TANTHETA_BINNING],
        "value_getter" : [lambda event: event.vtx[1],
                          lambda event: (lambda pr, pt:
                            (pr.Y()/pr.Z() if abs(pr.Z())>1e-9 else 0.0) -
                            (pt.Y()/pt.Z() if abs(pt.Z())>1e-9 else 0.0)
                        )(event.LeptonP3D(), event.kin_cal.true_LeptonP3D)],
        "tags": reco_tags   
    },


    "dPX vs Vertex X":
    {
        "name": "dPXVsVertexX",
        "title": "(Reco-True) p_{x} vs Vertex X; Vertex X (mm); (reco-true) p_{x} (MeV); NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PX_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[0],
            lambda event: event.LeptonP3D().X() - event.kin_cal.true_LeptonP3D.X()],
        "tags": reco_tags
    },
    "dPY vs Vertex X":
    {
        "name": "dPYVsVertexX",
        "title": "(Reco-True) p_{y} vs Vertex X; Vertex X (mm); (reco-true) p_{y} (MeV); NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PY_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[0],
            lambda event: event.LeptonP3D().Y() - event.kin_cal.true_LeptonP3D.Y()],
        "tags": reco_tags
    },
    "dPZ vs Vertex X":
    {
        "name": "dPZVsVertexX",
        "title": "(Reco-True) p_{z} vs Vertex X; Vertex X (mm); (reco-true) p_{z} (MeV); NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PZ_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[0],
            lambda event: event.LeptonP3D().Z() - event.kin_cal.true_LeptonP3D.Z()],
        "tags": reco_tags
    },
    "dPX vs Vertex X In Det Coordinate":
    {
        "name": "dPXVsVertexXDet",
        "title": "(Reco-True) p_{x} vs Vertex X In Det Coordinate; Vertex X (mm); (reco-true) p_{x} (MeV); NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PX_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[0],
            lambda event: (
                reco.X() - true.X()
                if (
                    (reco := event.LeptonP3D_det()) is not None
                    and event.kin_cal is not None
                    and (true := getattr(event.kin_cal, "true_LeptonP3D_det", None)) is not None
                )
                else None
            ),
        ],
        "tags": truth_tags,
    },
    "dPY vs Vertex X In Det Coordinate":
    {
        "name": "dPYVsVertexXDet",
        "title": "(Reco-True) p_{y} vs Vertex X In Det Coordinate; Vertex X (mm); (reco-true) p_{y} (MeV); NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PY_RESID_BINNING_DET],
        "value_getter": [
            lambda event: event.vtx[0],
            lambda event: (
                reco.Y() - true.Y()
                if (
                    (reco := event.LeptonP3D_det()) is not None
                    and event.kin_cal is not None
                    and (true := getattr(event.kin_cal, "true_LeptonP3D_det", None)) is not None
                )
                else None
            ),
        ],
        "tags": truth_tags,
    },
    "dPZ vs Vertex X In Det Coordinate":
    {
        "name": "dPZVsVertexXDet",
        "title": "(Reco-True) p_{z} vs Vertex X In Det Coordinate; Vertex X (mm); (reco-true) p_{z} (MeV); NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PZ_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[0],
            lambda event: (
                reco.Z() - true.Z()
                if (
                    (reco := event.LeptonP3D_det()) is not None
                    and event.kin_cal is not None
                    and (true := getattr(event.kin_cal, "true_LeptonP3D_det", None)) is not None
                )
                else None
            ),
        ],
        "tags": truth_tags,
    },
    "dPZ_frac vs Vertex X In Det Coordinate":
    {
        "name": "dPZFracVsVertexXDet",
        "title": "(Reco-True)/True p_{z} vs Vertex X In Det Coordinate; Vertex X (mm); (p_{z}^{reco}-p_{z}^{true})/p_{z}^{true}; NEvents",
        "binning": [
            PlotConfig.ELECTRON_VERTEX_BINNING_DET,
            PlotConfig.PZ_FRAC_RESID_BINNING
        ],
        "value_getter": [
            lambda event: event.vtx[0],
            lambda event: (
                (reco.Z() - true_z) / true_z
                if (
                    (reco := event.LeptonP3D_det()) is not None
                    and event.kin_cal is not None
                    and (true := getattr(event.kin_cal, "true_LeptonP3D_det", None)) is not None
                    and (true_z := true.Z()) != 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPhatX vs Vertex X In Det Coordinate":
    {
        "name": "dPhatXVsVertexXDet",
        "title": "(Reco-True) #hat{p}_{x} vs Vertex X In Det Coordinate; Vertex X (mm); #hat{p}_{x}^{reco}-#hat{p}_{x}^{true}; NEvents",
        "binning": [
            PlotConfig.ELECTRON_VERTEX_BINNING_DET,
            PlotConfig.PHAT_RESID_BINNING
        ],
        "value_getter": [
            lambda event: event.vtx[0],
            lambda event: (
                (reco.X() / reco_r) - (true.X() / true_mag)
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPhatY vs Vertex X In Det Coordinate":
    {
        "name": "dPhatYVsVertexXDet",
        "title": "(Reco-True) #hat{p}_{y} vs Vertex X In Det Coordinate; Vertex X (mm); #hat{p}_{y}^{reco}-#hat{p}_{y}^{true}; NEvents",
        "binning": [
            PlotConfig.ELECTRON_VERTEX_BINNING_DET,
            PlotConfig.PHAT_RESID_BINNING
        ],
        "value_getter": [
            lambda event: event.vtx[0],
            lambda event: (
                (reco.Y() / reco_r) - (true.Y() / true_mag)
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            )
        ],
        "tags": truth_tags
    },
    "dPhatZ vs Vertex X In Det Coordinate":
    {
        "name": "dPhatZVsVertexXDet",
        "title": "(Reco-True) #hat{p}_{z} vs Vertex X In Det Coordinate; Vertex X (mm); #hat{p}_{z}^{reco}-#hat{p}_{z}^{true}; NEvents",
        "binning": [
            PlotConfig.ELECTRON_VERTEX_BINNING_DET,
            PlotConfig.PHAT_RESID_BINNING
        ],
        "value_getter": [
            lambda event: event.vtx[0],
            lambda event: (
                (reco.Z() / reco_r) - (true.Z() / true_mag)
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPmag vs Vertex X In Det Coordinate":
    {
        "name": "dPmagVsVertexXDet",
        "title": "(Reco-True) |p| vs Vertex X In Det Coordinate; Vertex X (mm); |p|^{reco}-|p|^{true} (MeV); NEvents",
        "binning": [
            PlotConfig.ELECTRON_VERTEX_BINNING_DET,
            PlotConfig.PMAG_RESID_BINNING
        ],
        "value_getter": [
            lambda event: event.vtx[0],
            lambda event: (
                reco.R() - true_mag
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPmag_frac vs Vertex X In Det Coordinate":
    {
        "name": "dPmagFracVsVertexXDet",
        "title": "(Reco-True)/True |p| vs Vertex X (Det); Vertex X (mm); (|p|^{reco}-|p|^{true})/|p|^{true}; NEvents",
        "binning": [
            PlotConfig.ELECTRON_VERTEX_BINNING_DET,
            PlotConfig.PMAG_FRAC_RESID_BINNING
        ],
        "value_getter": [
            lambda event: event.vtx[0],
            lambda event: (
                (reco_r - true_mag) / true_mag
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "PhatX_reco vs Vertex X In Det Coordinate":
    {
        "name": "PhatXRecoVsVertexXDet",
        "title": "#hat{p}_{x}^{reco} vs Vertex X In Det Coordinate; Vertex X (mm); #hat{p}_{x}^{reco}; NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PHAT_BINNING],
        "value_getter": [
            lambda event: event.vtx[0],
            # lambda event: event.LeptonP3D_det().Unit().Y()
            lambda event: (
                (lambda p: (p.X()/p.R()) if (p is not None and p.R() > 0) else None)(event.kin_cal.reco_LeptonP3D_det)
            )
        ],
        "tags": reco_tags
    },
    "PhatX_true vs Vertex X In Det Coordinate":
    {
        "name": "PhatXTrueVsVertexXDet",
        "title": "#hat{p}_{x}^{true} vs True Vertex X In Det Coordinate; Vertex X (mm); #hat{p}_{x}^{true}; NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PHAT_BINNING],
        "value_getter": [
            lambda event: event.mc_vtx[0],
            # lambda event: event.kin_cal.true_LeptonP3D_det.Unit().Y()
            lambda event: (
                (lambda p: (p.X()/p.Mag()) if (p is not None and p.Mag() > 0) else None)(
                    event.kin_cal.true_LeptonP3D_det
                )
            )
        ],
        "tags": truth_tags
    },




    "dPX vs Vertex Y":
    {
        "name": "dPXVsVertexY",
        "title": "(Reco-True) p_{x} vs Vertex Y; Vertex Y (mm); (reco-true) p_{x} (MeV); NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PX_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[1],
            lambda event: event.LeptonP3D().X() - event.kin_cal.true_LeptonP3D.X()],
        "tags": reco_tags
    },
    "dPY vs Vertex Y":
    {
        "name": "dPYVsVertexY",
        "title": "(Reco-True) p_{y} vs Vertex Y; Vertex Y (mm); (reco-true) p_{y} (MeV); NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PY_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[1],
            lambda event: event.LeptonP3D().Y() - event.kin_cal.true_LeptonP3D.Y()],
        "tags": reco_tags
    },
    "dPZ vs Vertex Y":
    {
        "name": "dPZVsVertexY",
        "title": "(Reco-True) p_{z} vs Vertex Y; Vertex Y (mm); (reco-true) p_{z} (MeV); NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PZ_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[1],
            lambda event: event.LeptonP3D().Z() - event.kin_cal.true_LeptonP3D.Z()],
        "tags": reco_tags
    },
    "dPX vs Vertex Y In Det Coordinate":
    {
        "name": "dPXVsVertexYDet",
        "title": "(Reco-True) p_{x} vs Vertex Y In Det Coordinate; Vertex Y (mm); (reco-true) p_{x} (MeV); NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PX_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[1],
            lambda event: (
                reco.X() - true.X()
                if (
                    (reco := event.LeptonP3D_det()) is not None
                    and event.kin_cal is not None
                    and (true := getattr(event.kin_cal, "true_LeptonP3D_det", None)) is not None
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPY vs Vertex Y In Det Coordinate":
    {
        "name": "dPYVsVertexYDet",
        "title": "(Reco-True) p_{y} vs Vertex Y In Det Coordinate; Vertex Y (mm); (reco-true) p_{y} (MeV); NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PY_RESID_BINNING_DET],
        "value_getter": [
            lambda event: event.vtx[1],
            lambda event: (
                reco.Y() - true.Y()
                if (
                    (reco := event.LeptonP3D_det()) is not None
                    and event.kin_cal is not None
                    and (true := getattr(event.kin_cal, "true_LeptonP3D_det", None)) is not None
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPZ vs Vertex Y In Det Coordinate":
    {
        "name": "dPZVsVertexYDet",
        "title": "(Reco-True) p_{z} vs Vertex Y In Det Coordinate; Vertex Y (mm); (reco-true) p_{z} (MeV); NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PZ_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[1],
            lambda event: (
                reco.Z() - true.Z()
                if (
                    (reco := event.LeptonP3D_det()) is not None
                    and event.kin_cal is not None
                    and (true := getattr(event.kin_cal, "true_LeptonP3D_det", None)) is not None
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPZ_frac vs Vertex Y In Det Coordinate":
    {
        "name": "dPZFracVsVertexYDet",
        "title": "(Reco-True)/True p_{z} vs Vertex Y In Det Coordinate; Vertex Y (mm); (p_{z}^{reco}-p_{z}^{true})/p_{z}^{true}; NEvents",
        "binning": [
            PlotConfig.ELECTRON_VERTEX_BINNING_DET,
            PlotConfig.PZ_FRAC_RESID_BINNING
        ],
        "value_getter": [
            lambda event: event.vtx[1],
            lambda event: (
                (reco.Z() - true_z) / true_z
                if (
                    (reco := event.LeptonP3D_det()) is not None
                    and event.kin_cal is not None
                    and (true := getattr(event.kin_cal, "true_LeptonP3D_det", None)) is not None
                    and (true_z := true.Z()) != 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPhatX vs Vertex Y In Det Coordinate":
    {
        "name": "dPhatXVsVertexYDet",
        "title": "(Reco-True) #hat{p}_{x} vs Vertex Y In Det Coordinate; Vertex Y (mm); #hat{p}_{x}^{reco}-#hat{p}_{x}^{true}; NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PHAT_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[1],
            lambda event: (
                (reco.X() / reco_r) - (true.X() / true_mag)
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPhatY vs Vertex Y In Det Coordinate":
    {
        "name": "dPhatYVsVertexYDet",
        "title": "(Reco-True) #hat{p}_{y} vs Vertex Y In Det Coordinate; Vertex Y (mm); #hat{p}_{y}^{reco}-#hat{p}_{y}^{true}; NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PHAT_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[1],
            lambda event: (
                (reco.Y() / reco_r) - (true.Y() / true_mag)
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPhatZ vs Vertex Y In Det Coordinate":
    {
        "name": "dPhatZVsVertexYDet",
        "title": "(Reco-True) #hat{p}_{z} vs Vertex Y In Det Coordinate; Vertex Y (mm); #hat{p}_{z}^{reco}-#hat{p}_{z}^{true}; NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PHAT_RESID_BINNING],
        "value_getter": [
            lambda event: event.vtx[1],
            lambda event: (
                (reco.Z() / reco_r) - (true.Z() / true_mag)
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPmag vs Vertex Y In Det Coordinate":
    {
        "name": "dPmagVsVertexYDet",
        "title": "(Reco-True) |p| vs Vertex Y In Det Coordinate; Vertex Y (mm); |p|^{reco}-|p|^{true} (MeV); NEvents",
        "binning": [
            PlotConfig.ELECTRON_VERTEX_BINNING_DET,
            PlotConfig.PMAG_RESID_BINNING
        ],
        "value_getter": [
            lambda event: event.vtx[1],
            lambda event: (
                reco.R() - true_mag
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPmag_frac vs Vertex Y In Det Coordinate":
    {
        "name": "dPmagFracVsVertexYDet",
        "title": "(Reco-True)/True |p| vs Vertex Y (Det); Vertex Y (mm); (|p|^{reco}-|p|^{true})/|p|^{true}; NEvents",
        "binning": [
            PlotConfig.ELECTRON_VERTEX_BINNING_DET,
            PlotConfig.PMAG_FRAC_RESID_BINNING
        ],
        "value_getter": [
            lambda event: event.vtx[1],
            lambda event: (
                (reco.R() - true_mag) / true_mag
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "PhatY_reco vs Vertex Y In Det Coordinate":
    {
        "name": "PhatYRecoVsVertexYDet",
        "title": "#hat{p}_{y}^{reco} vs Vertex Y In Det Coordinate; Vertex Y (mm); #hat{p}_{y}^{reco}; NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PHAT_BINNING],
        "value_getter": [
            # lambda event: float(event.vtx[1]),
            lambda event: event.vtx[1],
            # lambda event: event.LeptonP3D_det().Unit().Y()
            lambda event: (
                (lambda p: (p.Y()/p.R()) if (p is not None and p.R() > 0) else None)(event.kin_cal.reco_LeptonP3D_det)
            )
        ],
        "tags": reco_tags
    },
    "PhatY_true vs Vertex Y In Det Coordinate":
    {
        "name": "PhatYTrueVsVertexYDet",
        "title": "#hat{p}_{y}^{true} vs True Vertex Y In Det Coordinate; Vertex Y (mm); #hat{p}_{y}^{true}; NEvents",
        "binning": [PlotConfig.ELECTRON_VERTEX_BINNING_DET, PlotConfig.PHAT_BINNING],
        "value_getter": [
            # lambda event: float(event.mc_vtx[1]),
            lambda event: event.mc_vtx[1],
            # lambda event: event.kin_cal.true_LeptonP3D_det.Unit().Y()
            lambda event: (
                (lambda p: (p.Y()/p.Mag()) if (p is not None and p.Mag() > 0) else None)(
                    event.kin_cal.true_LeptonP3D_det
                )
            )
        ],
        "tags": truth_tags
    },


    "dPmag_frac vs Vertex Z In Det Coordinate":
    {
        "name": "dPmagFracVsVertexZDet",
        "title": "(Reco-True)/True |p| vs Vertex Z (Det); Vertex Z (mm); (|p|^{reco}-|p|^{true})/|p|^{true}; NEvents",
        "binning": [
            [i for i in range(5500,8800,300)],
            PlotConfig.PMAG_FRAC_RESID_BINNING
        ],
        "value_getter": [
            lambda event: event.vtx[2],
            lambda event: (
                (reco.R() - true_mag) / true_mag
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPmag_frac vs Lepton Energy":
    {
        "name": "dPmagFracVsLeptonEnergy",
        "title": "(Reco-True)/True |p| vs Lepton Energy; Lepton Energy (GeV); (|p|^{reco}-|p|^{true})/|p|^{true}; NEvents",
        "binning": [
            PlotConfig.NEUTRINO4_EE_BINNING,
            PlotConfig.PMAG_FRAC_RESID_BINNING
        ],
        "value_getter": [
            lambda event: event.kin_cal.reco_E_lep,
            lambda event: (
                (reco.R() - true_mag) / true_mag
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dPmag_frac vs HCAL Fraction":
    {
        "name": "dPmagFracVsHCALFraction",
        "title": "(Reco-True)/True |p| vs HCAL fraction; HCAL fraction; (|p|^{reco}-|p|^{true})/|p|^{true}; NEvents",
        "binning": [
            # [i*0.002 for i in range(11)],
            [0, 0.0001, 0.002, 0.005, 0.008, 0.012, 0.02],
            PlotConfig.PMAG_FRAC_RESID_BINNING
        ],
        "value_getter": [
            lambda event: event.prong_HCALVisE[0]/event.prong_TotalVisE[0],
            lambda event: (
                (reco.R() - true_mag) / true_mag
                if (
                    (reco := getattr(getattr(event, "kin_cal", None), "reco_LeptonP3D_det", None)) is not None
                    and (true := getattr(getattr(event, "kin_cal", None), "true_LeptonP3D_det", None)) is not None
                    and (reco_r := reco.R()) > 0
                    and (true_mag := true.Mag()) > 0
                )
                else None
            ),
        ],
        "tags": truth_tags
    },


    "dThetaX vs Vertex X":
    {
        "name" : "dThetaXVsVertexXDet",

        "title": "(Reco-True) ThetaX vs Vertex X; Vertex X (mm); (reco-true) thetaX (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [  lambda event: event.vtx[0],
                            lambda event: (
                                reco_tx - true_tx
                                if (
                                    event.kin_cal is not None
                                    and (reco_tx := getattr(event.kin_cal, "reco_thetaX_lep_rad_det", None)) is not None
                                    and (true_tx := getattr(event.kin_cal, "true_thetaX_lep_rad_det", None)) is not None
                                )
                                else None
                            ),
                        ],
        "tags": truth_tags   
    },
    "dThetaX vs Vertex Y":
    {
        "name" : "dThetaXVsVertexYDet",

        "title": "(Reco-True) ThetaX vs Vertex Y; Vertex Y (mm); (reco-true) thetaX (rad); NEvents",
        "binning" : [PlotConfig.ELECTRON_VERTEX_BINNING_DET,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [  lambda event: event.vtx[1],
                            lambda event: (
                                reco_tx - true_tx
                                if (
                                    event.kin_cal is not None
                                    and (reco_tx := getattr(event.kin_cal, "reco_thetaX_lep_rad_det", None)) is not None
                                    and (true_tx := getattr(event.kin_cal, "true_thetaX_lep_rad_det", None)) is not None
                                )
                                else None
                            ),
                        ],
        "tags": truth_tags   
    },
    "dThetaX vs Vertex Z":
    {
        "name" : "dThetaXVsVertexZDet",

        "title": "(Reco-True) ThetaX vs Vertex Z; Vertex Z (mm); (reco-true) thetaX (rad); NEvents",
        "binning" : [[i for i in range(5500,9000,70)],
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [  lambda event: event.vtx[2],
                            lambda event: (
                                reco_tx - true_tx
                                if (
                                    event.kin_cal is not None
                                    and (reco_tx := getattr(event.kin_cal, "reco_thetaX_lep_rad_det", None)) is not None
                                    and (true_tx := getattr(event.kin_cal, "true_thetaX_lep_rad_det", None)) is not None
                                )
                                else None
                            ),
                        ],
        "tags": truth_tags   
    },
    "dThetaX vs Vertex R":
    {
        "name": "dThetaXVsVertexRDet",
        "title": "(Reco-True) ThetaX vs Vertex R; Vertex R (mm); (reco-true) thetaX (rad); NEvents",
        "binning": [PlotConfig.VERTEX_R_BINNING_DET, 
                    PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter": [
            lambda event: math.sqrt(event.vtx[0]**2 + event.vtx[1]**2),
            lambda event: (
                reco_tx - true_tx
                if (
                    event.kin_cal is not None
                    and (reco_tx := getattr(event.kin_cal, "reco_thetaX_lep_rad_det", None)) is not None
                    and (true_tx := getattr(event.kin_cal, "true_thetaX_lep_rad_det", None)) is not None
                )
                else None
            ),
        ],
        "tags": truth_tags
    },
    "dThetaX vs dVertex X":
    {
        "name": "dThetaXVsdVertexXDet",
        "title": "(Reco-True) ThetaX vs (Reco-True) Vertex X; (reco-true) Vertex X (mm); (reco-true) thetaX (rad); NEvents",
        "binning": [PlotConfig.ELECTRON_VTXRES_BINNING_DET, PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter": [
            lambda event: (
                (vx - mcx)
                if (
                    (vx := event.vtx[0]) is not None
                    and (mcx := event.mc_vtx[0]) is not None
                )
                else None
            ),
            lambda event: (
                reco_tx - true_tx
                if (
                    event.kin_cal is not None
                    and (reco_tx := getattr(event.kin_cal, "reco_thetaX_lep_rad_det", None)) is not None
                    and (true_tx := getattr(event.kin_cal, "true_thetaX_lep_rad_det", None)) is not None
                )
                else None
            ),
        ],
        "tags": truth_tags,
    },
    "dThetaX vs dVertex Y":
    {
        "name": "dThetaXVsdVertexYDet",
        "title": "(Reco-True) ThetaX vs (Reco-True) Vertex Y; (reco-true) Vertex Y (mm); (reco-true) thetaX (rad); NEvents",
        "binning": [PlotConfig.ELECTRON_VTXRES_BINNING_DET, PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter": [
            lambda event: (
                (vy - mcy)
                if (
                    (vy := event.vtx[1]) is not None
                    and (mcy := event.mc_vtx[1]) is not None
                )
                else None
            ),
            lambda event: (
                reco_tx - true_tx
                if (
                    event.kin_cal is not None
                    and (reco_tx := getattr(event.kin_cal, "reco_thetaX_lep_rad_det", None)) is not None
                    and (true_tx := getattr(event.kin_cal, "true_thetaX_lep_rad_det", None)) is not None
                )
                else None
            ),
        ],
        "tags": truth_tags,
    },
    "dThetaX vs dVertex Z":
    {
        "name": "dThetaXVsdVertexZDet",
        "title": "(Reco-True) ThetaX vs (Reco-True) Vertex Z; (reco-true) Vertex Z (mm); (reco-true) thetaX (rad); NEvents",
        # "binning": [[i for i in range(5500, 9000, 70)], PlotConfig.ELECTRON_ANGLE_BINNING],
        "binning": [PlotConfig.ELECTRON_VTXRES_BINNING_DET, PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter": [
            lambda event: (
                (vz - mcz)
                if (
                    (vz := event.vtx[2]) is not None
                    and (mcz := event.mc_vtx[2]) is not None
                )
                else None
            ),
            lambda event: (
                reco_tx - true_tx
                if (
                    event.kin_cal is not None
                    and (reco_tx := getattr(event.kin_cal, "reco_thetaX_lep_rad_det", None)) is not None
                    and (true_tx := getattr(event.kin_cal, "true_thetaX_lep_rad_det", None)) is not None
                )
                else None
            ),
        ],
        "tags": truth_tags,
    },
    "dThetaX vs true pHatZ":
    {
        "name": "dThetaXVsTruePhatZDet",
        "title": "(Reco-True) ThetaX vs true #hat{p}_{Z}; true #hat{p}_{Z}; (reco-true) #theta_{x} (rad); NEvents",
        "binning": [PlotConfig.PHATZ_BINNING,
                    PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter": [
            lambda event: (
                (lambda p: (p.Z()/p.Mag()) if (p is not None and p.Mag() > 0) else None)
                (event.kin_cal.true_LeptonP3D_det)
            ),
            lambda event: event.kin_cal.reco_thetaX_lep_rad_det
                        - event.kin_cal.true_thetaX_lep_rad_det
        ],
        "tags": truth_tags
    },
    "dThetaX vs true Theta":
    {
        "name": "dThetaXVsTrueThetaDet",
        "title": "(Reco-True) ThetaX vs true #theta; true #theta (rad); (reco-true) #theta_{x} (rad); NEvents",
        "binning": [PlotConfig.ELECTRON_ANGLE_BINNING,
                    PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter": [
            lambda event: event.kin_cal.true_LeptonP3D_det.Theta(),
            lambda event: event.kin_cal.reco_thetaX_lep_rad_det
                        - event.kin_cal.true_thetaX_lep_rad_det
        ],
        "tags": truth_tags
    },


    "dThetaX vs Front dEdX":
    {
        "name" : "dThetaXVsFrontdEdXDet",

        "title": "(Reco-True) ThetaX vs Front dEdX; Mean Front dEdX (MeV/cm); (reco-true) thetaX (rad); NEvents",
        "binning" : [PlotConfig.DEDX_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.prong_dEdXMeanFrontTracker[0],
                          lambda event: event.kin_cal.reco_thetaX_lep_rad_det - event.kin_cal.true_thetaX_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaX vs ConeOutsideE":
    {
        "name" : "dThetaXVsConeOutsideEDet",

        "title": "(Reco-True) ThetaX vs ConeOutsideE; ConeOutsideE (GeV); (reco-true) thetaX (rad); NEvents",
        "binning" : [PlotConfig.CONE_OUTSIDE_ENERGY_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.ConeOutsideE(),
                          lambda event: event.kin_cal.reco_thetaX_lep_rad_det - event.kin_cal.true_thetaX_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaX vs NeighborhoodE":
    {
        "name" : "dThetaXVsNeighborhoodEDet",

        "title": "(Reco-True) ThetaX vs NeighborhoodE; NeighborhoodE (GeV); (reco-true) thetaX (rad); NEvents",
        "binning" : [PlotConfig.NEIGHBORHOOD_ENERGY_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.NeighborhoodE(),
                          lambda event: event.kin_cal.reco_thetaX_lep_rad_det - event.kin_cal.true_thetaX_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaX vs Lepton Energy":
    {
        "name" : "dThetaXVsLepEDet",

        "title": "(Reco-True) ThetaX vs Reco Lepton Energy; Reco Lepton Energy (GeV); (reco-true) thetaX (rad); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_E_lep,
                          lambda event: event.kin_cal.reco_thetaX_lep_rad_det - event.kin_cal.true_thetaX_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaX vs True Lepton Energy":
    {
        "name" : "dThetaXVsTrueLepEDet",

        "title": "(Reco-True) ThetaX vs True Lepton Energy; True Lepton Energy (GeV); (reco-true) thetaX (rad); NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_BINNING,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep,
                          lambda event: event.kin_cal.reco_thetaX_lep_rad_det - event.kin_cal.true_thetaX_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaX vs Available Energy":
    {
        "name" : "dThetaXVsEavailDet",

        "title": "(Reco-True) ThetaX vs Available Energy; Available Energy (GeV); (reco-true) thetaX (rad); NEvents",
        "binning" : [PlotConfig.LOW_RECOIL_BIN_Q0,
                     PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [lambda event: event.kin_cal.reco_visE,
                          lambda event: event.kin_cal.reco_thetaX_lep_rad_det - event.kin_cal.true_thetaX_lep_rad_det],
        "tags": truth_tags   
    },
    "dThetaX vs Hex Edge Distance":
    {
        "name" : "dThetaXVsHexEdgeDistDet",
        "title": "(Reco-True) ThetaX vs Hex Edge Distance; d_{hex} to edge (mm); (reco-true) #theta_{x} (rad); NEvents",
        "binning" : [PlotConfig.HEX_EDGE_DIST_BINNING,
                    PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [
            lambda event: event.DistToHexEdge(),
            lambda event: event.kin_cal.reco_thetaX_lep_rad_det - event.kin_cal.true_thetaX_lep_rad_det],
        "tags": truth_tags
    },
    "dThetaX vs EMLikeTrackScore":
    {
        "name" : "dThetaXVsEMLikeTrackScoreDet",
        "title": "(Reco-True) ThetaX vs EMLikeTrackScore; EMLikeTrackScore; (reco-true) #theta_{x} (rad); NEvents",
        "binning" : [PlotConfig.EMLIKETRACKSCORE_BINNING,
                    PlotConfig.ELECTRON_ANGLE_BINNING],
        "value_getter" : [
            lambda event: event.prong_part_score[0],
            lambda event: event.kin_cal.reco_thetaX_lep_rad_det - event.kin_cal.true_thetaX_lep_rad_det],
        "tags": truth_tags
    },
    #### ========================================================================== ####




    "Reco Q2" :
    {
        "name" : "Q2_reco",
        "title": "Reco q2 ; Q2 (GeV^{2}); dNEvents/dq2",
        "binning" : [[i/10 for i in range(21)]],
        "value_getter" : [lambda event: event.kin_cal.reco_q2_cal],
        "tags": reco_tags
    },
    "True E Theta Squared":
    {
        "name" : "true_E_Theta_Squared",
        "title" : "E_{lepton} #theta^{2} ; E_{lepton} #theta^{2} (GeV) ; NEvents",
        "binning" : [PlotConfig.NEUTRINO4_EE_THETA_BINNING],
        "value_getter" : [lambda event: event.kin_cal.true_E_lep*(event.kin_cal.true_theta_lep_rad)**2],
        "tags":truth_tags
    },
    "Neutrino Vertex Apothem":
    {
        "name" : "neutrino_apothem",
        "title" : "Reco Neutrino Vertex Apothem; Vertex Apothem; NEvents",
        "binning" : [[30*i for i in range(40)]],
        "value_getter" : [lambda event: CalcApothem(event.vtx[0],event.vtx[1])],
        "tags":reco_tags
    },
    "Neutrino Vertex Z":
    {
        "name" : "neutrino_vertex_z",
        "title" : "Reco Neutrino Z Vertex; Z [ 10 mm ]; NEvents",
        "binning" : [[i for i in range(5500,9000,70)]],
        "value_getter" : [lambda event: event.vtx[2]],
        "tags":reco_tags
    },
    "EMLikeTrackScore":
    {
        "name" : "EMLikeScore",
        "title" : "EM-Like Score; EM-Like Score; NEvents",
        "binning" : [PlotConfig.EMLIKETRACKSCORE_BINNING],
        "value_getter" : [lambda event: event.prong_part_score[0]],
        "tags":reco_tags
    },
    "TransverseGapScore":
    {
        "name" : "TransGapScore",
        "title" : "Transverse Gap Score; Transverse Gap Score; NEvents",
        "binning" : [PlotConfig.TRANSVERSEGAPSCORE_BINNING],
        "value_getter" : [lambda event: event.prong_TransverseGapScore],
        "tags":reco_tags
    },
    "NonMIPClusFrac":
    {
        "name" : "NonMIPClusFracion",
        "title" : "Non-MIP Cluster Energy Fraction; NonMIPClusFrac; NEvents",
        "binning" : [PlotConfig.NONMIPCLUSFRAC_BINNING],
        "value_getter" : [lambda event: event.prong_NonMIPClusFrac],
        "tags":reco_tags
    },
    "ODCalVisE": 
    {
        "name" : "ODCalVisE",
        "title" : "ODCalVisE; ODCalVisE; NEvents",
        "binning" : [PlotConfig.ODCALVISE_BINNING],
        "value_getter": [
            lambda event: [
                (od / side if side > 0.1 else (1e10 if od > 0 else 0))
                for od, side in zip(event.prong_ODVisE, event.prong_SideECALVisE)
            ]
        ],
        "tags":reco_tags
    },
    "DSCalVisE": 
    {
        "name" : "DSCalVisE",
        "title" : "DSCalVisE; DSCalVisE; NEvents",
        "binning" : [PlotConfig.DSCALVISE_BINNING],
        "value_getter": [
            lambda event: [
                (h / ecal if ecal > 0.1 else (1e10 if h > 0 else 0))
                for h, ecal in zip(event.prong_HCALVisE, event.prong_ECALVisE)
            ]
        ],
        "tags":reco_tags
    },
    "Afterpulsing": 
    {
        "name" : "Afterpulsing",
        "title" : "Afterpulsing; Afterpulsing; NEvents",
        "binning" : [PlotConfig.AFTERPULSING_BINNING],
        "value_getter": [lambda event: event.prong_FirstFireFraction],
        "tags":reco_tags
    },
    "DeadTime": 
    {
        "name" : "DeadTime",
        "title" : "DeadTime; DeadTime; NEvents",
        "binning" : [[-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5]],
        "value_getter": [lambda event: event.phys_n_dead_discr_pair_upstream_prim_track_proj],
        "tags":reco_tags
    },

    "VertexTrackMultiplicity":
    {
        "name": "VertexTrackMultiplicity",
        "title": "VertexTrackMultiplicity; VertexTrackMultiplicity; NEvents",
        "binning": [[-1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5]],
        "value_getter": [lambda event: event.VertexTrackMultiplicity],
        "tags": reco_tags
    },
    "StartPointVertexMultiplicity":
    {
        "name": "StartPointVertexMultiplicity",
        "title": "StartPointVertexMultiplicity; StartPointVertexMultiplicity; NEvents",
        "binning": [[-1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5]],
        "value_getter": [lambda event: event.StartPointVertexMultiplicity],
        "tags": reco_tags
    },
    "HasNoVertexMismatch":
    {
        "name": "HasNoVertexMismatch",
        "title": "HasNoVertexMismatch; HasNoVertexMismatch; NEvents",
        "binning": [[-1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5]],
        "value_getter": [lambda event: event.HasNoVertexMismatch],
        "tags": reco_tags
    },
    "HasTracks":
    {
        "name": "HasTracks",
        "title": "HasTracks; HasTracks; NEvents",
        "binning": [[-1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5]],
        "value_getter": [lambda event: event.HasTracks],
        "tags": reco_tags
    },

    "HasNoBackExitingTracks": 
    {
        "name" : "HasNoBackExitingTracks",
        "title" : "HasNoBackExitingTracks; HasNoBackExitingTracks; NEvents",
        "binning" : [[-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5]],
        "value_getter": [lambda event: event.HasNoBackExitingTracks],
        "tags":reco_tags
    },
    "HasMINOSMatch":
    {
        "name": "HasMINOSMatch",
        "title": "HasMINOSMatch; HasMINOSMatch; NEvents",
        "binning": [[-0.5, 0.5, 1.5]],
        "value_getter": [lambda event: event.IsMinosMatchMuon()],
        "tags": reco_tags
    },

}

for i in PlotConfig.LOW_RECOIL_BIN_Q0:
    key = "Eavail bin "+str(i)
    name = "Eavail_bin_"+str(i).replace(".","p")
    title = "Reco E vs L/E"
    binning = [PlotConfig.NEUTRINO4_EE_BINNING,PlotConfig.NEUTRINO4_L_OVER_E_BINNING]
    value_getter = [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE, 
                    lambda event: (.9825+event.mc_vtx[2]/1e6 - event.mc_fr_nuParentDecVtx[2]/1e6)/(event.mc_incomingE/1000)]
    tags = signal_tags
    cuts = [(lambda i=i: lambda event: event.kin_cal.reco_visE < i)()]
    entry = {"name" : name,
             "title": title,
             "binning": binning,
             "value_getter":value_getter,
             "tags": tags,
             "cuts": cuts}

    PLOT_SETTINGS[key] = entry

    key = "E Estimator Eavail bin "+str(i)
    name = "E_Estimator_Eavail_bin_"+str(i).replace(".","p")
    title = "Reco E"
    binning = [PlotConfig.NEUTRINO4_EE_BINNING]
    value_getter = [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE]
    tags = reco_tags
    cuts = [(lambda i=i: lambda event: event.kin_cal.reco_visE < i)()]
    entry = {"name" : name,
             "title": title,
             "binning": binning,
             "value_getter":value_getter,
             "tags": tags,
             "cuts": cuts}

    PLOT_SETTINGS[key] = entry

    key = "E Estimator Eavail bin "+str(i) + " Background Subbed MC"
    name = "E_Estimator_Eavail_bin_"+str(i).replace(".","p") + "_mc_bkgSubbed"
    title = "Reco E"
    binning = [PlotConfig.NEUTRINO4_EE_BINNING]
    value_getter = [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE]
    tags = reco_tags
    cuts = [(lambda i=i: lambda event: event.kin_cal.reco_visE < i)()]
    entry = {"name" : name,
             "title": title,
             "binning": binning,
             "value_getter":value_getter,
             "tags": tags,
             "cuts": cuts}

    PLOT_SETTINGS[key] = entry

    key = "E Estimator Eavail bin "+str(i) + " Background Subbed Data"
    name = "E_Estimator_Eavail_bin_"+str(i).replace(".","p") + "_data_bkgSubbed"
    title = "Reco E"
    binning = [PlotConfig.NEUTRINO4_EE_BINNING]
    value_getter = [lambda event: event.kin_cal.reco_E_lep+event.kin_cal.reco_visE]
    tags = reco_tags
    cuts = [(lambda i=i: lambda event: event.kin_cal.reco_visE < i)()]
    entry = {"name" : name,
             "title": title,
             "binning": binning,
             "value_getter":value_getter,
             "tags": tags,
             "cuts": cuts}

    PLOT_SETTINGS[key] = entry


def PrintBinYields(h, label="hist", include_underflow_overflow=True):
    if not h:
        print(f"{label}: None")
        return

    cv = h.GetCVHistoWithStatError() if hasattr(h, "GetCVHistoWithStatError") else h
    nb = cv.GetNbinsX()

    print(f"\n--- {label} ---")
    total = 0.0

    start = 0 if include_underflow_overflow else 1
    end   = nb + 1 if include_underflow_overflow else nb

    for i in range(start, end + 1):
        val = cv.GetBinContent(i)
        err = cv.GetBinError(i)
        if i == 0:
            name = "underflow"
        elif i == nb + 1:
            name = "overflow"
        else:
            name = f"bin {i} [{cv.GetBinLowEdge(i)}, {cv.GetBinLowEdge(i+1)})"
        print(f"{name:30s} : {val:.6g} ± {err:.6g}")
        total += val

    print(f"sum of printed bins             : {total:.6g}")
    print(f"Integral(0, nb+1)              : {cv.Integral(0, nb+1):.6g}")


#like histfolio, connect related histograms together
class HistHolder:
    def __init__(self, name, f, sideband, is_mc, pot=1.0,data_pot=None): 
        self.plot_name = TranslateSettings(name)["name"]
        self.dimension = len(TranslateSettings(name)["value_getter"])
        self.is_mc = is_mc
        self.hists= {}
        self.sideband=sideband
        self.pot_scale = data_pot/pot if (data_pot is not None and pot is not None) else pot
        self.valid = False
        self.bin_width_scaled = False
        self.POT_scaled =False 
        
        if f is not None: 
            self.valid = self.ReadHistograms(f)

    def ReadHistograms(self,f):
        variant_arg = [self.plot_name]
        if self.sideband != "Signal":
            variant_arg.append(self.sideband)
        namestring = VariantPlotsNamingScheme(*variant_arg)
        self.hists["Total"] = Utilities.GetHistogram(f, namestring)
        if self.is_mc:
            for cate in list(SignalDef.TRUTH_CATEGORIES.keys())+["Other"]:
                cate_namestring = VariantPlotsNamingScheme(*(variant_arg+[cate]))
                self.hists[cate]=Utilities.GetHistogram(f, cate_namestring) 
        return self.hists["Total"] is not None


    def Scale(self, scale, bin_width_normalize):
        if not self.valid:
            return None
        if self.bin_width_scaled:
            raise ValueError("hist holder alreay scaled by bin_width")

        for k, v in self.hists.items():
            if v is not None:
                v.Scale(scale,"width" if bin_width_normalize else "")
        self.bin_width_scaled = bin_width_normalize

    def AreaScale(self,bin_width_normalize = False):
        if not self.valid:
            return None
        scale = 1.0/self.hists["Total"].Integral()
        self.Scale(scale,bin_width_normalize)


    def POTScale(self,bin_width_normalize = False):
        if not self.valid:
            return None
        if self.POT_scaled and self.pot_scale != 1.0:
            raise ValueError("hist holder alreay scaled by POT")

        for k, v in self.hists.items():
            if v is not None:                
                v.Scale(self.pot_scale if self.is_mc else 1.0,"width" if bin_width_normalize else "")

        self.POT_scaled = True

    def _clone(self, h, name_suffix="_clone"):
        hc = h.Clone(h.GetName() + name_suffix)
        hc.SetDirectory(0)  # avoid ROOT ownership surprises
        return hc

    def WidthScaleHist(self, h, target_width=None):
        """
        Return a clone of h scaled by bin width.

        - target_width is None: standard per-unit-x ("width") scaling (divide by bin width)
        - target_width is a float: scale to counts per target_width (multiply by target_width/bin_width)

        This does NOT change the original histogram.
        """
        if not h:
            return None

        hc = self._clone(h, "_wscaled")

        # If you just want true ROOT behavior, use Scale(...,"width")
        # for the default case:
        if target_width is None:
            hc.Scale(1.0, "width")
            return hc

        # Otherwise do custom scaling: content *= target_width / bin_width
        # Handle CV hist for MnvH* if needed
        # (If you're using MnvH1D, scaling it directly is fine; it propagates errors/universes)
        if hc.InheritsFrom("TH2"):
            # For TH2, scale by x-width * y-width to get density per (unit area),
            # then multiply by target_width_x * target_width_y if you want a target "area".
            # Here we interpret target_width as applying to X only unless you pass a tuple.
            if isinstance(target_width, (tuple, list)) and len(target_width) == 2:
                twx, twy = float(target_width[0]), float(target_width[1])
            else:
                twx, twy = float(target_width), float(target_width)

            ax = hc.GetXaxis()
            ay = hc.GetYaxis()
            for ix in range(1, hc.GetNbinsX() + 1):
                bwx = ax.GetBinWidth(ix)
                if bwx <= 0:
                    continue
                fx = twx / bwx
                for iy in range(1, hc.GetNbinsY() + 1):
                    bwy = ay.GetBinWidth(iy)
                    if bwy <= 0:
                        continue
                    f = fx * (twy / bwy)
                    c = hc.GetBinContent(ix, iy)
                    e = hc.GetBinError(ix, iy)
                    hc.SetBinContent(ix, iy, c * f)
                    hc.SetBinError(ix, iy, e * f)
            return hc

        # 1D
        ax = hc.GetXaxis()
        tw = float(target_width)
        for i in range(1, hc.GetNbinsX() + 1):
            bw = ax.GetBinWidth(i)
            if bw <= 0:
                continue
            f = tw / bw
            c = hc.GetBinContent(i)
            e = hc.GetBinError(i)
            hc.SetBinContent(i, c * f)
            hc.SetBinError(i, e * f)

        return hc

    def GetCateList(self, grouping=None, with_yield=False, width_scale_to=None):
        """
        If width_scale_to is not None, returned hists are width-scaled clones.
        If width_scale_to is None, returned hists are unmodified clones (yields).

        If with_yield is True, also returns POT-scaled yields (integrals) computed
        from the un-width-scaled clones.
        """
        if not self.valid:
            return None

        # def _yield_integral(h):
        #     if not h:
        #         return 0.0
        #     cv = h.GetCVHistoWithStatError() if hasattr(h, "GetCVHistoWithStatError") else h
        #     if cv.InheritsFrom("TH2"):
        #         return float(cv.Integral(0, cv.GetNbinsX() + 1, 0, cv.GetNbinsY() + 1))
        #     return float(cv.Integral(0, cv.GetNbinsX() + 1))

        def _yield_integral(h, include_flow=False):
            if not h:
                return 0.0
            cv = h.GetCVHistoWithStatError() if hasattr(h, "GetCVHistoWithStatError") else h
            if cv.InheritsFrom("TH2"):
                if include_flow:
                    return float(cv.Integral(0, cv.GetNbinsX() + 1, 0, cv.GetNbinsY() + 1))
                return float(cv.Integral(1, cv.GetNbinsX(), 1, cv.GetNbinsY()))
            else:
                if include_flow:
                    return float(cv.Integral(0, cv.GetNbinsX() + 1))
                return float(cv.Integral(1, cv.GetNbinsX()))


        _mc_hists, _colors, _titles, _yields = [], [], [], []
        local_grouping = grouping or {}

        for cate in list(local_grouping.keys())[::-1]:
            config = local_grouping[cate]
            hist = None

            if "cate" in config:
                for fine_cate in config["cate"]:
                    h = self.hists.get(fine_cate, None)
                    if not h:
                        continue
                    if hist is None:
                        hist = h.Clone()
                        hist.SetDirectory(0)
                    else:
                        hist.Add(h)
            else:
                h = self.hists.get(cate, None)
                if not h:
                    continue
                hist = h.Clone()
                hist.SetDirectory(0)

            if not hist:
                continue

            hist.SetTitle(config["title"])

            # cv = hist.GetCVHistoWithStatError() if hasattr(hist, "GetCVHistoWithStatError") else hist
            # print("nbins =", cv.GetNbinsX())
            # nb = cv.GetNbinsX()
            # for i in range(1, nb + 1):
            #     print(i, cv.GetBinLowEdge(i), cv.GetBinLowEdge(i+1))
            # print("overflow bin index =", nb + 1)
            # for i in range(0, nb + 2):
            #     print(config["title"], "bin", i, cv.GetBinContent(i))
            # print("total =", cv.Integral(0, nb + 1))

            # Compute yield BEFORE width scaling
            yld = _yield_integral(hist, include_flow=False)
            _yields.append(yld)

            # Optionally return width-scaled clone for plotting
            if width_scale_to is not None:
                hist_plot = self.WidthScaleHist(hist, target_width=width_scale_to)
            else:
                hist_plot = hist

            _mc_hists.append(hist_plot)
            _titles.append(config["title"])
            _colors.append(config["color"])

        if with_yield:
            return _mc_hists, _colors, _titles, _yields
        return _mc_hists, _colors, _titles

    ##### THIS VERSION WORKS FOR NOT SCALING WITH BINWIDTH #######
    # def GetCateList(self, grouping=None, with_raw=False):
    #     if not self.valid:
    #         return None

    #     def _raw_integral(h):
    #         if not h:
    #             return 0.0
    #         # MnvH1D/MnvH2D -> use CV hist for a stable integral
    #         cv = h.GetCVHistoWithStatError() if hasattr(h, "GetCVHistoWithStatError") else h

    #         # 2D vs 1D
    #         if cv.InheritsFrom("TH2"):
    #             return float(cv.Integral(0, cv.GetNbinsX() + 1, 0, cv.GetNbinsY() + 1))
    #         return float(cv.Integral(0, cv.GetNbinsX() + 1))

    #     _mc_ints, _colors, _titles, _raws = [], [], [], []
    #     local_grouping = grouping or {}

    #     for cate in list(local_grouping.keys())[::-1]:
    #         config = local_grouping[cate]
    #         hist = None
    #         raw = 0.0

    #         if "cate" in config:
    #             for fine_cate in config["cate"]:
    #                 h = self.hists.get(fine_cate, None)
    #                 if not h:
    #                     continue

    #                 # build summed hist
    #                 if hist is None:
    #                     hist = h.Clone()
    #                 else:
    #                     hist.Add(h)

    #                 # raw: prefer cached raw_counts if available, otherwise integrate
    #                 if getattr(self, "raw_counts", None):
    #                     raw += float(self.raw_counts.get(fine_cate, 0.0))
    #                 else:
    #                     raw += _raw_integral(h)

    #         else:
    #             h = self.hists.get(cate, None)
    #             if not h:
    #                 continue

    #             # IMPORTANT: clone here to avoid mutating originals downstream
    #             hist = h.Clone()

    #             if getattr(self, "raw_counts", None):
    #                 raw = float(self.raw_counts.get(cate, 0.0))
    #             else:
    #                 raw = _raw_integral(h)

    #         if hist:
    #             hist.SetTitle(config["title"])
    #             _mc_ints.append(hist)
    #             _titles.append(config["title"])
    #             _colors.append(config["color"])
    #             _raws.append(raw)

    #     if with_raw:
    #         return _mc_ints, _colors, _titles, _raws
    #     return _mc_ints, _colors, _titles

    def GetHist(self): 
        if not self.valid:  
            return None 
        return self.hists["Total"]

    def GetTrueSignalHist(self): 
        if not self.valid:  
            return None 
        return self.hists["CCNuE"]

    def ResumTotal(self):
        self.hists["Total"].Reset("ICESM")
        for i in self.hists:
            if i=="Total":
                continue
            else:
                self.hists["Total"].Add(self.hists[i])

    def GetSumCate(self,cate_list):
        if len(cate_list) == 0:
            return None
        hnew = self.hists[cate_list[0]].Clone()
        for i in range(1,len(cate_list)):
            htmp = self.hists[cate_list[i]]
            if htmp:
                hnew.Add(htmp)
            else:
                continue
        return hnew

    def Add(self,hist_holder):
        if not isinstance(hist_holder,HistHolder):
            raise ValueError("Can only add histholder to histholder")
        for i in self.hists:
            if self.hists[i] and hist_holder.hists[i]:
                self.hists[i].Add(hist_holder.hists[i])
            else:
                print(i,self.hists[i],hist_holder.hists[i])


    # def GetCateList(self,grouping = None):
    #     if not self.valid:
    #         return None
    #     _mc_ints = []
    #     _colors= []
    #     _titles= []
    #     local_grouping = grouping
    #     for cate in list(local_grouping.keys())[::-1]: 
    #         config = local_grouping[cate]
    #         hist = None
    #         if "cate" in config:
    #             for fine_cate in config["cate"]:
    #                 if fine_cate not in self.hists.keys(): 
    #                     continue
    #                 if hist is None and self.hists[fine_cate]:
    #                     hist = self.hists[fine_cate].Clone()
    #                 elif self.hists[fine_cate]:
    #                     hist.Add(self.hists[fine_cate])
    #                 else:
    #                     continue
    #         else:
    #             if not self.hists[cate]:
    #                 continue
    #             else:
    #                 hist = self.hists[cate] if self.hists[cate] else None
                
    #         if hist:
    #             hist.SetTitle(config["title"])
    #             _mc_ints.append(hist)
    #             _titles.append(config["title"])
    #             _colors.append(config["color"])
    #         else:
    #             continue
    #         del hist
    #     return _mc_ints,_colors,_titles



