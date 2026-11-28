#ifndef MNV_GLOBALINCLUDES_h
#define MNV_GLOBALINCLUDES_h 1

//-----------------------------------------------------------
// Included files needed from ROOT and C++
//-----------------------------------------------------------
// C++ headers
#include<iomanip>
#include<iostream>
#include<stdlib.h>
#include<fstream>
#include<math.h>
#include<stdio.h>
#include<string>
#include<sstream>
#include<time.h>
#include<zlib.h>
#include<algorithm>
#include<map>
#include<vector>

using std::cout;
using std::cin;
using std::endl;
using std::flush;
using std::setw;
using std::streamsize;
using std::setprecision;
using std::string;
using std::stringstream;
using std::ifstream;
using std::ios;
using std::sort;
using std::map;
using std::pair;
using std::vector;

// ROOT headers
#if !defined(__CINT__) || defined(__MAKECINT__)
#include "TApplication.h"
#include "TROOT.h"
#include "TSystem.h"
#include "TFile.h"
#include "TMath.h"
#include "TChain.h"
#include "TTree.h"
#include "TBranch.h"
#include "TLeaf.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TPostScript.h"
#include "TLatex.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TAxis.h"
#include "TProfile.h"
#include "TVector3.h"
#include "TStyle.h"
#include "TText.h"
#include "TStyle.h"
#include "TRandom.h"
#include "TArrow.h"
#include "TLine.h"
#include "TMarker.h"
#include "TF1.h"
#include "TF2.h"
#include "TGraph.h"
#include "TSpline.h"
#include "TVector.h"
#include "TArray.h"
#include "TLegend.h"
#include "THStack.h"
#include "TChainElement.h"
#include "TCollection.h"
#include "TFractionFitter.h"
#include "TParameter.h" 
#endif

#ifndef ROOT6
//#include "Cintex/Cintex.h"
#endif

//-----------------------------------------------------------
// Global definitions 
//-----------------------------------------------------------
namespace CCQENU_ANA{
  static const unsigned int nHistos = 55+19;
  static const unsigned int nHistosPID = 5;
  static const unsigned int nHistosInc = 26;
  static const unsigned int nHistosPion = 6;
  static const bool RunCodeWithSystematics = true; // This variable will turn off and on systematics. This includes making all the lat/vert error bands. You CANNOT mix with/without processings
  static const bool neutrinoMode = true; // Use: True = Neutrino Mode /  False = Antineutrino Mode	 
  static const bool RunCodeWithSysFluxUniverses = (neutrinoMode)? true:false; // This variable will apply a non-cv flux to systematic universes (if available). This is done by an extra correction factor wgt given by fluxreweighter.
  //static const bool RunCodeWithSysFluxUniverses = true; // This variable will apply a non-cv flux to systematic universes (if available). This is done by an extra correction factor wgt given by fluxreweighter.


  static const bool meMode = true; // Use: True = Medium Energy Mode / False =  Low Energy Mode 	 
  static const double bindingE = (neutrinoMode)? 34.0:30.0;

  static const int fsi_pdg = (neutrinoMode)? 2212: 2112; //2212: proton, 2112:neutron
  static const int fsi_config = 1; 
  static const bool fsi_rwQE = true;

  enum kAnalysis{//Analyses with differing signal definitions
    k2DNuLepton, //LE or ME neutrino mode 2D lepton results
    k2DAntiNuLepton, // LE or ME anti-neutrino mode 2D lepton result
    k2DTransverse, //Future LE or ME neutrino 2D transverse result
    kInclusive,//Future 2D inclusive result
    k3D,//Future 3D result. pt/pl/Eavail qelike
    k3DInclusive,//Future 3D result inclusive
    kNeutron,//Future results with neutrons
    k2DPion,//Pion Analysis
    kIMD//Inverse Muon Decay
  };


  /* Split MC in different templates and different ways
  * The different combinations are:
  *
  *  kMC = kQE + kQENot
  *  kMC = kQELike + kQELikeNot
  *  kMC = kQELike_QE + kQELike_QENot + kQELikeNot_QE + kQELikeNot_QENot
  *  **************************************************
  *  kQE = kQE_H + kQE_OTH
  *  kQENot = kQENot_PositivePions + kQENot_NegativePions + kQENot_NeutralPions + kQENot_NoPions
  *  kQENot = kRES + kDIS + k2p2h + kOTH
  *  **************************************************
  *  kQELike = kQELike_QE + kQELike_QENot
  *  *****
  *       kQELike_QE = kQELike_QE_H + kQELike_QE_OTH
  *       kQELike_QENot = kQELike_RES + kQELike_2p2h + kQELikeDIS + kQELike_OTH
  *
  *
  *
  *       kQENot_PositivePions = kQENot_PositivePions_TrueMichel + kQENot_PositivePions_TrueMichelNot  
  *
  *
  * **************************************************
  *  kQELikeNot = kQELikeNot_PositivePions + kQELikeNot_NegativePions + kQELikeNot_NeutralPions + kQELikeNot_NoPions
  ?  kQELikeNot = kQELikeNot_ChargedPions + kQELikeNot_ChargedPionsNot ---> does this include no pions..?
  *  kQELikeNot = kQELikeNot_QE + kQELikeNot_QENot
  *  ****  
  *      kQELikeNot_PositivePions = kQELikeNot_PositivePions_TrueMichel + kQELikeNot_PositivePions_TrueMichelNot
  *  ****  
  *      kQELikeNot_ChargedPions = kQELikeNot_ChargedPions_TrueMichel + kQELikeNot_ChargedPions_TrueMichelNot
  *  ****
  *      kQELikeNot_QENot = kQELikeNot_2p2h + kQELikeNot_RES + kQELikeNot_DIS + kQELikeNot_Coh + kQELikeNot_Other
  *  
  *
  *
  *
  *
  */
  //kHistos is the driver of the CCQELike analysis
  enum kHistos {
    kData,
    kMC,
    kQE,
    kQE_H,
    kQE_OTH,
    //kQE_OTH_noFSI,
    //kQE_OTH_elaFSI,
    //kQE_OTH_elaRWFSI,
    //kQE_OTH_othFSI,
    kQENot,
    k2p2h,
    kRES,
    kDIS,
    kOTH,
    kQENot_PositivePions,
    kQENot_PositivePions_TrueMichel,
    kQENot_PositivePions_TrueMichelNot,
    kQENot_NegativePions,
    kQENot_NeutralPions,
    kQENot_NoPions,
    kQELike_QE,
    kQELike_QE_H,
    kQELike_QE_OTH,
    //kQELike_OTH_noFSI,
    //kQELike_OTH_elaFSI,
    //kQELike_OTH_elaRWFSI,
    //kQELike_OTH_othFSI,
    kQELike_2p2h,
    kQELike_RES,
    kQELike_DIS,
    kQELike_OTH,
    kQELike,
    kQELikeNot,
    kQELikeNot_NoPions,
    kQELikeNot_PositivePions,
    kQELikeNot_PositivePions_TrueMichel,
    kQELikeNot_PositivePions_TrueMichelNot,
    kQELikeNot_NegativePions,
    kQELikeNot_NeutralPions,
    kQELikeNot_ChargedPions,
    kQELikeNot_ChargedPions_TrueMichel,
    kQELikeNot_ChargedPions_TrueMichelNot,
    kQELikeNot_ChargedPionsNot,
    kQELike_QENot,
    kQELikeNot_QE,
    kQELikeNot_QENot,
    kQELikeNot_2p2h,
    kQELikeNot_SinglePion,
    kQELikeNot_SingleChargedPion,
    kQELikeNot_SingleNeutralPion,
    kQELikeNot_MultiPion,
    kQELikeNot_Other,
    kQELikeNot_DIS,
    kQELikeNot_RES,
    kQELikeNot_Coh,
    kQELike_RES_NeutronFSI,
    kQELike_RES_ProtonFSI,
    kQELike_RES_NeutronIS,
    kQELike_RES_ProtonIS,
    kQELike_QE_ProtonFSI,
    kQELike_QE_NeutronFSI,
    kQELike_2p2h_np,
    kQELike_2p2h_nn,


    kBlob_Nuc_QELike_QE_H,
    kBlob_Nuc_QELike_QE_OTH,
    kBlob_Nuc_QELike_RES,
    kBlob_Nuc_QELike_2p2h,
    kBlob_Nuc_QELike_DIS,
    kBlob_Nuc_QELikeNot,

    kBlob_EM_QELike_QE_H,
    kBlob_EM_QELike_QE_OTH,
    kBlob_EM_QELike_RES,
    kBlob_EM_QELike_2p2h,
    kBlob_EM_QELike_DIS,
    kBlob_EM_QELikeNot,

    kBlob_OTH_QELike_QE_H,
    kBlob_OTH_QELike_QE_OTH,
    kBlob_OTH_QELike_RES,
    kBlob_OTH_QELike_2p2h,
    kBlob_OTH_QELike_DIS,
    kBlob_OTH_QELikeNot,

    kBlob_None

  };

  enum kHistosInc {//Inclusive mode of CCQENu
    kIncData,
    kIncMC,
    kIncCC,
    kIncNC,
    kIncNCNC,
    kIncNCWrong,
    kIncQE,
    kIncRES,
    kIncDIS,
    kInc2p2h,
    kIncDIS_SIS,
    kIncDIS_DIS,
    kIncDIS_SIS_1,
    kIncDIS_DIS_1,
    kIncDIS_SIS_2,
    kIncDIS_DIS_2,
    kIncDIS_SIS_3,
    kIncDIS_DIS_3,
    kIncOth,
    kIncIMD,
    kIncIMDNot,
    kIncCC_QELike,
    kIncCC_SingleCharged,
    kIncCC_SingleNeutral,
    kIncCC_Multipion,
    kIncCC_NotQElikeOrPion
  };

  enum kHistosPion {//Pion Mode of CCQENu
    kPionData,
    kPionMC,
    kPionSingleChargedPion,
    kPionSingleNeutralPion,
    kPionMultiPion,
    kPionOth,
  };

  /* Split MC depending on the reconstructed 
  *primary proton track true PID information
  *  pMC = pProton + pPion + pOther
  */
  enum pHistos { //proton score histos
    pData,
    pMC,
    pProton,
    pPion,
    pOther
  };

  enum vSTKI {//stki variable enum
    vEnu, vPn, vdpT, vdpL, vdpTx, vdpTy, vdalphaT, vdphiT, vsign, vEndSTKI
  };
  static string vars_stki[9] = {
    "enu_stki", "pn", "dpT", "dpL", "dpTx", "dpTy", "dalphaT", "dphiT", "sign"
  };
  enum vAngular{
    vdthetaP, vdthetaR,vdtheta, vdPp, vdPr, vdPpi, vdPri, vEndAngular
  };
  static string vars_angular[7] = {
    "dthetaP", "dthetaR","dtheta", "dPp", "dPr", "dPpi", "dPri"
  };

  static string names[nHistos] = {
    "data",
    "mc",
    "qe",
    "qe_h",
    "qe_oth",
    "qenot",
    "2p2h",
    "res",
    "dis",
    "oth",
    "qenot_positivepions",
    "qenot_positivepions_truemichel",
    "qenot_positivepions_truemichelnot",
    "qenot_negativepions",
    "qenot_neutralpions",
    "qenot_nopions",
    "qelike_qe",
    "qelike_qe_h",
    "qelike_qe_oth",
    "qelike_2p2h",
    "qelike_res",
    "qelike_dis",
    "qelike_oth",
    "qelike",
    "qelikenot",
    "qelikenot_nopions",
    "qelikenot_positivepions",
    "qelikenot_positivepions_truemichel",
    "qelikenot_positivepions_truemichelnot",
    "qelikenot_negativepions",
    "qelikenot_neutralpions",
    "qelikenot_chargedpions",
    "qelikenot_chargedpions_truemichel",
    "qelikenot_chargedpions_truemichelnot",
    "qelikenot_chargedpionsnot",
    "qelike_qenot",
    "qelikenot_qe",
    "qelikenot_qenot",
    "qelikenot_2p2h",
    "qelikenot_singlepion",
    "qelikenot_singlechargedpion",
    "qelikenot_singleneutralpion",
    "qelikenot_multipion",
    "qelikenot_not_scp_snp_mp",
    "qelikenot_dis",
    "qelikenot_res",
    "qelikenot_coh",
    "qelike_res_neutron_fsi",
    "qelike_res_proton_fsi",
    "qelike_res_neutron_is",
    "qelike_res_proton_is",
    "qelike_qe_proton_fsi",
    "qelike_qe_neutron_fsi",
    "qelike_2p2h_np",
    "qelike_2p2h_nn",

    
    "blob_nuc_qelike_qe_h",
    "blob_nuc_qelike_qe_oth",
    "blob_nuc_qelike_res",
    "blob_nuc_qelike_2p2h",
    "blob_nuc_qelike_dis",
    "blob_nuc_qelikenot",

    "blob_em_qelike_qe_h",
    "blob_em_qelike_qe_oth",
    "blob_em_qelike_res",
    "blob_em_qelike_2p2h",
    "blob_em_qelike_dis",
    "blob_em_qelikenot",

    "blob_oth_qelike_qe_h",
    "blob_oth_qelike_qe_oth",
    "blob_oth_qelike_res",
    "blob_oth_qelike_2p2h",
    "blob_oth_qelike_dis",
    "blob_oth_qelikenot",

    "blob_none"
    
  };
  static string namesPID[nHistosPID] = {
    "data",
    "mc",
    "proton",
    "pion",
    "oth"
  };


  static string namesInc[nHistosInc] = {
    "data",
    "mc",
    "CC",
    "NC",
    "NC_Bkg",
    "Bkg_Wrong_Sign",
    "qe",
    "res",
    "dis",
    "2p2h",
    "sis",
    "true_dis",
    "sis_1",
    "true_dis_1",
    "sis_2",
    "true_dis_2",
    "sis_3",
    "true_dis_3",
    "oth",
    "oth_imd",
    "oth_imdnot",
    "CC_qelike",
    "CC_single_charged_pion",
    "CC_single_neutral_pion",
    "CC_multi_pion",
    "CC_noqelike_or_pion"
  };

  static string namesPion[nHistosPion] = {
    "data",
    "mc",
    "single_charged_pion",
    "single_neutral_pion",
    "multi_pion",
    "oth"
  };



}


namespace Playlist{ 
  const std::string minerva1 = "minerva1"; 
  const std::string minerva5 = "minerva5"; 
  const std::string minerva7 = "minerva7"; 
  const std::string minerva9 = "minerva9"; 
  const std::string minerva10 = "minerva10"; 
  const std::string minerva13A = "minerva13A"; 
  const std::string minerva13B = "minerva13B"; 
  const std::string minerva13C = "minerva13C"; 
  const std::string minerva13D = "minerva13D"; 
  const std::string minerva13E = "minerva13E"; 
  const std::string minerva13  = "minerva13"; 
  const std::string minervame1A  = "minervame1A"; 
  const std::string minervame1B  = "minervame1B"; 
  const std::string minervame1C  = "minervame1C"; 
  const std::string minervame1D  = "minervame1D"; 
  const std::string minervame1E  = "minervame1E"; 
  const std::string minervame1F  = "minervame1F"; 
  const std::string minervame1G  = "minervame1G"; 
  const std::string minervame1H  = "minervame1H"; 
  const std::string minervame1L  = "minervame1L"; 
  const std::string minervame1M  = "minervame1M"; 
  const std::string minervame1N  = "minervame1N"; 
  const std::string minervame1O  = "minervame1O"; 
  const std::string minervame1P  = "minervame1P"; 
  const std::string minervame5A  = "minervame5A"; 
  const std::string minervame6A  = "minervame6A"; 
  const std::string minervame6B  = "minervame6B"; 
 
  const std::string all_nu = "Nu"; 
  const std::string all_antinu = "AntiNu"; 
}

namespace Analysis{ 
  const std::string ccqe = "ccqe"; 
}

const std::string DEFAULT_PLAYLIST = Playlist::all_nu; 


#endif
