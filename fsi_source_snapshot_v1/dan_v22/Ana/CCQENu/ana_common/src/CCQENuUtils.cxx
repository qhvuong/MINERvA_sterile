#ifndef MNV_CCQENUUTILS_cxx
#define MNV_CCQENUUTILS_cxx 1


#include "include/CCQENuUtils.h"
#include "include/playlists/playlist_minerva.h"
#include "PlotUtils/MnvHadronReweight.h" 
#include "PlotUtils/FluxReweighter.h"
#include "PlotUtils/HyperDimLinearizer.h"
#include "PlotUtils/MinosMuonEfficiencyCorrection.h"


using namespace CCQENU_ANA; 

//--Default constructor
CCQENuUtils::CCQENuUtils()
{

  histos1D.clear();
  histos2D.clear();
  histos3D.clear();
  HDLMap.clear();
  ResponseMap.clear();

  GlobalParameters::Get().m_useFluxConstraint = false; 
  GlobalParameters::Get().m_usePPFX1Flux = false; 
  cout << "Not using the nu_e flux constraint" << endl; 
  use_merged_files = false;
  if(neutrinoMode){
    incoming_pdg = 14;
    cout << "Initializing CCQENuUtils in Neutrino mode" << endl; 
  }
  else{
    incoming_pdg = -14;
    cout << "Initializing CCQENuUtils in Anti-Neutrino mode" << endl; 
  }
  loaded_pot_mc = false;
  loaded_pot_data = false;
  myPlaylist = new std::string (Playlist::minervame1A);
  myAnalysis = new std::string (Analysis::ccqe);
  myProcessing = new std::string ("Inextinguishable");
  mnvNormalizer = new MnvNormalizer(*myProcessing, *myPlaylist);
  recoShifter = new MnvRecoShifter( !neutrinoMode, m_nUniverses );
  recoShifter2Uni = new MnvRecoShifter( !neutrinoMode, 2 );
  use_norm_wgt = true;
  use_genie_split = true;
  cutter = new CCQENuCuts();
  wgt_CV = 1.0;
  wgt_CV_truth = 1.0;
  vert_error_band_wgts = NULL;
  lat_error_band_wgts = NULL; 
  doGenieTuning = getenv("DOPIONTUNE")!=NULL? true:false; // This just means you do it, go look at .cxx for which of the parameters below are used!!
  doFullBubbleConstraint = getenv("DOFULLBUBBLETUNE")!=NULL? true:false;
  doRPA = getenv("DOCCQERPA")!=NULL? true:false;
  do2p2h = getenv("DO2P2HTUNE")!=NULL? true:false;
  doRPA_Nieves_Resonant = getenv("DORPARESNIEVES")!=NULL? true:false;
  doRPA_MINOS_Resonant = getenv("DORPARESMINOS")!=NULL? true:false;
  doZExp = getenv("DOZEXP")!=NULL? true:false;
  doDIS_nCTEQ15 = getenv("DONCTEQ")!=NULL?true:false;
  doDIS_nCTEQnu = getenv("DONCTEQNU")!=NULL?true:false;
  doDIS_AMU = getenv("AMU")!=NULL?true:false;
  doElasticFSIQE = getenv("DOELASTICFSIQE")!=NULL? true:false;
  doElasticFSINotQE = getenv("DOELASTICFSINOTQE")!=NULL? true:false;
  doAbsFSIRES = getenv("DOABSFSIRES")!=NULL? true:false;
  doMK = getenv("DOMINOOPION")!=NULL? true:false;
  doMINERVALowQ2 = getenv("DOMINERVALOWQ2")!=NULL? true:false;
  doMINERVAQ2QE = getenv("DOMINERVAQ2QE")!=NULL? true:false;
  doPtRecoilReweight = getenv("DOPTRECOILREWEIGHT")!=NULL? true:false;
  doQ2Kf_nuwroSF = getenv("DOQ2KFREWEIGHTSF")!=NULL? true: false;
  doQ2Kf_nuwroLFG = getenv("DOQ2KFREWEIGHTLFG")!=NULL? true: false;
  if( doQ2Kf_nuwroSF && doQ2Kf_nuwroLFG ) doQ2Kf_nuwroLFG = false;
  doNeutronCVRW = getenv("DONEUTRONCVRW")!=NULL?true:false;
  doNeutronCVRW2 = getenv("DONEUTRONCVRW2")!=NULL?true:false;
  doNuclearScreen = getenv("DONUCLEARSCREEN")!=NULL?true:false;
  doLESim = getenv("DOLESIM")!=NULL?true:false;

  fluxtype = FluxReweighter::gen2thin;
  m_runHighNu = false;

  cout << "My configuration for tunes is (pion,rpa,2p2h,resnieves,resminos)\tNonresPion=" << doGenieTuning <<"\tdoFullBubbleChamberConstraint=" << doFullBubbleConstraint<< "\tCCQERPA=" << doRPA << "\t2p2hTune=" << do2p2h << "\tResRPANieves" << doRPA_Nieves_Resonant << "\tdoRPA_MINOS_Resonant" << doRPA_MINOS_Resonant  << "\tdoZExp=" <<doZExp  << "\tdoMK=" << doMK << "\tdoElasticFSIQE=" << doElasticFSIQE<< "\tdoElasticFSINotQE=" << doElasticFSINotQE<< "\tdoAbsFSIRes="<<doAbsFSIRES <<"\tdoMINERvaLowQ2=" << doMINERVALowQ2 << "\tdoMINERVAQ2QE=" << doMINERVAQ2QE << "\tdoPtRecoilReweight" << doPtRecoilReweight << "\tdoDIS_nCTEQ15=" << doDIS_nCTEQ15 <<"\tdoDIS_nCTEQnu=" << doDIS_nCTEQnu << "\tdoQ2Kf_nuwroSF"<<doQ2Kf_nuwroSF<<"\t doQ2Kf_nuwroLFG"<<doQ2Kf_nuwroLFG<<"\tdoDIS_AMU="<<doDIS_AMU<<"\tdoNeutronRW="<<doNeutronCVRW << "\tdoNuclearScreen="<<doNuclearScreen<<"\tdoLESim="<<doLESim<< endl;

  frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv

  char *mparalocation = std::getenv("MPARAMFILESROOT");
  string directory_data = string(mparalocation)+"/data/Reweight/";
  weight_cv_2p2h= new weight_2p2h(directory_data+"/fit-mec-2d-noScaleDown-penalty00300-best-fit");
  weight_np_2p2h = new weight_2p2h(directory_data+"/fit-mec-2d-np-only-noScaleDown-penalty02000-best-fit");
  weight_nn_2p2h = new weight_2p2h(directory_data+"/fit-mec-2d-nn-only-noScaleDown-penalty00300-best-fit");
  weight_qe_2p2h = new weight_2p2h(directory_data+"/fit-qe-gaussian-noScaleDown-penalty02000-best-fit");
  if(neutrinoMode) weight_cv_and_var_RPA = new weightRPA(directory_data+"/outNievesRPAratio-nu12C-20GeV-20170202.root",isNX);
  else weight_cv_and_var_RPA = new weightRPA(directory_data+"/outNievesRPAratio-anu12C-20GeV-20170202.root",isNX);
  weight_cv_zexp = new weightZExp(directory_data+"/Z_Expansion_Reweight_v2126.root");
  if(doDIS_nCTEQ15) weight_cv_DIS = new weightDIS(weightDIS::knCTEQ15);
  else if(doDIS_AMU) weight_cv_DIS = new weightDIS(weightDIS::kAMU);
  else if(doDIS_nCTEQnu) weight_cv_DIS = new weightDIS(weightDIS::knCTEQ15nu);
  if(doDIS_nCTEQ15 && doDIS_AMU){
    cout << "You cannot specify two DIS model modifications. Please choose either AMU or nCTEQ15" << endl;
    exit(1);
  }
  weight_fsi_ccqenu = new weight_fsi();
  weight_fsi_ccqenu_cai = new weight_fsi_cai("");
  weight_MK = new weightMK(directory_data+"/output_ratio_genie_neut_for_MKmodel.root");
  weight_minerva_lowq2 = new weightLowQ2Pi();
  weight_minerva_q2qe = new weight_minervaq2qe(directory_data+"/MINERvA_DataMC_Q2QE.root");
  string tnamef = directory_data+"/PtRecoilReweight.root";
  TFile *myfile = new TFile(tnamef.c_str());
  weight_PtRecoil_signal =(TH2D*)myfile->Get("Signal_qelikenot_scaled");
  weight_PtRecoil_michel =(TH2D*)myfile->Get("Michel_qelikenot_scaled");
  weight_PtRecoil_blob =(TH2D*)myfile->Get("Blob_qelikenot_scaled");
  weight_PtRecoil_micblob =(TH2D*)myfile->Get("Micblob_qelikenot_scaled");

  cout << "ptrecoil hists" << weight_PtRecoil_signal << "\t" << weight_PtRecoil_michel <<"\t" << weight_PtRecoil_blob << "\t" << weight_PtRecoil_micblob << endl;

  string fname_q0q3w = directory_data+"/q0q3ProtonWeight.root";
  TFile *q0q3wFile = new TFile(fname_q0q3w.c_str());
  weight_qsqkf_sf = (TH2D*) q0q3wFile->Get("nuwroSF_mnvGENIEv2_qsq_kF_qelike_qe_oth_ratio");
  weight_qsqkf_lfg = (TH2D*) q0q3wFile->Get("nuwroLFG_mnvGENIEv2_qsq_kF_qelike_qe_oth_ratio");
  weight_q0q3kf_sf = (TH3D*) q0q3wFile->Get("nuwroSF_mnvGENIEv2_q0_q3_kF_qelike_qe_oth_ratio");
  weight_q0q3kf_lfg = (TH3D*) q0q3wFile->Get("nuwroLFG_mnvGENIEv2_q0_q3_kF_qelike_qe_oth_ratio");
  cout<<"Read in "<<weight_qsqkf_sf->GetName()<<endl;
  weight_nuclearscreening = new weightNuclearScreening(directory_data+"/reweight_nuclearScreen.root");

  char *ccqenubase = std::getenv("CCQENU_ANA");
  string hybridname = string(ccqenubase)+"/data/HybridCutEffSys.root";
  TFile *hybridFile = new TFile(hybridname.c_str());
  weight_hybridCut_eff = (TH1D*) hybridFile->Get("doublediff_proj");

  string MELEcorrname = directory_data+"/LEMECorrection.root";
  TFile *MELECorrFile = new TFile(MELEcorrname.c_str());
  weight_MELECorr = (TH3D*)MELECorrFile->Get("FluxFocusCorrection");

  //--------------------------------------------------------------
  // Initializing the reco efficiency normalization weights  
  // actual values filled inside updatePlaylistNorm() 
  //--------------------------------------------------------------
  c_normWgt_low = 1.0, c_normWgt_high = 1.0;
  c_normWgtErr_low = 1.0, c_normWgtErr_high = 1.0;

  //Target Mass uncertainty 
  target_mass_weights.push_back(0.986); //Uncertainty is 1.4% hence 1-0.014
  target_mass_weights.push_back(1.014); //Uncertainty is 1.4% hence 1+0.014  

  //---------------------------------------------------------------
  // Michel weights extracted for minerva1: 0.986196 & 1.0138 
  // Michel weights extracted for minerva13C: 0.986608 & 1.01339 
  // Use neutrino weights for general constructor
  // Vector declared in header file
  //---------------------------------------------------------------
  michel_weights.push_back(0.986);
  michel_weights.push_back(1.013);

  // HadronReweight
  cout << "Initialize MHRW" << endl;
  mnvHadronReweight = new MnvHadronReweight(); 
  cout << "Set HDXSec" << endl;
  mnvHadronReweight->useHDXSec(true);
  if(doNeutronCVRW) 
  {
    mnvHadronReweight->useReweightedNeutronCV();
  }

  geoUtils = new GeoUtils(); 
}

CCQENuUtils::CCQENuUtils( bool use_mergedFiles )
{
  histos1D.clear();
  histos2D.clear();
  histos3D.clear();
  HDLMap.clear();
  ResponseMap.clear();

  GlobalParameters::Get().m_useFluxConstraint = false; 
  GlobalParameters::Get().m_usePPFX1Flux = false; 
  cout << "Not using the nu_e flux constraint" << endl; 
  use_merged_files = use_mergedFiles;

  if( neutrinoMode ) { 
    incoming_pdg = 14;
    cout << "Initializing CCQENuUtils in Neutrino mode" << endl; 
  } else { 
    incoming_pdg = -14;
    cout << "Initializing CCQENuUtils in Antineutrino mode" << endl; 
  }

  loaded_pot_mc = false;
  loaded_pot_data = false;
  myPlaylist = new std::string (Playlist::minervame1A);
  myAnalysis = new std::string (Analysis::ccqe);
  myProcessing = new std::string ("Inextinguishable");
  mnvNormalizer = new MnvNormalizer(*myProcessing, *myPlaylist);
  recoShifter = new MnvRecoShifter( !neutrinoMode, m_nUniverses );
  recoShifter2Uni = new MnvRecoShifter( !neutrinoMode, 2 );
  use_norm_wgt = true;
  use_genie_split = true;
  cutter = new CCQENuCuts();
  wgt_CV = 1.0;
  wgt_CV_truth = 1.0;
  vert_error_band_wgts = NULL;
  lat_error_band_wgts = NULL; 
  doGenieTuning = getenv("DOPIONTUNE")!=NULL?true:false; // This just means you do it, go look at .cxx for which of the parameters below are used!!
  doFullBubbleConstraint = getenv("DOFULLBUBBLETUNE")!=NULL? true:false;
  doRPA = getenv("DOCCQERPA")!=NULL?true:false;
  do2p2h = getenv("DO2P2HTUNE")!=NULL?true:false;
  doRPA_Nieves_Resonant = getenv("DORPARESNIEVES")!=NULL?true:false;
  doRPA_MINOS_Resonant = getenv("DORPARESMINOS")!=NULL?true:false;
  doZExp = getenv("DOZEXP")!=NULL? true:false;
  doDIS_nCTEQ15 = getenv("DONCTEQ")!=NULL?true:false;
  doDIS_nCTEQnu = getenv("DONCTEQNU")!=NULL?true:false;
  doDIS_AMU = getenv("AMU")!=NULL?true:false;
  doElasticFSIQE = getenv("DOELASTICFSIQE")!=NULL? true:false;
  doElasticFSINotQE = getenv("DOELASTICFSINOTQE")!=NULL? true:false;
  doAbsFSIRES = getenv("DOABSFSIRES")!=NULL? true:false;
  doMK = getenv("DOMINOOPION")!=NULL? true:false;
  doMINERVALowQ2 = getenv("DOMINERVALOWQ2")!=NULL? true:false;
  doMINERVAQ2QE = getenv("DOMINERVAQ2QE")!=NULL? true:false;
  doPtRecoilReweight = getenv("DOPTRECOILREWEIGHT")!=NULL? true:false;
  doQ2Kf_nuwroSF = getenv("DOQ2KFREWEIGHTSF")!=NULL? true: false;
  doQ2Kf_nuwroLFG = getenv("DOQ2KFREWEIGHTLFG")!=NULL? true: false;
  if( doQ2Kf_nuwroSF && doQ2Kf_nuwroLFG ) doQ2Kf_nuwroLFG = false;
  doNeutronCVRW = getenv("DONEUTRONCVRW")!=NULL?true:false;
  doNeutronCVRW2 = getenv("DONEUTRONCVRW2")!=NULL?true:false;
  doNuclearScreen = getenv("DONUCLEARSCREEN")!=NULL?true:false;
  doLESim = getenv("DOLESIM")!=NULL?true:false;

  fluxtype = FluxReweighter::gen2thin;
  m_runHighNu = false;

  cout << "My configuration for tunes is (pion,rpa,2p2h,resnieves,resminos)\tNonresPion=" << doGenieTuning <<"\tdoFullBubbleChamberConstraint=" << doFullBubbleConstraint<< "\tCCQERPA=" << doRPA << "\t2p2hTune=" << do2p2h << "\tResRPANieves" << doRPA_Nieves_Resonant << "\tdoRPA_MINOS_Resonant" << doRPA_MINOS_Resonant  << "\tdoZExp=" <<doZExp  << "\tdoMK=" << doMK << "\tdoElasticFSIQE=" << doElasticFSIQE<< "\tdoElasticFSINotQE=" << doElasticFSINotQE<< "\tdoAbsFSIRes="<<doAbsFSIRES <<"\tdoMINERvaLowQ2=" << doMINERVALowQ2 << "\tdoMINERVAQ2QE=" << doMINERVAQ2QE << "\tdoPtRecoilReweight" << doPtRecoilReweight << "\tdoDIS_nCTEQ15=" << doDIS_nCTEQ15 <<"\tdoDIS_nCTEQnu=" << doDIS_nCTEQnu << "\tdoQ2Kf_nuwroSF"<<doQ2Kf_nuwroSF<<"\t doQ2Kf_nuwroLFG"<<doQ2Kf_nuwroLFG<<"\tdoDIS_AMU="<<doDIS_AMU<<"\tdoNeutronRW="<<doNeutronCVRW << "\tdoNuclearScreen="<<doNuclearScreen<<"\tdoLESim="<<doLESim<< endl;


  frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv

  char *mparalocation = std::getenv("MPARAMFILESROOT");
  string directory_data = string(mparalocation)+"/data/Reweight/";
  weight_cv_2p2h= new weight_2p2h(directory_data+"/fit-mec-2d-noScaleDown-penalty00300-best-fit");
  weight_np_2p2h = new weight_2p2h(directory_data+"/fit-mec-2d-np-only-noScaleDown-penalty02000-best-fit");
  weight_nn_2p2h = new weight_2p2h(directory_data+"/fit-mec-2d-nn-only-noScaleDown-penalty00300-best-fit");
  weight_qe_2p2h = new weight_2p2h(directory_data+"/fit-qe-gaussian-noScaleDown-penalty02000-best-fit");
  if(neutrinoMode) weight_cv_and_var_RPA = new weightRPA(directory_data+"/outNievesRPAratio-nu12C-20GeV-20170202.root",isNX);
  else weight_cv_and_var_RPA = new weightRPA(directory_data+"/outNievesRPAratio-anu12C-20GeV-20170202.root",isNX);
  weight_cv_zexp = new weightZExp(directory_data+"/Z_Expansion_Reweight_v2126.root");
  if(doDIS_nCTEQ15) weight_cv_DIS = new weightDIS(weightDIS::knCTEQ15);
  else if(doDIS_AMU) weight_cv_DIS = new weightDIS(weightDIS::kAMU);
  else if(doDIS_nCTEQnu) weight_cv_DIS = new weightDIS(weightDIS::knCTEQ15nu);
  if(doDIS_nCTEQ15 && doDIS_AMU){
    cout << "You cannot specify two DIS model modifications. Please choose either AMU or nCTEQ15" << endl;
    exit(1);
  }
  weight_fsi_ccqenu = new weight_fsi();
  weight_fsi_ccqenu_cai = new weight_fsi_cai("");
  weight_MK = new weightMK(directory_data+"/output_ratio_genie_neut_for_MKmodel.root");
  weight_minerva_lowq2 = new weightLowQ2Pi();
  weight_minerva_q2qe = new weight_minervaq2qe(directory_data+"/MINERvA_DataMC_Q2QE.root");
  string tnamef = directory_data+"/PtRecoilReweight.root";
  TFile *myfile = new TFile(tnamef.c_str());
  weight_PtRecoil_signal =(TH2D*)myfile->Get("Signal_qelikenot_scaled");
  weight_PtRecoil_michel =(TH2D*)myfile->Get("Michel_qelikenot_scaled");
  weight_PtRecoil_blob =(TH2D*)myfile->Get("Blob_qelikenot_scaled");
  weight_PtRecoil_micblob =(TH2D*)myfile->Get("Micblob_qelikenot_scaled");
  cout << "ptrecoil hists" << weight_PtRecoil_signal << "\t" << weight_PtRecoil_michel <<"\t" << weight_PtRecoil_blob << "\t" << weight_PtRecoil_micblob << endl;
  string fname_q0q3w = directory_data+"/q0q3ProtonWeight.root";
  TFile *q0q3wFile = new TFile(fname_q0q3w.c_str());
  weight_qsqkf_sf = (TH2D*) q0q3wFile->Get("nuwroSF_mnvGENIEv2_qsq_kF_qelike_qe_oth_ratio");
  weight_qsqkf_lfg = (TH2D*) q0q3wFile->Get("nuwroLFG_mnvGENIEv2_qsq_kF_qelike_qe_oth_ratio");
  weight_q0q3kf_sf = (TH3D*) q0q3wFile->Get("nuwroSF_mnvGENIEv2_q0_q3_kF_qelike_qe_oth_ratio");
  weight_q0q3kf_lfg = (TH3D*) q0q3wFile->Get("nuwroLFG_mnvGENIEv2_q0_q3_kF_qelike_qe_oth_ratio");
  cout<<"Read in "<<weight_qsqkf_sf->GetName()<<endl;
  weight_nuclearscreening = new weightNuclearScreening(directory_data+"/reweight_nuclearScreen.root");


  char *ccqenubase = std::getenv("CCQENU_ANA");
  string hybridname = string(ccqenubase)+"/data/HybridCutEffSys.root";
  TFile *hybridFile = new TFile(hybridname.c_str());
  weight_hybridCut_eff = (TH1D*) hybridFile->Get("doublediff_proj");

  string MELEcorrname = directory_data+"/LEMECorrection.root";
  TFile *MELECorrFile = new TFile(MELEcorrname.c_str());
  weight_MELECorr = (TH3D*)MELECorrFile->Get("FluxFocusCorrection");
  //--------------------------------------------------------------
  // Initializing the reco efficiency normalization weights  
  // actual values filled inside updatePlaylistNorm() 
  //--------------------------------------------------------------
  c_normWgt_low = 1.0, c_normWgt_high = 1.0; 
  c_normWgtErr_low = 0.0, c_normWgtErr_high = 0.0; 
  
  //Target Mass uncertainty 
  target_mass_weights.push_back(0.986); //Uncertainty is 1.4% hence 1-0.014
  target_mass_weights.push_back(1.014); //Uncertainty is 1.4% hence 1+0.014  
  
  //------------------------------------------------------------------
  // Michel weights extracted for minerva1: 0.986196 & 1.0138 
  // Michel weights extracted for minerva13C: 0.986608 & 1.01339 
  //------------------------------------------------------------------
  if( neutrinoMode ){
    //Use neutrino weights for general constructor
    //Vector declared in header file
    michel_weights.push_back(0.986);
    michel_weights.push_back(1.013);
  } else{
    //For antineutrino, set weights to 0. at present 
    michel_weights.push_back(1.0);
    michel_weights.push_back(1.0);
  }
  
  // HadronReweight
  cout << "Setup MHDR" << endl;
  mnvHadronReweight = new MnvHadronReweight(); 
  cout << "Set HDXSec" << endl;
  mnvHadronReweight->useHDXSec(true);
  if(doNeutronCVRW) mnvHadronReweight->useReweightedNeutronCV();

  geoUtils = new GeoUtils(); 
}

CCQENuUtils::CCQENuUtils( bool use_mergedFiles, bool useFluxConstraint )  
{ 
  histos1D.clear();
  histos2D.clear();
  histos3D.clear();
  HDLMap.clear();
  ResponseMap.clear();

  GlobalParameters::Get().m_useFluxConstraint = useFluxConstraint; 
  GlobalParameters::Get().m_usePPFX1Flux = false; 
  use_merged_files = use_mergedFiles; 
  if( neutrinoMode ) { 
    incoming_pdg = 14;
     cout << "Initializing CCQENuUtils in Neutrino mode" << endl; 
   } 
  else { 
    incoming_pdg = -14;
    cout << "Initializing CCQENuUtils in Antineutrino mode" << endl; 
   }

   loaded_pot_mc = false;
   loaded_pot_data = false;
   myPlaylist = new std::string (Playlist::minervame1A);
   myAnalysis = new std::string (Analysis::ccqe);
   myProcessing = new std::string ("Inextinguishable");
   mnvNormalizer = new MnvNormalizer(*myProcessing, *myPlaylist);
   recoShifter = new MnvRecoShifter( !neutrinoMode, m_nUniverses );
   recoShifter2Uni = new MnvRecoShifter( !neutrinoMode, 2 );
   use_norm_wgt = true;
   use_genie_split = true;
   cutter = new CCQENuCuts();
   wgt_CV = 1.0;
   wgt_CV_truth = 1.0;
   vert_error_band_wgts = NULL;
   lat_error_band_wgts = NULL; 
   doGenieTuning = getenv("DOPIONTUNE")!=NULL?true:false; // This just means you do it, go look at .cxx for which of the parameters below are used!!
   doFullBubbleConstraint = getenv("DOFULLBUBBLETUNE")!=NULL? true:false;
   doRPA = getenv("DOCCQERPA")!=NULL?true:false;
   do2p2h = getenv("DO2P2HTUNE")!=NULL?true:false;
   doRPA_Nieves_Resonant = getenv("DORPARESNIEVES")!=NULL?true:false;
   doRPA_MINOS_Resonant = getenv("DORPARESMINOS")!=NULL?true:false;
   doZExp = getenv("DOZEXP")!=NULL? true:false;
   doDIS_nCTEQ15 = getenv("DONCTEQ")!=NULL?true:false;
   doDIS_nCTEQnu = getenv("DONCTEQNU")!=NULL?true:false;
   doDIS_AMU = getenv("AMU")!=NULL?true:false;
   doElasticFSIQE = getenv("DOELASTICFSIQE")!=NULL? true:false;
   doElasticFSINotQE = getenv("DOELASTICFSINOTQE")!=NULL? true:false;
   doAbsFSIRES = getenv("DOABSFSIRES")!=NULL? true:false;
   doMK = getenv("DOMINOOPION")!=NULL? true:false;
   doMINERVALowQ2 = getenv("DOMINERVALOWQ2")!=NULL? true:false;
   doMINERVAQ2QE = getenv("DOMINERVAQ2QE")!=NULL? true:false;
   doPtRecoilReweight = getenv("DOPTRECOILREWEIGHT")!=NULL? true:false;
   doQ2Kf_nuwroSF = getenv("DOQ2KFREWEIGHTSF")!=NULL? true: false;
   doQ2Kf_nuwroLFG = getenv("DOQ2KFREWEIGHTLFG")!=NULL? true: false;
   if( doQ2Kf_nuwroSF && doQ2Kf_nuwroLFG ) doQ2Kf_nuwroLFG = false;
   doNeutronCVRW = getenv("DONEUTRONCVRW")!=NULL?true:false;
   doNeutronCVRW2 = getenv("DONEUTRONCVRW2")!=NULL?true:false;
   doNuclearScreen = getenv("DONUCLEARSCREEN")!=NULL?true:false;
   doLESim = getenv("DOLESIM")!=NULL?true:false;
  
   fluxtype = FluxReweighter::gen2thin;
   m_runHighNu = false;

  cout << "My configuration for tunes is (pion,rpa,2p2h,resnieves,resminos)\tNonresPion=" << doGenieTuning <<"\tdoFullBubbleChamberConstraint=" << doFullBubbleConstraint<< "\tCCQERPA=" << doRPA << "\t2p2hTune=" << do2p2h << "\tResRPANieves" << doRPA_Nieves_Resonant << "\tdoRPA_MINOS_Resonant" << doRPA_MINOS_Resonant  << "\tdoZExp=" <<doZExp  << "\tdoMK=" << doMK << "\tdoElasticFSIQE=" << doElasticFSIQE<< "\tdoElasticFSINotQE=" << doElasticFSINotQE<< "\tdoAbsFSIRes="<<doAbsFSIRES <<"\tdoMINERvaLowQ2=" << doMINERVALowQ2 << "\tdoMINERVAQ2QE=" << doMINERVAQ2QE << "\tdoPtRecoilReweight" << doPtRecoilReweight << "\tdoDIS_nCTEQ15=" << doDIS_nCTEQ15 <<"\tdoDIS_nCTEQnu=" << doDIS_nCTEQnu << "\tdoQ2Kf_nuwroSF"<<doQ2Kf_nuwroSF<<"\t doQ2Kf_nuwroLFG"<<doQ2Kf_nuwroLFG<<"\tdoDIS_AMU="<<doDIS_AMU<<"\tdoNeutronRW="<<doNeutronCVRW << "\tdoNuclearScreen="<<doNuclearScreen<<"\tdoLESim="<<doLESim<< endl;

  frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
 
  char *mparalocation = std::getenv("MPARAMFILESROOT");
  string directory_data = string(mparalocation)+"/data/Reweight/";

  weight_cv_2p2h= new weight_2p2h(directory_data+"/fit-mec-2d-noScaleDown-penalty00300-best-fit");
  weight_np_2p2h = new weight_2p2h(directory_data+"/fit-mec-2d-np-only-noScaleDown-penalty02000-best-fit");
  weight_nn_2p2h = new weight_2p2h(directory_data+"/fit-mec-2d-nn-only-noScaleDown-penalty00300-best-fit");
  weight_qe_2p2h = new weight_2p2h(directory_data+"/fit-qe-gaussian-noScaleDown-penalty02000-best-fit");

  if(neutrinoMode) weight_cv_and_var_RPA = new weightRPA(directory_data+"/outNievesRPAratio-nu12C-20GeV-20170202.root",isNX);
  else weight_cv_and_var_RPA = new weightRPA(directory_data+"/outNievesRPAratio-anu12C-20GeV-20170202.root",isNX);
  weight_cv_zexp = new weightZExp(directory_data+"/Z_Expansion_Reweight_v2126.root");
  if(doDIS_nCTEQ15) weight_cv_DIS = new weightDIS(weightDIS::knCTEQ15);
  else if(doDIS_AMU) weight_cv_DIS = new weightDIS(weightDIS::kAMU);
  else if(doDIS_nCTEQnu) weight_cv_DIS = new weightDIS(weightDIS::knCTEQ15nu);
  if(doDIS_nCTEQ15 && doDIS_AMU){
    cout << "You cannot specify two DIS model modifications. Please choose either AMU or nCTEQ15" << endl;
    exit(1);
  }
  weight_fsi_ccqenu= new weight_fsi();
  weight_fsi_ccqenu_cai = new weight_fsi_cai("");
  weight_MK = new weightMK(directory_data+"/output_ratio_genie_neut_for_MKmodel.root");
  weight_minerva_lowq2 = new weightLowQ2Pi();
  weight_minerva_q2qe = new weight_minervaq2qe(directory_data+"/MINERvA_DataMC_Q2QE.root");
  string tnamef = directory_data+"/PtRecoilReweight.root";
  TFile *myfile = new TFile(tnamef.c_str());
  weight_PtRecoil_signal =(TH2D*)myfile->Get("Signal_qelikenot_scaled");
  weight_PtRecoil_michel =(TH2D*)myfile->Get("Michel_qelikenot_scaled");
  weight_PtRecoil_blob =(TH2D*)myfile->Get("Blob_qelikenot_scaled");
  weight_PtRecoil_micblob =(TH2D*)myfile->Get("Micblob_qelikenot_scaled");
  cout << "ptrecoil hists" << weight_PtRecoil_signal << "\t" << weight_PtRecoil_michel <<"\t" << weight_PtRecoil_blob << "\t" << weight_PtRecoil_micblob << endl;
  string fname_q0q3w = directory_data+"/q0q3ProtonWeight.root";
  TFile *q0q3wFile = new TFile(fname_q0q3w.c_str());
  weight_qsqkf_sf = (TH2D*) q0q3wFile->Get("nuwroSF_mnvGENIEv2_qsq_kF_qelike_qe_oth_ratio");
  weight_qsqkf_lfg = (TH2D*) q0q3wFile->Get("nuwroLFG_mnvGENIEv2_qsq_kF_qelike_qe_oth_ratio");
  weight_q0q3kf_sf = (TH3D*) q0q3wFile->Get("nuwroSF_mnvGENIEv2_q0_q3_kF_qelike_qe_oth_ratio");
  weight_q0q3kf_lfg = (TH3D*) q0q3wFile->Get("nuwroLFG_mnvGENIEv2_q0_q3_kF_qelike_qe_oth_ratio");
  cout<<"Read in "<<weight_qsqkf_sf->GetName()<<endl;
  weight_nuclearscreening = new weightNuclearScreening(directory_data+"/reweight_nuclearScreen.root");

  char *ccqenubase = std::getenv("CCQENU_ANA");
  string hybridname = string(ccqenubase)+"/data/HybridCutEffSys.root";
  TFile *hybridFile = new TFile(hybridname.c_str());
  weight_hybridCut_eff = (TH1D*) hybridFile->Get("doublediff_proj");

  string MELEcorrname = directory_data+"/LEMECorrection.root";
  TFile *MELECorrFile = new TFile(MELEcorrname.c_str());
  weight_MELECorr = (TH3D*)MELECorrFile->Get("FluxFocusCorrection");
   //--------------------------------------------------------------
   // Initializing the reco efficiency normalization weights  
   // actual values filled inside updatePlaylistNorm() 
   //--------------------------------------------------------------
   c_normWgt_low = 1.0, c_normWgt_high = 1.0; 
   // ... and the errors on the weights 
   c_normWgtErr_low = 0.0, c_normWgtErr_high = 0.0; 

   //Target Mass uncertainty 
   target_mass_weights.push_back(0.986); //Uncertainty is 1.4% hence 1-0.014
   target_mass_weights.push_back(1.014); //Uncertainty is 1.4% hence 1+0.014  

   //-------------------------------------------------------------------
   // Michel weights extracted for minerva1: 0.986196 & 1.0138 
   // Michel weights extracted for minerva13C: 0.986608 & 1.01339 
   //-------------------------------------------------------------------
   if( neutrinoMode ){
     //Use neutrino weights for general constructor
     //Vector declared in header file
     michel_weights.push_back(0.986);
     michel_weights.push_back(1.013);
   } else{
     //For antineutrino, set weights to 0. at present 
     michel_weights.push_back(1.0);
     michel_weights.push_back(1.0);
   }

   // HadronReweight
   cout << "Setup MHRW" << endl;
   mnvHadronReweight = new MnvHadronReweight(); 
   cout << "Set HDXSec" << endl;
   mnvHadronReweight->useHDXSec(true);
   if(doNeutronCVRW) mnvHadronReweight->useReweightedNeutronCV();

   geoUtils = new GeoUtils(); 
 }

 //--Destructor
 CCQENuUtils::~CCQENuUtils()
 {
   if( mnvNormalizer) delete mnvNormalizer;
   if( cutter ) delete cutter;
   if( recoShifter ) delete recoShifter;
   if( recoShifter2Uni ) delete recoShifter2Uni;
   if( myPlaylist ) delete myPlaylist; 
   // HadronReweight
   if( mnvHadronReweight ) delete mnvHadronReweight;
   
   //Compute Utils
   if( geoUtils ) delete geoUtils;

   histos1D.clear();
   histos2D.clear();
   histos3D.clear();
   HDLMap.clear();
   ResponseMap.clear();
 }

 CCQENuUtils& CCQENuUtils::Get(){
   static CCQENuUtils singleton;
   return singleton;
 }

 //=========================================================
 // Build a Tree of DATA entries from the available file bank
 // If "partial_sample" is true, then load the Tree with only 
 // events from the selected partial list of files
 //=========================================================
 TChain* CCQENuUtils::getDataTree( string name, int files_to_read, int first_file ){

   TChain* chain = new TChain( "chain" );
   TChain* tree  = new TChain( name.c_str() );

   if(use_merged_files) get_data_files_merged( chain ) ;
   else{
     get_data_files( chain, *myPlaylist );
     cout << "Getting files from " << *myPlaylist << endl;
   }

   //Disable MC Truth variables in Data
   chain->SetBranchStatus("mc_*",kFALSE);
   chain->SetBranchStatus("truth_*",kFALSE);

   int nfiles = 0;

   if( files_to_read > 0 ) {
     TObjArray *fileElements=chain->GetListOfFiles();
     TIter next(fileElements);
     TChainElement *chEl=0;
     int count = 1;
     while (( chEl=(TChainElement*)next() ) && count <= first_file + files_to_read ) {
       if( count >= first_file ) {
	 tree->Add(chEl->GetTitle());
	 nfiles++;
       }
       count++;
     }
   }
   else {
     TObjArray *fileElements=chain->GetListOfFiles();
     TIter next(fileElements);
     TChainElement *chEl=0;
     while (( chEl=(TChainElement*)next() )) {
       tree->Add(chEl->GetTitle());
       nfiles++;
     }
   }

   cout << "Loaded " << nfiles << " DATA files from TTree : " << name << endl;

   if( name != "Meta" && !loaded_pot_data ){
     cout<<"Trying to find DATA POT"<<endl;
     TChain *meta = getDataTree( "Meta", files_to_read, first_file );
     setPOTData( meta );
     delete meta;
   }

   delete chain;

   return tree;
 }

 //=========================================================
 // Build a TChain of MC files
 // @name = 
 //=========================================================
 TChain* CCQENuUtils::getMCTree( string name, int files_to_read )
 {
   TChain* chain  = new TChain( "chain" );
   TChain* tree   = new TChain( name.c_str() );

   //HadronReweight
   //   const char* cache_filename = Form("%s/ana_common/data/", getenv("CCQENUROOT") );

   //HadronReweight 2.0
   //std::string projectname = "HadronReweight-tracker-";
   std::string myplaylist = *myPlaylist;
   //   projectname += myplaylist;
   //const char* project_name = projectname.c_str(); 

   //mnvHadronReweight->setBasicFiducial();
   cout << "Set MHRW readoutVolume" << endl;
   mnvHadronReweight->setReadoutVolume("Tracker");
   cout << "Set MHRW useDefaultPartilces" << endl;
   mnvHadronReweight->useDefaultParticles();
   

   if( name=="Truth" )
   {
     if(use_merged_files) get_truth_files_merged( chain ) ;
     else{
       get_truth_files( chain, *myPlaylist );
       cout << "Getting TRUTH files from " << *myPlaylist << endl;
     }
   }
   else if( name=="CCQENu" || name=="Meta")
   {
     if(use_merged_files) get_mc_files_merged( chain ) ;
     else{
       get_mc_files( chain, *myPlaylist );
       cout << "Getting MC files from " << *myPlaylist << endl;
     }
   }
   else
   {
     Error("CCQENuUtils::getMCTree",Form("Did not find TTree with name: %s",name.c_str()));
   }

   int nfiles = 0;
   if( files_to_read > 0 ) {
     TObjArray *fileElements=chain->GetListOfFiles();
     TIter next(fileElements);
     TChainElement *chEl=0;
     int count = 1;
     while (( chEl=(TChainElement*)next() ) && count <= files_to_read ) {
       if( count >= 1 ) {
	 tree->Add(chEl->GetTitle());
	 nfiles++;
       }
       count++;
     }
   }
   else {
     TObjArray *fileElements=chain->GetListOfFiles();
     TIter next(fileElements);
     TChainElement *chEl=0;
     while (( chEl=(TChainElement*)next() )) {
       tree->Add(chEl->GetTitle());
       nfiles++;
     }
   }

   cout << "Loaded " << nfiles << " MC files from TTree : " << name << endl;
   // HadronReweight
   if (name == "Truth"){
     cout << "skip" << endl;
   }
   else if (name == "CCQENu"){
     //mnvHadronReweight->setDataTree(tree);
     cout << "skip" << endl;
   }
   if( name != "Meta" && !loaded_pot_mc ){
     cout<<"Trying to find MC POT"<<endl;
     TChain *meta = getMCTree( "Meta", files_to_read );
     setPOTMC( meta );
     delete meta;
   }

   delete chain;
   return tree;
 }

void CCQENuUtils::setmnvHadronReweightTruthTree(TChain *tree){
  cout << "Set MHRW truth tree" << endl;
  mnvHadronReweight->setTruthTree(tree);
  //  const char* cache_filename = Form("%s/ana_common/data/", getenv("CCQENUROOT") );
  std::string projectname = "HadronReweight-tracker-";
  std::string myplaylist = *myPlaylist;
  projectname += myplaylist;
  //  const char* project_name = projectname.c_str(); 
  //if(!mnvHadronReweight->tryLoadingFromFile(cache_filename,project_name) ){
  //  cout << "IN HERE" << endl;
  //  mnvHadronReweight->getRenormFactors(cache_filename,project_name, tree);
  //  cout << "Got norm" << endl;
  //}
  cout << "Set MHRW playlist to "<< myplaylist << endl;
 mnvHadronReweight->setPlaylist(myplaylist);
  cout << "Set MHRW truthKineRenomr" << endl;
  mnvHadronReweight->getTruthKineRenorm();
}

void CCQENuUtils::setmnvHadronReweightDataTree(TChain *tree){
  cout << "Set MHRW data tree" << endl;
  mnvHadronReweight->setDataTree(tree);
  //const char* cache_filename = Form("%s/ana_common/data/", getenv("CCQENUROOT") );
  //std::string projectname = "HadronReweight-tracker-";
  std::string myplaylist = *myPlaylist;
  //projectname += myplaylist;
  //const char* project_name = projectname.c_str(); 
  //if(!mnvHadronReweight->tryLoadingFromFile(cache_filename,project_name) ){
  //  cout << "IN HERE" << endl;
  //  mnvHadronReweight->getRenormFactors(cache_filename,project_name, tree);
  //  cout << "Got norm" << endl;
  //}
  cout << "Set MHRW playlist " << myplaylist << endl;
 mnvHadronReweight->setPlaylist(myplaylist);
  cout << "Set MHRW truthkinerenomr" << endl;
  mnvHadronReweight->getTruthKineRenorm();
}


 double CCQENuUtils::getPOTData(){

   if( loaded_pot_data ) return global_pot_data;
   else{
     cout << "You have not loaded a Data Tree!  use getMCTree()" << endl;
     return 0;
   }
 }

 void CCQENuUtils::setPOTData( TChain *data ){

   Int_t Ndata  = data->GetEntries();
   TObjArray* files = data->GetListOfFiles();

   TIter next(files);
   //-------------------------------------------------
   // For data, loop over the AnaDST files and sum
   // the POT_Used variable in the Meta Tree
   // There is one entry in this tree per file which
   // is written during the finalize routine of AnaDST
   //-------------------------------------------------
   double pot_data = 0; 
   double total_pot_data = 0;
   TBranch *b_pot_data; 
   data->SetBranchAddress( "POT_Used", &pot_data, &b_pot_data );
   for( Int_t i=0; i<Ndata; i++ ){
     data->GetEntry(i);
     total_pot_data += pot_data; 
   }
   loaded_pot_data = true;
   global_pot_data = total_pot_data;
   cout << "DATA POT = " << total_pot_data << endl;
 }

 double CCQENuUtils::getPOTMC( bool single_nu_mc ){

   if( loaded_pot_mc ) return global_used_pot_mc;
   else{
     cout << "You have not loaded a MC Tree!  use getMCTree()" << endl;
     return 0;
   }
 }

 double CCQENuUtils::GetPOTWeight(){
  
   if( loaded_pot_mc ){
     return global_used_pot_mc/global_total_pot_mc;
   }
   else{
     cout << "You have not loaded a MC Tree!  use getMCTree()" << endl;
     return 0;
   }
 }

 std::vector< std::string > CCQENuUtils::split_line( std::string line, const char* split_var )
 {
     std::vector< std::string > col;
     std::string str = "";

     for(unsigned int i = 0; i < line.size(); i++) {
       std::string s(1,line[i]);
       if( s.find(split_var) != std::string::npos ) { col.push_back( str ); str.clear(); }
       else {
	 str += s;
	 if( i == line.size()-1 ) col.push_back( str );
       }
     }

     return col;
 }

 void CCQENuUtils::setPOTMC( TChain *mc ){

   Int_t Nmc  = mc->GetEntries();
   TObjArray* files = mc->GetListOfFiles();

   TIter next(files);

   //----------------------------------------------------------------------------------------
   // Pre-EROICA we count POT by: No. of subruns * POT per MC file 
   // EROICA onwards we count POT by: sum over the spills in the simulation POT per file  
   // (EROICA has overlay, handles spill-by-spill intensity correctly) 
   //----------------------------------------------------------------------------------------

   double used_pot_mc = 0;
   double total_pot_mc = 0;

   double final_used_pot_mc = 0;
   double final_total_pot_mc = 0;

   TBranch *b_used_pot_mc;
   TBranch *b_total_pot_mc;

   mc->SetBranchAddress( "POT_Used", &used_pot_mc, &b_used_pot_mc );
   mc->SetBranchAddress( "POT_Total", &total_pot_mc, &b_total_pot_mc );
   for( Int_t i=0; i<Nmc; i++ ){
     mc->GetEntry(i);
     final_total_pot_mc += total_pot_mc;
     final_used_pot_mc += used_pot_mc;
     cout << "MC File " << i  << "\t" << mc->GetFile()->GetName()<< " : POT in this file: "<< " Total: " << total_pot_mc << ", Used: " << used_pot_mc << endl;
   }

   loaded_pot_mc = true;
   global_total_pot_mc = final_total_pot_mc;
   global_used_pot_mc = final_used_pot_mc;
   cout << "MC (Used) POT = " << global_used_pot_mc << endl;
   cout << "MC (Total) POT = " << global_total_pot_mc << endl;
 }

void CCQENuUtils::getPOT( double& total_pot_data, double& total_pot_mc, bool single_nu_mc ){
  
  total_pot_data = getPOTData();
  total_pot_mc   = getPOTMC( single_nu_mc );
  
  cout << "DATA pot = " << total_pot_data << endl;
  cout << "MC pot   = " << total_pot_mc << endl;
  
}

void CCQENuUtils::writePOT( TFile *f ){
  
  double data = getPOTData();
  double mc   = getPOTMC();
  
  TVector2 *pot = new TVector2( data, mc );
   f->WriteTObject( pot, "pot" );
   
 }

void CCQENuUtils::SetHyperDim(HyperDimLinearizer *mydim){
  m_hyperDim = mydim;
}
HyperDimLinearizer* CCQENuUtils::GetHyperDim(){
  return m_hyperDim;
}

void CCQENuUtils::setPlaylist(string playlist){
  //  if(playlist.find("minerva13C")!=std::string::npos) playlist="minerva13C";//I call the special eroica 2p2h 13C_2p2h, but needs to be 13C.
  *myPlaylist = playlist;
}

void CCQENuUtils::setAnalysisType(kAnalysis val){
  cout << "My initial setting = " << GlobalParameters::Get().m_analysisType << endl;
  GlobalParameters::Get().m_analysisType = val;
  cout << "My new setting = " << GlobalParameters::Get().m_analysisType << endl;
}

FluxReweighter::EFluxVersion CCQENuUtils::getFluxType(){
  return fluxtype;
}

void CCQENuUtils::setFluxType(FluxReweighter::EFluxVersion myflux){
  fluxtype = myflux;
}

void CCQENuUtils::setCorrelatedSystematicsCheck(bool check_correlation){
  cout << "I'm setting m_check_correlation = " << check_correlation << endl;
  m_check_correlation = check_correlation;
}


void CCQENuUtils::setRunHighNu(bool runHighNu, int fluxtype){
  m_runHighNu = runHighNu;
  if(runHighNu){
    if(fluxtype == 1) setFluxType(FluxReweighter::highNu);
    else if(fluxtype == 2) setFluxType(FluxReweighter::lowNu);
    else if(fluxtype == 3) setFluxType(FluxReweighter::comboPPFXHighNu);
    else if(fluxtype == 4) setFluxType(FluxReweighter::ppfxDebug);
    else if(fluxtype == 5) setFluxType(FluxReweighter::gen2thin);
  }
  cout << "I am running HighNu running mode. Correlated universes should be turned on" << endl;
}


void CCQENuUtils::setFluxReweighterPlaylist(){
  if(GlobalParameters::Get().m_useFluxConstraint) cout << "Using flux constraint" << endl;
  else cout << "NOT using flux constraint" << endl;
  string myplaylist = *myPlaylist;
  cout << "I'm running frw with " << myplaylist << " and flux type " << fluxtype << endl;
  if(myplaylist.find("me")!=string::npos){//I found a medium energy list
    if(myplaylist.find("1A")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("1B")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1B,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("1C")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1C,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("1D")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1D,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("1E")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1E,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("1F")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1F,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("1G")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1G,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("1L")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1L,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("1M")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1M,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("1N")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1N,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("1O")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1O,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("1P")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame1P,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("5A")!=string::npos){
    frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame5A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if(myplaylist.find("6A")!=string::npos){
    frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame6A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }   
    else if(myplaylist.find("6B")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame6A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }   
    else if(myplaylist.find("6C")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame6A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    } 
    else if(myplaylist.find("6D")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame6A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    } 
    else if(myplaylist.find("6E")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame6A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    } 
    else if(myplaylist.find("6F")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame6A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    } 
    else if(myplaylist.find("6G")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame6A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    } 

    else if(myplaylist.find("6H")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame6A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    } 

    else if(myplaylist.find("6I")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame6A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    } 

    else if(myplaylist.find("6J")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minervame6A,fluxtype, FluxReweighter::g4numiv6,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    } 
    else cout << "Playlist not found" << endl;
  }
  else{//
    if(myplaylist.find("13")!=string::npos){//use 13
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minerva13,fluxtype, FluxReweighter::g4numiv5,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if (myplaylist.find("7")!=string::npos){//use 1
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minerva1,fluxtype, FluxReweighter::g4numiv5,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv7
    }
    else if (myplaylist.find("9")!=string::npos){//use 1
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minerva1,fluxtype, FluxReweighter::g4numiv5,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if (myplaylist.find("1")!=string::npos){//use 1
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minerva1,fluxtype, FluxReweighter::g4numiv5,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else if (myplaylist.find("5")!=string::npos){
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minerva5,fluxtype, FluxReweighter::g4numiv5,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
    else{//default to minerva13
      cout << "This is an LE processing? Playlist not recognized. Defaulting to minerva13" << endl;
      frw = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minerva13,fluxtype, FluxReweighter::g4numiv5,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv
    }
  }//end else
  frw_leme = new FluxReweighter(incoming_pdg,GlobalParameters::Get().m_useFluxConstraint,FluxReweighter::minerva13,fluxtype, FluxReweighter::g4numiv5,m_nFluxUniverses);//new new variables for flux type (gen2thin) and g4numiv

  ME_Flux = frw->GetFluxReweighted(incoming_pdg);
  LE_Flux = frw_leme->GetFluxReweighted(incoming_pdg);
    
}

MnvH1D* CCQENuUtils::getReweightedFluxHist(){
  return frw->GetFluxReweighted(incoming_pdg);
}
MnvH1D* CCQENuUtils::getUnweightedFluxHist(){
  return frw->GetFluxGenerated(incoming_pdg);
}

void CCQENuUtils::CheckAndFixFluxErrorBand(MnvH2D* h){
  return frw->CheckAndFixFluxErrorBand(h);
}

FluxReweighter* CCQENuUtils::getFluxReweighter(){
  return frw;
}

MnvH1D* CCQENuUtils::getIntegratedFluxReweighted(int nuPDG, MnvH1D* temp_hist,double min_energy,double max_energy, bool use_muon_correlation){
  return frw->GetIntegratedFluxReweighted(nuPDG,temp_hist,min_energy,max_energy,use_muon_correlation);
}

double CCQENuUtils::GetLEToMEReweight(double enu){
  
  double MEval = ME_Flux->GetBinContent(ME_Flux->FindBin(enu));
  double LEval = LE_Flux->GetBinContent(LE_Flux->FindBin(enu));
  if(MEval==0){
    cout << "MEVal==0 returning 0" << endl;
    return 0;
  }
  return LEval/MEval;


}



 //============================================================================
 // BookHistos
 //===========================================================================
 void CCQENuUtils::bookHistos( MnvH1D** h, string var_name, string title, int nbins, double min, double max ){

   if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion && GlobalParameters::Get().m_analysisType != kIMD){
     for( unsigned int i = 0; i < nHistos; ++i )
       h[i] = new MnvH1D( ( var_name + '_' + names[i] ). c_str(),title.c_str(),
			  nbins, min, max );
   }
   else if( GlobalParameters::Get().m_analysisType == k2DPion){
     for( unsigned int i = 0; i < nHistosPion; ++i )
       h[i] = new MnvH1D( ( var_name + '_' + namesPion[i] ). c_str(),title.c_str(),
			  nbins, min, max );
   }
   else{
     for( unsigned int i = 0; i < nHistosInc; ++i )
       h[i] = new MnvH1D( ( var_name + '_' + namesInc[i] ). c_str(),title.c_str(),
			  nbins, min, max );
   }
    histos1D[var_name] = h;
 }

 void CCQENuUtils::bookHistos( MnvH1D** h, string var_name, string title, axis_binning xbins ){

   if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion && GlobalParameters::Get().m_analysisType != kIMD) {
     for( unsigned int i = 0; i < nHistos; ++i )
       h[i] = new  MnvH1D( ( var_name + '_' + names[i] ).c_str(), title.c_str(),
			   xbins.nbins, &( xbins.bin_edges[0] ), xbins.default_width );
   }
   else if( GlobalParameters::Get().m_analysisType == k2DPion){
     for( unsigned int i = 0; i < nHistosPion; ++i )
       h[i] = new  MnvH1D( ( var_name + '_' + namesPion[i] ).c_str(), title.c_str(),
			   xbins.nbins, &( xbins.bin_edges[0] ), xbins.default_width );
   }
   else{
     for( unsigned int i = 0; i < nHistosInc; ++i )
       h[i] = new  MnvH1D( ( var_name + '_' + namesInc[i] ).c_str(), title.c_str(),
			   xbins.nbins, &( xbins.bin_edges[0] ), xbins.default_width );
   }
    histos1D[var_name] = h;
 }
 void CCQENuUtils::bookHistosByPID( MnvH1D** h, string var_name, string title, int nbins, double min, double max ){

   for( unsigned int i = 0; i < nHistosPID; ++i )
     h[i] = new MnvH1D( ( var_name + '_' + namesPID[i] ). c_str(),title.c_str(),
			  nbins, min, max );

 }

 void CCQENuUtils::bookHistosByPID( MnvH1D** h, string var_name, string title, axis_binning xbins ){

   for( unsigned int i = 0; i < nHistosPID; ++i )
     h[i] = new  MnvH1D( ( var_name + '_' + namesPID[i] ).c_str(), title.c_str(),
			   xbins.nbins, &( xbins.bin_edges[0] ), xbins.default_width );

    histos1D[var_name] = h;
 }

 void CCQENuUtils::bookHistos( MnvH2D** h, string var_name, string title, int xnbins, double xmin, double xmax, int ynbins, double ymin, double ymax ){
   if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion && GlobalParameters::Get().m_analysisType != kIMD ){
     for( unsigned int i = 0; i < nHistos; ++i )
       h[i] = new MnvH2D( ( var_name + '_' + names[i] ). c_str(),title.c_str(),
			  xnbins, xmin, xmax, ynbins, ymin, ymax );
   }
   else if(GlobalParameters::Get().m_analysisType == k2DPion){
     for( unsigned int i = 0; i < nHistosPion; ++i )
       h[i] = new MnvH2D( ( var_name + '_' + namesPion[i] ). c_str(),title.c_str(),
			  xnbins, xmin, xmax, ynbins, ymin, ymax );
   }
   else{
     for( unsigned int i = 0; i < nHistosInc; ++i )
       h[i] = new MnvH2D( ( var_name + '_' + namesInc[i] ). c_str(),title.c_str(),
			  xnbins, xmin, xmax, ynbins, ymin, ymax );
   }

    histos2D[var_name] = h;
 }

 void CCQENuUtils::bookHistosByPID( MnvH2D** h,string var_name,string title,axis_binning xbins, axis_binning ybins ){
   Double_t xbinsarray[xbins.nbins];
   for( unsigned int i = 0; i <= xbins.nbins; i++ )
     xbinsarray[i] = xbins.bin_edges[i];
   Double_t ybinsarray[ybins.nbins];
   for( unsigned int i = 0; i <= ybins.nbins; i++ )
     ybinsarray[i] = ybins.bin_edges[i];

   for( unsigned int i = 0; i < nHistosPID; i++ )
     h[i] = new MnvH2D((var_name+Form("_%s",namesPID[i].c_str())).c_str(),title.c_str(),xbins.nbins,xbinsarray,ybins.nbins,ybinsarray);

    histos2D[var_name] = h;
 }

 void CCQENuUtils::bookHistosByPID( MnvH2D** h, string var_name, string title, int xnbins, double xmin, double xmax, int ynbins, double ymin, double ymax ){

   for( unsigned int i = 0; i < nHistosPID; ++i )
     h[i] = new MnvH2D( ( var_name + '_' + namesPID[i] ). c_str(),title.c_str(),
			  xnbins, xmin, xmax, ynbins, ymin, ymax );

    histos2D[var_name] = h;
 }

 void CCQENuUtils::bookHistos( MnvH2D** h,string var_name,string title,axis_binning xbins, axis_binning ybins ){
   Double_t xbinsarray[xbins.nbins];
   for( unsigned int i = 0; i <= xbins.nbins; i++ )
     xbinsarray[i] = xbins.bin_edges[i];
   Double_t ybinsarray[ybins.nbins];
   for( unsigned int i = 0; i <= ybins.nbins; i++ )
     ybinsarray[i] = ybins.bin_edges[i];

   if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion && GlobalParameters::Get().m_analysisType != kIMD){
     for( unsigned int i = 0; i < nHistos; i++ )
       h[i] = new MnvH2D((var_name+Form("_%s",names[i].c_str())).c_str(),title.c_str(),xbins.nbins,xbinsarray,ybins.nbins,ybinsarray);
   }
   else if(GlobalParameters::Get().m_analysisType == k2DPion){
     for( unsigned int i = 0; i < nHistosPion; i++ )
       h[i] = new MnvH2D((var_name+Form("_%s",namesPion[i].c_str())).c_str(),title.c_str(),xbins.nbins,xbinsarray,ybins.nbins,ybinsarray);
   }
   else{
     for( unsigned int i = 0; i < nHistosInc; i++ )
       h[i] = new MnvH2D((var_name+Form("_%s",namesInc[i].c_str())).c_str(),title.c_str(),xbins.nbins,xbinsarray,ybins.nbins,ybinsarray);
   }

    histos2D[var_name] = h;
 }

 void CCQENuUtils::bookHistos( MnvH3D** h, string var_name, string title, int xnbins, double xmin, double xmax, int ynbins, double ymin, double ymax, int znbins, double zmin, double zmax ){

   for( unsigned int i = 0; i < nHistos; ++i )
     h[i] = new MnvH3D( ( var_name + '_' + names[i] ). c_str(),title.c_str(),
			  xnbins, xmin, xmax, ynbins, ymin, ymax, znbins, zmin, zmax );

    histos3D[var_name] = h;
 }

 void CCQENuUtils::bookHistos( MnvH3D** h,string var_name,string title, axis_binning xbins, axis_binning ybins, axis_binning zbins ){
   Double_t xbinsarray[xbins.nbins];
   for( unsigned int i = 0; i <= xbins.nbins; i++ )
     xbinsarray[i] = xbins.bin_edges[i];
   Double_t ybinsarray[ybins.nbins];
   for( unsigned int i = 0; i <= ybins.nbins; i++ )
     ybinsarray[i] = ybins.bin_edges[i];
   Double_t zbinsarray[zbins.nbins];
   for( unsigned int i = 0; i <= zbins.nbins; i++ )
     zbinsarray[i] = zbins.bin_edges[i];

   for( unsigned int i = 0; i < nHistos; i++ )
     h[i] = new MnvH3D((var_name+Form("_%s",names[i].c_str())).c_str(),title.c_str(),xbins.nbins,xbinsarray,ybins.nbins,ybinsarray, zbins.nbins,zbinsarray);

    histos3D[var_name] = h;
 }
 void CCQENuUtils::bookDataHisto( MnvH2D** h,string var_name,string title,axis_binning xbins, axis_binning ybins ){
   Double_t xbinsarray[xbins.nbins];
   for( unsigned int i = 0; i <= xbins.nbins; i++ )
     xbinsarray[i] = xbins.bin_edges[i];
   Double_t ybinsarray[ybins.nbins];
   for( unsigned int i = 0; i <= ybins.nbins; i++ )
     ybinsarray[i] = ybins.bin_edges[i];

   if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion && GlobalParameters::Get().m_analysisType != kIMD){
     h[kData] = new MnvH2D((var_name+"_data").c_str(),title.c_str(),xbins.nbins,xbinsarray,ybins.nbins,ybinsarray);
   }
   else if(GlobalParameters::Get().m_analysisType == k2DPion){
     h[kPionData] = new MnvH2D((var_name+"_data").c_str(),title.c_str(),xbins.nbins,xbinsarray,ybins.nbins,ybinsarray);
   }
   else {
     h[kIncData] = new MnvH2D((var_name+"_data").c_str(),title.c_str(),xbins.nbins,xbinsarray,ybins.nbins,ybinsarray);
   }

    histos2D[var_name] = h;
 }

void CCQENuUtils::bookHistos( TFile* file, TH1D** h, string var_name ){

  if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive  && GlobalParameters::Get().m_analysisType != k2DPion && GlobalParameters::Get().m_analysisType != kIMD){
    for( unsigned int i = 0; i < nHistos; i++ ){
      h[i] = (TH1D*)file->Get( ( var_name + '_' + names[i] ).c_str() );
    }
  }
  else if(GlobalParameters::Get().m_analysisType == k2DPion){
    for( unsigned int i = 0; i < nHistosPion; i++ ){
      h[i] = (TH1D*)file->Get( ( var_name + '_' + namesPion[i] ).c_str() );
    }
  }
  else{
    for( unsigned int i = 0; i < nHistosInc; i++ ){
      h[i] = (TH1D*)file->Get( ( var_name + '_' + namesInc[i] ).c_str() );
    }
  }
}



void CCQENuUtils::bookHistos( TFile* file, MnvH1D** h, string var_name ){

  if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion && GlobalParameters::Get().m_analysisType != kIMD){
    for( unsigned int i = 0; i < nHistos; i++ ){
      h[i] = (MnvH1D*)file->Get( ( var_name + '_' + names[i] ).c_str() );
    }
  }
  else if(GlobalParameters::Get().m_analysisType == k2DPion){
    for( unsigned int i = 0; i < nHistosPion; i++ ){
      h[i] = (MnvH1D*)file->Get( ( var_name + '_' + namesPion[i] ).c_str() );
    }
  }
  else{
    for( unsigned int i = 0; i < nHistosInc; i++ ){
      h[i] = (MnvH1D*)file->Get( ( var_name + '_' + namesInc[i] ).c_str() );
    }
  }
}

void CCQENuUtils::bookHistos( TFile* file, TH2D** h, string var_name ){
  if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion && GlobalParameters::Get().m_analysisType != kIMD){
    for( unsigned int i = 0; i < nHistos; i++ ){
      h[i] = (TH2D*)file->Get( ( var_name + '_' + names[i] ).c_str() );
    }
  }
  else if(GlobalParameters::Get().m_analysisType == k2DPion){
    for( unsigned int i = 0; i < nHistosPion; i++ ){
      h[i] = (TH2D*)file->Get( ( var_name + '_' + namesPion[i] ).c_str() );
    }

  }
  else{
    for( unsigned int i = 0; i < nHistosInc; i++ ){
      h[i] = (TH2D*)file->Get( ( var_name + '_' + namesInc[i] ).c_str() );
    }
  }
}


void CCQENuUtils::bookHistos( TFile* file, MnvH2D** h, string var_name ){
  if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion && GlobalParameters::Get().m_analysisType != kIMD){
    for( unsigned int i = 0; i < nHistos; i++ ){
      h[i] = (MnvH2D*)file->Get( ( var_name + '_' + names[i] ).c_str() );
    }
  }
  else if(GlobalParameters::Get().m_analysisType == k2DPion){
    for( unsigned int i = 0; i < nHistosPion; i++ ){
      h[i] = (MnvH2D*)file->Get( ( var_name + '_' + namesPion[i] ).c_str() );
    }
  }
  else{
    for( unsigned int i = 0; i < nHistosInc; i++ ){
      cout << i << "\t" << ( var_name + '_' + namesInc[i] ).c_str() << endl;
      h[i] = (MnvH2D*)file->Get( ( var_name + '_' + namesInc[i] ).c_str() );
    }

  }
}




 //==============================================================
 // Setup Response
 //==============================================================

 void CCQENuUtils::setupResponse( MinervaUnfold::MnvResponse*& response, string var_name, string title, axis_binning x_reco, axis_binning y_reco, axis_binning x_truth, axis_binning y_truth ){
   if(GlobalParameters::Get().m_analysisType== kInclusive || GlobalParameters::Get().m_analysisType == k3DInclusive ||GlobalParameters::Get().m_analysisType == kIMD  ){
     response = new MinervaUnfold::MnvResponse((var_name+"_qelike" ).c_str(), title.c_str(), x_reco, y_reco, x_truth, y_truth );
   }
   else if(GlobalParameters::Get().m_analysisType== kNeutron)
   {
     response = new MinervaUnfold::MnvResponse((var_name+"_qelike_qe_h" ).c_str(), title.c_str(), x_reco, y_reco, x_truth, y_truth );
   }
   else if(GlobalParameters::Get().m_analysisType== k2DPion){
     response = new MinervaUnfold::MnvResponse((var_name+"_single_charged_pion" ).c_str(), title.c_str(), x_reco, y_reco, x_truth, y_truth );

   }
   else{//All QELike
     response = new MinervaUnfold::MnvResponse((var_name+"_qelike" ).c_str(), title.c_str(), x_reco, y_reco, x_truth, y_truth );

   }
   cout << response << endl;
 }

 //====================================================================================
 // Fill Histos
 //====================================================================================


template<class T, class H>
void CCQENuUtils::fillQELikeHist(H** h, double var_x, double var_y, double var_z, T* event, double w){

  FillSingleHistoND(h[kMC], var_x, var_y, var_z, w );
  
  if( cutter->passTrueCCQE( event )  )  FillSingleHistoND(h[kQE], var_x, var_y, var_z, w );
  else                                  FillSingleHistoND(h[kQENot], var_x, var_y, var_z, w );
  
  //GENIE Categories
  if( cutter->passTrueMEC( event ) )    FillSingleHistoND(h[k2p2h],var_x, var_y, var_z, w );
  if( cutter->passTrueCCRES( event ) )  FillSingleHistoND(h[kRES], var_x, var_y, var_z, w );
  if( cutter->passTrueCCDIS( event ) )  FillSingleHistoND(h[kDIS], var_x, var_y, var_z, w );
  if( !cutter->passTrueCCQE( event ) && !cutter->passTrueCCRES( event ) && !cutter->passTrueCCDIS( event ) && !cutter->passTrueMEC( event ) )
    FillSingleHistoND(h[kOTH], var_x, var_y, var_z, w);
  // End GENIE Categories

  //QELike or not
  if( cutter->passTrueCCQELike( event ) ) FillSingleHistoND(h[kQELike], var_x, var_y, var_z, w );
  else                                    FillSingleHistoND(h[kQELikeNot], var_x, var_y, var_z, w );
  //End QELike or not

  //QELike with GENIE sub categories
  if( cutter->passTrueCCQELike( event ) && cutter->passTrueCCQE( event )  ){ 
    FillSingleHistoND(h[kQELike_QE], var_x, var_y, var_z, w );
    if( cutter->passTrueFSProton( event ) ) FillSingleHistoND(h[kQELike_QE_ProtonFSI], var_x, var_y, var_z, w );
    else FillSingleHistoND(h[kQELike_QE_NeutronFSI], var_x, var_y, var_z, w );
  }
  if( cutter->passTrueCCQELike( event ) && cutter->passTrueMEC( event )  ){
    FillSingleHistoND(h[kQELike_2p2h], var_x, var_y, var_z, w );
    if(cutter->passMECnp( event ) )FillSingleHistoND(h[kQELike_2p2h_np], var_x, var_y, var_z, w );
    if(cutter->passMECnn( event ) ) FillSingleHistoND(h[kQELike_2p2h_nn], var_x, var_y, var_z, w );
  }
  if( cutter->passTrueCCQELike( event ) && cutter->passTrueCCRES( event ) ){
    FillSingleHistoND(h[kQELike_RES], var_x, var_y, var_z, w );
    if( cutter->passTrueFSProton( event ) ) FillSingleHistoND(h[kQELike_RES_ProtonFSI], var_x, var_y, var_z, w );
    else FillSingleHistoND(h[kQELike_RES_NeutronFSI], var_x, var_y, var_z, w );
    if( cutter->passTrueISProton( event ) ) FillSingleHistoND(h[kQELike_RES_ProtonIS], var_x, var_y, var_z, w );
    else FillSingleHistoND(h[kQELike_RES_NeutronIS], var_x, var_y, var_z, w );
  }
  if( cutter->passTrueCCQELike( event ) && cutter->passTrueCCDIS( event ) )  FillSingleHistoND(h[kQELike_DIS], var_x, var_y, var_z, w ); 
  if( cutter->passTrueCCQELike( event ) && (!cutter->passTrueCCQE( event ) && !cutter->passTrueCCRES( event ) && !cutter->passTrueCCDIS( event ) && ! cutter->passTrueMEC( event ) ) )
    FillSingleHistoND(h[kQELike_OTH], var_x, var_y, var_z, w );
  //End QELike with GENIE sub categories
  
  //QELikeNOT with one type of pion breakdown
  if( !cutter->passTrueCCQELike( event ) && cutter->passTruePositivePion( event ) ){
    FillSingleHistoND(h[kQELikeNot_PositivePions], var_x, var_y, var_z, w );
    if( event->truth_has_michel_electron )
      FillSingleHistoND(h[kQELikeNot_PositivePions_TrueMichel], var_x, var_y, var_z, w );
    else 
      FillSingleHistoND(h[kQELikeNot_PositivePions_TrueMichelNot], var_x, var_y, var_z, w );
  }
  if( !cutter->passTrueCCQELike( event ) && cutter->passTrueNegativePion( event ) )  FillSingleHistoND(h[kQELikeNot_NegativePions], var_x, var_y, var_z, w );
  if( !cutter->passTrueCCQELike( event ) && cutter->passTrueNeutralPion( event ) )   FillSingleHistoND(h[kQELikeNot_NeutralPions], var_x, var_y, var_z, w );
  if( !cutter->passTrueCCQELike( event ) && !cutter->passTruePion( event ) )         FillSingleHistoND(h[kQELikeNot_NoPions], var_x, var_y, var_z, w );
  //End QELike with one type of pion breakdown
  
  //QELikeNOT with another type of pion breakdown
  if( !cutter->passTrueCCQELike( event ) && (cutter->passTruePositivePion( event ) || cutter->passTrueNegativePion( event )) ){
    FillSingleHistoND(h[kQELikeNot_ChargedPions], var_x, var_y, var_z, w );
    if( event->truth_has_michel_electron )
      FillSingleHistoND(h[kQELikeNot_ChargedPions_TrueMichel], var_x, var_y, var_z, w );
    else 
      FillSingleHistoND(h[kQELikeNot_ChargedPions_TrueMichelNot], var_x, var_y, var_z, w );
  }
  if( !cutter->passTrueCCQELike( event ) &&  !cutter->passTruePositivePion( event ) && !cutter->passTrueNegativePion( event ) )
    FillSingleHistoND(h[kQELikeNot_ChargedPionsNot], var_x, var_y, var_z, w );
  //End QELikeNOT with another type of pion breakdown
  
  //QENOT with pion
  if( !cutter->passTrueCCQE( event ) && cutter->passTruePositivePion( event ) ){
    FillSingleHistoND(h[kQENot_PositivePions], var_x, var_y, var_z, w );
    if( event->truth_has_michel_electron )
      FillSingleHistoND(h[kQENot_PositivePions_TrueMichel], var_x, var_y, var_z, w );
    else 
      FillSingleHistoND(h[kQENot_PositivePions_TrueMichelNot], var_x, var_y, var_z, w );
  }
  if( !cutter->passTrueCCQE( event ) && cutter->passTrueNegativePion( event ) )  FillSingleHistoND(h[kQENot_NegativePions], var_x, var_y, var_z, w );
  if( !cutter->passTrueCCQE( event ) && cutter->passTrueNeutralPion( event ) )   FillSingleHistoND(h[kQENot_NeutralPions], var_x, var_y, var_z, w );
  if( !cutter->passTrueCCQE( event ) && !cutter->passTruePion( event ) )         FillSingleHistoND(h[kQENot_NoPions], var_x, var_y, var_z, w );
  //End QENot with pion

  //QE status - missing QELike_QE
  if( cutter->passTrueCCQELike( event ) && !cutter->passTrueCCQE( event ) )  FillSingleHistoND(h[kQELike_QENot], var_x, var_y, var_z, w );
  if( !cutter->passTrueCCQELike( event ) && cutter->passTrueCCQE( event ) )  FillSingleHistoND(h[kQELikeNot_QE], var_x, var_y, var_z, w );
  if( !cutter->passTrueCCQELike( event ) && !cutter->passTrueCCQE( event ) )  FillSingleHistoND(h[kQELikeNot_QENot], var_x, var_y, var_z, w );
  //End QE status
  
  //Sideband categories broken by multiplicity and charge
  if( !cutter->passTrueCCQELike( event ) && cutter->passTrueSingleChargedPion( event ) )  FillSingleHistoND(h[kQELikeNot_SingleChargedPion], var_x, var_y, var_z, w );
  if( !cutter->passTrueCCQELike( event ) && cutter->passTrueSingleNeutralPion( event ) )  FillSingleHistoND(h[kQELikeNot_SingleNeutralPion], var_x, var_y, var_z, w );
  if( !cutter->passTrueCCQELike( event ) && ( cutter->passTrueSingleChargedPion( event ) || cutter->passTrueSingleNeutralPion( event ) ))  FillSingleHistoND(h[kQELikeNot_SinglePion], var_x, var_y, var_z, w );
  if( !cutter->passTrueCCQELike( event ) && cutter->passTrueMultiPion( event ) )  FillSingleHistoND(h[kQELikeNot_MultiPion], var_x, var_y, var_z, w );
  if( !cutter->passTrueCCQELike( event ) && !cutter->passTrueSingleChargedPion( event ) && !cutter->passTrueSingleNeutralPion( event ) && !cutter->passTrueMultiPion( event ) )  FillSingleHistoND(h[kQELikeNot_Other], var_x, var_y, var_z, w );
  //End Sidband categories

  //QELikeNot GENIE categories
  if( !cutter->passTrueCCQELike( event ) && cutter->passTrueMEC( event ) )  FillSingleHistoND(h[kQELikeNot_2p2h], var_x, var_y, var_z, w );	 
  if( !cutter->passTrueCCQELike( event ) && cutter->passTrueCCDIS( event ) )  FillSingleHistoND(h[kQELikeNot_DIS], var_x, var_y, var_z, w );	 
  if( !cutter->passTrueCCQELike( event ) && cutter->passTrueCCRES( event ) )  FillSingleHistoND(h[kQELikeNot_RES], var_x, var_y, var_z, w );	 
  if( !cutter->passTrueCCQELike( event ) && cutter->passTrueCoh( event ) )  FillSingleHistoND(h[kQELikeNot_Coh], var_x, var_y, var_z, w );
  //End QELikeNot GENIE categories
}

template void CCQENuUtils::fillQELikeHist(MnvH1D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w);
template void CCQENuUtils::fillQELikeHist(MnvH1D** h, double var_x, double var_y, double var_z, CCQENuTruth* event, double w);
template void CCQENuUtils::fillQELikeHist(MnvH2D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w);
template void CCQENuUtils::fillQELikeHist(MnvH2D** h, double var_x, double var_y, double var_z, CCQENuTruth* event, double w);
template void CCQENuUtils::fillQELikeHist(MnvH3D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w);
template void CCQENuUtils::fillQELikeHist(MnvH3D** h, double var_x, double var_y, double var_z, CCQENuTruth* event, double w);


template<class T,class H>
void CCQENuUtils::fillPionHist(H** h, double var_x, double var_y, double var_z, T* event, double w){

     FillSingleHistoND(h[kPionMC], var_x, var_y, var_z, w );
     if( cutter->passTrueSingleChargedPion( event ) ) FillSingleHistoND(h[kPionSingleChargedPion], var_x, var_y, var_z, w );
     else if( cutter->passTrueSingleNeutralPion( event ) ) FillSingleHistoND(h[kPionSingleNeutralPion], var_x, var_y, var_z, w );
     else if( cutter->passTrueMultiPion( event ) ) FillSingleHistoND(h[kPionMultiPion], var_x, var_y, var_z, w );
     else FillSingleHistoND(h[kPionOth], var_x, var_y, var_z, w );


}
template void CCQENuUtils::fillPionHist(MnvH1D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w);
template void CCQENuUtils::fillPionHist(MnvH1D** h, double var_x, double var_y, double var_z, CCQENuTruth* event, double w);
template void CCQENuUtils::fillPionHist(MnvH2D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w);
template void CCQENuUtils::fillPionHist(MnvH2D** h, double var_x, double var_y, double var_z, CCQENuTruth* event, double w);
template void CCQENuUtils::fillPionHist(MnvH3D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w);
template void CCQENuUtils::fillPionHist(MnvH3D** h, double var_x, double var_y, double var_z, CCQENuTruth* event, double w);

template<class T,class H>
void CCQENuUtils::fillInclusiveHist(H** h, double var_x, double var_y, double var_z, T* event, double w){

     FillSingleHistoND(h[kIncMC], var_x, var_y, var_z, w );
     //GENIE Categories
     if( cutter->passTrueCCQE( event )  )  FillSingleHistoND(h[kIncQE], var_x, var_y, var_z, w );
     if( cutter->passTrueMEC( event ) )    FillSingleHistoND(h[kInc2p2h],var_x, var_y, var_z, w );
     if( cutter->passTrueCCRES( event ) )  FillSingleHistoND(h[kIncRES], var_x, var_y, var_z, w );
     if( cutter->passTrueCCDIS( event ) ){
       FillSingleHistoND(h[kIncDIS], var_x, var_y, var_z, w );
       if(cutter->passTrueCCTrueDIS( event, 0 ) ) FillSingleHistoND(h[kIncDIS_DIS], var_x, var_y, var_z, w);
       if(cutter->passTrueCCTrueSIS( event, 0 ) ) FillSingleHistoND(h[kIncDIS_SIS], var_x, var_y, var_z, w);

       if(cutter->passTrueCCTrueDIS( event, 1 ) ) FillSingleHistoND(h[kIncDIS_DIS_1], var_x, var_y, var_z, w);
       if(cutter->passTrueCCTrueSIS( event, 1 ) ) FillSingleHistoND(h[kIncDIS_SIS_1], var_x, var_y, var_z, w);

       if(cutter->passTrueCCTrueDIS( event, 2 ) ) FillSingleHistoND(h[kIncDIS_DIS_2], var_x, var_y, var_z, w);
       if(cutter->passTrueCCTrueSIS( event, 2 ) ) FillSingleHistoND(h[kIncDIS_SIS_2], var_x, var_y, var_z, w);

       if(cutter->passTrueCCTrueDIS( event, 3 ) ) FillSingleHistoND(h[kIncDIS_DIS_3], var_x, var_y, var_z, w);
       if(cutter->passTrueCCTrueSIS( event, 3 ) ) FillSingleHistoND(h[kIncDIS_SIS_3], var_x, var_y, var_z, w);
     }
     if( !cutter->passTrueCCQE( event ) && !cutter->passTrueCCRES( event ) && !cutter->passTrueCCDIS( event ) && !cutter->passTrueMEC( event ) && cutter->passTrueCC( event) ){
       FillSingleHistoND(h[kIncOth], var_x, var_y, var_z, w);
       if(event->mc_intType==6) FillSingleHistoND(h[kIncIMD], var_x, var_y, var_z, w);
       else FillSingleHistoND(h[kIncIMDNot], var_x, var_y, var_z, w);
     }
     //End GENIE Categories
     //Sig or bkg with various study subcategories.
     if( cutter->passTrueCC( event )){
       FillSingleHistoND(h[kIncCC], var_x, var_y, var_z, w);
       //FillSubCategories
       if(cutter->passTrueCCQELike( event ) ) FillSingleHistoND(h[kIncCC_QELike], var_x, var_y, var_z , w);
       else if(cutter->passTrueSingleChargedPion( event ) ) FillSingleHistoND(h[kIncCC_SingleCharged], var_x, var_y, var_z, w);
       else if(cutter->passTrueSingleNeutralPion( event ) ) FillSingleHistoND(h[kIncCC_SingleNeutral], var_x, var_y, var_z, w);
       else if(cutter->passTrueMultiPion( event ) ) FillSingleHistoND(h[kIncCC_Multipion], var_x, var_y, var_z, w);
       else FillSingleHistoND(h[kIncCC_NotQElikeOrPion], var_x, var_y, var_z, w);
     }
     else{
       FillSingleHistoND(h[kIncNC], var_x, var_y, var_z, w);
       if(event->mc_current==2) FillSingleHistoND(h[kIncNCNC],var_x, var_y, var_z,w);//Truely NC
       else FillSingleHistoND(h[kIncNCWrong],var_x, var_y, var_z,w);//anti_mu				 
     }

}
template void CCQENuUtils::fillInclusiveHist(MnvH1D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w);
template void CCQENuUtils::fillInclusiveHist(MnvH1D** h, double var_x, double var_y, double var_z, CCQENuTruth* event, double w);
template void CCQENuUtils::fillInclusiveHist(MnvH2D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w);
template void CCQENuUtils::fillInclusiveHist(MnvH2D** h, double var_x, double var_y, double var_z, CCQENuTruth* event, double w);
template void CCQENuUtils::fillInclusiveHist(MnvH3D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w);
template void CCQENuUtils::fillInclusiveHist(MnvH3D** h, double var_x, double var_y, double var_z, CCQENuTruth* event, double w);


template<class T, class H>
void CCQENuUtils::fillBlobHist(H** h, double var_x, double var_y, double var_z, T* event, double w){
  /*
  
  int blobid = NeutronBlobCuts::GetMainCandidateID();
  int parttype = NeutronBlobCuts::BlobPartType( event, blobid, true );
  if( parttype == 0 )
  {
    FillSingleHistoND(h[kBlob_None], var_x, var_y, var_z, w );
    return;
  }


  int A = event->mc_targetA;
  vector<int> types;
  int mod = (parttype-1)*6;// fill em and oth types by adding the modulus, which is 6 * (i-1)

  
  if( cutter->passTrueCCQELike( event ) )
  {
    
    if(cutter->passTrueCCQE( event ) )
    {
      if( A == 1 ) types.push_back( kBlob_Nuc_QELike_QE_H + mod);
      else types.push_back( kBlob_Nuc_QELike_QE_OTH + mod);
    }
    else if ( cutter->passTrueMEC( event )  ) types.push_back( kBlob_Nuc_QELike_2p2h + mod );
    else if ( cutter->passTrueCCRES( event )  ) types.push_back( kBlob_Nuc_QELike_RES + mod );
    else if ( cutter->passTrueCCDIS( event )  ) types.push_back( kBlob_Nuc_QELike_DIS + mod );
  }
  else
  {
    types.push_back( kBlob_Nuc_QELikeNot + mod );
  }

  for( auto t: types ) FillSingleHistoND(h[t], var_x, var_y, var_z, w );
  */
}

template void CCQENuUtils::fillBlobHist(MnvH1D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w);
template void CCQENuUtils::fillBlobHist(MnvH2D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w);
template void CCQENuUtils::fillBlobHist(MnvH3D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w);




void CCQENuUtils::fillHistos( MnvH1D** h, double var ){  // fill data

  if(GlobalParameters::Get().m_analysisType== kInclusive || GlobalParameters::Get().m_analysisType == k3DInclusive || GlobalParameters::Get().m_analysisType == kIMD){
    h[kIncData]->Fill( var );
  }
  else if( GlobalParameters::Get().m_analysisType == k2DPion ){
    h[kPionData]->Fill( var );
  }
  else{
    h[kData]->Fill( var );
  }
}
template<class T>
void CCQENuUtils::fillHistos( MnvH1D** h, double var, T* event, double w ){  // fill mc
  
  
  if(GlobalParameters::Get().m_analysisType== kInclusive || GlobalParameters::Get().m_analysisType == k3DInclusive || GlobalParameters::Get().m_analysisType == kIMD){
    fillInclusiveHist(h,var,0,0,event,w);
  }
  else if( GlobalParameters::Get().m_analysisType == k2DPion ){
    fillPionHist(h,var,0,0,event,w);
  }
  else{
    fillQELikeHist(h,var,0,0,event,w);
  }
}
template void CCQENuUtils::fillHistos( MnvH1D** h, double var, CCQENuEvent* event, double w );
template void CCQENuUtils::fillHistos( MnvH1D** h, double var, CCQENuTruth* event, double w );

void CCQENuUtils::fillHistosByPID( MnvH1D** h, double var, CCQENuEvent* event, double w){
  h[pMC]->Fill( var, w );
  if( abs(event->proton_prong_PDG) == 2212) 
    h[pProton]->Fill( var, w );
  else if( abs(event->proton_prong_PDG) == 211)
    h[pPion]->Fill( var, w);
  else{
    h[pOther]->Fill(var, w);
  }
}

void CCQENuUtils::fillHistosByPID( MnvH1D** h, double var){
  h[pData]->Fill( var );
}

void CCQENuUtils::fillHistos( MnvH2D** h, double var_x, double var_y ){  // fill data
  
  if(GlobalParameters::Get().m_analysisType== kInclusive || GlobalParameters::Get().m_analysisType == k3DInclusive || GlobalParameters::Get().m_analysisType == kIMD){
    h[kIncData]->Fill( var_x, var_y );
  }
  else if( GlobalParameters::Get().m_analysisType == k2DPion ){
    h[kPionData]->Fill( var_x, var_y );
  }
  else{
    h[kData]->Fill( var_x, var_y );
  }
}
template<class T>
void CCQENuUtils::fillHistos( MnvH2D** h, double var_x, double var_y, T* event, double w ){  // fill mc  
  if(GlobalParameters::Get().m_analysisType== kInclusive || GlobalParameters::Get().m_analysisType == k3DInclusive || GlobalParameters::Get().m_analysisType == kIMD){
    fillInclusiveHist(h,var_x, var_y,0,event,w);
  }
  else if( GlobalParameters::Get().m_analysisType == k2DPion ){
    fillPionHist(h,var_x, var_y,0,event,w);
  }
  else{
    fillQELikeHist(h,var_x, var_y,0,event,w);
  }
}
template void CCQENuUtils::fillHistos( MnvH2D** h, double var_x, double var_y, CCQENuEvent* event, double w );
template void CCQENuUtils::fillHistos( MnvH2D** h, double var_x, double var_y, CCQENuTruth* event, double w );

void CCQENuUtils::fillResponse( MinervaUnfold::MnvResponse* response, double var_x, double var_y, double var_xtrue, double var_ytrue, CCQENuEvent* event, double w ){  // fill mc

  if(GlobalParameters::Get().m_analysisType== kInclusive || GlobalParameters::Get().m_analysisType == k3DInclusive || GlobalParameters::Get().m_analysisType == kIMD){
    if( cutter->passTrueCC( event ) ) response->Fill( var_x, var_y, var_xtrue, var_ytrue, w );
  }
  else if(GlobalParameters::Get().m_analysisType == k2DPion){
    if( cutter->passTrueSingleChargedPion( event ) ) response->Fill( var_x, var_y, w );
  }
  else{
    if(cutter->passTrueCCQELike( event ))  response->Fill( var_x, var_y, var_xtrue, var_ytrue, w );
  }
}

void CCQENuUtils::fillHistosByPID( MnvH2D** h, double var_x, double var_y, CCQENuEvent* event, double w){
  h[pMC]->Fill( var_x, var_y, w );
  if( abs(event->proton_prong_PDG) == 2212) 
    h[pProton]->Fill( var_x, var_y, w );
  else if( abs(event->proton_prong_PDG) == 211)
    h[pPion]->Fill( var_x, var_y, w);
  else{
    h[pOther]->Fill(var_x, var_y, w);
  }
}

void CCQENuUtils::fillHistosByPID( MnvH2D** h, double var_x, double var_y){
  h[pData]->Fill( var_x, var_y );
}

void CCQENuUtils::fillHistos( MnvH3D** h, double var_x, double var_y, double var_z ){  // fill data
  h[kData]->Fill( var_x, var_y, var_z );
}

template<class T>
void CCQENuUtils::fillHistos( MnvH3D** h, double var_x, double var_y, double var_z, T* event, double w ){  // fill mc

  if(GlobalParameters::Get().m_analysisType== kInclusive || GlobalParameters::Get().m_analysisType == k3DInclusive || GlobalParameters::Get().m_analysisType == kIMD){
    fillInclusiveHist(h,var_x, var_y, var_z,event,w);
  }
  else if( GlobalParameters::Get().m_analysisType == k2DPion ){
    fillPionHist(h,var_x, var_y, var_z,event,w);
  }
  else{
    fillQELikeHist(h,var_x, var_y, var_z,event,w);
  }
}
template void CCQENuUtils::fillHistos( MnvH3D** h, double var_x, double var_y, double var_z, CCQENuEvent* event, double w );
template void CCQENuUtils::fillHistos( MnvH3D** h, double var_x, double var_y, double var_z, CCQENuTruth* event, double w );


double CCQENuUtils::GetCVWeight( CCQENuEvent *event , string sample, bool isTrue){

  double final_wgt = 1.0;

  //  cout << "Starting CV weight for an event with enu/int type of "<< event->mc_incomingE/1000. << "\t" << event->mc_intType << endl;
  final_wgt = frw->GetFluxCVWeight(event->mc_incomingE/1000.,event->mc_incoming);//new flux reweighter methodology
  if(doLESim){
    final_wgt*=GetLEToMEReweight(event->mc_incomingE/1000.);
    int globbin = weight_MELECorr->FindBin(event->mc_vtx[0],event->mc_vtx[1],event->mc_incomingE/1000.0);
    double content = weight_MELECorr->GetBinContent(globbin);
    if(content>0)final_wgt/=content;
  }

  //  cout << "wgt after flux " << final_wgt << endl;
  if( 1E3 < final_wgt || fabs( final_wgt ) < 1E-3 ) final_wgt = 1.0; 
  
  //Update playlist normalization correction before calling mnvNormalizer
  updatePlaylistNorm(event); 

  if( use_norm_wgt ) final_wgt *= GetNormWeight( event ); 

  //  cout << "wgt after norm wgt " << final_wgt << endl;
  //Using pion data fits
  if ( doGenieTuning ){
    bool isGenieNonRes1pi = event->truth_genie_wgt_Rvn1pi[2] < 1.0 || event->truth_genie_wgt_Rvp1pi[2] < 1.0;
    
    bool isGenieCCRes = event->mc_current == 1 && event->mc_intType == 2;
    //See docdb 11524 and 11567 for central value and error band modification values
    //It was decided the resonant pion modifications were too much when used with the nonresonant pion modification.
    //Well... that changes in 2021. 3D analysis is fairly sensitive to MaRes and MvRes due to probing high recoil spaces.
    
    if(isGenieCCRes && doFullBubbleConstraint){
      final_wgt *= 1.15;
      final_wgt *= 1.0 + fabs( deuteriumMaRes - genieMaRes ) * ( event->truth_genie_wgt_MaRES[2] - 1.0 ) / genieMaRes1sig;
    }
    
    
    
    //if NonResPion // Only doing this because the CV now includes the 2p2h signal which mostly preserves the total CC cross section

    if(isGenieNonRes1pi) final_wgt *= deuteriumNonResNorm; //0.43
  }
  //  cout << "wgt after genie tune " << final_wgt << endl;
  //do I do RPA supression?
  if ( doRPA ){
    //cout << final_wgt << endl;
    final_wgt *= CCQENuUtils::GetRPAWeight( event, 0 );
    //cout << final_wgt << endl;
  }
  
  if ( do2p2h ){
    final_wgt *= CCQENuUtils::Get2p2hWeight( event , 0);
  }
  
  if (doRPA_Nieves_Resonant && doRPA_MINOS_Resonant){
    cout << "You cannot apply RPA weights from Nieves and MINOS. It's one or the other. Check your CCQENuUtils.h and turn one of them off" << endl;
    exit(1);
  }

  if ( doRPA_Nieves_Resonant ){
    final_wgt *= CCQENuUtils::GetRPANievesResonantWeight( event, 0);
  }
  if ( doRPA_MINOS_Resonant ){
    final_wgt *= CCQENuUtils::GetRPAMINOSResonantWeight( event, 0);
  }

  if ( doZExp ){
    final_wgt *= CCQENuUtils::GetZExpWeight( event, 0);
  }

  if ( doDIS_nCTEQ15 || doDIS_AMU || doDIS_nCTEQnu){
    final_wgt *= CCQENuUtils::GetDISWeight( event );
  }

  if( doElasticFSIQE){
    if( event->mc_intType == 1 ) final_wgt *= CCQENuUtils::GetElasticWeight( event );
  }

  if( doElasticFSINotQE){
    if( event->mc_intType != 1 ) final_wgt *= CCQENuUtils::GetElasticWeight( event );
  }

  if( doAbsFSIRES){
    final_wgt *= CCQENuUtils::GetAbsorptionWeight( event );
  }

  if( doMK ){
    final_wgt *= CCQENuUtils::GetMKWeight( event );
  }

  if( doMINERVALowQ2 ){
    final_wgt *= CCQENuUtils::GetMINERvALowQ2( event );
  }

  if( doMINERVAQ2QE ){
    final_wgt *= CCQENuUtils::GetMINERVAQ2QEWeight( event );
  }

  if( doPtRecoilReweight ){
    final_wgt *= CCQENuUtils::GetPtRecoilQELikeWeight( event , sample);
  }
  if( doQ2Kf_nuwroSF || doQ2Kf_nuwroLFG  ){
    if(doQ2Kf_nuwroSF) final_wgt *= CCQENuUtils::GetQ2KfWeight( event ,0);
    else if(doQ2Kf_nuwroLFG) final_wgt *= CCQENuUtils::GetQ2KfWeight( event ,1);
  }
  if( doNeutronCVRW ){
    int mode = (doNeutronCVRW2)? 1: 0;
    final_wgt *= CCQENuUtils::GetNeutronCVRW(event, mode);
  }

  if(doNuclearScreen){
    final_wgt *= CCQENuUtils::GetNuclearScreeningWeight(event);
  }
  
  //fill all weights containers
  if( vert_error_band_wgts && !vert_error_band_wgts->empty() ){
    fillVertErrorBandWgts( event );
  }
  if( lat_error_band_wgts && !lat_error_band_wgts->empty() ){
    fillLatErrorBandWgts( event, sample, isTrue );
  }
  
  
  //  cout << "my final final wgt" << final_wgt << endl;
  //  cout << "-----------------" << endl;
  wgt_CV = final_wgt;
  return final_wgt;
}

double CCQENuUtils::GetCVWeight( CCQENuTruth *truth ){ 

  double final_wgt = 1.0;
  final_wgt = frw->GetFluxCVWeight(truth->mc_incomingE/1000.,truth->mc_incoming);//new flux reweighter methodology
  if(doLESim){ 
    final_wgt*=GetLEToMEReweight(truth->mc_incomingE/1000.);
    int globbin = weight_MELECorr->FindBin(truth->mc_vtx[0],truth->mc_vtx[1],truth->mc_incomingE/1000.0);
    double content = weight_MELECorr->GetBinContent(globbin);
    if(content>0)final_wgt/=content;
  }
  if( 1E3 < final_wgt || fabs( final_wgt ) < 1E-3 ) final_wgt = 1.0; 

  //Using pion data fits
  if ( doGenieTuning ){
    bool isGenieNonRes1pi = truth->truth_genie_wgt_Rvn1pi[2] < 1.0 || truth->truth_genie_wgt_Rvp1pi[2] < 1.0;
    
    bool isGenieCCRes = truth->mc_current == 1 && truth->mc_intType == 2;
    //See docdb 11524 and 11567 for central value and error band modification values
    //It was decided the resonant pion modifications were too much when used with the nonresonant pion modification.
      //Well... changes in 2021. 3D analysis is sensitive to pions at high recoil 

    if(isGenieCCRes && doFullBubbleConstraint){
      final_wgt *= 1.15;
      final_wgt *= 1.0 + fabs( deuteriumMaRes - genieMaRes ) * ( truth->truth_genie_wgt_MaRES[2] - 1.0 ) / genieMaRes1sig;
    }

    
    
    //if NonResPion // Only doing this because the CV now includes the 2p2h signal which mostly preserves the total CC cross section
    if(isGenieNonRes1pi) final_wgt *= deuteriumNonResNorm; //0.43
  }

  //do I do RPA supression?
  if ( doRPA ){
    final_wgt *= CCQENuUtils::GetRPAWeight( truth, 0 );
  }

  if ( do2p2h ){
    final_wgt *= CCQENuUtils::Get2p2hWeight( truth , 0);
  }

  if (doRPA_Nieves_Resonant && doRPA_MINOS_Resonant){
    cout << "You cannot apply RPA weights from Nieves and MINOS. It's one or the other. Check your CCQENuUtils.h and turn one of them off" << endl;
    exit(1);
  }

  if ( doRPA_Nieves_Resonant ){
    final_wgt *= CCQENuUtils::GetRPANievesResonantWeight( truth, 0);
  }
  if ( doRPA_MINOS_Resonant ){
    final_wgt *= CCQENuUtils::GetRPAMINOSResonantWeight( truth, 0);
  }

  if ( doZExp ){
    final_wgt *= CCQENuUtils::GetZExpWeight( truth, 0);
  }

  if ( doDIS_nCTEQ15 || doDIS_AMU ||doDIS_nCTEQnu ){
    final_wgt *= CCQENuUtils::GetDISWeight( truth );
  }

  if( doElasticFSIQE){
    if( truth->mc_intType == 1 ) final_wgt *= CCQENuUtils::GetElasticWeight( truth );
  }

  if( doElasticFSINotQE){
    if( truth->mc_intType != 1 ) final_wgt *= CCQENuUtils::GetElasticWeight( truth );
  }

  if( doAbsFSIRES){
    final_wgt *= CCQENuUtils::GetAbsorptionWeight( truth );
  }

  if( doMK ){
    final_wgt *= CCQENuUtils::GetMKWeight( truth );
  }

  if( doMINERVALowQ2 ){
    final_wgt *= CCQENuUtils::GetMINERvALowQ2( truth );
  }

  if( doMINERVAQ2QE ){
    final_wgt *= CCQENuUtils::GetMINERVAQ2QEWeight( truth );
  }


  if( doQ2Kf_nuwroSF || doQ2Kf_nuwroLFG  ){
    if(doQ2Kf_nuwroSF) final_wgt *= CCQENuUtils::GetQ2KfWeight( truth ,0);
    else if(doQ2Kf_nuwroLFG) final_wgt *= CCQENuUtils::GetQ2KfWeight( truth ,1);
  }

  if( doNeutronCVRW ){
    int mode = (doNeutronCVRW2)? 1: 0;
    final_wgt *= CCQENuUtils::GetNeutronCVRW(truth, mode);
  }

  if(doNuclearScreen){
    final_wgt *= CCQENuUtils::GetNuclearScreeningWeight(truth);
  }


  //Set all weights
  if( vert_error_band_wgts && !vert_error_band_wgts->empty() ){
    fillVertErrorBandWgts( truth );
  }
  
  
  if( wgt_CV > 1.0e6 ){
    cout << "weight has a weird value" << endl;
    return 1.0;
  }

  wgt_CV_truth = final_wgt;
  wgt_CV = final_wgt;
  return final_wgt;
}

double CCQENuUtils::GetNormWeight( CCQENuEvent *event ){
  double effWgt = 1.0;
  double batch_pot = 0.;
  //ME methods
  string myplaylist = *myPlaylist;
  if(myplaylist.find("me")!=string::npos){
    if(event->batch_structure==0 || event->batch_structure==3) batch_pot = event->numi_pot/6.;
    else if(event->batch_structure==1 && event->reco_vertex_batch < 3) batch_pot = event->numi_pot/4.;
    else if(event->batch_structure==1 && event->reco_vertex_batch > 2) batch_pot = event->numi_pot/8.;
    else if(event->batch_structure==2 && event->reco_vertex_batch < 5) batch_pot = event->numi_pot/5.;
    else if(event->batch_structure==2 && event->reco_vertex_batch > 4) batch_pot = event->numi_pot/10.;
    else batch_pot = event->numi_pot/6;//assume no slipstack
    
    effWgt =  MinosMuonEfficiencyCorrection::Get(neutrinoMode).GetCorrection(event->CCQENu_minos_trk_p/1000, batch_pot, neutrinoMode); 
  }
  //LE Eroica Methods
  else{
    const bool isLowP = event->CCQENu_minos_trk_p < MnvNorm::minosP_minos_trk_eff_threshP; 
    effWgt = isLowP ? c_normWgt_low:c_normWgt_high; 
  }
 
  return effWgt;
}

double CCQENuUtils::GetNormWeightErr( CCQENuEvent *event ){
  double err = 0.0;
  double batch_pot = 0.;
  string myplaylist = *myPlaylist;
  if(myplaylist.find("me")!=string::npos){
    if(event->batch_structure==0 || event->batch_structure==3) batch_pot = event->numi_pot/6.;
    else if(event->batch_structure==1 && event->reco_vertex_batch < 3) batch_pot = event->numi_pot/4.;
    else if(event->batch_structure==1 && event->reco_vertex_batch > 2) batch_pot = event->numi_pot/8.;
    else if(event->batch_structure==2 && event->reco_vertex_batch < 5) batch_pot = event->numi_pot/5.;
    else if(event->batch_structure==2 && event->reco_vertex_batch > 4) batch_pot = event->numi_pot/10.;
    else batch_pot = event->numi_pot/6;//assume no slipstack
    
    err = MinosMuonEfficiencyCorrection::Get(neutrinoMode).GetCorrectionErr(event->CCQENu_minos_trk_p/1000,event->CCQENu_muon_theta*(180.0/3.1415),batch_pot,neutrinoMode);
  }
  else{
    const bool isLowP = event->CCQENu_minos_trk_p < MnvNorm::minosP_minos_trk_eff_threshP; 
    err = isLowP ? c_normWgtErr_low: c_normWgtErr_high; 
  }

  return err;
}

double CCQENuUtils::GetHybridCutEff( CCQENuEvent *event, int uni){
  if( GlobalParameters::Get().m_analysisType!= k2DTransverse) return 1.0;//We only do this for the transverse analysis
  //Proton Variables
  TVector3 protonVect(event->CCQENu_proton_Px_fromdEdx,event->CCQENu_proton_Py_fromdEdx,event->CCQENu_proton_Pz_fromdEdx);//MeV
  double protonMom = protonVect.Mag();//MeV
  double protonTn = TMath::Sqrt(protonMom*protonMom+this->M_p*this->M_p)-this->M_p;//Done in MeV
  if(protonVect.X()<-1000&&protonVect.Y()<-1000&&protonVect.Z()<-1000) return 1;//This is the no proton case.
  if(protonTn < 140) return 1;
  int sign = uni==0?-1:1;
  double val = weight_hybridCut_eff->GetBinContent(weight_hybridCut_eff->FindBin(protonTn/1000.0));
  val = val*sign;
  return 1+val;
}


double CCQENuUtils::GetHighestTrueProtonMomentum( CCQENuEvent *event){

  double proton_p = -1.0;
  for(int i=0; i<event->mc_nFSPart; ++i){
    if( event->mc_FSPartPDG[i]!=2212 ) continue;
    double proton_p_temp = sqrt( pow(event->mc_FSPartPx[i],2) + pow(event->mc_FSPartPy[i],2) + pow(event->mc_FSPartPz[i],2) );
    //Pick the highest proton
    if( proton_p_temp > proton_p ) proton_p = proton_p_temp;
    
  }
  return proton_p;
}




double CCQENuUtils::GetHighestTrueProtonMomentum( CCQENuTruth *truth){

  double proton_p = -1.0;
  for(int i=0; i<truth->mc_nFSPart; ++i){
    if( truth->mc_FSPartPDG[i]!=2212 ) continue;
    double proton_p_temp = sqrt( pow(truth->mc_FSPartPx[i],2) + pow(truth->mc_FSPartPy[i],2) + pow(truth->mc_FSPartPz[i],2) );
    //Pick the highest proton
    if( proton_p_temp > proton_p ) proton_p = proton_p_temp;
    
  }
  return proton_p;
  
}

template<class T>
TVector3 CCQENuUtils::GetHighestTrueProtonInTKIWindowComp(T *event){
  TVector3 proton_p_comp;
  double proton_p = -1.0;
  //  bool FoundOne = false;
  for(int i=0; i<event->mc_nFSPart; ++i){
    if( event->mc_FSPartPDG[i]!=2212 ) continue;
    TVector3 proton_p_temp(event->mc_FSPartPx[i],event->mc_FSPartPy[i],event->mc_FSPartPz[i]);
    //Pick the highest proton
    double proton_pyprime = -1.0*sin(numi_beam_angle_rad)*proton_p_temp.Z() + cos(numi_beam_angle_rad)*proton_p_temp.Y();
    double proton_pzprime =  1.0*cos(numi_beam_angle_rad)*proton_p_temp.Z() + sin(numi_beam_angle_rad)*proton_p_temp.Y();
    double proton_pSquare = pow(proton_p_temp.X(),2) + pow(proton_pyprime,2) + pow(proton_pzprime,2);
    double proton_angle = acos( proton_pzprime / sqrt(proton_pSquare) )*180.0/TMath::Pi();
    
    if(proton_angle>70) continue;
    if(proton_p_temp.Mag()<450 || proton_p_temp.Mag()>1200) continue;
    //    FoundOne=true;//We found at least one proton in the window
    if( proton_p_temp.Mag() > proton_p ){
      proton_p = proton_p_temp.Mag();
      proton_p_comp.SetXYZ(event->mc_FSPartPx[i],event->mc_FSPartPy[i],event->mc_FSPartPz[i]);
    }
  }
  
  return proton_p_comp;

}
template TVector3 CCQENuUtils::GetHighestTrueProtonInTKIWindowComp(CCQENuEvent *event);
template TVector3 CCQENuUtils::GetHighestTrueProtonInTKIWindowComp(CCQENuTruth *event);




template<class T> 
TLorentzVector CCQENuUtils::GetHighestTruePart4P( T *event, int pdg )
{
  TLorentzVector ret(-9999,-9999,-9999,-9999);
  double part_p = -1.0;
  for(int i=0; i<event->mc_nFSPart; ++i){
    if( event->mc_FSPartPDG[i]!=pdg ) continue;
    double part_p_temp = sqrt( pow(event->mc_FSPartPx[i],2) + pow(event->mc_FSPartPy[i],2) + pow(event->mc_FSPartPz[i],2) );
    //Pick the highest proton
    if( part_p_temp > part_p ){
      part_p = part_p_temp;
      ret.SetXYZT(event->mc_FSPartPx[i],event->mc_FSPartPy[i],event->mc_FSPartPz[i],event->mc_FSPartE[i]);
    }
  }
  return ret;
}

template TLorentzVector CCQENuUtils::GetHighestTruePart4P( CCQENuEvent *event, int pdg );
template TLorentzVector CCQENuUtils::GetHighestTruePart4P( CCQENuTruth *event, int pdg );

TVector3 CCQENuUtils::GetHighestTrueProtonMomentumComp( CCQENuEvent *event){
  TVector3 proton_p_comp;
  double proton_p = -1.0;
  for(int i=0; i<event->mc_nFSPart; ++i){
    if( event->mc_FSPartPDG[i]!=2212 ) continue;
    double proton_p_temp = sqrt( pow(event->mc_FSPartPx[i],2) + pow(event->mc_FSPartPy[i],2) + pow(event->mc_FSPartPz[i],2) );
    //Pick the highest proton
    if( proton_p_temp > proton_p ){
      proton_p = proton_p_temp;
      proton_p_comp.SetXYZ(event->mc_FSPartPx[i],event->mc_FSPartPy[i],event->mc_FSPartPz[i]);

    }
  }
  return proton_p_comp;
}


TVector3 CCQENuUtils::GetHighestTrueProtonMomentumComp( CCQENuTruth *truth){
  TVector3 proton_p_comp;
  double proton_p = -1.0;
  for(int i=0; i<truth->mc_nFSPart; ++i){
    if( truth->mc_FSPartPDG[i]!=2212 ) continue;
    double proton_p_temp = sqrt( pow(truth->mc_FSPartPx[i],2) + pow(truth->mc_FSPartPy[i],2) + pow(truth->mc_FSPartPz[i],2) );
    //Pick the highest proton
    if( proton_p_temp > proton_p ){
      proton_p = proton_p_temp;
      proton_p_comp.SetXYZ(truth->mc_FSPartPx[i],truth->mc_FSPartPy[i],truth->mc_FSPartPz[i]);
    }
  }
  return proton_p_comp;
  
}

double CCQENuUtils::GetTotalMomentum( double px, double py, double pz ){
  return sqrt(pow(px,2) + pow(py,2) + pow(pz,2));
}


TVector3 CCQENuUtils::GetRecoPavailable(CCQENuEvent *event, double mass){
  /*
  b_vtx->GetEntry(entry);
  b_recoil_energy_nonmuon_nonvtx0mm->GetEntry(entry);

  b_EnergyPointsX_sz->GetEntry(entry);
  b_EnergyPointsX->GetEntry(entry);
  b_EnergyPointsY->GetEntry(entry);
  b_EnergyPointsZ->GetEntry(entry);
  b_EnergyPointsE->GetEntry(entry);
  */
 

  //Charge weighted unit vector
  TVector3 All(0,0,0);
  TVector3 vertex(event->vtx[0],event->vtx[1],event->vtx[2]);
  double blob_energy = 0;
  if(event->EnergyPointsX_sz==0) return All;
  for(int i=0;i<event->EnergyPointsX_sz;i++){
    TVector3 blob(event->EnergyPointsX[i],event->EnergyPointsY[i],event->EnergyPointsZ[i]);
    blob = blob-vertex;//Vector between vertex and blob
    TVector3 tmp = blob.Unit();
    tmp*=event->EnergyPointsE[i];
    All+=tmp;//unit vector time fraction of total energy
    blob_energy+=event->EnergyPointsE[i];
  }
  double energy = event->recoil_energy_nonmuon_nonvtx0mm;  //This is total E, we reconstruct somethign closer to T
  if(energy==0) energy = blob_energy;
  double momentummag = TMath::Sqrt(energy*energy+2*energy*mass);

  TVector3 final = All.Unit();
  return final*momentummag;//Return based on the guessed momentum. 


}

TVector3 CCQENuUtils::GetTruePavailable(CCQENuEvent *event){
  /*
  b_mc_nFSPart->GetEntry(entry);
  b_mc_FSPartPDG->GetEntry(entry);
  b_mc_FSPartPx->GetEntry(entry);
  b_mc_FSPartPy->GetEntry(entry);
  b_mc_FSPartPz->GetEntry(entry);
  b_mc_FSPartE->GetEntry(entry);
  */
  int n_parts = event->mc_nFSPart;
  
  double glob_px = 0;
  double glob_py = 0;
  double glob_pz = 0;
  double glob_e = 0;


  double availableenergy = 0.0;
  double mass_pion = 135;
  double mass_proton = 938.27;
  TVector3 mom_total;
  for(int i=0;i<n_parts;i++){
    int pdg = event->mc_FSPartPDG[i];
    //Eavail
    if(pdg != 2212 && pdg != 211 && pdg != -211 && pdg!=111 && pdg!=311 &&pdg !=-311 & pdg!=321) continue;
    //if(pdg != 2212) continue;
    double px = event->mc_FSPartPx[i];
    double py = event->mc_FSPartPy[i];
    double pz = event->mc_FSPartPz[i];
    double energy = event->mc_FSPartE[i];
    TVector3 mom(px,py,pz);
    mom_total+=mom;
  }//End loop particles


  return mom_total;


}

TVector3 CCQENuUtils::GetTruePavailable(CCQENuTruth *event){
  /*
  b_mc_nFSPart->GetEntry(entry);
  b_mc_FSPartPDG->GetEntry(entry);
  b_mc_FSPartPx->GetEntry(entry);
  b_mc_FSPartPy->GetEntry(entry);
  b_mc_FSPartPz->GetEntry(entry);
  b_mc_FSPartE->GetEntry(entry);
  */
  int n_parts = event->mc_nFSPart;
  
  double glob_px = 0;
  double glob_py = 0;
  double glob_pz = 0;
  double glob_e = 0;


  double availableenergy = 0.0;
  double mass_pion = 135;
  double mass_proton = 938.27;
  TVector3 mom_total;
  for(int i=0;i<n_parts;i++){
    int pdg = event->mc_FSPartPDG[i];
    //Eavail
    if(pdg != 2212 && pdg != 211 && pdg != -211 && pdg!=111 && pdg!=311 &&pdg !=-311 & pdg!=321) continue;
    //if(pdg != 2212) continue;
    double px = event->mc_FSPartPx[i];
    double py = event->mc_FSPartPy[i];
    double pz = event->mc_FSPartPz[i];
    double energy = event->mc_FSPartE[i];
    TVector3 mom(px,py,pz);
    mom_total+=mom;
  }//End loop particles


  return mom_total;


}




double CCQENuUtils::GetTransverseMomentumWRTBeam( double px, double py, double pz, double bias ){

  double py_prime = -1.0 *sin( numi_beam_angle_rad +bias )*pz + cos( numi_beam_angle_rad +bias )*py;
  double pt       = sqrt( pow(px,2) + pow(py_prime,2) );
  return pt;
}

double CCQENuUtils::GetLongitudinalMomentumWRTBeam( double px, double py, double pz, double bias ){

  double pz_prime = cos( numi_beam_angle_rad +bias )*pz + sin( numi_beam_angle_rad +bias )*py;
  return pz_prime;
}

double CCQENuUtils::GetThetaXWRTBeam(double px, double py, double pz, double bias){
  double pz_prime = cos( numi_beam_angle_rad +bias )*pz + sin( numi_beam_angle_rad +bias )*py;
  int sign = (px<0.)? -1: 1;
  double denom2 = px*px+pz_prime*pz_prime;
  if(0.==denom2){
    return -999;
  }
  else{
    return sign*acos(pz_prime/sqrt(denom2));
  }
}

double CCQENuUtils::GetThetaYWRTBeam(double px, double py, double pz, double bias){
  double py_prime = -1.0 *sin( numi_beam_angle_rad +bias )*pz + cos( numi_beam_angle_rad +bias )*py;
  double pz_prime = cos( numi_beam_angle_rad +bias )*pz + sin( numi_beam_angle_rad +bias )*py;
  int sign = (py_prime<0.)? -1: 1;
  double denom2 = py_prime*py_prime+pz_prime*pz_prime;
  if(0.==denom2){
    return -999;
  }
  else{
    return sign*acos(pz_prime/sqrt(denom2));
  }
}



double CCQENuUtils::GetTrueCCQENeutrinoEnergy(double muonP, double muonTheta, const double bindingE){


 double nuE = -9999.0; 
 const double muonE = sqrt( pow( muonP, 2 ) + pow( M_mu, 2 ) );
 double nu_energy_num = pow( M_p, 2 ) - pow( M_n - bindingE, 2 ) - pow( M_mu, 2 ) + 2.0 * ( M_n - bindingE ) * muonE;
 double nu_energy_den = 2.0 * ( M_n - bindingE - muonE + muonP * cos( muonTheta ) );
 if (nu_energy_den)
   nuE = nu_energy_num / nu_energy_den;

 return nuE;
}

double CCQENuUtils::GetTrueCCQEQ2(double muonP, double muonTheta, const double bindingE ){

  double q2 = -9999.0;
  const double muonE = sqrt( pow( muonP, 2 ) + pow( M_mu, 2 ) );
  double nuE = GetTrueCCQENeutrinoEnergy( muonP, muonTheta, bindingE);
  q2 = 2.0 * nuE * ( muonE - muonP * cos( muonTheta ) ) - pow( M_mu, 2 );

  return q2;
}

/*
1) proton_P_fromdEdx  (uses tracked estimate)
2) proton_E_fromdEdx  (uses tracked estimate)
3) proton_T_fromdEdx  (uses tracked estimate)
4) proton_theta (ROTATED with respect to the neutrino beam axis)
5) proton_phi   (ROTATED with respect to the neutrino beam axies)

1) muon_theta  (Kludged to node downstream. ROTATED with respect to the neutrino beam axis)
2) CCQENu_leptonE ( 4 vector of muon (px,py,pz,E)) Nothing is rotated here.
*/




double CCQENuUtils::GetDeltaPt(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias){
  //The difference between transverse momenta.
  double dpt = -99;
  TVector3 protonVect(proton_px,-1.0*sin( numi_beam_angle_rad + bias )*proton_pz + cos(numi_beam_angle_rad + bias )*proton_py,0);
  TVector3 muonVect(muon_px,-1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,0);
  
  TVector3 dptVect = protonVect+muonVect;
  dpt = dptVect.Mag();

  return dpt;
}


double CCQENuUtils::GetDeltaPl(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias){


  TVector3 protonVect(proton_px,
		      -1.0*sin(numi_beam_angle_rad + bias)*proton_pz + cos(numi_beam_angle_rad + bias)*proton_py,
		      1.0*cos(numi_beam_angle_rad+bias)*proton_pz + sin(numi_beam_angle_rad+bias)*proton_py);
  TVector3 muonVect(muon_px,
		    -1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,
		    1.0*cos(numi_beam_angle_rad+bias)*muon_pz + sin(numi_beam_angle_rad+bias)*muon_py);

  TVector3 protonPtVect(proton_px,
			-1.0*sin(numi_beam_angle_rad + bias)*proton_pz + cos(numi_beam_angle_rad + bias)*proton_py,
			0);
  TVector3 muonPtVect(muon_px,
		      -1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,
		      0);



  TVector3 muonUnit = -muonVect.Unit();  

  //Adapted from NukeCCQE/Include/TransverseUtils.h which is from J. Sobczyk 14 Nov 2017
  //https://journals.aps.org/prc/abstract/10.1103/PhysRevC.95.065501
  //Eq. 11


  double dpl = -99;
  double Mn = M_n/1E3;
  double Mp = M_p/1E3;
  double Mmu = M_mu/1E3;
  double MA = 6*Mn + 6*Mp - 92.162/1E3;//GeV
  double Bin=27.13/1E3;//GeV //average excitation energy instead of sampling it as in the paper
  double MAstar = MA - Mn + Bin; //GeV

  const double Epprim = sqrt(Mp*Mp + protonVect.Mag2());
  const double kprimL = muonVect.Z();
  const double pprimL = protonVect.Z();
  const double Eprim = sqrt(Mmu*Mmu+muonVect.Mag2());
  //const double pprimT = fPtProton->Mag();
  const double factor = MA - Eprim - Epprim + kprimL + pprimL;
  const double pT = (protonPtVect+muonPtVect).Mag();
  const double pL = -(MAstar*MAstar + pT*pT-factor*factor)/2.0/factor;

  dpl = pL;
  return dpl;
}
double CCQENuUtils::GetMuonProtonSign(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias){
  //So dot product between the normal of the muon-neutrino plane and the proton vector.
  TVector3 protonVect(proton_px,
		      -1.0*sin(numi_beam_angle_rad + bias)*proton_pz + cos(numi_beam_angle_rad + bias)*proton_py,
		      1.0*cos(numi_beam_angle_rad+bias)*proton_pz + sin(numi_beam_angle_rad+bias)*proton_py);
  TVector3 muonVect(muon_px,
		    -1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,
		    1.0*cos(numi_beam_angle_rad+bias)*muon_pz + sin(numi_beam_angle_rad+bias)*muon_py);
  
  TVector3 neutrinoUnit(0,0,1);
  
  double dotcross = protonVect.Dot(neutrinoUnit.Cross(muonVect));
  if(dotcross<0) return -0.5;
  return 0.5;
  
}

double CCQENuUtils::GetSignedDeltaPhiT(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias){
  //The angle between the transverse component of the proton and neutron
  double dphit = -99;
  TVector3 protonVect(proton_px,-1.0*sin( numi_beam_angle_rad + bias )*proton_pz + cos(numi_beam_angle_rad + bias )*proton_py,0);
  TVector3 muonVect(muon_px,-1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,0);
  TVector3 muonUnit = -muonVect.Unit();  
  dphit = TMath::ACos(protonVect.Dot(muonUnit)/protonVect.Mag())*TMath::RadToDeg();


  //So dot product between the normal of the muon-neutrino plane and the proton vector.
  TVector3 protonVectSign(proton_px,
		      -1.0*sin(numi_beam_angle_rad + bias)*proton_pz + cos(numi_beam_angle_rad + bias)*proton_py,
		      1.0*cos(numi_beam_angle_rad+bias)*proton_pz + sin(numi_beam_angle_rad+bias)*proton_py);
  TVector3 muonVectSign(muon_px,
		    -1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,
		    1.0*cos(numi_beam_angle_rad+bias)*muon_pz + sin(numi_beam_angle_rad+bias)*muon_py);
  
  TVector3 neutrinoUnit(0,0,1);
  
  double dotcross = protonVectSign.Dot(neutrinoUnit.Cross(muonVectSign));
  if(dotcross<0) dphit*= -1;



  return dphit;
}

double CCQENuUtils::GetSignedDeltaAlphaT(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias){
  //The angle between the vector sum of the muon/proton transverse with repect to the muon pt.
  double dalphat = -99;

  TVector3 protonVect(proton_px,-1.0*sin(numi_beam_angle_rad + bias)*proton_pz + cos(numi_beam_angle_rad + bias)*proton_py,0);
  TVector3 muonVect(muon_px,-1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,0);
  TVector3 muonUnit = -muonVect.Unit();  
  dalphat = TMath::ACos((protonVect+muonVect).Dot(muonUnit)/(protonVect+muonVect).Mag())*TMath::RadToDeg();
    //So dot product between the normal of the muon-neutrino plane and the proton vector.
  TVector3 protonVectSign(proton_px,
		      -1.0*sin(numi_beam_angle_rad + bias)*proton_pz + cos(numi_beam_angle_rad + bias)*proton_py,
		      1.0*cos(numi_beam_angle_rad+bias)*proton_pz + sin(numi_beam_angle_rad+bias)*proton_py);
  TVector3 muonVectSign(muon_px,
		    -1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,
		    1.0*cos(numi_beam_angle_rad+bias)*muon_pz + sin(numi_beam_angle_rad+bias)*muon_py);
  
  TVector3 neutrinoUnit(0,0,1);
  
  double dotcross = protonVectSign.Dot(neutrinoUnit.Cross(muonVectSign));
  if(dotcross<0) dalphat*= -1;

  return dalphat;
}




double CCQENuUtils::GetDeltaPhiT(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias){
  //The angle between the transverse component of the proton and neutron
  double dphit = -99;
  TVector3 protonVect(proton_px,-1.0*sin( numi_beam_angle_rad + bias )*proton_pz + cos(numi_beam_angle_rad + bias )*proton_py,0);
  TVector3 muonVect(muon_px,-1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,0);
  TVector3 muonUnit = -muonVect.Unit();  
  dphit = TMath::ACos(protonVect.Dot(muonUnit)/protonVect.Mag())*TMath::RadToDeg();

  return dphit;
}

double CCQENuUtils::GetDeltaAlphaT(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias){
  //The angle between the vector sum of the muon/proton transverse with repect to the muon pt.
  double dalphat = -99;

  TVector3 protonVect(proton_px,-1.0*sin(numi_beam_angle_rad + bias)*proton_pz + cos(numi_beam_angle_rad + bias)*proton_py,0);
  TVector3 muonVect(muon_px,-1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,0);
  TVector3 muonUnit = -muonVect.Unit();  
  dalphat = TMath::ACos((protonVect+muonVect).Dot(muonUnit)/(protonVect+muonVect).Mag())*TMath::RadToDeg();
  
  return dalphat;
}

double CCQENuUtils::GetDeltaPtx(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias){
  double dpt = CCQENuUtils::GetDeltaPt(proton_px,proton_py,proton_pz,muon_px,muon_py,muon_pz,bias);//Gev
  double dalphat = CCQENuUtils::GetDeltaAlphaT(proton_px,proton_py,proton_pz,muon_px,muon_py,muon_pz,bias)*TMath::DegToRad();//rad
  double dptx = dpt*sin(dalphat);


  //So dot product between the normal of the muon-neutrino plane and the proton vector.
  TVector3 protonVect(proton_px,
		      -1.0*sin(numi_beam_angle_rad + bias)*proton_pz + cos(numi_beam_angle_rad + bias)*proton_py,
		      1.0*cos(numi_beam_angle_rad+bias)*proton_pz + sin(numi_beam_angle_rad+bias)*proton_py);
  TVector3 muonVect(muon_px,
		    -1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,
		    1.0*cos(numi_beam_angle_rad+bias)*muon_pz + sin(numi_beam_angle_rad+bias)*muon_py);
  
  TVector3 neutrinoUnit(0,0,1);
  
  double dotcross = protonVect.Dot(neutrinoUnit.Cross(muonVect));
  if(dotcross<0) dptx*= -1;

  return dptx;
}

double CCQENuUtils::GetDeltaPty(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias){
  double dpt = CCQENuUtils::GetDeltaPt(proton_px,proton_py,proton_pz,muon_px,muon_py,muon_pz,bias);//Gev
  double dalphat = CCQENuUtils::GetDeltaAlphaT(proton_px,proton_py,proton_pz,muon_px,muon_py,muon_pz,bias)*TMath::DegToRad();//rad
  double dpty = dpt*cos(dalphat);

  return dpty;
}



double CCQENuUtils::GetPn(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias){
  //The momentum of the struck neutron assuming CCQE interaction.


  TVector3 protonVect(proton_px,
		      -1.0*sin(numi_beam_angle_rad + bias)*proton_pz + cos(numi_beam_angle_rad + bias)*proton_py,
		      1.0*cos(numi_beam_angle_rad+bias)*proton_pz + sin(numi_beam_angle_rad+bias)*proton_py);
  TVector3 muonVect(muon_px,
		    -1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,
		    1.0*cos(numi_beam_angle_rad+bias)*muon_pz + sin(numi_beam_angle_rad+bias)*muon_py);

  TVector3 protonPtVect(proton_px,
			-1.0*sin(numi_beam_angle_rad + bias)*proton_pz + cos(numi_beam_angle_rad + bias)*proton_py,
			0);
  TVector3 muonPtVect(muon_px,
		      -1.0*sin(numi_beam_angle_rad + bias)*muon_pz + cos(numi_beam_angle_rad + bias)*muon_py,
		      0);



  TVector3 muonUnit = -muonVect.Unit();  

  //Adapted from NukeCCQE/Include/TransverseUtils.h which is from J. Sobczyk 14 Nov 2017
  //https://journals.aps.org/prc/abstract/10.1103/PhysRevC.95.065501
  //Eq. 11

  double pn = -99;
  double Mn = M_n/1E3;
  double Mp = M_p/1E3;
  double Mmu = M_mu/1E3;
  double MA = 6*Mn + 6*Mp - 92.162/1E3;//GeV
  double Bin=27.13/1E3;//GeV //average excitation energy instead of sampling it as in the paper
  double MAstar = MA - Mn + Bin; //GeV

  const double Epprim = sqrt(Mp*Mp + protonVect.Mag2());
  const double kprimL = muonVect.Z();
  const double pprimL = protonVect.Z();
  const double Eprim = sqrt(Mmu*Mmu+muonVect.Mag2());
  //const double pprimT = fPtProton->Mag();
  const double factor = MA - Eprim - Epprim + kprimL + pprimL;
  const double pT = (protonPtVect+muonPtVect).Mag();
  const double pL = -(MAstar*MAstar + pT*pT-factor*factor)/2.0/factor;
  

  pn = sqrt(pL*pL + pT*pT);
  
  return pn;
}




double CCQENuUtils::GetTheta(double px, double py, double pz){
   double pyprime = -1.0*sin(numi_beam_angle_rad)*pz + cos(numi_beam_angle_rad)*py;
   double pzprime =  1.0*cos(numi_beam_angle_rad)*pz + sin(numi_beam_angle_rad)*py;
   double pSquare = pow(px,2) + pow(pyprime,2) + pow(pzprime,2);
   if( 0. == pSquare )
     return -999.;
   else
     return acos( pzprime / sqrt(pSquare) );
}


double CCQENuUtils::GetTrueQ0(CCQENuEvent *event){
  double q0 = -1;
  q0 = event->mc_incomingPartVec[3]-event->mc_primFSLepton[3];
  return q0/1000.0;
}

double CCQENuUtils::GetTrueQ0(CCQENuTruth *event){
  double q0 = -1;
  q0 = event->mc_incomingPartVec[3]-event->mc_primFSLepton[3];
  return q0/1000.0;
}

double CCQENuUtils::GetTrueQ3(CCQENuEvent *event){
  double px = event->mc_primFSLepton[0]-event->mc_incomingPartVec[0];
  double py = event->mc_primFSLepton[1]-event->mc_incomingPartVec[1];
  double pz = event->mc_primFSLepton[2]-event->mc_incomingPartVec[2];
  double q3 = sqrt(px*px+py*py+pz*pz);

  return q3/1000.0;
}

double CCQENuUtils::GetTrueQ3(CCQENuTruth *event){
  double px = event->mc_primFSLepton[0]-event->mc_incomingPartVec[0];
  double py = event->mc_primFSLepton[1]-event->mc_incomingPartVec[1];
  double pz = event->mc_primFSLepton[2]-event->mc_incomingPartVec[2];
  double q3 = sqrt(px*px+py*py+pz*pz);

  return q3/1000.0;
}

double CCQENuUtils::GetTrueQ2(CCQENuEvent *event){
  double muon_theta=GetTheta(event->mc_primFSLepton[0], event->mc_primFSLepton[1], event->mc_primFSLepton[2]);
  return GetTrueQ2(event->mc_incomingE, event->mc_primFSLepton[3], muon_theta);
}

double CCQENuUtils::GetTrueQ2(CCQENuTruth *event){
  double muon_theta=GetTheta(event->mc_primFSLepton[0], event->mc_primFSLepton[1], event->mc_primFSLepton[2]);
  return GetTrueQ2(event->mc_incomingE, event->mc_primFSLepton[3], muon_theta);
}

double CCQENuUtils::GetTrueQ2(double Enu, double Emu, double muon_theta){
  //  return 4 * Emu * Enu *  pow( sin(muon_theta /2), 2);//in Mev^2
  return 2.0*Enu*(Emu-TMath::Sqrt(Emu*Emu-M_mu*M_mu)*cos(muon_theta))-(M_mu*M_mu);//in MeV^2
}
			      
double CCQENuUtils::GetTrueW(CCQENuEvent *event){
  double nuclMass = M_nucleon;
  if( NEUTRON_PDG == event->mc_targetNucleon )
    nuclMass = M_n;
  else if( PROTON_PDG == event->mc_targetNucleon )
    nuclMass = M_p;
  return GetTrueW(event->mc_incomingE, event->mc_primFSLepton[3], nuclMass , GetTrueQ2(event));
}

double CCQENuUtils::GetTrueW(CCQENuTruth *event){
  double nuclMass = M_nucleon;
  if( NEUTRON_PDG == event->mc_targetNucleon )
    nuclMass = M_n;
  else if( PROTON_PDG == event->mc_targetNucleon )
    nuclMass = M_p;
  return GetTrueW(event->mc_incomingE, event->mc_primFSLepton[3], nuclMass , GetTrueQ2(event));
}

double CCQENuUtils::GetTrueW(double Enu, double Emu, double m_nucleon, double Q2){
  return TMath::Sqrt( pow(m_nucleon,2) + 2.* (Enu - Emu) * m_nucleon - Q2)  ;//in MeV
}




double CCQENuUtils::GetTruex(CCQENuEvent *event){
  return GetTruex(this->GetTrueQ2(event),event->mc_incomingE-event->mc_primFSLepton[3]);
}
double CCQENuUtils::GetTruex(CCQENuTruth *event){
  return GetTruex(this->GetTrueQ2(event),event->mc_incomingE-event->mc_primFSLepton[3]);
}
double CCQENuUtils::GetTruex(double Q2, double nu){
  return Q2/(2*(M_n+M_p)/2*nu);
}

double CCQENuUtils::GetTruey(CCQENuEvent *event){
  return GetTruey(event->mc_incomingE,event->mc_incomingE-event->mc_primFSLepton[3]);
}
double CCQENuUtils::GetTruey(CCQENuTruth *event){
    return GetTruey(event->mc_incomingE,event->mc_incomingE-event->mc_primFSLepton[3]);
}
double CCQENuUtils::GetTruey(double enu, double nu){
  return nu/enu;
}











double CCQENuUtils::GetRPANievesResonantWeight(CCQENuEvent *event, int variation){
  double ret = 1.0;
  int inttype = event->mc_intType;
  if(inttype==2 ){
    ret = weight_cv_and_var_RPA->getWeight(event->mc_Q2/(1.0e6));//Requires Q2 in GeV^2 not MeV
  }
  return ret;
}
double CCQENuUtils::GetRPANievesResonantWeight(CCQENuTruth *event, int variation){
  double ret = 1.0;
  int inttype = event->mc_intType;
  if(inttype==2 ){
    ret = weight_cv_and_var_RPA->getWeight(event->mc_Q2/(1.0e6));//Requires Q2 in GeV^2 not MeV
  }
  return ret;
}

double CCQENuUtils::GetRPAMINOSResonantWeight(CCQENuEvent *event, int variation){
  //This is from arxiv.org:1410.8613 Adamson et al PRD 91 (2015) 012005
  double ret = 1.0;
  if(event->mc_intType!=2) return ret;
  ret = 1.010 / (1.0 + TMath::Exp(1.0 - TMath::Sqrt(event->mc_Q2/(1.0e6))/0.156));
  return ret;
}

double CCQENuUtils::GetRPAMINOSResonantWeight(CCQENuTruth *event, int variation){
  //This is from arxiv.org:1410.8613 Adamson et al PRD 91 (2015) 012005
  double ret = 1.0;
  if(event->mc_intType!=2) return ret;
  ret = 1.010 / (1.0 + TMath::Exp(1.0 - TMath::Sqrt(event->mc_Q2/(1.0e6))/0.156));
  return ret;
}

double CCQENuUtils::GetZExpWeight(CCQENuEvent *event,int variation){
  double ret = 1.0;

  //variations
  //0 : CV value
  //!0 : Universe number+1
 
  if(variation <0|| (!doZExp&&!m_runHighNu)){
    return 1.0;
  }
  if(event->mc_intType!=1) return 1.0;//CCQE
  if(event->mc_targetZ<6) return 1.0;//Don't apply to hydrogen
  const double q2 = event->mc_Q2/(1000*1000);//GeV
  if(variation==0) ret=weight_cv_zexp->getWeight(q2);
  else ret=weight_cv_zexp->getWeight(q2,variation-1);
  return ret;
}

double CCQENuUtils::GetZExpWeight(CCQENuTruth *event,int variation){
  double ret = 1.0;

  //variations
  //0 : CV value
  //!0 : Universe number+1
  if(variation < 0|| (!doZExp&&!m_runHighNu)){
    return 1.0;
  }
  if(event->mc_intType!=1) return 1.0;//CCQE
  if(event->mc_targetZ<6) return 1.0;//Don't apply to hydrogen
  const double q2 = event->mc_Q2/(1000*1000);//GeV
  if(variation==0) ret=weight_cv_zexp->getWeight(q2);
  else ret=weight_cv_zexp->getWeight(q2,variation-1);
  return ret;
}

double CCQENuUtils::GetDISWeight(CCQENuEvent *event){
  double ret = 1.0;


  const double Enu= event->mc_incomingE;//in MeV
  const double Q2=GetTrueQ2(event);
  const double W=GetTrueW(event);
  bool trueDIS= ( (W/1000. >= 2.0) && (Q2/1.0e6 >= 1.0) && (event->mc_intType == 3) );
  if(!trueDIS) return 1.0;
  const double x=event->mc_Bjorkenx;
  const double y=event->mc_Bjorkeny;
  const int targetZ=event->mc_targetZ;
  ret=weight_cv_DIS->getWeight(x,y,Enu/1000.,targetZ);
    
  return ret;
}

double CCQENuUtils::GetDISWeight(CCQENuTruth *truth){
  double ret = 1.0;


  const double Enu= truth->mc_incomingE;//in MeV
  const double Q2=GetTrueQ2(truth);
  const double W=GetTrueW(truth);
  bool trueDIS= ( (W/1000. >= 2.0) && (Q2/1.0e6 >= 1.0) && (truth->mc_intType == 3) );
  if(!trueDIS) return 1.0;
  const double x=truth->mc_Bjorkenx;
  const double y=truth->mc_Bjorkeny;
  const int targetZ=truth->mc_targetZ;
  ret=weight_cv_DIS->getWeight(x,y,Enu/1000.,targetZ);
    
  return ret;
}


double CCQENuUtils::GetRPAWeight(CCQENuEvent *event,int variation){
  double ret = 1.0;

  //variations
  //0 : CV value
  //1 : hq2pos
  //2 : hq2neg
  //3 : lq2pos
  //4 : lq2neg

  if(variation > 4|| !doRPA){
    return 1.0;
  }
  if(event->mc_intType!=1) return 1.0;
  if(event->mc_targetZ<6) return 1.0;
  const double q3=GetTrueQ3( event );//GeV
  const double q0=GetTrueQ0( event );//GeV
  if(variation==0) ret=weight_cv_and_var_RPA->getWeight(q0,q3);
  else if(variation==1) ret=weight_cv_and_var_RPA->getWeightHighQ2(q0,q3,1);
  else if(variation==2) ret=weight_cv_and_var_RPA->getWeightHighQ2(q0,q3,-1);
  else if(variation==3) ret=weight_cv_and_var_RPA->getWeightLowQ2(q0,q3,1);
  else if(variation==4) ret=weight_cv_and_var_RPA->getWeightLowQ2(q0,q3,-1);
  else cout << "Should not have gotten here. CCQENuUtils::GetRPAWeight(CCQENuTruth *event, int variation)"<< endl;
  return ret;
}

double CCQENuUtils::GetRPAWeight(CCQENuTruth *event, int variation){
  double ret = 1.0;
  
  //variations
  //0 : CV value
  //1 : hq2pos
  //2 : hq2neg
  //3 : lq2pos
  //4 : lq2neg

  if(variation > 4|| !doRPA){
    return 1.0;
  }
  if(event->mc_intType!=1) return 1.0;
  if(event->mc_targetZ<6) return 1.0;
  const double q3=GetTrueQ3( event );//GeV
  const double q0=GetTrueQ0( event );//GeV
  if(variation==0) ret=weight_cv_and_var_RPA->getWeight(q0,q3);
  else if(variation==1) ret=weight_cv_and_var_RPA->getWeightHighQ2(q0,q3,1);
  else if(variation==2) ret=weight_cv_and_var_RPA->getWeightHighQ2(q0,q3,-1);
  else if(variation==3) ret=weight_cv_and_var_RPA->getWeightLowQ2(q0,q3,1);
  else if(variation==4) ret=weight_cv_and_var_RPA->getWeightLowQ2(q0,q3,-1);
  else cout << "Should not have gotten here. CCQENuUtils::GetRPAWeight(CCQENuTruth *event, int variation)"<< endl;

  return ret;
}

template<class T> T sqr(T x) { return x*x; }
double CCQENuUtils::Get2p2hWeight(CCQENuTruth *event, int variation){
  
  //variations
  //0 : CV value 
  //1 : nn+pp pair only
  //2 : np pair only
  //3 : qe 1p1h variation. 
  //4 : wgt = 1


  if(variation>=4 || !do2p2h ){
    return 1.0;
  }
  if(event->mc_intType!=1 && event->mc_intType!=8){
    return 1.0; //if given invalid variations or the user doesn't want to apply this modification or the MC event is not CCQE or MEC
  }

  if(event->mc_targetA == 1){
    return 1.0;
  }
  bool applyOn2p2h = false;
  bool applyOn1p1h = false;
  
  if(variation==0 || variation==1 || variation==2) applyOn2p2h = true;//CV, nn+pp pair only, np pair only fits
  else if (variation ==3) applyOn1p1h = true;
  if(event->mc_intType==1 && !applyOn1p1h) return 1.0; //if CCQE and don't apply 1p1h don't apply weights
  if(event->mc_intType==8 && !applyOn2p2h) return 1.0; //if MEC and don't apply 2p2h don't apply weights
  if(event->mc_intType==8 && applyOn1p1h) return 1.0; //if MEC and apply 1p1h don't apply weights
  bool isnnorpp = false;
  bool isnp = false;

  //now target analysis
  int target = event->mc_targetNucleon;
  if(target-2000000200==0 || target-2000000200==2) isnnorpp = true;
  if(target-2000000200==1) isnp = true;

  if(variation==1 && !isnnorpp) return 1.0;//variation 1 is for nn/pp only interactions
  if(variation==2 && !isnp) return 1.0;//variation 2 is for np only interactions

  const double q3=GetTrueQ3( event );//GeV
  const double q0=GetTrueQ0( event );//GeV
  double ret = 1.0;
  //Add mcreweight code here
  if(variation==0) ret=weight_cv_2p2h->getWeight(q0,q3);
  else if(variation==1) ret=weight_nn_2p2h->getWeight(q0,q3);
  else if(variation==2) ret=weight_np_2p2h->getWeight(q0,q3);
  else if(variation==3) ret=weight_qe_2p2h->getWeight(q0,q3);
  else cout <<"Should not have gotten here. CCQENuUtils::Get2p2hWeight(CCQENuTruth *event, int variation)"<< endl;
  return ret;
}

double CCQENuUtils::Get2p2hWeight(CCQENuEvent *event, int variation){
  
  //variations
  //0 : CV value 
  //1 : nn+pp pair only
  //2 : np pair only
  //3 : qe 1p1h variation. 
  //4 : wgt = 1

  if(variation>=4 || !do2p2h ){
    return 1.0;
  }
  if(event->mc_targetA == 1){
    return 1.0;
  }
  if(event->mc_intType!=1 && event->mc_intType!=8){
    return 1.0; //if given invalid variations or the user doesn't want to apply this modification or the MC event is not CCQE or MEC
  }
  bool applyOn2p2h = false;
  bool applyOn1p1h = false;
  
  if(variation==0 || variation==1 || variation==2) applyOn2p2h = true;//CV, nn+pp pair only, np pair only fits
  else if (variation ==3) applyOn1p1h = true;
  if(event->mc_intType==1 && !applyOn1p1h) return 1.0; //if CCQE and don't apply 1p1h don't apply weights
  if(event->mc_intType==8 && !applyOn2p2h) return 1.0; //if MEC and don't apply 2p2h don't apply weights
  if(event->mc_intType==8 && applyOn1p1h) return 1.0; //if MEC and don't apply 1p1h don't apply weights  
  bool isnnorpp = false;
  bool isnp = false;

  //now target analysis
  int target = event->mc_targetNucleon;
  if(target-2000000200==0 || target-2000000200==2) isnnorpp = true;
  if(target-2000000200==1) isnp = true;
  
  if(variation==1 && !isnnorpp) return 1.0;//variation 1 is for nn/pp only interactions
  if(variation==2 && !isnp) return 1.0;//variation 2 is for np only interactions
 

  const double q3=GetTrueQ3( event );//GeV
  const double q0=GetTrueQ0( event );//GeV
  double ret = 1.0;
  //Add mcreweight code here
  if(variation==0) ret=weight_cv_2p2h->getWeight(q0,q3);
  else if(variation==1) ret=weight_nn_2p2h->getWeight(q0,q3);
  else if(variation==2) ret=weight_np_2p2h->getWeight(q0,q3);
  else if(variation==3) ret=weight_qe_2p2h->getWeight(q0,q3);
  else cout <<"Should not have gotten here. CCQENuUtils::Get2p2hWeight(CCQENuEvent *event, int variation)"<< endl;

  return ret;
}

double CCQENuUtils::GetElasticWeight ( CCQENuEvent *event ){
  Long64_t entry = (Long64_t) event->eventID;
  weight_fsi_ccqenu->calcWeights( 
             event->mc_incoming, event->mc_primaryLepton, event->mc_charm, 
             event->mc_intType, event->mc_targetA, event->mc_targetZ, event->mc_resID, 
					   event->mc_er_nPart, event->mc_er_ID, event->mc_er_status, 
					   event->mc_er_FD, event->mc_er_LD, event->mc_er_mother, 
					   event->mc_er_Px, event->mc_er_Py, event->mc_er_Pz, event->mc_er_E, 
             entry );

  double ret = 1;
  ret =  weight_fsi_ccqenu->GetElasticWeight( fsi_config );
  return ret;
}

double CCQENuUtils::GetElasticWeight ( CCQENuTruth *event ){
  Long64_t entry = (Long64_t) event->eventID;
  weight_fsi_ccqenu->calcWeights( 
             event->mc_incoming, event->mc_primaryLepton, event->mc_charm, 
             event->mc_intType, event->mc_targetA, event->mc_targetZ, event->mc_resID, 
					   event->mc_er_nPart, event->mc_er_ID, event->mc_er_status, 
					   event->mc_er_FD, event->mc_er_LD, event->mc_er_mother, 
					   event->mc_er_Px, event->mc_er_Py, event->mc_er_Pz, event->mc_er_E, 
             entry );

  double ret = 1;
  ret =  weight_fsi_ccqenu->GetElasticWeight( fsi_config );
  return ret;
}

double CCQENuUtils::GetElasticWeightCai ( CCQENuEvent *event ){
  return weight_fsi_ccqenu_cai->getWeightPoly( 
             event->mc_intType, event->mc_targetA, event->mc_targetZ, 
					   event->mc_er_nPart, event->mc_er_ID, event->mc_er_status, 
					   event->mc_er_FD, event->mc_er_LD, event->mc_er_mother, 
					   event->mc_er_Px, event->mc_er_Py, event->mc_er_Pz, event->mc_er_E);

}

double CCQENuUtils::GetElasticWeightCai ( CCQENuTruth *event ){
  return weight_fsi_ccqenu_cai->getWeightPoly( 
             event->mc_intType, event->mc_targetA, event->mc_targetZ, 
					   event->mc_er_nPart, event->mc_er_ID, event->mc_er_status, 
					   event->mc_er_FD, event->mc_er_LD, event->mc_er_mother, 
					   event->mc_er_Px, event->mc_er_Py, event->mc_er_Pz, event->mc_er_E);
}



double CCQENuUtils::GetAbsorptionWeight ( CCQENuEvent *event ){
  Long64_t entry = (Long64_t) event->eventID;
  weight_fsi_ccqenu->calcWeights( 
             event->mc_incoming, event->mc_primaryLepton, event->mc_charm, 
             event->mc_intType, event->mc_targetA, event->mc_targetZ, event->mc_resID, 
					   event->mc_er_nPart, event->mc_er_ID, event->mc_er_status, 
					   event->mc_er_FD, event->mc_er_LD, event->mc_er_mother, 
					   event->mc_er_Px, event->mc_er_Py, event->mc_er_Pz, event->mc_er_E, 
             entry );

  double ret = 1;
  ret =  weight_fsi_ccqenu->GetAbsorptionWeight( );
  return ret;
}


double CCQENuUtils::GetAbsorptionWeight ( CCQENuTruth *event ){
  Long64_t entry = (Long64_t) event->eventID;
  weight_fsi_ccqenu->calcWeights( 
             event->mc_incoming, event->mc_primaryLepton, event->mc_charm, 
             event->mc_intType, event->mc_targetA, event->mc_targetZ, event->mc_resID, 
					   event->mc_er_nPart, event->mc_er_ID, event->mc_er_status, 
					   event->mc_er_FD, event->mc_er_LD, event->mc_er_mother, 
					   event->mc_er_Px, event->mc_er_Py, event->mc_er_Pz, event->mc_er_E, 
             entry );

  double ret = 1;
  ret =  weight_fsi_ccqenu->GetAbsorptionWeight( );
  return ret;
}

double CCQENuUtils::GetMKWeight( CCQENuEvent *event ){
  double ret = 1;
  ret = weight_MK->getWeight(event->mc_w*1e-3, event->mc_Q2*1e-6, event->mc_current, event->mc_intType, 
			    event->mc_er_nPart, event->mc_targetA, event->mc_er_ID, event->mc_er_status);

  return ret;
}

double CCQENuUtils::GetMKWeight( CCQENuTruth *event ){
  double ret = 1;
  ret = weight_MK->getWeight(event->mc_w*1e-3, event->mc_Q2*1e-6, event->mc_current, event->mc_intType, 
			    event->mc_er_nPart, event->mc_targetA, event->mc_er_ID, event->mc_er_status);

  return ret;
}

double CCQENuUtils::GetMINERvALowQ2( CCQENuEvent *event ){
  double ret = 1;
  if(event->mc_intType == 2 && event->mc_current == 1)  ret = weight_minerva_lowq2->getWeight( GetTrueQ2(event)*1e-6, "JOINT", 0 );

  return ret;
}

double CCQENuUtils::GetMINERvALowQ2( CCQENuTruth *event ){
  double ret = 1;
  if(event->mc_intType == 2 && event->mc_current == 1)  ret = weight_minerva_lowq2->getWeight( GetTrueQ2(event)*1e-6, "JOINT", 0 );

  return ret;
}

double CCQENuUtils::GetMINERVAQ2QEWeight(CCQENuEvent *event) {
  double ret = 1;
  double bindingE = 34.0;
  double true_muon_px   = event->mc_primFSLepton[0];
  double true_muon_py   = event->mc_primFSLepton[1];
  double true_muon_pz   = event->mc_primFSLepton[2];
  double true_muon_p    = this->GetTotalMomentum( true_muon_px, true_muon_py, true_muon_pz );
  double true_theta     = this->GetTheta( true_muon_px, true_muon_py, true_muon_pz );
  double true_q2_tmk    = this->GetTrueCCQEQ2( true_muon_p, true_theta, bindingE );

  if( cutter->passTrueCCQELike( event )) ret = weight_minerva_q2qe->getWeight(true_q2_tmk);
  return ret;
}
double CCQENuUtils::GetMINERVAQ2QEWeight(CCQENuTruth *event) {
  double ret = 1;
  double bindingE = 34.0;
  double true_muon_px   = event->mc_primFSLepton[0];
  double true_muon_py   = event->mc_primFSLepton[1];
  double true_muon_pz   = event->mc_primFSLepton[2];
  double true_muon_p    = this->GetTotalMomentum( true_muon_px, true_muon_py, true_muon_pz );
  double true_theta     = this->GetTheta( true_muon_px, true_muon_py, true_muon_pz );
  double true_q2_tmk    = this->GetTrueCCQEQ2( true_muon_p, true_theta, bindingE );
  if( cutter->passTrueCCQELike( event )) ret = weight_minerva_q2qe->getWeight(true_q2_tmk);
  return ret;
}

double CCQENuUtils::GetNuclearScreeningWeight(double nu, double Q2){
  double ret =1;
  ret = weight_nuclearscreening->GetWeight(nu,Q2);
  return ret;
}

double CCQENuUtils::GetNuclearScreeningWeight(CCQENuEvent *event){
  double ret =1;
  if(event->mc_intType==1 || event->mc_intType>3) return 1;
  double nu = this->GetTrueQ0(event);
  double Q2 = this->GetTrueQ2(event)/(1000.*1000.);
  ret = weight_nuclearscreening->GetWeight(nu,Q2);
  
  return ret;
}

double CCQENuUtils::GetNuclearScreeningWeight(CCQENuTruth *event){
  double ret =1;
  if(event->mc_intType==1 || event->mc_intType>3) return 1;
  double nu = this->GetTrueQ0(event);
  double Q2 = this->GetTrueQ2(event)/(1000.*1000.);
  ret = weight_nuclearscreening->GetWeight(nu,Q2);
  
  return ret;
}


void CCQENuUtils::SetNeutronReweight()
{
  mnvHadronReweight->useReweightedNeutronCV();
}

double CCQENuUtils::GetNeutronCVRW( CCQENuEvent* event, int mode )
{
  Long64_t entry = event->fChain->GetReadEntry();
  double w = mnvHadronReweight->reweightNeutronCV(entry,false);
  //  cout << "\tCVWEIGHT\t" << w << endl;
  return w;
}

double CCQENuUtils::GetNeutronCVRW( CCQENuTruth* event, int mode )
{
  //Long64_t entry = event->fChain->GetReadEntry();
  //double w = mnvHadronReweight->reweightNeutronCV(entry,true);
  double w = 1;
  return w;
}

double CCQENuUtils::GetNeutronCVTest( CCQENuEvent* event, int mode, double rw, TH1D* weights  )
{
  //mnvHadronReweight->neutronWeightModElastic = weights;
  //mnvHadronReweight->neutronReweightScale = rw;
  //mnvHadronReweight->SetInelasticWeight( weights );
  //Long64_t entry = event->fChain->GetReadEntry();
  //double w = mnvHadronReweight->reweightNeutronCV(entry,false);

  //cout<<"GetCVRW: "<<rw<<", "<<w<<endl;
  //if(w != 1 && mode !=0 )
  //{
  //  double keLimit = 150; //MeV
  //  double mass = 939.56542052 ;

  //  for( int i = 0; i< event->mc_nFSPart; i ++ )
  //  {
  //    if ( event->mc_FSPartPDG[i] != 2112 ) continue;
  //    if( event->mc_FSPartE[i]-mass > keLimit ) 
  //    {
  //      cout<<"KE: "<< event->mc_FSPartE[i]-mass<<", "<< w<<endl;
  //      return 1;
  //    }
  //  }
  //}
  double w = 1;
  return w;
}

double CCQENuUtils::GetPtRecoilBkgWeight(CCQENuEvent *event){
  double ret = 1.0;
  if(!cutter->passTrueSingleChargedPion( event ) && !cutter->passTrueSingleNeutralPion( event ) && !cutter->passTrueMultiPion( event )) return 1; //This event is not a pion state event therefore we don't reweight
  double reco_muon_px   =  event->CCQENu_leptonE[0];
  double reco_muon_py   =  event->CCQENu_leptonE[1];
  double reco_muon_pz   =  event->CCQENu_leptonE[2];
  double recoil = event->recoil_summed_energy[0]/1000.0;
  double pt = this->GetTransverseMomentumWRTBeam( reco_muon_px, reco_muon_py, reco_muon_pz ) / pow(10,3);  
  //01-20-2020 new kevin fit
  ret = 1 + (-0.40352354995845363 + 7.567852048332732/Power(2.718281828459045,10.079490850299035*Power(pt,2)) -  0.30287822718991253*pt)/Power(2.718281828459045,(1250*Power(recoil,2))/9.) + 0.9000000000000001*recoil*(0.5 + 0.1625/Max(0.075,pt));

  return ret;
  
}

double CCQENuUtils::GetPtRecoilQELikeWeight(CCQENuEvent *event, string sample){
  double ret = 1.0;
  if(cutter->passTrueCCQELike( event )) return 1;//If qelike we don't care.
  //Was doing this in reco space... 
  
  double reco_muon_px   =  event->CCQENu_leptonE[0];
  double reco_muon_py   =  event->CCQENu_leptonE[1];
  double reco_muon_pz   =  event->CCQENu_leptonE[2];
  double recoil = event->recoil_energy_nonmuon_nonvtx0mm;
  double pt = this->GetTransverseMomentumWRTBeam( reco_muon_px, reco_muon_py, reco_muon_pz ) / pow(10,3);  
  
  /*  
  double true_muon_px   =  event->mc_primFSLepton[0];
  double true_muon_py   =  event->mc_primFSLepton[1];
  double true_muon_pz   =  event->mc_primFSLepton[2];
  double recoil = this->GetEventTrueVisibleEnergy(event,false,0);
  double pt = this->GetTransverseMomentumWRTBeam( true_muon_px, true_muon_py, true_muon_pz ) / pow(10,3);  
  */

  int mybin = -1;
  if(sample=="Signal") {
    mybin = weight_PtRecoil_signal->FindBin(recoil,pt);
    ret = weight_PtRecoil_signal->GetBinContent(mybin);
  }
  else if(sample=="MichelSideBand"){
    mybin = weight_PtRecoil_michel->FindBin(recoil,pt);
    ret = weight_PtRecoil_michel->GetBinContent(mybin);
  }
  else if(sample=="BlobSideBand"){
    mybin =  weight_PtRecoil_blob->FindBin(recoil,pt);
    ret = weight_PtRecoil_blob->GetBinContent(mybin);
  }
  else if(sample=="MicBlobSideBand"){
    mybin =  weight_PtRecoil_micblob->FindBin(recoil,pt);
    ret = weight_PtRecoil_micblob->GetBinContent(mybin);
  }
  else cout << "You passed a sample that is not constrained in the ptrecoil weighter" << endl;


  //  cout << pt << "\t" << recoil << "\t" << ret << endl;

  if(ret<0) ret=0;
  return ret;
  
}

vector<double> CCQENuUtils::RemapShifts(double cvval_x,vector<double> vals,vector<double> mypzshift,vector<double> myrecoilshift,HyperDimLinearizer *dim){
  vector<double> mappedShifts;
  //This explicitly assumes we are doing a 2D analysis with pz and recoil mapped on the xaxis
  if(vals.size()!=3) cout<<"Your coding of the filllaterrorbands() for pz recoil mapped on the x axis via HyperDimLinearizer is done incorrectly. Please only pass the three values necessary. Pz ,pt,and recoil."<< endl;
  for(unsigned int i=0;i<mypzshift.size();i++){
    double newpz = mypzshift[i]+vals[2];
    double newrecoil = myrecoilshift[i]+vals[0];
    if(mypzshift[i]<-100000) newpz = vals[2];
    if(myrecoilshift[i]<-100000) newrecoil = vals[0];
    vector<double> binvals;
    binvals.push_back(newrecoil);//don't fill pt as that is handled in 2D
    binvals.push_back(0);
    binvals.push_back(newpz);

    double newbin = dim->GetBin(binvals).first;
    mappedShifts.push_back(newbin-cvval_x);
  }  
  return mappedShifts;
}


template<class T>
double CCQENuUtils::GetQ2KfWeight( T* event, int model )
{
  //cout<<"entering GetQ2KfWeight"<<endl;
  if( event->mc_intType != 1 || event->mc_current != 1 ) return 1.; //not ccqe
  if( event->mc_targetZ != 6 ) return 1.; // not carbon.. return 1. 

  //cout<<"Get init parts"<<endl;
  TLorentzVector neutrino( event->mc_incomingPartVec[0],event->mc_incomingPartVec[1],event->mc_incomingPartVec[2],event->mc_incomingPartVec[3]);
  TLorentzVector lepton( event->mc_primFSLepton[0],event->mc_primFSLepton[1],event->mc_primFSLepton[2],event->mc_primFSLepton[3]);
  TLorentzVector initNuc( event->mc_initNucVec[0],event->mc_initNucVec[1],event->mc_initNucVec[2],event->mc_initNucVec[3]);

  //cout<<"Get Nucleon part"<<endl;
  Int_t nucleon_index = -1;
  int npart = event->mc_er_nPart;
  //if(event->mc_er_nPart<npart ) npart = event->mc_er_nPart;
  for( Int_t i = 0; i < npart; ++i )
  {
    if( event->mc_er_status[i] != 14 ) continue;
    if( (event->mc_er_ID[i] == 2212 || event->mc_er_ID[i] == 2112) &&  event->mc_er_FD[i] == event->mc_er_LD[i]  )
    {
      nucleon_index = i;
      break;
    }
  }

  //cout<<"nucleon index = " << nucleon_index<<endl;
  if( nucleon_index == -1 ) return 1.; // not sure what this is, let's just return 1. 

  TLorentzVector istNucInNucleus( event->mc_er_Px[nucleon_index],event->mc_er_Py[nucleon_index],event->mc_er_Pz[nucleon_index],event->mc_er_E[nucleon_index]);

  //double q0 = (neutrino-lepton).E()/1000.;
  //double q3 = (neutrino-lepton).P()/1000.;
  double qsq = abs((neutrino-lepton).M()/1000.);
  //double tp = (istNucInNucleus.E()-istNucInNucleus.M())/1000.;
  double kf = initNuc.P()/1000.;


  TH2D* h = NULL;
  if(model==0) h = weight_qsqkf_sf;
  else if (model==1) h = weight_qsqkf_lfg ;

  //int q0bin = h->GetXaxis()->FindBin(q0);
  //int q3bin = h->GetYaxis()->FindBin(q3);
  //cout<<"got h"<<endl;
  int qsqbin = h->GetXaxis()->FindBin(qsq);
  int kfbin = h->GetYaxis()->FindBin(kf);
  if( qsqbin > h->GetNbinsX() ) return 1.;
  if( kfbin > h->GetNbinsY() ) return 1.;

  double w = h->GetBinContent(qsqbin,kfbin);
  //cout<<"returning "<< w<<endl;
  //return h->GetBinContent(q0bin,q3bin,kfbin);
  return w;
}

template double CCQENuUtils::GetQ2KfWeight( CCQENuEvent* event , int model);
template double CCQENuUtils::GetQ2KfWeight( CCQENuTruth* truth , int model);


double CCQENuUtils::GetNeutronIntWeight( const CCQENuEvent* event, double dropRate, double threshold )
{
  std::vector< double > energy3D;
  // for( int i = 0; i<event->CCQENu_BlobIs3D_sz; i++ )
  // {
  //   if( event->CCQENu_BlobIs3D[i] != 1 ) continue;
  //   //if( event->CCQENu_BlobZ[i] < event->vtx[2] ) continue;
  //   energy3D.push_back( event->CCQENu_BlobTotalE[i] );
  // }
  std::sort( energy3D.rbegin(), energy3D.rend() );
  double dw = 0;
  int nBlobs = energy3D.size();
  if( nBlobs > 0 )
  {
    if(energy3D[0]<threshold){
      for( int i = 0; i< nBlobs; i++ ) dw+= pow(dropRate,i+1);
    }
  }
  dw = std::min(1., dw );

  return 1-dw;
}

double CCQENuUtils::GetNeutronIntWeight( const CCQENuTruth* event, double dropRate, double threshold )
{
  return 1.0;
}


std::vector<string> CCQENuUtils::GetGenieKnobNames() 
{ 

  std::vector<string> genieKnobNames; 

  if( ! use_genie_split ){
    genieKnobNames.push_back( "GENIE" );
  } else {
    genieKnobNames.push_back( "GENIE_AGKYxF1pi" );
    genieKnobNames.push_back( "GENIE_CCQEPauliSupViaKF" );
    genieKnobNames.push_back( "GENIE_EtaNCEL" );
    genieKnobNames.push_back( "GENIE_FrAbs_N" );
    genieKnobNames.push_back( "GENIE_FrAbs_pi" );
    genieKnobNames.push_back( "GENIE_FrCEx_N" ); 
    genieKnobNames.push_back( "GENIE_FrCEx_pi" );
    genieKnobNames.push_back( "GENIE_FrElas_N" );
    genieKnobNames.push_back( "GENIE_FrElas_pi" );
    genieKnobNames.push_back( "GENIE_FrInel_N" );
    //    genieKnobNames.push_back( "GENIE_FrInel_pi" );//Removed after it was discovered FSI knobs are NOT independent. This was essentially double counting with absorption
    genieKnobNames.push_back( "GENIE_FrPiProd_N" );
    genieKnobNames.push_back( "GENIE_FrPiProd_pi" );
    genieKnobNames.push_back( "GENIE_MFP_N" );
    genieKnobNames.push_back( "GENIE_MFP_pi" );
    if (useGENIE_MaCCQE) genieKnobNames.push_back( "GENIE_MaCCQE" );
    else
    {
      genieKnobNames.push_back( "GENIE_MaCCQEshape" );
      genieKnobNames.push_back( "GENIE_NormCCQE" );
    }
    genieKnobNames.push_back( "GENIE_MaNCEL" );
    genieKnobNames.push_back( "GENIE_MaRES" );
    genieKnobNames.push_back( "GENIE_MvRES" );
    genieKnobNames.push_back( "GENIE_NormCCRES" );
    genieKnobNames.push_back( "GENIE_NormDISCC" );
    genieKnobNames.push_back( "GENIE_NormNCRES" );
    genieKnobNames.push_back( "GENIE_RDecBR1gamma" );
    genieKnobNames.push_back( "GENIE_Rvn1pi" );
    genieKnobNames.push_back( "GENIE_Rvn2pi" );
    genieKnobNames.push_back( "GENIE_Rvp1pi" );
    genieKnobNames.push_back( "GENIE_Rvp2pi" );
    genieKnobNames.push_back( "GENIE_Theta_Delta2Npi" );
    genieKnobNames.push_back( "GENIE_VecFFCCQEshape" );
    genieKnobNames.push_back( "GENIE_AhtBY" ); 
    genieKnobNames.push_back( "GENIE_BhtBY" );
    genieKnobNames.push_back( "GENIE_CV1uBY" );
    genieKnobNames.push_back( "GENIE_CV2uBY" ); 
  }

  return genieKnobNames; 
}


//====================================================================
// Create and Get Error Band Functions
//====================================================================
void CCQENuUtils::createVertErrorBandWgts()
{

  vert_error_band_wgts = new StrVecMap();

  (*vert_error_band_wgts)["Flux"] = new vector<double>( m_nFluxUniverses, 1.0 );

  (*vert_error_band_wgts)["MINOS_Reconstruction_Efficiency"] = new vector<double>( 2, 1.0 ); 

  // HadronReweight
  string myplaylist = *myPlaylist;
  if(myplaylist.find("me")!=string::npos){
    (*vert_error_band_wgts)["Reweight_Pion"] = new vector<double>( 2, 1.0 ); 
    (*vert_error_band_wgts)["Reweight_Proton"] = new vector<double>( 2, 1.0 ); 
    (*vert_error_band_wgts)["Reweight_Neutron"] = new vector<double>( 2, 1.0 ); 
  }
  
  if(GlobalParameters::Get().m_analysisType == kNeutron) (*vert_error_band_wgts)["Neutron_Interaction"] = new vector<double>( 2, 1.0 ); 

  (*vert_error_band_wgts)["Target_Mass"] = new vector<double>( 2, 1.0 ); 

  (*vert_error_band_wgts)["Proton_TrackEff"] = new vector<double>( 2, 1.0 ); 

  (*vert_error_band_wgts)["Michel_Efficiency"] = new vector<double>( 2, 1.0 ); 

  (*vert_error_band_wgts)["HybridCut_Efficiency"] = new vector<double>( 2, 1.0);
  
  // rpa weight
  (*vert_error_band_wgts)["RPA_HighQ2"] = new vector<double>( 2 , 1.0 );
  (*vert_error_band_wgts)["RPA_LowQ2"] = new vector<double>( 2 , 1.0 );
  // 2p2h weights
  (*vert_error_band_wgts)["Low_Recoil_2p2h_Tune"] = new vector<double>( 3, 1.0 );


  // ZExp only useful for a plot.
  if(doZExp && !m_runHighNu){
    (*vert_error_band_wgts)["ZExpansion"] = new vector<double>(100, 1.0);
  }
  if(m_runHighNu){
    (*vert_error_band_wgts)["GENIE_MaCCQE"] = new vector<double>(100, 1.0);
    (*vert_error_band_wgts)["NOMAD_normalization"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["CCQE_3D_Fit1"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["CCQE_3D_Fit2"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["CCQE_3D_Fit3"] = new vector<double>(2, 1.0);

    (*vert_error_band_wgts)["HighNu_Stat_Bin_01"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_02"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_03"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_04"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_05"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_06"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_07"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_08"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_09"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_10"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_11"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_12"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_13"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_14"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_15"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_16"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_17"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_18"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_19"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_20"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_21"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_22"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_23"] = new vector<double>(2, 1.0);
    (*vert_error_band_wgts)["HighNu_Stat_Bin_24"] = new vector<double>(2, 1.0);

  }


  std::vector<string> genieKnobNames = GetGenieKnobNames();
  std::vector<string>::iterator itName = genieKnobNames.begin(); 
  if( genieKnobNames.size() ==1 ) { 
    (*vert_error_band_wgts)[*itName] = new vector<double>( m_nUniverses, 1.0 ); 
  } else {  
    for( ; itName != genieKnobNames.end(); ++itName ) { 
      if(m_runHighNu && *itName=="GENIE_MaCCQEshape") continue;
      if(m_runHighNu && *itName=="GENIE_NormCCQE") continue;
      if(doZExp && *itName=="GENIE_MaCCQEshape") continue;
      if(doZExp &&!m_runHighNu&& *itName=="GENIE_MaCCQE") continue;
      if(doZExp && *itName=="GENIE_NormCCQE") continue;
      //if(m_runHighNu && *itName=="GENIE_MaCCQE") continue;
      //if(*itName=="GENIE_NormCCRes") continue; // We now need to add this in...

      (*vert_error_band_wgts)[*itName] = new vector<double>( 2, 1.0 ); 
    }
  }
  cout << "END CREATEVERTERRORBANDWGTS"<< endl;
} //End of createVertErrorBandWgts() 

void CCQENuUtils::createLatErrorBandWgts(){

  // create lat. error band weights ( minos matched muon systematics)
  lat_error_band_wgts = new StrVecMap();

  (*lat_error_band_wgts)["Muon_Energy_MINOS"] = new vector<double>( 2, 1.0 );
  (*lat_error_band_wgts)["Muon_Energy_MINERvA"] = new vector<double>( 2, 1.0 );

  (*lat_error_band_wgts)["BeamAngleX"] = new vector<double>( 2, 1.0 );
  (*lat_error_band_wgts)["BeamAngleY"] = new vector<double>( 2, 1.0 );
  (*lat_error_band_wgts)["Muon_Energy_Resolution"] = new vector<double>( 2, 1.0 );


  //Particle Response ErrorBand Names (non-vtx energy systematics)
  (*lat_error_band_wgts)["Proton_Response"] = new vector<double>( 2, 1.0 );
  //as per conversation between Dan And Trung, neutron systematics are handled by HadronReweight Systematics. (07/14/2019)
  /*  if(!neutrinoMode){
    (*lat_error_band_wgts)["Low_Neutron_Response"] = new vector<double>( 2, 1.0 );
    (*lat_error_band_wgts)["Mid_Neutron_Response"] = new vector<double>( 2, 1.0 );
    (*lat_error_band_wgts)["High_Neutron_Response"] = new vector<double>( 2, 1.0 );
    }

  */
  (*lat_error_band_wgts)["Pion_Response"] = new vector<double>( 2, 1.0 );
  //  (*lat_error_band_wgts)["Muon_Response"] = new vector<double>( 2, 1.0 );
  (*lat_error_band_wgts)["EM_Response"] = new vector<double>( 2, 1.0 );
  (*lat_error_band_wgts)["Other_Response"] = new vector<double>( 2, 1.0 );
  (*lat_error_band_wgts)["Crosstalk"] = new vector<double>( 2, 1.0 );
  //(*lat_error_band_wgts)["MEU_Recoil"] = new vector<double>( m_nUniverses, 1.0 );

  //Proton related
  (*lat_error_band_wgts)["Bethe_Bloch"] = new vector<double>( 2, 1.0 ); 
  (*lat_error_band_wgts)["MEU_Proton"] = new vector<double>( 2, 1.0 ); 
  (*lat_error_band_wgts)["Mass_Model_Proton"] = new vector<double>( 2, 1.0 );  
  (*lat_error_band_wgts)["Birks_Response_Proton"] = new vector<double>( 2, 1.0 ); 
  if(!m_runHighNu)  (*lat_error_band_wgts)["Proton_Angle"]= new vector<double>(2,1.0);


  // ... and shifts
  recoil_lat_shifts = new StrVecMap();
  tmu_lat_shifts = new StrVecMap();
  theta_lat_shifts = new StrVecMap();
  pT_lat_shifts = new StrVecMap();
  pZ_lat_shifts = new StrVecMap();
  q2_lat_shifts = new StrVecMap();
  enu_lat_shifts = new StrVecMap();
  emu_lat_shifts = new StrVecMap();  
  etheta_lat_shifts = new StrVecMap();
  ethetacutoff_lat_shifts = new StrVecMap();
  tp_lat_shifts = new StrVecMap();
  ptheta_lat_shifts = new StrVecMap();
  hadq2_lat_shifts = new StrVecMap();
  nu_lat_shifts = new StrVecMap();
  W_lat_shifts = new StrVecMap();
  q0qe_lat_shifts = new StrVecMap();
  x_lat_shifts = new StrVecMap();
  y_lat_shifts = new StrVecMap();
  q3_lat_shifts = new StrVecMap();
  thetapn_lat_shifts = new StrVecMap();
 

  recoil_lat_0_shifts = new StrVecMap();
  tmu_lat_0_shifts = new StrVecMap();
  theta_lat_0_shifts = new StrVecMap();
  pT_lat_0_shifts = new StrVecMap();
  pZ_lat_0_shifts = new StrVecMap();
  q2_lat_0_shifts = new StrVecMap();
  enu_lat_0_shifts = new StrVecMap();
  emu_lat_0_shifts = new StrVecMap();  
  etheta_lat_0_shifts = new StrVecMap();
  ethetacutoff_lat_0_shifts = new StrVecMap();
  tp_lat_0_shifts = new StrVecMap();
  ptheta_lat_0_shifts = new StrVecMap();
  hadq2_lat_0_shifts = new StrVecMap();
  nu_lat_0_shifts = new StrVecMap();
  W_lat_0_shifts = new StrVecMap();
  q0qe_lat_0_shifts = new StrVecMap();
  x_lat_0_shifts = new StrVecMap();
  y_lat_0_shifts = new StrVecMap();
  q3_lat_0_shifts = new StrVecMap();
  thetapn_lat_0_shifts = new StrVecMap();

  stki_lat_shifts=vector<StrVecMap>( vEndSTKI);
  stki_lat_0_shifts=vector<StrVecMap>( vEndSTKI);
  angular_lat_shifts=vector<StrVecMap>( vEndAngular);
  angular_lat_0_shifts=vector<StrVecMap>( vEndAngular);


  //for( int i = 0; i< vEndSTKI; i++ ) 
  //{
  //  stki_lat_shifts.push_back( new StrVecMap() );
  //  stki_lat_0_shifts.push_back( new StrVecMap() );
  //}
  //for( int i = 0; i< vEndAngular; i++ ) 
  //{
  //  angular_lat_shifts.push_back( new StrVecMap() );
  //  angular_lat_0_shifts.push_back( new StrVecMap() );
  //}

  /////////////////////////////////////////////////////////////////////////////////////////////
  //Add variable string to vector here or it will never be filled event if you make the map!!//
  /////////////////////////////////////////////////////////////////////////////////////////////

  lat_shifts_var_names = vector<string>({"recoil","tmu","theta","pT","pZ","q2","enu","emu","etheta","ethetacutoff","tp","ptheta","hadq2","nu","W","q0qe","x","y","q3"});
  for( int i = 0; i< vEndSTKI; i++ ) lat_shifts_var_names.push_back( vars_stki[i] );
  for( int i = 0; i< vEndAngular; i++ ) lat_shifts_var_names.push_back( vars_angular[i] );

  lat_shifts_map["recoil"] = recoil_lat_shifts;
  lat_shifts_map["tmu"] = tmu_lat_shifts;
  lat_shifts_map["theta"] = theta_lat_shifts;
  lat_shifts_map["pT"] = pT_lat_shifts;
  lat_shifts_map["pZ"] = pZ_lat_shifts;
  lat_shifts_map["q2"] = q2_lat_shifts;
  lat_shifts_map["enu"] = enu_lat_shifts;
  lat_shifts_map["emu"] = emu_lat_shifts;
  lat_shifts_map["etheta"] = etheta_lat_shifts;
  lat_shifts_map["ethetacutoff"] = ethetacutoff_lat_shifts;
  lat_shifts_map["tp"] = tp_lat_shifts;
  lat_shifts_map["ptheta"] = ptheta_lat_shifts;
  lat_shifts_map["hadq2"] = hadq2_lat_shifts;
  lat_shifts_map["nu"] = nu_lat_shifts;
  lat_shifts_map["W"] = W_lat_shifts;
  lat_shifts_map["q0qe"] = q0qe_lat_shifts;
  lat_shifts_map["x"] = x_lat_shifts;
  lat_shifts_map["y"] = y_lat_shifts;
  lat_shifts_map["q3"] = q3_lat_shifts;
  lat_shifts_map["thetapn"]= thetapn_lat_shifts;
  for( int i = 0; i< vEndSTKI; i++ ) lat_shifts_map[vars_stki[i]] = &stki_lat_shifts[i];
  for( int i = 0; i< vEndAngular; i++ ) lat_shifts_map[vars_angular[i]] = &angular_lat_shifts[i];

  lat_0_shifts_map["recoil"] = recoil_lat_0_shifts;
  lat_0_shifts_map["tmu"] = tmu_lat_0_shifts;
  lat_0_shifts_map["theta"] = theta_lat_0_shifts;
  lat_0_shifts_map["pT"] = pT_lat_0_shifts;
  lat_0_shifts_map["pZ"] = pZ_lat_0_shifts;
  lat_0_shifts_map["q2"] = q2_lat_0_shifts;
  lat_0_shifts_map["enu"] = enu_lat_0_shifts;
  lat_0_shifts_map["emu"] = emu_lat_0_shifts;
  lat_0_shifts_map["etheta"] = etheta_lat_0_shifts;
  lat_0_shifts_map["ethetacutoff"] = ethetacutoff_lat_0_shifts;
  lat_0_shifts_map["tp"] = tp_lat_0_shifts;
  lat_0_shifts_map["ptheta"] = ptheta_lat_0_shifts;
  lat_0_shifts_map["hadq2"] = hadq2_lat_0_shifts;
  lat_0_shifts_map["nu"] = nu_lat_0_shifts;
  lat_0_shifts_map["W"] = W_lat_0_shifts;
  lat_0_shifts_map["q0qe"] = q0qe_lat_0_shifts;
  lat_0_shifts_map["x"] = x_lat_0_shifts;
  lat_0_shifts_map["y"] = y_lat_0_shifts;
  lat_0_shifts_map["q3"] = q3_lat_0_shifts;
  lat_0_shifts_map["thetapn"]= thetapn_lat_0_shifts;

  for( int i = 0; i< vEndSTKI; i++ ) lat_0_shifts_map[vars_stki[i]] = &stki_lat_0_shifts[i];
  for( int i = 0; i< vEndAngular; i++ ) lat_0_shifts_map[vars_angular[i]] = &angular_lat_0_shifts[i];



  for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it ){
    (*recoil_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*tmu_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*theta_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*pT_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*pZ_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*q2_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*enu_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*emu_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*etheta_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*ethetacutoff_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*ptheta_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*tp_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*hadq2_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0);
    (*nu_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0);
    (*W_lat_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0);
    (*q0qe_lat_shifts)[it->first] =new vector<double> (m_nUniverses, 0.0);
    (*x_lat_shifts)[it->first] =new vector<double> (m_nUniverses, 0.0);
    (*y_lat_shifts)[it->first] =new vector<double> (m_nUniverses, 0.0);
    (*q3_lat_shifts)[it->first] =new vector<double> (m_nUniverses, 0.0);
    (*thetapn_lat_shifts)[it->first] =new vector<double> (m_nUniverses, 0.0);
    

    (*recoil_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*tmu_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*theta_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*pT_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*pZ_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*q2_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*enu_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*emu_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*etheta_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*ethetacutoff_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*tp_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*ptheta_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*hadq2_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*nu_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*W_lat_0_shifts)[it->first] = new vector<double>( m_nUniverses, 0.0 );
    (*q0qe_lat_0_shifts)[it->first] =new vector<double> (m_nUniverses, 0.0);
    (*x_lat_0_shifts)[it->first] =new vector<double> (m_nUniverses, 0.0);
    (*y_lat_0_shifts)[it->first] =new vector<double> (m_nUniverses, 0.0);
    (*q3_lat_0_shifts)[it->first] =new vector<double> (m_nUniverses, 0.0);
    (*thetapn_lat_0_shifts)[it->first] =new vector<double> (m_nUniverses, 0.0);


    for( int i = 0; i< vEndSTKI; i++ ) 
    {
      (stki_lat_shifts[i])[it->first] = new vector<double>( m_nUniverses, 0.0 );
      (stki_lat_0_shifts[i])[it->first] = new vector<double>( m_nUniverses, 0.0 );
    }
    for( int i = 0; i< vEndAngular; i++ ) 
    {
      (angular_lat_shifts[i])[it->first] = new vector<double>( m_nUniverses, 0.0 );
      (angular_lat_0_shifts[i])[it->first] = new vector<double>( m_nUniverses, 0.0 );
    }


  }
} //End of createLatErrorBandWgts() 


//=======================================================
// addVertErrorBands for MnvH1D, MnvH2D, MnvResponse
//=======================================================

template<class T> 
void CCQENuUtils::addInclusiveVertErrorBands(T** h){
  addVertErrorBands( h[kIncMC] );
  addVertErrorBands( h[kIncCC] );
  addVertErrorBands( h[kIncNC] );
  addVertErrorBands( h[kIncQE] );
  addVertErrorBands( h[kIncRES] );
  addVertErrorBands( h[kIncDIS] );
  addVertErrorBands( h[kInc2p2h] );
  addVertErrorBands( h[kIncDIS_SIS] );
  addVertErrorBands( h[kIncDIS_DIS] );
  addVertErrorBands( h[kIncOth] );
  addVertErrorBands( h[kIncIMD] );
  addVertErrorBands( h[kIncIMDNot] );
}
template void CCQENuUtils::addInclusiveVertErrorBands(MnvH1D** h);
template void CCQENuUtils::addInclusiveVertErrorBands(MnvH2D** h);

template<class T> 
void CCQENuUtils::addQELikeVertErrorBands(T** h){
  addVertErrorBands( h[kMC] );
  addVertErrorBands( h[kQE] );
  addVertErrorBands( h[kQENot] );
  addVertErrorBands( h[kQELike] );
  addVertErrorBands( h[kQELike_QE] );
  addVertErrorBands( h[kQELike_RES] );
  addVertErrorBands( h[kQELike_DIS] );
  addVertErrorBands( h[kQELike_2p2h] );
  addVertErrorBands( h[kQELike_OTH] );
  addVertErrorBands( h[kQELikeNot] );
  addVertErrorBands( h[kQELikeNot_NoPions] );
  addVertErrorBands( h[kQELikeNot_SinglePion] );
  addVertErrorBands( h[kQELikeNot_SingleNeutralPion] );
  addVertErrorBands( h[kQELikeNot_SingleChargedPion] );
  addVertErrorBands( h[kQELikeNot_MultiPion] );
  addVertErrorBands( h[kQELikeNot_Other] );
}
template void CCQENuUtils::addQELikeVertErrorBands(MnvH1D** h);
template void CCQENuUtils::addQELikeVertErrorBands(MnvH2D** h);

template<class T> 
void CCQENuUtils::addNeutronVertErrorBands(T** h){
  addVertErrorBands( h[kQE_H] );
  addVertErrorBands( h[kQE_OTH] );
  addVertErrorBands( h[kQELike_QE_H] );
  addVertErrorBands( h[kQELike_QE_OTH] );
  //  addVertErrorBands( h[kQELike_OTH] ); // DGR added this by default in the QELike bands
}
template void CCQENuUtils::addNeutronVertErrorBands(MnvH1D** h);
template void CCQENuUtils::addNeutronVertErrorBands(MnvH2D** h);

template<class T> 
void CCQENuUtils::addPionVertErrorBands(T** h){
  addVertErrorBands( h[kPionMC] );
  addVertErrorBands( h[kPionSingleChargedPion] );
  addVertErrorBands( h[kPionSingleNeutralPion] );
  addVertErrorBands( h[kPionMultiPion] );
  addVertErrorBands( h[kPionOth] );
}
template void CCQENuUtils::addPionVertErrorBands(MnvH1D** h);
template void CCQENuUtils::addPionVertErrorBands(MnvH2D** h);


template<class T>
void CCQENuUtils::addVertErrorBands( T** h )
{
  if( vert_error_band_wgts==NULL ){
    createVertErrorBandWgts();
  }

  if(GlobalParameters::Get().m_analysisType== kInclusive || GlobalParameters::Get().m_analysisType == k3DInclusive || GlobalParameters::Get().m_analysisType == kIMD)  addInclusiveVertErrorBands(h);
  else if(GlobalParameters::Get().m_analysisType == k2DPion) addPionVertErrorBands(h);
  else{
    addQELikeVertErrorBands(h);
    if( GlobalParameters::Get().m_analysisType == kNeutron ) addNeutronVertErrorBands(h);
  }
}
template void CCQENuUtils::addVertErrorBands(MnvH1D** h);
template void CCQENuUtils::addVertErrorBands(MnvH2D** h);


template<class T>
void CCQENuUtils::addVertErrorBands( T* h )
{

  for( StrVecMap::iterator it=vert_error_band_wgts->begin(); it!=vert_error_band_wgts->end(); ++it ){
    if(it->first!="Flux") h->AddVertErrorBand( it->first, it->second->size() );
    else frw->AddFluxErrorBand(h);
  }
}
template void CCQENuUtils::addVertErrorBands( MnvH1D* h );
template void CCQENuUtils::addVertErrorBands( MnvH2D* h );


void CCQENuUtils::addVertErrorBands( MinervaUnfold::MnvResponse* response )
{

  if( vert_error_band_wgts==NULL ){
    createVertErrorBandWgts();
  }

  for( StrVecMap::iterator it=vert_error_band_wgts->begin(); it!=vert_error_band_wgts->end(); ++it ){
    response->AddVertErrorBand( it->first, it->second->size() );
  }

  
}

//=======================================================
// addLatErrorBands for MnvH1D, MnvH2D, MnvResponse
//=======================================================
template<class T> 
void CCQENuUtils::addInclusiveLatErrorBands(T** h){
  addLatErrorBands( h[kIncMC] );
  addLatErrorBands( h[kIncCC] );
  addLatErrorBands( h[kIncNC] );
  addLatErrorBands( h[kIncQE] );
  addLatErrorBands( h[kIncRES] );
  addLatErrorBands( h[kIncDIS] );
  addLatErrorBands( h[kInc2p2h] );
  addLatErrorBands( h[kIncDIS_SIS] );
  addLatErrorBands( h[kIncDIS_DIS] );
  addLatErrorBands( h[kIncOth] );
  addLatErrorBands( h[kIncIMD] );
  addLatErrorBands( h[kIncIMDNot] );
}
template void CCQENuUtils::addInclusiveLatErrorBands(MnvH1D** h);
template void CCQENuUtils::addInclusiveLatErrorBands(MnvH2D** h);

template<class T> 
void CCQENuUtils::addQELikeLatErrorBands(T** h){
  addLatErrorBands( h[kMC] );
  addLatErrorBands( h[kQE] );
  addLatErrorBands( h[kQENot] );
  addLatErrorBands( h[kQELike] );
  addLatErrorBands( h[kQELike_QE] );
  addLatErrorBands( h[kQELike_RES] );
  addLatErrorBands( h[kQELike_DIS] );
  addLatErrorBands( h[kQELike_2p2h] );
  addLatErrorBands( h[kQELike_OTH] );
  addLatErrorBands( h[kQELikeNot] );
  addLatErrorBands( h[kQELikeNot_NoPions] );
  addLatErrorBands( h[kQELikeNot_SinglePion] );
  addLatErrorBands( h[kQELikeNot_SingleNeutralPion] );
  addLatErrorBands( h[kQELikeNot_SingleChargedPion] );
  addLatErrorBands( h[kQELikeNot_MultiPion] );
  addLatErrorBands( h[kQELikeNot_Other] );
}
template void CCQENuUtils::addQELikeLatErrorBands(MnvH1D** h);
template void CCQENuUtils::addQELikeLatErrorBands(MnvH2D** h);

template<class T> 
void CCQENuUtils::addNeutronLatErrorBands(T** h){
  addLatErrorBands( h[kQE_H] );
  addLatErrorBands( h[kQE_OTH] );
  addLatErrorBands( h[kQELike_QE_H] );
  addLatErrorBands( h[kQELike_QE_OTH] );
  // addLatErrorBands( h[kQELike_RES] );//RES,DIS,2p2h,OTH added by DGR in default QELike bands
  // addLatErrorBands( h[kQELike_DIS] );
  // addLatErrorBands( h[kQELike_2p2h] );
  // addLatErrorBands( h[kQELike_OTH] );
}
template void CCQENuUtils::addNeutronLatErrorBands(MnvH1D** h);
template void CCQENuUtils::addNeutronLatErrorBands(MnvH2D** h);

template<class T> 
void CCQENuUtils::addPionLatErrorBands(T** h){
  addLatErrorBands( h[kPionMC] );
  addLatErrorBands( h[kPionSingleChargedPion] );
  addLatErrorBands( h[kPionSingleNeutralPion] );
  addLatErrorBands( h[kPionMultiPion] );
  addLatErrorBands( h[kPionOth] );
}
template void CCQENuUtils::addPionLatErrorBands(MnvH1D** h);
template void CCQENuUtils::addPionLatErrorBands(MnvH2D** h);

template<class T>
void CCQENuUtils::addLatErrorBands( T** h ){
  
  if( lat_error_band_wgts==NULL ){
    createLatErrorBandWgts();
  }
  if(GlobalParameters::Get().m_analysisType== kInclusive || GlobalParameters::Get().m_analysisType == k3DInclusive || GlobalParameters::Get().m_analysisType == kIMD) addInclusiveLatErrorBands(h);
  else if(GlobalParameters::Get().m_analysisType == k2DPion) addPionLatErrorBands(h);
  else{
    addQELikeLatErrorBands(h);
    if( GlobalParameters::Get().m_analysisType == kNeutron ) addNeutronLatErrorBands(h);
  }
}
template void CCQENuUtils::addLatErrorBands( MnvH1D** h );
template void CCQENuUtils::addLatErrorBands( MnvH2D** h );

template<class T>
void CCQENuUtils::addLatErrorBands( T* h ){

  for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it ){
    h->AddLatErrorBand( it->first, it->second->size() );
  }
}
template void CCQENuUtils::addLatErrorBands( MnvH1D* h );
template void CCQENuUtils::addLatErrorBands( MnvH2D* h );

void CCQENuUtils::addLatErrorBands( MinervaUnfold::MnvResponse* response ){

  if( lat_error_band_wgts==NULL ){
    createLatErrorBandWgts();
  }


  for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it ){
    response->AddLatErrorBand( it->first, it->second->size() );
  }

}

void CCQENuUtils::fillVertErrorBands( MnvH1D** h, double cvval, CCQENuTruth* event ){

  vector<int> types = getErrorBandTypeVector( event );
  for( auto c: types ) fillVertErrorBands( h[c], cvval, event );
}


void CCQENuUtils::fillVertErrorBands( MnvH1D** h, double cvval, CCQENuEvent* event ){

  vector<int> types = getErrorBandTypeVector( event );
  for( auto c: types ) fillVertErrorBands( h[c], cvval, event );
}

void CCQENuUtils::fillVertErrorBands( MnvH1D* h, double cvval, CCQENuTruth *event ){

  std::vector<std::string> names;
  names = h->GetVertErrorBandNames();
  for( unsigned int i=0; i<names.size(); ++i ){

    if ( names[i]=="Low_Recoil_2p2h_Tune"){
      h->FillVertErrorBand( names[i], cvval, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::Get2p2hWeight( event , 0));
    }
    else if (names[i]=="RPA_HighQ2"){
      h->FillVertErrorBand( names[i], cvval, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 ));
    }
    else if (names[i]=="RPA_LowQ2"){
      h->FillVertErrorBand( names[i], cvval, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 ));
    } 
    else if (names[i]=="ZExpansion"){
      h->FillVertErrorBand( names[i], cvval, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::GetZExpWeight( event, 0 ));
    }
    else {
      h->FillVertErrorBand( names[i], cvval, *(*vert_error_band_wgts)[names[i]], wgt_CV );
    }
  }
  
}
void CCQENuUtils::fillVertErrorBands( MnvH1D* h, double cvval, CCQENuEvent *event ){

  std::vector<std::string> names;
  names = h->GetVertErrorBandNames();
  for( unsigned int i=0; i<names.size(); ++i ){

    if ( names[i]=="Low_Recoil_2p2h_Tune"){
      h->FillVertErrorBand( names[i], cvval, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::Get2p2hWeight( event , 0));
    }
    else if (names[i]=="RPA_HighQ2"){
      h->FillVertErrorBand( names[i], cvval, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 ));
    }
    else if (names[i]=="RPA_LowQ2"){
      h->FillVertErrorBand( names[i], cvval, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 ));
    } 
    else if (names[i]=="ZExpansion"){
      h->FillVertErrorBand( names[i], cvval, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::GetZExpWeight( event, 0 ));
    }
    else {
      h->FillVertErrorBand( names[i], cvval, *(*vert_error_band_wgts)[names[i]], wgt_CV );
    }
  }
  
}

void CCQENuUtils::fillVertErrorBands( MnvH2D** h, double cvval_x, double cvval_y, CCQENuTruth* event ){
  vector<int> types = getErrorBandTypeVector( event );
  for( auto c: types ) fillVertErrorBands( h[c], cvval_x, cvval_y, event );
  //if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion  && GlobalParameters::Get().m_analysisType != kIMD){

  //  fillVertErrorBands( h[kMC], cvval_x, cvval_y, event );

  //  if( cutter->passTrueCCQE( event ) ){ 
  //    fillVertErrorBands( h[kQE], cvval_x, cvval_y, event );
  //    if(GlobalParameters::Get().m_analysisType == kNeutron )fillVertErrorBands( h[GetTargetZ(event)], cvval_x, cvval_y, event );
  //  } else {
  //    fillVertErrorBands( h[kQENot], cvval_x, cvval_y, event );
  //  }
  //  if( cutter->passTrueCCQELike( event ) ){ 
  //    fillVertErrorBands( h[kQELike], cvval_x, cvval_y, event );
  //    if(GlobalParameters::Get().m_analysisType == kNeutron )
  //    {
  //      int type = -1;
  //      if ( cutter->passTrueCCQE( event ) ) type=GetTargetZQELike(event);
  //      else if( cutter->passTrueCCDIS( event ) )  type = kQELike_DIS;
  //      else if( cutter->passTrueCCRES( event ) )  type = kQELike_RES;
  //      else if( cutter->passTrueMEC( event ) )  type = kQELike_2p2h;
  //      else  type = kQELike_OTH;
  //      fillVertErrorBands( h[type], cvval_x, cvval_y, event );
  //    }
  //  } else {
  //    if(!cutter->passTruePion( event ))fillVertErrorBands( h[kQELikeNot_NoPions], cvval_x, cvval_y, event );
  //    if(cutter->passTrueSingleNeutralPion( event ))fillVertErrorBands( h[kQELikeNot_SingleNeutralPion], cvval_x, cvval_y, event );
  //    if(cutter->passTrueSingleChargedPion( event ))fillVertErrorBands( h[kQELikeNot_SingleChargedPion], cvval_x, cvval_y, event );
  //    if(cutter->passTrueSingleChargedPion( event ) || cutter->passTrueSingleNeutralPion( event )) fillVertErrorBands( h[kQELikeNot_SinglePion], cvval_x, cvval_y, event );
  //    if(cutter->passTrueMultiPion( event ))fillVertErrorBands( h[kQELikeNot_MultiPion], cvval_x, cvval_y, event );
  //    if(!cutter->passTrueSingleChargedPion( event ) && !cutter->passTrueSingleNeutralPion( event ) && !cutter->passTrueMultiPion( event ) )fillVertErrorBands( h[kQELikeNot_Other], cvval_x, cvval_y, event );


  //    fillVertErrorBands( h[kQELikeNot], cvval_x, cvval_y, event );
  //  }
  //}
  //else if(GlobalParameters::Get().m_analysisType == k2DPion){
  //  fillVertErrorBands( h[kPionMC], cvval_x, cvval_y, event);
  //  if( cutter->passTrueSingleChargedPion( event ) ) fillVertErrorBands( h[kPionSingleChargedPion], cvval_x, cvval_y, event);
  //  else if( cutter->passTrueSingleNeutralPion( event ) ) fillVertErrorBands( h[kPionSingleNeutralPion], cvval_x, cvval_y, event);
  //  else if( cutter->passTrueMultiPion( event ) ) fillVertErrorBands( h[kPionMultiPion], cvval_x, cvval_y, event);
  //  else fillVertErrorBands( h[kPionOth], cvval_x, cvval_y, event);
  //}
  //else{
  //  fillVertErrorBands( h[kIncMC], cvval_x, cvval_y, event);
  //  if( cutter->passTrueCCQE( event )  )  fillVertErrorBands( h[kIncQE], cvval_x, cvval_y, event);
  //  if( cutter->passTrueMEC( event ) )    fillVertErrorBands( h[kInc2p2h], cvval_x, cvval_y, event);
  //  if( cutter->passTrueCCRES( event ) )  fillVertErrorBands( h[kIncRES], cvval_x, cvval_y, event);
  //  if( cutter->passTrueCCDIS( event ) )  fillVertErrorBands( h[kIncDIS], cvval_x, cvval_y, event);
  //  if( cutter->passTrueCCDIS( event ) ){
  //    fillVertErrorBands( h[kIncDIS], cvval_x, cvval_y, event);
  //    if(cutter->passTrueCCTrueDIS( event ) ) fillVertErrorBands( h[kIncDIS_DIS], cvval_x, cvval_y, event);
  //    if(cutter->passTrueCCTrueSIS( event ) ) fillVertErrorBands( h[kIncDIS_SIS], cvval_x, cvval_y, event);
  //  }

  //  if( !cutter->passTrueCCQE( event ) && !cutter->passTrueCCRES( event ) && !cutter->passTrueCCDIS( event ) && !cutter->passTrueMEC( event ) && cutter->passTrueCC( event) ){
  //    fillVertErrorBands( h[kIncOth], cvval_x, cvval_y, event);
  //  }
  //  if( cutter->passTrueCC( event )){
  //    fillVertErrorBands( h[kIncCC], cvval_x, cvval_y, event);
  //  }
  //  else{
  //    fillVertErrorBands( h[kIncNC], cvval_x, cvval_y, event);
  //  }

  //}
}

void CCQENuUtils::fillVertErrorBands( MnvH2D** h, double cvval_x, double cvval_y, CCQENuEvent* event ){
  vector<int> types = getErrorBandTypeVector( event );
  for( auto c: types ) fillVertErrorBands( h[c], cvval_x, cvval_y, event );

//  if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion  && GlobalParameters::Get().m_analysisType != kIMD){
//    fillVertErrorBands( h[kMC], cvval_x, cvval_y, event );
//    
//    if( cutter->passTrueCCQE( event ) ){
//      fillVertErrorBands( h[kQE], cvval_x, cvval_y, event );
//      if(GlobalParameters::Get().m_analysisType == kNeutron )fillVertErrorBands( h[GetTargetZ(event)], cvval_x, cvval_y, event );
//    } else {
//      fillVertErrorBands( h[kQENot], cvval_x, cvval_y, event );
//    }
//    if( cutter->passTrueCCQELike( event ) ){
//      fillVertErrorBands( h[kQELike], cvval_x, cvval_y, event );
//      if(GlobalParameters::Get().m_analysisType == kNeutron )
//      {
//        int type = -1;
//        if ( cutter->passTrueCCQE( event ) ) type=GetTargetZQELike(event);
//        else if( cutter->passTrueCCDIS( event ) )  type = kQELike_DIS;
//        else if( cutter->passTrueCCRES( event ) )  type = kQELike_RES;
//        else if( cutter->passTrueMEC( event ) )  type = kQELike_2p2h;
//        else  type = kQELike_OTH;
//        fillVertErrorBands( h[type], cvval_x, cvval_y, event );
//      }
//    } else {
//      if(!cutter->passTruePion( event ))fillVertErrorBands( h[kQELikeNot_NoPions], cvval_x, cvval_y, event );
//      if(cutter->passTrueSingleNeutralPion( event ))fillVertErrorBands( h[kQELikeNot_SingleNeutralPion], cvval_x, cvval_y, event );
//      if(cutter->passTrueSingleChargedPion( event ))fillVertErrorBands( h[kQELikeNot_SingleChargedPion], cvval_x, cvval_y, event );
//      if(cutter->passTrueSingleChargedPion( event ) || cutter->passTrueSingleNeutralPion( event )) fillVertErrorBands( h[kQELikeNot_SinglePion], cvval_x, cvval_y, event );
//      if(cutter->passTrueMultiPion( event ))fillVertErrorBands( h[kQELikeNot_MultiPion], cvval_x, cvval_y, event );
//      if(!cutter->passTrueSingleChargedPion( event ) && !cutter->passTrueSingleNeutralPion( event ) && !cutter->passTrueMultiPion( event ) )fillVertErrorBands( h[kQELikeNot_Other], cvval_x, cvval_y, event );
//      
//      fillVertErrorBands( h[kQELikeNot], cvval_x, cvval_y, event );
//    }
//  }
//  else if(GlobalParameters::Get().m_analysisType == k2DPion){
//    fillVertErrorBands( h[kPionMC], cvval_x, cvval_y, event);
//    if( cutter->passTrueSingleChargedPion( event ) ) fillVertErrorBands( h[kPionSingleChargedPion], cvval_x, cvval_y, event);
//    else if( cutter->passTrueSingleNeutralPion( event ) ) fillVertErrorBands( h[kPionSingleNeutralPion], cvval_x, cvval_y, event);
//    else if( cutter->passTrueMultiPion( event ) ) fillVertErrorBands( h[kPionMultiPion], cvval_x, cvval_y, event);
//    else fillVertErrorBands( h[kPionOth], cvval_x, cvval_y, event);
//  }
//  else{
//    fillVertErrorBands( h[kIncMC], cvval_x, cvval_y, event);
//    if( cutter->passTrueCCQE( event )  )  fillVertErrorBands( h[kIncQE], cvval_x, cvval_y, event);
//    if( cutter->passTrueMEC( event ) )    fillVertErrorBands( h[kInc2p2h], cvval_x, cvval_y, event);
//    if( cutter->passTrueCCRES( event ) )  fillVertErrorBands( h[kIncRES], cvval_x, cvval_y, event);
//    if( cutter->passTrueCCDIS( event ) ){
//      fillVertErrorBands( h[kIncDIS], cvval_x, cvval_y, event);
//      if(cutter->passTrueCCTrueDIS( event ) ) fillVertErrorBands( h[kIncDIS_DIS], cvval_x, cvval_y, event);
//      if(cutter->passTrueCCTrueSIS( event ) ) fillVertErrorBands( h[kIncDIS_SIS], cvval_x, cvval_y, event);
//    }
//    if( !cutter->passTrueCCQE( event ) && !cutter->passTrueCCRES( event ) && !cutter->passTrueCCDIS( event ) && !cutter->passTrueMEC( event ) && cutter->passTrueCC( event) ){
//      fillVertErrorBands( h[kIncOth], cvval_x, cvval_y, event);
//    }
//    if( cutter->passTrueCC( event )){
//      fillVertErrorBands( h[kIncCC], cvval_x, cvval_y, event);
//    }
//    else{
//      fillVertErrorBands( h[kIncNC], cvval_x, cvval_y, event);
//    }
//
//  }
  
}

void CCQENuUtils::fillVertErrorBands( MnvH2D* h, double cvval_x, double cvval_y, CCQENuTruth *event ){

  std::vector<std::string> names;
  names = h->GetVertErrorBandNames();
  for( unsigned int i=0; i<names.size(); ++i ){
    if ( names[i]=="Low_Recoil_2p2h_Tune"){
      h->FillVertErrorBand( names[i], cvval_x, cvval_y, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::Get2p2hWeight( event , 0));
    }
    else if (names[i]=="RPA_HighQ2"){
      h->FillVertErrorBand( names[i], cvval_x, cvval_y, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 ));
    }
    else if (names[i]=="RPA_LowQ2"){
      h->FillVertErrorBand( names[i], cvval_x, cvval_y, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 ));
    }
    else if (names[i]=="ZExpansion"){
      h->FillVertErrorBand( names[i], cvval_x, cvval_y, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::GetZExpWeight( event, 0 ));
    }
    else {
      h->FillVertErrorBand( names[i], cvval_x, cvval_y, *(*vert_error_band_wgts)[names[i]], wgt_CV );
    }
  }
  
}
void CCQENuUtils::fillVertErrorBands( MnvH2D* h, double cvval_x, double cvval_y, CCQENuEvent *event ){
  std::vector<std::string> names;
  names = h->GetVertErrorBandNames();
  for( unsigned int i=0; i<names.size(); ++i ){

    if ( names[i]=="Low_Recoil_2p2h_Tune"){
      h->FillVertErrorBand( names[i], cvval_x, cvval_y, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::Get2p2hWeight( event , 0));
    }
    else if (names[i]=="RPA_HighQ2"){
      h->FillVertErrorBand( names[i], cvval_x, cvval_y, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 ));
    }
    else if (names[i]=="RPA_LowQ2"){
      h->FillVertErrorBand( names[i], cvval_x, cvval_y, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 ));
    }
    else if (names[i]=="ZExpansion"){
      h->FillVertErrorBand( names[i], cvval_x, cvval_y, *(*vert_error_band_wgts)[names[i]], wgt_CV, CCQENuUtils::GetZExpWeight( event, 0 ));
    }
    else {
      h->FillVertErrorBand( names[i], cvval_x, cvval_y, *(*vert_error_band_wgts)[names[i]], wgt_CV );
    }
  }
  
}

void CCQENuUtils::fillVertErrorBands( MinervaUnfold::MnvResponse* response, double cvval_x, double cvval_y, double cvval_xtrue, double cvval_ytrue,  CCQENuEvent* event ){
  if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion && GlobalParameters::Get().m_analysisType != kIMD){
    if( cutter->passTrueCCQELike( event ) ){
      
      for( StrVecMap::iterator it=vert_error_band_wgts->begin(); it!=vert_error_band_wgts->end(); ++it ){
        if ( it->first=="Low_Recoil_2p2h_Tune"){
          response->FillVertErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, *(*vert_error_band_wgts)[it->first], wgt_CV, CCQENuUtils::Get2p2hWeight( event , 0));
        }
        else if (it->first=="RPA_HighQ2"){
          response->FillVertErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, *(*vert_error_band_wgts)[it->first], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 ));
        }
        else if (it->first=="RPA_LowQ2"){
          response->FillVertErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, *(*vert_error_band_wgts)[it->first], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 ));
        }

        else if (it->first=="ZExpansion"){
          response->FillVertErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, *(*vert_error_band_wgts)[it->first], wgt_CV, CCQENuUtils::GetZExpWeight( event, 0 ));
        }

        else {
          response->FillVertErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, *(*vert_error_band_wgts)[it->first], wgt_CV );
        }
      }
    }
  }//if not kInclusive and not k3DInclusive and not k2dPion
  else if(GlobalParameters::Get().m_analysisType == k2DPion){
    //need to add things here
  }
  else{//I am inclusive or 3d inclusive!!
    if( cutter->passTrueCC( event ) ){
      
      for( StrVecMap::iterator it=vert_error_band_wgts->begin(); it!=vert_error_band_wgts->end(); ++it ){
	if ( it->first=="Low_Recoil_2p2h_Tune"){
	  response->FillVertErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, *(*vert_error_band_wgts)[it->first], wgt_CV, CCQENuUtils::Get2p2hWeight( event , 0));
	}
	else if (it->first=="RPA_HighQ2"){
	  response->FillVertErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, *(*vert_error_band_wgts)[it->first], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 ));
	}
	else if (it->first=="RPA_LowQ2"){
	  response->FillVertErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, *(*vert_error_band_wgts)[it->first], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 ));
	}

	else if (it->first=="ZExpansion"){
	  response->FillVertErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, *(*vert_error_band_wgts)[it->first], wgt_CV, CCQENuUtils::GetZExpWeight( event, 0 ));
	}

	else {
	  response->FillVertErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, *(*vert_error_band_wgts)[it->first], wgt_CV );
	}
      }
    }
  }
  
}


void CCQENuUtils::fillVertErrorBands( MinervaUnfold::MnvResponse* response, double cvval_x, double cvval_xtrue, CCQENuEvent* event ){
  if(GlobalParameters::Get().m_analysisType == kNeutron)
  {
    if( cutter->passTrueCCQELike( event ) && event->mc_targetA == 1 && event->mc_intType == 1 ){
      for( StrVecMap::iterator it=vert_error_band_wgts->begin(); it!=vert_error_band_wgts->end(); ++it ){
        response->FillVertErrorBand( it->first, cvval_x, cvval_xtrue, *(*vert_error_band_wgts)[it->first], wgt_CV );
        if ( it->first=="Low_Recoil_2p2h_Tune"){  response->FillVertErrorBand( it->first, cvval_x,  cvval_xtrue, *(*vert_error_band_wgts)[it->first], wgt_CV, CCQENuUtils::Get2p2hWeight( event , 0)); }
        else if (it->first=="RPA_HighQ2"){        response->FillVertErrorBand( it->first, cvval_x,  cvval_xtrue, *(*vert_error_band_wgts)[it->first], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 )); }
        else if (it->first=="RPA_LowQ2"){         response->FillVertErrorBand( it->first, cvval_x,  cvval_xtrue, *(*vert_error_band_wgts)[it->first], wgt_CV, CCQENuUtils::GetRPAWeight( event, 0 )); }
        else if (it->first=="ZExpansion"){        response->FillVertErrorBand( it->first, cvval_x,  cvval_xtrue, *(*vert_error_band_wgts)[it->first], wgt_CV, CCQENuUtils::GetZExpWeight( event, 0 )); }
        else { response->FillVertErrorBand( it->first, cvval_x,  cvval_xtrue, *(*vert_error_band_wgts)[it->first], wgt_CV ); }


      }
    }
  }
}

//=======================================================
// fillLatErrorBands for MnvH1D, MnvH2D, MnvResponse
//=======================================================
void CCQENuUtils::fillLatErrorBands( MnvH1D** h, string var, double cvval, CCQENuEvent* event, bool passcv, bool doShift ){
  vector<int>types = getErrorBandTypeVector( event );
  for( auto cat : types ) fillLatErrorBands( h[cat], var, cvval, passcv, doShift );
}


void CCQENuUtils::fillLatErrorBands( MnvH1D* h, string var, double cvval, bool passcv, bool doShift ){

  if( find( lat_shifts_var_names.begin(), lat_shifts_var_names.end(), var ) != lat_shifts_var_names.end() )
  {
    for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it )
    {
      if( doShift ) h->FillLatErrorBand( it->first, cvval, & ((*lat_shifts_map[var])[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      else h->FillLatErrorBand( it->first, cvval,0.0 , wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
    }
  }
}

void CCQENuUtils::fillLatErrorBands( MnvH2D** h, string var_x, string var_y, double cvval_x, double cvval_y, CCQENuEvent* event, bool passcv, bool doShift ){

  vector<int>types = getErrorBandTypeVector( event );
  for( auto cat : types ) fillLatErrorBands( h[cat], var_x, var_y, cvval_x, cvval_y, passcv, doShift );
}



void CCQENuUtils::fillLatErrorBands( MnvH2D** h, string var_x, string var_y, string var_z, double cvval_x, double cvval_y, double cvval_z,CCQENuEvent*event, HyperDimLinearizer*hdl, bool passcv, bool doShift  )
{

  vector<int>types = getErrorBandTypeVector( event );
  for( auto cat : types ) fillLatErrorBands( h[cat], var_x, var_y,var_z, cvval_x, cvval_y,cvval_z,hdl, passcv, doShift );


}

void CCQENuUtils::fillLatErrorBands( MnvH2D** h, string var_x, string var_y, double cvval_x, double cvval_y, CCQENuEvent* event, vector<double> vals, bool passcv, bool doShift ){//special case for mapped variabls

  vector<int>types = getErrorBandTypeVector( event );
  for(auto type : types) fillLatErrorBands( h[type], var_x, var_y, cvval_x, cvval_y, vals, passcv, doShift);
}



void CCQENuUtils::fillLatErrorBandsMigration1D( MnvH2D** h, string var, double reco_x, double truth_x, CCQENuEvent* event, bool passcv, bool doShift  )
{
  vector<int>types = getErrorBandTypeVector( event );
  for(auto type : types) fillLatErrorBandsMigration1D(h[type], var, reco_x, truth_x, passcv, doShift );
}

void CCQENuUtils::fillLatErrorBands( MnvH2D* h, string var_x, string var_y, double cvval_x, double cvval_y, bool passcv , bool doShift){
  if( find( lat_shifts_var_names.begin(), lat_shifts_var_names.end(), var_x ) != lat_shifts_var_names.end() &&
   find( lat_shifts_var_names.begin(), lat_shifts_var_names.end(), var_y ) != lat_shifts_var_names.end() )
  {
    //cout<<"fillLatErrBands "<<h->GetName()<<": "<<var_x<<", "<<var_y<<"=================="<<endl;
    for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it )
    {
      if(doShift) 
      {
        h->FillLatErrorBand( it->first, cvval_x, cvval_y, & ((*lat_shifts_map[var_x])[it->first]->at(0)), & ((*lat_shifts_map[var_y])[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
        //if(var_y=="q2" && var_x=="
      }
      else
      {
        double tmp_val = 0.0;
        h->FillLatErrorBand( it->first, cvval_x, cvval_y, &tmp_val, &tmp_val, wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      }
    } //end loop through strvecmap
  }//end if
}




void CCQENuUtils::fillLatErrorBandsMigration1D( MnvH2D* h, string var, double reco_x, double truth_x, bool passcv, bool doShift )
{
  for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it ){
    if(doShift){
      h->FillLatErrorBand( it->first, reco_x, truth_x, & ((*lat_shifts_map[var])[it->first]->at(0)), & ((*lat_0_shifts_map[var])[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //if( var=="tmu" ){
      //  
      //h->FillLatErrorBand( it->first, reco_x, truth_x, & ((*tmu_lat_shifts)[it->first]->at(0)), & ((*tmu_lat_0_shifts)[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //}
      //if( var=="pZ" ){
      //h->FillLatErrorBand( it->first, reco_x, truth_x, & ((*pZ_lat_shifts)[it->first]->at(0)), & ((*pZ_lat_0_shifts)[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //}
      //if( var=="enu"){
      //h->FillLatErrorBand( it->first, reco_x, truth_x, & ((*enu_lat_shifts)[it->first]->at(0)), & ((*enu_lat_0_shifts)[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //}
      //if( var=="q2"){
      //h->FillLatErrorBand( it->first, reco_x, truth_x, & ((*q2_lat_shifts)[it->first]->at(0)), & ((*q2_lat_0_shifts)[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //}
      //if( var=="recoil"){
      //h->FillLatErrorBand( it->first, reco_x, truth_x, & ((*recoil_lat_shifts)[it->first]->at(0)), & ((*recoil_lat_0_shifts)[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //}
      //if( var=="emu"){
      //h->FillLatErrorBand( it->first, reco_x, truth_x, & ((*emu_lat_shifts)[it->first]->at(0)), & ((*emu_lat_0_shifts)[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //}
    }
    else{
      double tmp_val = 0.0;
      h->FillLatErrorBand( it->first, reco_x, truth_x, &tmp_val, &tmp_val, wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //if( var=="tmu"){
      //h->FillLatErrorBand( it->first, reco_x, truth_x, &tmp_val, &tmp_val, wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //}
      //if( var=="pZ"){
	    //h->FillLatErrorBand( it->first, reco_x, truth_x, &tmp_val, &tmp_val, wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //}
      //if( var=="enu"){
      //h->FillLatErrorBand( it->first, reco_x, truth_x, &tmp_val, &tmp_val, wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //}
      //if( var=="q2"){
      //h->FillLatErrorBand( it->first, reco_x, truth_x, &tmp_val, &tmp_val, wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //}
      //if( var=="recoil"){
      //h->FillLatErrorBand( it->first, reco_x, truth_x, &tmp_val, &tmp_val, wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //}
      //if( var=="emu"){
      //h->FillLatErrorBand( it->first, reco_x, truth_x, &tmp_val, &tmp_val, wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      //}
    }//end else from doShifts 
  }//end loop over lats
}




void CCQENuUtils::fillLatErrorBands( MnvH2D* h, string var_x, string var_y, double cvval_x, double cvval_y, vector<double> vals, bool passcv , bool doShift){

  for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it ){
    if(doShift){
      if( var_x=="pzrecoil" && var_y=="pT"){//recall that the x bin is mapped. shifts need to be precalced and then the mapped bin determined. This is complicated!!
	
	vector<double> mypzshift =  *(*pZ_lat_shifts)[it->first];
	vector<double> myrecoilshift = *(*recoil_lat_shifts)[it->first];
	vector<double> newxshifts = CCQENuUtils::RemapShifts(cvval_x,vals,mypzshift,myrecoilshift,CCQENuUtils::GetHyperDim());//tricky... m_hyperdim is a class object user should have filled in their macros.
       
	h->FillLatErrorBand( it->first, cvval_x, cvval_y, &newxshifts[0], & ((*pT_lat_shifts)[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      }
      if( var_x=="emurecoil" && var_y=="q0qe"){

	vector<double> myemushift = *(*emu_lat_shifts)[it->first];
	vector<double> myrecoilshift = *(*recoil_lat_shifts)[it->first];
	vector<double> newxshifts = CCQENuUtils::RemapShifts(cvval_x,vals,myemushift,myrecoilshift,CCQENuUtils::GetHyperDim());//tricky... m_hyperdim is a class object user should have filled in their macros.
	h->FillLatErrorBand( it->first, cvval_x, cvval_y, &newxshifts[0], & ((*q0qe_lat_shifts)[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );

      }
      
    }
    else{
      double tmp_val = 0.0;
      h->FillLatErrorBand( it->first, cvval_x, cvval_y, &tmp_val, &tmp_val, wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );      
    }//end else from doShifts 
  }//end loop over lats
}


void CCQENuUtils::fillLatErrorBands( MnvH2D* h, string var_x, string var_y, string var_z, double cvval_x, double cvval_y, double cvval_z, HyperDimLinearizer*hdl, bool passcv, bool doShift )
{
  if (!( 
      find(lat_shifts_var_names.begin(), lat_shifts_var_names.end(), var_x) != lat_shifts_var_names.end() &&
      find(lat_shifts_var_names.begin(), lat_shifts_var_names.end(), var_y) != lat_shifts_var_names.end() &&
      find(lat_shifts_var_names.begin(), lat_shifts_var_names.end(), var_z) != lat_shifts_var_names.end() )
      ) return;

  vector<double> vals({cvval_x, cvval_y, cvval_z});
  double global_x = hdl->GetBin( vals ).first+0.0001;
  for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it )
  {
    if(!doShift)
    {
      double tmp_val = 0.0;
      h->FillLatErrorBand( it->first, global_x, cvval_y, &tmp_val, &tmp_val, wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
    }
    else
    {
      vector<double> xshifts = *( *lat_shifts_map[var_x])[it->first];
      vector<double> yshifts = *( *lat_shifts_map[var_y])[it->first];
      vector<double> zshifts = *( *lat_shifts_map[var_z])[it->first];
      vector<double> globalx_shifts = RemapShifts( global_x, vals, xshifts, zshifts, hdl );
      h->FillLatErrorBand( it->first, global_x, cvval_y, &globalx_shifts[0], &yshifts[0], wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
    }
  }
}


void CCQENuUtils::fillLatErrorBands( MinervaUnfold::MnvResponse* response, string var_x, string var_y, double cvval_x, double cvval_y, double cvval_xtrue, double cvval_ytrue, CCQENuEvent* event, bool passcv ){
  if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion &&  GlobalParameters::Get().m_analysisType != kIMD){

    if( cutter->passTrueCCQELike( event ) ){
      for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it ){
        response->FillLatErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, & ((*lat_shifts_map[var_x])[it->first]->at(0)), & ((*lat_shifts_map[var_y])[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      }
    }
  }//if not kinclusive or not k3dinclusive or not k2dpion
  else if(GlobalParameters::Get().m_analysisType == k2DPion){
    //need to add things here
  }
  else{//I am inclusive or 3d inclusive!!
    if( cutter->passTrueCC( event ) ){
      for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it ){
        response->FillLatErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, & ((*lat_shifts_map[var_x])[it->first]->at(0)), & ((*lat_shifts_map[var_y])[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
      }
    }
  }//end else
}

void CCQENuUtils::fillLatErrorBands( MinervaUnfold::MnvResponse* response, string var_x, string var_y, double cvval_x, double cvval_y, double cvval_xtrue, double cvval_ytrue, CCQENuEvent* event, vector<double> vals, bool passcv ){
  if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion && GlobalParameters::Get().m_analysisType != kIMD){

    if( cutter->passTrueCCQELike( event ) ){
      for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it ){
	
	if( var_x=="pzrecoil" && var_y=="pT"){//recall that the x bin is mapped. shifts need to be precalced and then the mapped bin determined. This is complicated!!
	  
	  vector<double> mypzshift =  *(*pZ_lat_shifts)[it->first];
	  vector<double> myrecoilshift = *(*recoil_lat_shifts)[it->first];
	  vector<double> newxshifts = CCQENuUtils::RemapShifts(cvval_x,vals,mypzshift,myrecoilshift,CCQENuUtils::GetHyperDim());//tricky... m_hyperdim is a class object user should have filled in their macros.
	  
	  response->FillLatErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, &newxshifts[0], & ((*pT_lat_shifts)[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
	}

	if( var_x=="emurecoil" && var_y=="q0qe"){
	  
	  vector<double> myemushift = *(*emu_lat_shifts)[it->first];
	  vector<double> myrecoilshift = *(*recoil_lat_shifts)[it->first];
	  vector<double> newxshifts = CCQENuUtils::RemapShifts(cvval_x,vals,myemushift,myrecoilshift,CCQENuUtils::GetHyperDim());//tricky... m_hyperdim is a class object user should have filled in their macros.
	  response->FillLatErrorBand( it->first, cvval_x, cvval_y,cvval_xtrue,cvval_ytrue,  &newxshifts[0], & ((*q0qe_lat_shifts)[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
	}
      }//endfor
    }
  }//end if not kinclusive and not k3dinclusive and not k2dpion
 else if(GlobalParameters::Get().m_analysisType == k2DPion){
    //need to add things here
  }
  else{//I am inclusive or 3d inclusive!!
    if( cutter->passTrueCC( event ) ){
      for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it ){
	
	if( var_x=="pzrecoil" && var_y=="pT"){//recall that the x bin is mapped. shifts need to be precalced and then the mapped bin determined. This is complicated!!
	  
	  vector<double> mypzshift =  *(*pZ_lat_shifts)[it->first];
	  vector<double> myrecoilshift = *(*recoil_lat_shifts)[it->first];
	  vector<double> newxshifts = CCQENuUtils::RemapShifts(cvval_x,vals,mypzshift,myrecoilshift,CCQENuUtils::GetHyperDim());//tricky... m_hyperdim is a class object user should have filled in their macros.
	  
	  response->FillLatErrorBand( it->first, cvval_x, cvval_y, cvval_xtrue, cvval_ytrue, &newxshifts[0], & ((*pT_lat_shifts)[it->first]->at(0)), wgt_CV, passcv, & ((*lat_error_band_wgts)[it->first]->at(0)) );
	}
      }
    }
  }//end else

}

void CCQENuUtils::fillHadronReweightVertErrorBandWgts(Long64_t entry_number, bool usetruth, double wgt){
  //  cout << "Get MHRW weights" << endl;
  InelXSecWeights weights = mnvHadronReweight->getWeights(entry_number, usetruth);

  //  cout << weights.weightDown[211] << "\t" << weights.weightDown[2212] << endl;
  //double wgt = 1;
  //HadronReweight 2.0:
  (*vert_error_band_wgts)["Reweight_Pion"]->at(0) = weights.weightDown[211];
  (*vert_error_band_wgts)["Reweight_Pion"]->at(1) = weights.weightUp[211];
  (*vert_error_band_wgts)["Reweight_Proton"]->at(0) = weights.weightDown[2212];
  (*vert_error_band_wgts)["Reweight_Proton"]->at(1) = weights.weightUp[2212];
  (*vert_error_band_wgts)["Reweight_Neutron"]->at(0) = weights.weightDown[2112];
  (*vert_error_band_wgts)["Reweight_Neutron"]->at(1) = weights.weightUp[2112];
  /*
  cout << entry_number << endl;
  cout << "\tMYNEUTRONWEIGHTS\t" << weights.weightDown[2112] << "\t" << weights.weightUp[2112] << endl;
  cout << "\tMYPROTONWEIGHTS\t" << weights.weightDown[2212] << "\t" << weights.weightUp[2212] << endl;
  */
}

//==============================================================
// Functions to get the weights of each universe
//==============================================================


void CCQENuUtils::ApplyRecoSys(CCQENuTruth *myevent, double wgt, Long64_t entry_number){
  string myplaylist = *myPlaylist;
  if(myplaylist.find("me")!=string::npos){
    (*vert_error_band_wgts)["Reweight_Pion"]->at(0)     =  1.0;
    (*vert_error_band_wgts)["Reweight_Pion"]->at(1)     =  1.0;
    (*vert_error_band_wgts)["Reweight_Proton"]->at(0)   =  1.0;
    (*vert_error_band_wgts)["Reweight_Proton"]->at(1)   =  1.0;
    (*vert_error_band_wgts)["Reweight_Neutron"]->at(0)  =  1.0;
    (*vert_error_band_wgts)["Reweight_Neutron"]->at(1)  =  1.0;
  }

  (*vert_error_band_wgts)["MINOS_Reconstruction_Efficiency"]->at(0) = 1.0;
  (*vert_error_band_wgts)["MINOS_Reconstruction_Efficiency"]->at(1) = 1.0;
  // Apply Target Mass weights 
  (*vert_error_band_wgts)["Target_Mass"]->at(0) = 1.0 ;  
  (*vert_error_band_wgts)["Target_Mass"]->at(1) = 1.0 ;  
    
  // Apply weights for Proton Tracking Efficiency 
  (*vert_error_band_wgts)["Proton_TrackEff"]->at(0) = 1.0 ;  
  (*vert_error_band_wgts)["Proton_TrackEff"]->at(1) = 1.0 ;  
    
  // Apply Michel Efficiency weights  
  if(myevent->truth_reco_has_michel_electron){
    (*vert_error_band_wgts)["Michel_Efficiency"]->at(0) = michel_weights.at(0);
    (*vert_error_band_wgts)["Michel_Efficiency"]->at(1) = michel_weights.at(1);
  } else {
    // If there is no Michel tag (and with that, I mean a tag from the Michel Tool
    // applied to the reconstructed part), do not apply any weight.
    (*vert_error_band_wgts)["Michel_Efficiency"]->at(0) = 1 ;
    (*vert_error_band_wgts)["Michel_Efficiency"]->at(1) = 1 ;
  }
}

void CCQENuUtils::ApplyRecoSys(CCQENuEvent *myevent, double wgt, Long64_t entry_number){
  CCQENuEvent *tmp_event = (CCQENuEvent*)myevent;
  string myplaylist = *myPlaylist;
  if(myplaylist.find("me")!=string::npos) fillHadronReweightVertErrorBandWgts(entry_number, false, wgt);
  (*vert_error_band_wgts)["MINOS_Reconstruction_Efficiency"]->at(0) = 1 - GetNormWeightErr( tmp_event )/ GetNormWeight( tmp_event);
  (*vert_error_band_wgts)["MINOS_Reconstruction_Efficiency"]->at(1) = 1 + GetNormWeightErr( tmp_event )/GetNormWeight( tmp_event);


  // Apply Target Mass weights 
  (*vert_error_band_wgts)["Target_Mass"]->at(0) = target_mass_weights.at(0);  
  (*vert_error_band_wgts)["Target_Mass"]->at(1) = target_mass_weights.at(1);  
  
  // Apply weights for Proton Tracking Efficiency 
  double protonTrackLength = myevent->proton_track_length; 
  double track_eff_error = 0.0;
  if (myevent->multiplicity>1){
    track_eff_error = protonTrackLength < 8*17.0 ? 0.046 : 0.003; //Ref: TN048
  }
  double track_eff_corr = 1.0; 
  double track_eff_weights_down = 1.0 - track_eff_error/track_eff_corr; 
  double track_eff_weights_up = 1.0 + track_eff_error/track_eff_corr; 
  
  (*vert_error_band_wgts)["Proton_TrackEff"]->at(0) = track_eff_weights_down;  
  (*vert_error_band_wgts)["Proton_TrackEff"]->at(1) = track_eff_weights_up;
  
  // Apply Michel Efficiency weights 
  (*vert_error_band_wgts)["Michel_Efficiency"]->at(0) = michel_weights.at(0);
  (*vert_error_band_wgts)["Michel_Efficiency"]->at(1) = michel_weights.at(1); 

  //HybridCut eff
  (*vert_error_band_wgts)["HybridCut_Efficiency"]->at(0) = GetHybridCutEff(myevent,0);
  (*vert_error_band_wgts)["HybridCut_Efficiency"]->at(1) = GetHybridCutEff(myevent,1);

}



template<class T> 
void CCQENuUtils::fillVertErrorBandWgts(const T *myevent){

  T *tmp_event = (T*)myevent;
  if( vert_error_band_wgts==NULL ){
    throw std::runtime_error( "Error band weights map hasn't been created !" );
  }
  //Apply flux weights
  std::vector<double> totalFluxErrorWeights; 
  for( int iUnv=0; iUnv<m_nFluxUniverses; ++iUnv ) { 
    if(doLESim){
      totalFluxErrorWeights.push_back( frw->GetFluxErrorWeight(myevent->mc_incomingE/1000.,myevent->mc_incoming,iUnv)*GetLEToMEReweight(myevent->mc_incomingE/1000.));
    }
    else{
      totalFluxErrorWeights.push_back( frw->GetFluxErrorWeight(myevent->mc_incomingE/1000.,myevent->mc_incoming,iUnv));
    }
  }
  (*vert_error_band_wgts)["Flux"]->assign( totalFluxErrorWeights.begin(), totalFluxErrorWeights.end() ); 

  // Apply HadronReweight weights 
  // int entry_number = myevent->fChain->GetReadEntry();
  Long64_t entry_number = myevent->fChain->GetReadEntry();
  //  double wgt = myevent->wgt;
  double wgt = GetEventCVWeight(tmp_event);


  // Apply RPA weights
  (*vert_error_band_wgts)["RPA_HighQ2"]->at(0) = GetRPAWeight(tmp_event,1);
  (*vert_error_band_wgts)["RPA_HighQ2"]->at(1) = GetRPAWeight(tmp_event,2);

  (*vert_error_band_wgts)["RPA_LowQ2"]->at(0) = GetRPAWeight(tmp_event,3);
  (*vert_error_band_wgts)["RPA_LowQ2"]->at(1) = GetRPAWeight(tmp_event,4);


  // Apply 2p2h low recoil fit weights
  (*vert_error_band_wgts)["Low_Recoil_2p2h_Tune"]->at(0) = Get2p2hWeight(tmp_event,1);
  (*vert_error_band_wgts)["Low_Recoil_2p2h_Tune"]->at(1) = Get2p2hWeight(tmp_event,2);
  (*vert_error_band_wgts)["Low_Recoil_2p2h_Tune"]->at(2) = Get2p2hWeight(tmp_event,3)*0.5+Get2p2hWeight(tmp_event,0)*0.5;//QE effect which we want to halve

  //if doZExp, fill universes
  if(doZExp && !m_runHighNu){
    for(int iUnv=0;iUnv<100;++iUnv){
      (*vert_error_band_wgts)["ZExpansion"]->at(iUnv) = GetZExpWeight(tmp_event,iUnv+1);//recall the 0 element is reserved for CV
    }
  }

  ApplyRecoSys(tmp_event,wgt,entry_number);

  (*vert_error_band_wgts)["GENIE_AGKYxF1pi"]->at(0) = myevent->truth_genie_wgt_AGKYxF1pi[2];
  (*vert_error_band_wgts)["GENIE_AGKYxF1pi"]->at(1) = myevent->truth_genie_wgt_AGKYxF1pi[4];
  (*vert_error_band_wgts)["GENIE_CCQEPauliSupViaKF"]->at(0) = myevent->truth_genie_wgt_CCQEPauliSupViaKF[2];
  (*vert_error_band_wgts)["GENIE_CCQEPauliSupViaKF"]->at(1) = myevent->truth_genie_wgt_CCQEPauliSupViaKF[4];
  (*vert_error_band_wgts)["GENIE_EtaNCEL"]->at(0) = myevent->truth_genie_wgt_EtaNCEL[2];
  (*vert_error_band_wgts)["GENIE_EtaNCEL"]->at(1) = myevent->truth_genie_wgt_EtaNCEL[4];
  (*vert_error_band_wgts)["GENIE_FrAbs_N"]->at(0) = myevent->truth_genie_wgt_FrAbs_N[2];
  (*vert_error_band_wgts)["GENIE_FrAbs_N"]->at(1) = myevent->truth_genie_wgt_FrAbs_N[4];
  //Standard FSI error band
  
  (*vert_error_band_wgts)["GENIE_FrAbs_pi"]->at(0) = myevent->truth_genie_wgt_FrAbs_pi[2];
  (*vert_error_band_wgts)["GENIE_FrAbs_pi"]->at(1) = myevent->truth_genie_wgt_FrAbs_pi[4];
  
  //3D QELike error band tests
  //RES or DIS
  /*
  if(myevent->mc_intType==2 || myevent->mc_intType==3){
    double pionKE = this->GetISIPionE(myevent);//
    //    cout <<pionKE <<endl;
    if(pionKE<0.5){

      (*vert_error_band_wgts)["GENIE_FrAbs_pi"]->at(0) = myevent->truth_genie_wgt_FrAbs_pi[2];
      (*vert_error_band_wgts)["GENIE_FrAbs_pi"]->at(1) = myevent->truth_genie_wgt_FrAbs_pi[4];
      //      cout << "Pion weighting, less than 0.5GeV " << myevent->truth_genie_wgt_FrAbs_pi[2]  << endl;
    }
    else{//Cut off unc at high pion KE
      (*vert_error_band_wgts)["GENIE_FrAbs_pi"]->at(0) = 1.0;
      (*vert_error_band_wgts)["GENIE_FrAbs_pi"]->at(1) = 1.0;
      //      cout << "Pion weighting, more than 0.5GeV" << endl;
    }
  }
  else{
    (*vert_error_band_wgts)["GENIE_FrAbs_pi"]->at(0) = myevent->truth_genie_wgt_FrAbs_pi[2];
    (*vert_error_band_wgts)["GENIE_FrAbs_pi"]->at(1) = myevent->truth_genie_wgt_FrAbs_pi[4];
  }
  */

  (*vert_error_band_wgts)["GENIE_FrCEx_N"]->at(0) = myevent->truth_genie_wgt_FrCEx_N[2];
  (*vert_error_band_wgts)["GENIE_FrCEx_N"]->at(1) = myevent->truth_genie_wgt_FrCEx_N[4];
  (*vert_error_band_wgts)["GENIE_FrCEx_pi"]->at(0) = myevent->truth_genie_wgt_FrCEx_pi[2];
  (*vert_error_band_wgts)["GENIE_FrCEx_pi"]->at(1) = myevent->truth_genie_wgt_FrCEx_pi[4];
  (*vert_error_band_wgts)["GENIE_FrElas_N"]->at(0) = myevent->truth_genie_wgt_FrElas_N[2];
  (*vert_error_band_wgts)["GENIE_FrElas_N"]->at(1) = myevent->truth_genie_wgt_FrElas_N[4];
  (*vert_error_band_wgts)["GENIE_FrElas_pi"]->at(0) = myevent->truth_genie_wgt_FrElas_pi[2];
  (*vert_error_band_wgts)["GENIE_FrElas_pi"]->at(1) = myevent->truth_genie_wgt_FrElas_pi[4];
  (*vert_error_band_wgts)["GENIE_FrInel_N"]->at(0) = myevent->truth_genie_wgt_FrInel_N[2];
  (*vert_error_band_wgts)["GENIE_FrInel_N"]->at(1) = myevent->truth_genie_wgt_FrInel_N[4];
  // (*vert_error_band_wgts)["GENIE_FrInel_pi"]->at(0) = myevent->truth_genie_wgt_FrInel_pi[2];
  // (*vert_error_band_wgts)["GENIE_FrInel_pi"]->at(1) = myevent->truth_genie_wgt_FrInel_pi[4];
  (*vert_error_band_wgts)["GENIE_FrPiProd_N"]->at(0) = myevent->truth_genie_wgt_FrPiProd_N[2];
  (*vert_error_band_wgts)["GENIE_FrPiProd_N"]->at(1) = myevent->truth_genie_wgt_FrPiProd_N[4];
  (*vert_error_band_wgts)["GENIE_FrPiProd_pi"]->at(0) = myevent->truth_genie_wgt_FrPiProd_pi[2];
  (*vert_error_band_wgts)["GENIE_FrPiProd_pi"]->at(1) = myevent->truth_genie_wgt_FrPiProd_pi[4];

  //  if(myevent->mc_intType!=2){
    if(abs(myevent->truth_genie_wgt_MFP_N[2])<10) (*vert_error_band_wgts)["GENIE_MFP_N"]->at(0) = myevent->truth_genie_wgt_MFP_N[2];
    else (*vert_error_band_wgts)["GENIE_MFP_N"]->at(0) = 5;
    
    if(abs(myevent->truth_genie_wgt_MFP_N[4])<10) (*vert_error_band_wgts)["GENIE_MFP_N"]->at(1) = myevent->truth_genie_wgt_MFP_N[4];
    else (*vert_error_band_wgts)["GENIE_MFP_N"]->at(1) = 5;
  // }
  // else{
  //   (*vert_error_band_wgts)["GENIE_MFP_N"]->at(0) = 1.0;
  //   (*vert_error_band_wgts)["GENIE_MFP_N"]->at(1) = 1.0;
  // }



  //      (*vert_error_band_wgts)["GENIE_MFP_N"]->at(0) = myevent->truth_genie_wgt_MFP_N[2];
  //      (*vert_error_band_wgts)["GENIE_MFP_N"]->at(1) = myevent->truth_genie_wgt_MFP_N[4];
  (*vert_error_band_wgts)["GENIE_MFP_pi"]->at(0) = myevent->truth_genie_wgt_MFP_pi[2];
  (*vert_error_band_wgts)["GENIE_MFP_pi"]->at(1) = myevent->truth_genie_wgt_MFP_pi[4];


  if(m_runHighNu){
    for(int iUnv=0;iUnv<100;++iUnv){
      (*vert_error_band_wgts)["GENIE_MaCCQE"]->at(iUnv) = GetZExpWeight(tmp_event,iUnv+1)/GetZExpWeight(tmp_event,0);//recall the 0 element is reserved for CV High uses the fraction effect of the error
    }
    (*vert_error_band_wgts)["NOMAD_normalization"]->at(0) = 1.0;
    (*vert_error_band_wgts)["NOMAD_normalization"]->at(1) = 1.0;
    (*vert_error_band_wgts)["CCQE_3D_Fit1"]->at(0) = 1.0;
    (*vert_error_band_wgts)["CCQE_3D_Fit1"]->at(1) = 1.0;
    (*vert_error_band_wgts)["CCQE_3D_Fit2"]->at(0) = 1.0;
    (*vert_error_band_wgts)["CCQE_3D_Fit2"]->at(1) = 1.0;
    (*vert_error_band_wgts)["CCQE_3D_Fit3"]->at(0) = 1.0;
    (*vert_error_band_wgts)["CCQE_3D_Fit3"]->at(1) = 1.0;


    (*vert_error_band_wgts)["HighNu_Stat_Bin_01"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_02"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_03"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_04"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_05"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_06"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_07"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_08"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_09"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_10"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_11"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_12"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_13"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_14"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_15"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_16"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_17"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_18"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_19"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_20"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_21"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_22"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_23"]->at(0) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_24"]->at(0) = 1.0;


    (*vert_error_band_wgts)["HighNu_Stat_Bin_01"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_02"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_03"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_04"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_05"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_06"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_07"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_08"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_09"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_10"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_11"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_12"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_13"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_14"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_15"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_16"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_17"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_18"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_19"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_20"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_21"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_22"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_23"]->at(1) = 1.0;
    (*vert_error_band_wgts)["HighNu_Stat_Bin_24"]->at(1) = 1.0;

    
  }
  else{
    if(!doZExp){
      (*vert_error_band_wgts)["GENIE_MaCCQEshape"]->at(0) = myevent->truth_genie_wgt_MaCCQEshape[2];
      (*vert_error_band_wgts)["GENIE_MaCCQEshape"]->at(1) = myevent->truth_genie_wgt_MaCCQEshape[4];
      (*vert_error_band_wgts)["GENIE_NormCCQE"]->at(0) = myevent->truth_genie_wgt_NormCCQE[2];
      (*vert_error_band_wgts)["GENIE_NormCCQE"]->at(1) = myevent->truth_genie_wgt_NormCCQE[4];
      //(*vert_error_band_wgts)["GENIE_MaCCQE"]->at(0) = myevent->truth_genie_wgt_MaCCQE[2];
      //(*vert_error_band_wgts)["GENIE_MaCCQE"]->at(1) = myevent->truth_genie_wgt_MaCCQE[4];
    }
  }
  (*vert_error_band_wgts)["GENIE_MaNCEL"]->at(0) = myevent->truth_genie_wgt_MaNCEL[2];
  (*vert_error_band_wgts)["GENIE_MaNCEL"]->at(1) = myevent->truth_genie_wgt_MaNCEL[4];

  //Mislivec standard is implemented 20-50 lines below
  //(*vert_error_band_wgts)["GENIE_MaRES"]->at(0) = myevent->truth_genie_wgt_MaRES[2];
  //(*vert_error_band_wgts)["GENIE_MaRES"]->at(1) = myevent->truth_genie_wgt_MaRES[4];
  //(*vert_error_band_wgts)["GENIE_MvRES"]->at(0) = myevent->truth_genie_wgt_MvRES[2];
  //(*vert_error_band_wgts)["GENIE_MvRES"]->at(1) = myevent->truth_genie_wgt_MvRES[4];

  //(*vert_error_band_wgts)["GENIE_NormCCRES"]->at(0) = myevent->truth_genie_wgt_NormCCRES[2];
  //(*vert_error_band_wgts)["GENIE_NormCCRES"]->at(1) = myevent->truth_genie_wgt_NormCCRES[4];
  (*vert_error_band_wgts)["GENIE_NormDISCC"]->at(0) = myevent->truth_genie_wgt_NormDISCC[2];
  (*vert_error_band_wgts)["GENIE_NormDISCC"]->at(1) = myevent->truth_genie_wgt_NormDISCC[4];
  (*vert_error_band_wgts)["GENIE_NormNCRES"]->at(0) = myevent->truth_genie_wgt_NormNCRES[2];
  (*vert_error_band_wgts)["GENIE_NormNCRES"]->at(1) = myevent->truth_genie_wgt_NormNCRES[4];
  (*vert_error_band_wgts)["GENIE_RDecBR1gamma"]->at(0) = myevent->truth_genie_wgt_RDecBR1gamma[2];
  (*vert_error_band_wgts)["GENIE_RDecBR1gamma"]->at(1) = myevent->truth_genie_wgt_RDecBR1gamma[4];
  //    (*vert_error_band_wgts)["GENIE_Rvn1pi"]->at(0) = myevent->truth_genie_wgt_Rvn1pi[2];
  //    (*vert_error_band_wgts)["GENIE_Rvn1pi"]->at(1) = myevent->truth_genie_wgt_Rvn1pi[4];
  (*vert_error_band_wgts)["GENIE_Rvn2pi"]->at(0) = myevent->truth_genie_wgt_Rvn2pi[2];
  (*vert_error_band_wgts)["GENIE_Rvn2pi"]->at(1) = myevent->truth_genie_wgt_Rvn2pi[4];
  //    (*vert_error_band_wgts)["GENIE_Rvp1pi"]->at(0) = myevent->truth_genie_wgt_Rvp1pi[2];
  //    (*vert_error_band_wgts)["GENIE_Rvp1pi"]->at(1) = myevent->truth_genie_wgt_Rvp1pi[4];
  (*vert_error_band_wgts)["GENIE_Rvp2pi"]->at(0) = myevent->truth_genie_wgt_Rvp2pi[2];
  (*vert_error_band_wgts)["GENIE_Rvp2pi"]->at(1) = myevent->truth_genie_wgt_Rvp2pi[4];
  (*vert_error_band_wgts)["GENIE_Theta_Delta2Npi"]->at(0) = myevent->truth_genie_wgt_Theta_Delta2Npi[2];
  (*vert_error_band_wgts)["GENIE_Theta_Delta2Npi"]->at(1) = myevent->truth_genie_wgt_Theta_Delta2Npi[4];
  (*vert_error_band_wgts)["GENIE_VecFFCCQEshape"]->at(0) = myevent->truth_genie_wgt_VecFFCCQEshape[2];
  (*vert_error_band_wgts)["GENIE_VecFFCCQEshape"]->at(1) = myevent->truth_genie_wgt_VecFFCCQEshape[4];
  (*vert_error_band_wgts)["GENIE_AhtBY"]->at(0) = myevent->truth_genie_wgt_AhtBY[2];
  (*vert_error_band_wgts)["GENIE_AhtBY"]->at(1) = myevent->truth_genie_wgt_AhtBY[4];
  (*vert_error_band_wgts)["GENIE_BhtBY"]->at(0) = myevent->truth_genie_wgt_BhtBY[2];
  (*vert_error_band_wgts)["GENIE_BhtBY"]->at(1) = myevent->truth_genie_wgt_BhtBY[4];
  (*vert_error_band_wgts)["GENIE_CV1uBY"]->at(0) = myevent->truth_genie_wgt_CV1uBY[2]; 
  (*vert_error_band_wgts)["GENIE_CV1uBY"]->at(1) = myevent->truth_genie_wgt_CV1uBY[4]; 
  (*vert_error_band_wgts)["GENIE_CV2uBY"]->at(0) = myevent->truth_genie_wgt_CV2uBY[2]; 
  (*vert_error_band_wgts)["GENIE_CV2uBY"]->at(1) = myevent->truth_genie_wgt_CV2uBY[4]; 
    
  if ( doGenieTuning ){
    //Bools checking CCRes and NonRes1pi
    bool isGenieNonRes1pi = myevent->truth_genie_wgt_Rvn1pi[2] < 1.0 || myevent->truth_genie_wgt_Rvp1pi[2] < 1.0;
    bool isGenieCCRes = myevent->mc_current == 1 && myevent->mc_intType == 2;
    if ( isGenieCCRes ){
      //[4] is the +1 sigma, [2] is the -1 sigma
      double MaResUp = (1.0 + fabs( deuteriumMaRes + deuteriumMaRes1sig  - genieMaRes ) * ( myevent->truth_genie_wgt_MaRES[4] - 1.0 ) / genieMaRes1sig) / (1.0 + fabs( deuteriumMaRes - genieMaRes ) * ( myevent->truth_genie_wgt_MaRES[4] - 1.0 ) / genieMaRes1sig);
      double MaResDown = (1.0 + fabs( deuteriumMaRes - deuteriumMaRes1sig  - genieMaRes ) * ( myevent->truth_genie_wgt_MaRES[2] - 1.0 ) / genieMaRes1sig) / (1.0 + fabs( deuteriumMaRes - genieMaRes ) * ( myevent->truth_genie_wgt_MaRES[2] - 1.0 ) / genieMaRes1sig);
      double NormResUp = 1.07;
      double NormResDown = 0.93;
      //      double correlationFactor = 0.9;
      double CorrelatedUp = (MaResUp-1)*(-0.9)+0.43589*(NormResUp-1)+1;
      double CorrelatedDown = (MaResDown-1)*(-0.9)+0.43589*(NormResDown-1)+1;
      if(doFullBubbleConstraint){
	(*vert_error_band_wgts)[ "GENIE_MaRES"     ]->at(0) =  MaResDown;
	(*vert_error_band_wgts)[ "GENIE_MaRES"     ]->at(1) =  MaResUp;
	//We don't mess with norm because MaRES is norm+shape? In the pion fit they use both with strong correlations. Use that
	(*vert_error_band_wgts)[ "GENIE_NormCCRES" ]->at(0) = CorrelatedDown;
	(*vert_error_band_wgts)[ "GENIE_NormCCRES" ]->at(1) = CorrelatedUp;
      }
      else{
	(*vert_error_band_wgts)["GENIE_MaRES"]->at(0) = myevent->truth_genie_wgt_MaRES[2];
	(*vert_error_band_wgts)["GENIE_MaRES"]->at(1) = myevent->truth_genie_wgt_MaRES[4];
	(*vert_error_band_wgts)[ "GENIE_NormCCRES" ]->at(0) = 1.0;
	(*vert_error_band_wgts)[ "GENIE_NormCCRES" ]->at(1) = 1.0;
      }
      (*vert_error_band_wgts)[ "GENIE_MvRES"     ]->at(0) = 1.0 + fabs(genieMvRes - electroProdMvRes1sig - genieMvRes ) * ( myevent->truth_genie_wgt_MvRES[2] - 1.0 ) / genieMvRes1sig;
      (*vert_error_band_wgts)[ "GENIE_MvRES"     ]->at(1) = 1.0 + fabs(genieMvRes + electroProdMvRes1sig - genieMvRes ) * ( myevent->truth_genie_wgt_MvRES[4] - 1.0 ) / genieMvRes1sig;
    }//end if CCRes
    else{
      (*vert_error_band_wgts)[ "GENIE_MaRES"     ]->at(0) =  1.0 ;
      (*vert_error_band_wgts)[ "GENIE_MaRES"     ]->at(1) =  1.0 ;
      (*vert_error_band_wgts)[ "GENIE_MvRES"     ]->at(0) =  1.0 ;
      (*vert_error_band_wgts)[ "GENIE_MvRES"     ]->at(1) =  1.0 ;
      //We don't mess with norm because MaRES is norm+shape? In the pion fit they use both with strong correlations. Use that
      (*vert_error_band_wgts)[ "GENIE_NormCCRES" ]->at(0) =  1.0 ;
      (*vert_error_band_wgts)[ "GENIE_NormCCRES" ]->at(1) =  1.0 ;
    }//THse are all 1 for nonRes

    // Non-resonant 1pi production normalization errors from deuterium fit
    if ( isGenieNonRes1pi ){
      (*vert_error_band_wgts)[ "GENIE_Rvn1pi" ]->at(0) = (deuteriumNonResNorm-deuteriumNonResNorm1sig)/deuteriumNonResNorm ;
      (*vert_error_band_wgts)[ "GENIE_Rvn1pi" ]->at(1) = (deuteriumNonResNorm+deuteriumNonResNorm1sig)/deuteriumNonResNorm ;
      (*vert_error_band_wgts)[ "GENIE_Rvp1pi" ]->at(0) = (deuteriumNonResNorm-deuteriumNonResNorm1sig)/deuteriumNonResNorm ;
      (*vert_error_band_wgts)[ "GENIE_Rvp1pi" ]->at(1) = (deuteriumNonResNorm+deuteriumNonResNorm1sig)/deuteriumNonResNorm ;
    }
    else{
      (*vert_error_band_wgts)[ "GENIE_Rvn1pi" ]->at(0) =  1.0 ;
      (*vert_error_band_wgts)[ "GENIE_Rvn1pi" ]->at(1) =  1.0 ;
      (*vert_error_band_wgts)[ "GENIE_Rvp1pi" ]->at(0) =  1.0 ;
      (*vert_error_band_wgts)[ "GENIE_Rvp1pi" ]->at(1) =  1.0 ;

    }
  }//end doGENIETuning

  else{//give the unmodified weights instead
    (*vert_error_band_wgts)[ "GENIE_Rvn1pi"    ]->at(0) =  myevent->truth_genie_wgt_Rvn1pi[2] ;
    (*vert_error_band_wgts)[ "GENIE_Rvn1pi"    ]->at(1) =  myevent->truth_genie_wgt_Rvn1pi[4] ;
    (*vert_error_band_wgts)[ "GENIE_Rvp1pi"    ]->at(0) =  myevent->truth_genie_wgt_Rvp1pi[2] ;
    (*vert_error_band_wgts)[ "GENIE_Rvp1pi"    ]->at(1) =  myevent->truth_genie_wgt_Rvp1pi[4] ;

    (*vert_error_band_wgts)["GENIE_MaRES"]->at(0) = myevent->truth_genie_wgt_MaRES[2];
    (*vert_error_band_wgts)["GENIE_MaRES"]->at(1) = myevent->truth_genie_wgt_MaRES[4];
    (*vert_error_band_wgts)["GENIE_MvRES"]->at(0) = myevent->truth_genie_wgt_MvRES[2];
    (*vert_error_band_wgts)["GENIE_MvRES"]->at(1) = myevent->truth_genie_wgt_MvRES[4];
    //We don't mess with norm because MaRES is norm+shape? 
    //(*vert_error_band_wgts)["GENIE_NormCCRES"]->at(0) = myevent->truth_genie_wgt_NormCCRES[2];
    //(*vert_error_band_wgts)["GENIE_NormCCRES"]->at(1) = myevent->truth_genie_wgt_NormCCRES[4];

  }

  if(m_runHighNu) ModifyVertWeightsToNonCV(myevent);
  if(GlobalParameters::Get().m_analysisType == kNeutron){
    //fill neutron_int systematics
    double neut_int_w_down = GetNeutronIntWeight( myevent, 0.2, 10 );
    double neut_int_w_up = 2-neut_int_w_down;// 2- (1-dw ) = 1+dw
    (*vert_error_band_wgts)[ "Neutron_Interaction" ]->at(0) = neut_int_w_up;
    (*vert_error_band_wgts)[ "Neutron_Interaction" ]->at(1) = neut_int_w_down;
  }
    
}
template void CCQENuUtils::fillVertErrorBandWgts(const CCQENuTruth *myevent);
template void CCQENuUtils::fillVertErrorBandWgts(const CCQENuEvent *myevent);



void CCQENuUtils::fillLatErrorBandWgts( CCQENuEvent* event, string sample, bool istrue ) {

  if( lat_error_band_wgts==NULL ){
    cout << "Error band weights map hasn't been created" << endl;
    return;
  }

  for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it ) {

    // fill lateral error bands weights
    
    if(it->first=="Muon_Energy_MINOS" && RunCodeWithSysFluxUniverses){
      (*lat_error_band_wgts)[it->first]->assign( 2 , 1.0 );
      (*lat_error_band_wgts)[it->first]->at(0) = frw->GetSysUniFluxWeightCorrection(event->mc_incomingE/1000.,event->mc_incoming,"Muon_Energy_MINOS",0);
      (*lat_error_band_wgts)[it->first]->at(1) = frw->GetSysUniFluxWeightCorrection(event->mc_incomingE/1000.,event->mc_incoming,"Muon_Energy_MINOS",1);
    }
    else{
      (*lat_error_band_wgts)[it->first]->assign( 2, 1.0 );
    }

    if(m_runHighNu) ModifyLatWeightsToNonCV(event);

    // ... and shifts 
    for( int i=0; i<recoShifter->GetNumberOfUniverses(); ++i ){

      fillLatErrorBandShifts( event, it->first, i, sample, istrue );

    }
  }

}

void CCQENuUtils::fillLatErrorBandShiftsMuonVar( CCQENuEvent* event, string name, int universe, string sample, bool istrue ) {

  double mass_muon      = 0.105658375;
  double mass_nucleon_avg = (938.272088+939.565420)/2;
  double muT_shift      = 0.0;
  double muTheta_shift  = 0.0;
  double muPT_shift     = 0.0;
  double muPZ_shift     = 0.0;
  double muQ2_shift     = 0.0;
  double recoil_shift   = 0.0; 
  double enu_shift      = 0.0;
  double emu_shift      = 0.0;
  double etheta_shift   = 0.0;
  double ethetacutoff_shift   = 0.0;
  double primaryProton_scoreShift = 0.0; 
  double *secProtons_scoreShifts = NULL; 
  double hadq2_shift = 0.0;
  double nu_shift = 0.0;
  double W_shift = 0.0;
  double q0qe_shift = 0.0;
  double x_shift = 0.0;
  double y_shift = 0.0;
  double dpl_shift = 0.0;
  double thetapn_shift = 0.0;
  double q3_shift = 0.0;

  vector<double> transverseShifts(vEndSTKI,0.0);
  vector<double> neutronShifts(vEndAngular,0.0);
  //--------------------------------------------------------------------------------
  // Get Q2 shift (computed from muon arm) for this systematic for this universe 
  //--------------------------------------------------------------------------------
  getQ2Shift( muQ2_shift, event, name, universe );
  
  ///-------------------------------------------------------------------------------
  // Get Enu shift which is computer from the muon arm
  double bE = bindingE;
  if( GlobalParameters::Get().m_analysisType  == kNeutron ) bE=0;
  getEnuShift( enu_shift, event, name, universe, bE );

  //------------------------------------------------------------------------------
  // Obtain the shifts in muon kinematics due to shifts in muonP and muonTheta 
  //------------------------------------------------------------------------------
  //------------------------------------------------------------------------------
  // Obtain the CV in transverse kinematics due to shifts in muonP and muonTheta 
  //------------------------------------------------------------------------------

  double mu_px = event->CCQENu_leptonE[0]/1000;
  double mu_py = event->CCQENu_leptonE[1]/1000;
  double mu_pz = event->CCQENu_leptonE[2]/1000;
  double mu_E = event->CCQENu_muon_E/1000;
  double hadronicQ2 = event->qsquared_recoil;//MeV
  // Must have set transverse variables
  TVector3 beam3P = geoUtils->BeamAxisV3(0) ;
  TLorentzVector lepton4P( mu_px, mu_py, mu_pz, mu_E );

  bool useDegree= true;
  vector<double> transverseCV = geoUtils->GetTransverseVariables(  beam3P ,  lepton4P ,  this->nucleon4P , this->NucMass, this->Eb, useDegree);
  TLorentzVector expected4P = geoUtils->ComputeExpectedNucleon( beam3P, lepton4P, this->isMass, this->fsMass, this->Eb);

  vector<double> neutronCV =  geoUtils->ComputeNeutronAngularVars( beam3P, (TVector3) expected4P.Vect(), (TVector3) this->nucleon4P.Vect(), useDegree );
  
  //  for(int vv=0;vv<transverseCV.size();vv++) cout << "UNIVERSE CV: " << vv << "\t" << transverseCV[vv] << endl;


  if( name == "Muon_Energy_MINERvA" ) {
    
    // Get shift due to muon momentum (actually momentum) 
    double muonP = event->CCQENu_muon_P; // MeV 
    double muonPErr = event->CCQENu_sys_muon_minerva_energy_shift[1]; // MeV
    double muonTheta = event->CCQENu_muon_theta; //rad 
    double muonE = event->CCQENu_muon_E; // MeV
    double hadronicE = event->recoilE_SplineCorrected;//MeV
    double muonEErr = muonPErr;//<NEEDS FIXING>

    
    recoShifter2Uni->GetShift_ccqe_muonT_muonP( muT_shift, muonP, muonPErr, universe+1 );
    recoShifter2Uni->GetShift_ccqe_muonPT_muonP( muPT_shift, muonP, muonTheta, muonPErr, universe+1);
    recoShifter2Uni->GetShift_ccqe_muonPZ_muonP( muPZ_shift, muonP, muonTheta, muonPErr, universe+1 );
    recoShifter2Uni->GetShift_ccqe_muonE_muonP( emu_shift, muonP, muonPErr, universe+1);
    recoShifter2Uni->GetShift_q2_muonE( hadq2_shift, muonE, hadronicE, muonTheta,muonEErr, universe+1);
    recoShifter2Uni->GetShift_w_muonE( W_shift, muonE, hadronicE, muonTheta, muonEErr,universe+1);

    
    double q3_cv = TMath::Sqrt(hadronicQ2+hadronicE*hadronicE);//Mev
    double q3_mod = TMath::Sqrt(hadronicQ2-hadq2_shift+hadronicE*hadronicE);//Mev
    q3_shift = q3_mod-q3_cv;

    double etheta_cv = muonTheta*muonTheta*event->CCQENu_leptonE[3]/1000;
    double etheta_sys = (muonTheta+muTheta_shift)*(muonTheta+muTheta_shift)*((event->CCQENu_leptonE[3]+emu_shift)/1000);
    etheta_shift = etheta_sys-etheta_cv;

    double ethetacutoff_cv = (muonTheta*muonTheta*event->CCQENu_leptonE[3]/1000)/(1-event->CCQENu_leptonE[3]/1000/35.0);//Enu IMD cutoff is 35 GeV
    double ethetacutoff_sys = ((muonTheta+muTheta_shift)*(muonTheta+muTheta_shift)*((event->CCQENu_leptonE[3]+emu_shift)/1000))/((1-(event->CCQENu_leptonE[3]+emu_shift)/1000/35.0)); // Enu IMD cutoff is 35 GeV
    ethetacutoff_shift = ethetacutoff_sys-ethetacutoff_cv;

    double shifted_muonp = TMath::Sqrt((muonE+emu_shift)*(muonE+emu_shift)-(105.658375*105.658375));
    double enu_cv = event->CCQENu_enu_muon;//MeV
    double enu_sys = 0;
    recoShifter2Uni->Calc_ccqe_nuE(enu_sys,shifted_muonp,muonTheta,bindingE,105.658375);
    double q0qe_cv = enu_cv - muonE;
    double q0qe_sys = enu_sys - (muonE+emu_shift);
    q0qe_shift = q0qe_sys-q0qe_cv;//Done in MeV
    double y_cv = hadronicE/(hadronicE+muonE);
    double y_sys = hadronicE/(hadronicE+muonE+emu_shift);
    y_shift = y_sys-y_cv;//done in MeV, but result is unitless
    double hadQ2_cv = 0.0;
    recoShifter2Uni->Calc_q2(hadQ2_cv,muonE,hadronicE,muonTheta);
    double x_cv = hadQ2_cv/(2*mass_nucleon_avg*hadronicE);
    double x_sys = (hadQ2_cv+hadq2_shift)/(2*mass_nucleon_avg*hadronicE);
    x_shift = x_sys-x_cv;//done in MeV, but result is unitless

    muT_shift /= 1000.; //GeV
    muPT_shift /= 1000.; // GeV
    muPZ_shift /= 1000.; // GeV
    emu_shift /= 1000.; //GeV

    TLorentzVector lepton4Pp = shiftEnergy( lepton4P, emu_shift/1000. );
    vector<double> transverseSys = geoUtils->GetTransverseVariables(  beam3P ,  lepton4Pp ,  this->nucleon4P , this->NucMass, this->Eb, useDegree );
    TLorentzVector expected4PSys = geoUtils->ComputeExpectedNucleon( beam3P, lepton4Pp, this->isMass, this->fsMass, this->Eb);
    vector<double> neutronSys =  geoUtils->ComputeNeutronAngularVars( beam3P, (TVector3) expected4PSys.Vect(), (TVector3) this->nucleon4P.Vect(), useDegree );
    SubtractArray( transverseCV, transverseSys, transverseShifts );
    SubtractArray( neutronCV, neutronSys, neutronShifts );

    double mass_n = 0.93956536;
    double mass_p = 0.938272013;
    double Q2qe = event->CCQENu_Q2/(1000.0*1000.0);
    double P_proton = event->CCQENu_proton_P_fromdEdx/1000.0;
    double E_proton = event->CCQENu_proton_E_fromdEdx/1000.0;
    double E_neutron = TMath::Sqrt(transverseCV[1]*transverseCV[1]+mass_n*mass_n);
    double E_neutron_mod = TMath::Sqrt(transverseSys[1]*transverseSys[1]+mass_n*mass_n);//[1] should be pn modified

    double thetapn_cv = (Q2qe+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron)/(-2*P_proton*transverseCV[1]);;
    double thetapn_mod = (Q2qe+muQ2_shift/(1000*1000)+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron_mod)/(-2*P_proton*transverseSys[1]);//[1] should be pn modified
    thetapn_shift = thetapn_mod-thetapn_cv;


  }
  else if( name == "Muon_Energy_MINOS" ) {
    
    // Get shift due to muon momentum (actually momentum) 
    double muonP = event->CCQENu_muon_P; // MeV 
    double muonPErr_range = event->CCQENu_sys_muon_range_energy_shift[1]; // MeV
    double muonPErr_curve = event->CCQENu_sys_muon_curve_energy_shift[1]; // MeV
    double muonPErr = sqrt(muonPErr_range*muonPErr_range+muonPErr_curve*muonPErr_curve);
    double muonTheta = event->CCQENu_muon_theta; //rad 
    double muonE = event->CCQENu_muon_E; // MeV
    double hadronicE = event->recoilE_SplineCorrected;//MeV
    double muonEErr = muonPErr;//<NEEDS FIXING>

    
    ////////////////////////////
    //Special code for a study//
    ////////////////////////////
    // 10 universes -5,-4,-3,-2,-1 1,2,3,4,5 [0,1,2,3,4,5,6,7,8,9]
    // [-5,-4,-3,-2,-1,0,1,2,3,4]
    // 2 universes -1,1 [0,1]
    /*
    int tmp_universe = 0;
    int sigma = 0;
    if(universe<5){
      tmp_universe = 1;
      sigma = abs(universe-5);
    }
    else{
      tmp_universe = 2;
      sigma = abs(universe-5)+1;
    }
    //    cout << universe << "\t" << tmp_universe << endl;
    recoShifter2Uni->GetShift_ccqe_muonT_muonP( muT_shift, muonP, muonPErr*sigma, tmp_universe );
    recoShifter2Uni->GetShift_ccqe_muonPT_muonP( muPT_shift, muonP, muonTheta, muonPErr*sigma, tmp_universe);
    recoShifter2Uni->GetShift_ccqe_muonPZ_muonP( muPZ_shift, muonP, muonTheta, muonPErr*sigma, tmp_universe );
    recoShifter2Uni->GetShift_ccqe_muonE_muonP( emu_shift, muonP, muonPErr*sigma, tmp_universe);
    */
    
    //////////////////////////////////
    // This is the standard method!!//
    //////////////////////////////////
    recoShifter2Uni->GetShift_ccqe_muonT_muonP( muT_shift, muonP, muonPErr, universe+1 );
    recoShifter2Uni->GetShift_ccqe_muonPT_muonP( muPT_shift, muonP, muonTheta, muonPErr, universe+1);
    recoShifter2Uni->GetShift_ccqe_muonPZ_muonP( muPZ_shift, muonP, muonTheta, muonPErr, universe+1 );
    recoShifter2Uni->GetShift_ccqe_muonE_muonP( emu_shift, muonP, muonPErr, universe+1);
    recoShifter2Uni->GetShift_q2_muonE( hadq2_shift, muonE, hadronicE, muonTheta,muonEErr, universe+1);    
    recoShifter2Uni->GetShift_w_muonE( W_shift, muonE, hadronicE, muonTheta, muonEErr,universe+1);
    double q3_cv = TMath::Sqrt(hadronicQ2+hadronicE*hadronicE);//Mev
    double q3_mod = TMath::Sqrt(hadronicQ2-hadq2_shift+hadronicE*hadronicE);//Mev
    q3_shift = q3_mod-q3_cv;

    double etheta_cv = muonTheta*muonTheta*event->CCQENu_leptonE[3]/1000;
    double etheta_sys = (muonTheta+muTheta_shift)*(muonTheta+muTheta_shift)*((event->CCQENu_leptonE[3]+emu_shift)/1000);
    etheta_shift = etheta_sys-etheta_cv;

    double ethetacutoff_cv = (muonTheta*muonTheta*event->CCQENu_leptonE[3]/1000)/(1-event->CCQENu_leptonE[3]/1000/35.0);//Enu IMD cutoff is 35 GeV
    double ethetacutoff_sys = ((muonTheta+muTheta_shift)*(muonTheta+muTheta_shift)*((event->CCQENu_leptonE[3]+emu_shift)/1000))/((1-(event->CCQENu_leptonE[3]+emu_shift)/1000/35.0)); // Enu IMD cutoff is 35 GeV
    ethetacutoff_shift = ethetacutoff_sys-ethetacutoff_cv;


    double shifted_muonp = TMath::Sqrt((muonE+emu_shift)*(muonE+emu_shift)-(105.658375*105.658375));
    double enu_cv = event->CCQENu_enu_muon;//MeV
    double enu_sys = 0;
    recoShifter2Uni->Calc_ccqe_nuE(enu_sys,shifted_muonp,muonTheta,bindingE,105.658375);
    double q0qe_cv = enu_cv - muonE;
    double q0qe_sys = enu_sys - (muonE+emu_shift);
    q0qe_shift = q0qe_sys-q0qe_cv;//Done in MeV
    double y_cv = hadronicE/(hadronicE+muonE);
    double y_sys = hadronicE/(hadronicE+muonE+emu_shift);
    y_shift = y_sys-y_cv;//done in MeV, but result is unitless
    double hadQ2_cv = 0.0;
    recoShifter2Uni->Calc_q2(hadQ2_cv,muonE,hadronicE,muonTheta);
    double x_cv = hadQ2_cv/(2*mass_nucleon_avg*hadronicE);
    double x_sys = (hadQ2_cv+hadq2_shift)/(2*mass_nucleon_avg*hadronicE);
    x_shift = x_sys-x_cv;//done in MeV, but result is unitless

    muT_shift /= 1000.; //GeV
    muPT_shift /= 1000.; // GeV
    muPZ_shift /= 1000.; // GeV
    emu_shift /= 1000.; //GeV

    TLorentzVector lepton4Pp = shiftEnergy( lepton4P, emu_shift/1000. );
    vector<double> transverseSys = geoUtils->GetTransverseVariables(  beam3P ,  lepton4Pp ,  this->nucleon4P , this->NucMass, this->Eb, useDegree );
    TLorentzVector expected4PSys = geoUtils->ComputeExpectedNucleon( beam3P, lepton4Pp, this->isMass, this->fsMass, this->Eb);
    vector<double> neutronSys =  geoUtils->ComputeNeutronAngularVars( beam3P, (TVector3) expected4PSys.Vect(), (TVector3) this->nucleon4P.Vect(), useDegree );
    SubtractArray( transverseCV, transverseSys, transverseShifts );
    SubtractArray( neutronCV, neutronSys, neutronShifts );

    double mass_n = 0.93956536;
    double mass_p = 0.938272013;
    double Q2qe = event->CCQENu_Q2/(1000.0*1000.0);
    double P_proton = event->CCQENu_proton_P_fromdEdx/1000.0;
    double E_proton = event->CCQENu_proton_E_fromdEdx/1000.0;
    double E_neutron = TMath::Sqrt(transverseCV[1]*transverseCV[1]+mass_n*mass_n);
    double E_neutron_mod = TMath::Sqrt(transverseSys[1]*transverseSys[1]+mass_n*mass_n);//[1] should be pn modified

    double thetapn_cv = (Q2qe+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron)/(-2*P_proton*transverseCV[1]);;
    double thetapn_mod = (Q2qe+muQ2_shift/(1000*1000)+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron_mod)/(-2*P_proton*transverseSys[1]);//[1] should be pn modified
    thetapn_shift = thetapn_mod-thetapn_cv;
    
  } else if( name == "BeamAngleX" ) {
    // Get shift due to muon angle 
    double muonP = event->CCQENu_muon_P; // MeV
    double muonTheta = event->CCQENu_muon_theta; //rad
    
    //This direct change to polar angle is not desired. Shifts in X and Y components are required  
    // double muonThetaErr = 0.002; //rad
   
    double muonThetaX = event->muon_thetaX; //rad
    double muonThetaY = event->muon_thetaY; //rad
    double muonThetaX_Err = 0.001;  //rad (error on beam angleX correction from Edgar Valencia's DocDB 11550) 
    double muonThetaY_Err = 0; //rad (error on beam angleY correction from Edgar Valencia's DocDB 11550)
    double spec_muonTheta_shift = 0;
    double muonE = event->CCQENu_muon_E; // MeV
    double hadronicE = event->recoilE_SplineCorrected;//MeV
    //Get new theta
    recoShifter2Uni->GetShift_ccqe_muonThetaXY(spec_muonTheta_shift,muonTheta,muonThetaX,muonThetaX_Err,muonThetaY,muonThetaY_Err,universe+1);
    double newhadQ2 = this->GetTrueQ2(muonE+hadronicE,muonE,muonTheta+spec_muonTheta_shift);//N.B. I'm just piggybacking off the calculator here, this is NOT truth
    double orighadQ2 = this->GetTrueQ2(muonE+hadronicE,muonE,muonTheta);//N.B. I'm just piggybacking off the calculator here, this is NOT truth
    hadq2_shift = newhadQ2-orighadQ2;
    
    //W will be modified q2
    //That work is done custom above.
    double origW,newW;
    recoShifter2Uni->Calc_w(newW,muonE,hadronicE,muonTheta+spec_muonTheta_shift);//shifted W
    recoShifter2Uni->Calc_w(origW,muonE,hadronicE,muonTheta);//shifted W
    W_shift = newW-origW;
    

    recoShifter2Uni->GetShift_ccqe_muonThetaXY( muTheta_shift, muonTheta, muonThetaX, muonThetaX_Err, muonThetaY, muonThetaY_Err, universe+1 );
    recoShifter2Uni->GetShift_ccqe_muonPT_muonThetaXY( muPT_shift, muonP, muonTheta, muonThetaX, muonThetaX_Err, muonThetaY, muonThetaY_Err, universe+1 );
    recoShifter2Uni->GetShift_ccqe_muonPZ_muonThetaXY( muPZ_shift, muonP, muonTheta, muonThetaX, muonThetaX_Err, muonThetaY, muonThetaY_Err, universe+1 );
    double q3_cv = TMath::Sqrt(hadronicQ2+hadronicE*hadronicE);//Mev
    double q3_mod = TMath::Sqrt(hadronicQ2-hadq2_shift+hadronicE*hadronicE);//Mev
    q3_shift = q3_mod-q3_cv;

    double etheta_cv = muonTheta*muonTheta*event->CCQENu_leptonE[3]/1000;
    double etheta_sys = (muonTheta+muTheta_shift)*(muonTheta+muTheta_shift)*((event->CCQENu_leptonE[3]+emu_shift)/1000);
    etheta_shift = etheta_sys-etheta_cv;

    double ethetacutoff_cv = (muonTheta*muonTheta*event->CCQENu_leptonE[3]/1000)/(1-event->CCQENu_leptonE[3]/1000/35.0);//Enu IMD cutoff is 35 GeV
    double ethetacutoff_sys = ((muonTheta+muTheta_shift)*(muonTheta+muTheta_shift)*((event->CCQENu_leptonE[3]+emu_shift)/1000))/((1-(event->CCQENu_leptonE[3]+emu_shift)/1000/35.0)); // Enu IMD cutoff is 35 GeV
    ethetacutoff_shift = ethetacutoff_sys-ethetacutoff_cv;

    double shifted_muonp = TMath::Sqrt((muonE+emu_shift)*(muonE+emu_shift)-(105.658375*105.658375));
    double enu_cv = event->CCQENu_enu_muon;//MeV
    double enu_sys = 0;
    recoShifter2Uni->Calc_ccqe_nuE(enu_sys,shifted_muonp,muonTheta+muTheta_shift,bindingE,105.658375);
    double q0qe_cv = enu_cv - muonE;
    double q0qe_sys = enu_sys - (muonE+emu_shift);
    q0qe_shift = q0qe_sys-q0qe_cv;//Done in MeV
    double y_cv = hadronicE/(hadronicE+muonE);
    double y_sys = hadronicE/(hadronicE+muonE+emu_shift);
    y_shift = y_sys-y_cv;//done in MeV, but result is unitless
    double hadQ2_cv = 0.0;
    recoShifter2Uni->Calc_q2(hadQ2_cv,muonE,hadronicE,muonTheta);
    double x_cv = hadQ2_cv/(2*mass_nucleon_avg*hadronicE);
    double x_sys = (hadQ2_cv+hadq2_shift)/(2*mass_nucleon_avg*hadronicE);
    x_shift = x_sys-x_cv;//done in MeV, but result is unitless

    muTheta_shift *= (180/3.14159); //Degrees
    muPT_shift /= 1000.; // GeV
    muPZ_shift /= 1000.; // GeV
    emu_shift /= 1000.; //GeV


    double muonThetaX_shift = 0;
    recoShifter2Uni->GetShift_ccqe_muonTheta(muonThetaX_shift, muonThetaX_Err, universe+1); 
    TVector3 beam3Pp = shiftAngleX( beam3P, muonThetaX_shift );

    vector<double> transverseSys = geoUtils->GetTransverseVariables(  beam3Pp ,  lepton4P ,  this->nucleon4P , this->NucMass, this->Eb, useDegree );
    TLorentzVector expected4PSys = geoUtils->ComputeExpectedNucleon( beam3Pp, lepton4P, this->isMass, this->fsMass, this->Eb);
    vector<double> neutronSys =  geoUtils->ComputeNeutronAngularVars( beam3Pp, (TVector3) expected4PSys.Vect(), (TVector3) this->nucleon4P.Vect(), useDegree );
    SubtractArray( transverseCV, transverseSys, transverseShifts );
    SubtractArray( neutronCV, neutronSys, neutronShifts );

    double mass_n = 0.93956536;
    double mass_p = 0.938272013;
    double Q2qe = event->CCQENu_Q2/(1000.0*1000.0);
    double P_proton = event->CCQENu_proton_P_fromdEdx/1000.0;
    double E_proton = event->CCQENu_proton_E_fromdEdx/1000.0;
    double E_neutron = TMath::Sqrt(transverseCV[1]*transverseCV[1]+mass_n*mass_n);
    double E_neutron_mod = TMath::Sqrt(transverseSys[1]*transverseSys[1]+mass_n*mass_n);//[1] should be pn modified

    double thetapn_cv = (Q2qe+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron)/(-2*P_proton*transverseCV[1]);;
    double thetapn_mod = (Q2qe+muQ2_shift/(1000*1000)+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron_mod)/(-2*P_proton*transverseSys[1]);//[1] should be pn modified
    thetapn_shift = thetapn_mod-thetapn_cv;



  } else if( name == "BeamAngleY" ) {

    // Get shift due to muon angle 
    double muonP = event->CCQENu_muon_P; // MeV
    double muonTheta = event->CCQENu_muon_theta; //rad
    
    //This direct change to polar angle is not desired. Shifts in X and Y components are required  
    // double muonThetaErr = 0.002; //rad
   
    double muonThetaX = event->muon_thetaX; //rad
    double muonThetaY = event->muon_thetaY; //rad
    double muonThetaX_Err = 0;  //rad (error on beam angleX correction from Edgar Valencia's DocDB 11550) 
    double muonThetaY_Err = 0.0009; //rad (error on beam angleY correction from Edgar Valencia's DocDB 11550)
    double spec_muonTheta_shift = 0;
    double muonE = event->CCQENu_muon_E; // MeV
    double hadronicE = event->recoilE_SplineCorrected;//MeV
    //Get new theta
    recoShifter2Uni->GetShift_ccqe_muonThetaXY(spec_muonTheta_shift,muonTheta,muonThetaX,muonThetaX_Err,muonThetaY,muonThetaY_Err,universe+1);
    double newhadQ2 = this->GetTrueQ2(muonE+hadronicE,muonE,muonTheta+spec_muonTheta_shift);
    double orighadQ2 = this->GetTrueQ2(muonE+hadronicE,muonE,muonTheta);
    hadq2_shift = newhadQ2-orighadQ2;

    //W will be modified q2
    //That work is done custom above.
    double origW,newW;
    recoShifter2Uni->Calc_w(newW,muonE,hadronicE,muonTheta+spec_muonTheta_shift);//shifted W
    recoShifter2Uni->Calc_w(origW,muonE,hadronicE,muonTheta);//shifted W
    W_shift = newW-origW;

    
    recoShifter2Uni->GetShift_ccqe_muonThetaXY( muTheta_shift, muonTheta, muonThetaX, muonThetaX_Err, muonThetaY, muonThetaY_Err, universe+1 );
    recoShifter2Uni->GetShift_ccqe_muonPT_muonThetaXY( muPT_shift, muonP, muonTheta, muonThetaX, muonThetaX_Err, muonThetaY, muonThetaY_Err, universe+1 );
    recoShifter2Uni->GetShift_ccqe_muonPZ_muonThetaXY( muPZ_shift, muonP, muonTheta, muonThetaX, muonThetaX_Err, muonThetaY, muonThetaY_Err, universe+1 );
    double q3_cv = TMath::Sqrt(hadronicQ2+hadronicE*hadronicE);//Mev
    double q3_mod = TMath::Sqrt(hadronicQ2-hadq2_shift+hadronicE*hadronicE);//Mev
    q3_shift = q3_mod-q3_cv;

    double etheta_cv = muonTheta*muonTheta*event->CCQENu_leptonE[3]/1000;
    double etheta_sys = (muonTheta+muTheta_shift)*(muonTheta+muTheta_shift)*((event->CCQENu_leptonE[3]+emu_shift)/1000);
    etheta_shift = etheta_sys-etheta_cv;

    double ethetacutoff_cv = (muonTheta*muonTheta*event->CCQENu_leptonE[3]/1000)/(1-event->CCQENu_leptonE[3]/1000/35.0);//Enu IMD cutoff is 35 GeV
    double ethetacutoff_sys = ((muonTheta+muTheta_shift)*(muonTheta+muTheta_shift)*((event->CCQENu_leptonE[3]+emu_shift)/1000))/((1-(event->CCQENu_leptonE[3]+emu_shift)/1000/35.0)); // Enu IMD cutoff is 35 GeV
    ethetacutoff_shift = ethetacutoff_sys-ethetacutoff_cv;


    double shifted_muonp = TMath::Sqrt((muonE+emu_shift)*(muonE+emu_shift)-(105.658375*105.658375));
    double enu_cv = event->CCQENu_enu_muon;//MeV
    double enu_sys = 0;
    recoShifter2Uni->Calc_ccqe_nuE(enu_sys,shifted_muonp,muonTheta+muTheta_shift,bindingE,105.658375);
    double q0qe_cv = enu_cv - muonE;
    double q0qe_sys = enu_sys - (muonE+emu_shift);
    q0qe_shift = q0qe_sys-q0qe_cv;//Done in MeV
    double y_cv = hadronicE/(hadronicE+muonE);
    double y_sys = hadronicE/(hadronicE+muonE+emu_shift);
    y_shift = y_sys-y_cv;//done in MeV, but result is unitless
    double hadQ2_cv = 0.0;
    recoShifter2Uni->Calc_q2(hadQ2_cv,muonE,hadronicE,muonTheta);
    double x_cv = hadQ2_cv/(2*mass_nucleon_avg*hadronicE);
    double x_sys = (hadQ2_cv+hadq2_shift)/(2*mass_nucleon_avg*hadronicE);
    x_shift = x_sys-x_cv;//done in MeV, but result is unitless

    muTheta_shift *= (180/3.14159); //Degrees
    muPT_shift /= 1000.; // GeV
    muPZ_shift /= 1000.; // GeV    
    emu_shift /= 1000.; //GeV


    double muonThetaY_shift = 0.;
    recoShifter2Uni->GetShift_ccqe_muonTheta(muonThetaY_shift, muonThetaY_Err, universe+1); 
    TVector3 beam3Pp = shiftAngleY( beam3P, muonThetaY_shift );

    vector<double> transverseSys = geoUtils->GetTransverseVariables(  beam3Pp ,  lepton4P ,  this->nucleon4P , this->NucMass, this->Eb, useDegree );
    TLorentzVector expected4PSys = geoUtils->ComputeExpectedNucleon( beam3Pp, lepton4P, this->isMass, this->fsMass, this->Eb);
    vector<double> neutronSys =  geoUtils->ComputeNeutronAngularVars( beam3Pp, (TVector3) expected4PSys.Vect(), (TVector3) this->nucleon4P.Vect(), useDegree );
    SubtractArray( transverseCV, transverseSys, transverseShifts );
    SubtractArray( neutronCV, neutronSys, neutronShifts );

    double mass_n = 0.93956536;
    double mass_p = 0.938272013;
    double Q2qe = event->CCQENu_Q2/(1000.0*1000.0);
    double P_proton = event->CCQENu_proton_P_fromdEdx/1000.0;
    double E_proton = event->CCQENu_proton_E_fromdEdx/1000.0;
    double E_neutron = TMath::Sqrt(transverseCV[1]*transverseCV[1]+mass_n*mass_n);
    double E_neutron_mod = TMath::Sqrt(transverseSys[1]*transverseSys[1]+mass_n*mass_n);//[1] should be pn modified

    double thetapn_cv = (Q2qe+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron)/(-2*P_proton*transverseCV[1]);;
    double thetapn_mod = (Q2qe+muQ2_shift/(1000*1000)+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron_mod)/(-2*P_proton*transverseSys[1]);//[1] should be pn modified
    thetapn_shift = thetapn_mod-thetapn_cv;



  } else if( name == "Muon_Energy_Resolution"){

    // Get shift due to muon angle 
    double muonP          = event->CCQENu_muon_P/pow(10,3); // MeV
    double muonT          = event->CCQENu_muon_T/pow(10,3); //MeV
    double muonTheta      = event->CCQENu_muon_theta; //rad
    double true_muon_px   = event->mc_primFSLepton[0]/pow(10,3);//GeV
    double true_muon_py   = event->mc_primFSLepton[1]/pow(10,3);
    double true_muon_pz   = event->mc_primFSLepton[2]/pow(10,3);
    double true_muon_p    = this->GetTotalMomentum( true_muon_px, true_muon_py, true_muon_pz ); //GeV

    double modP  = 0;
    double modpt = 0;
    double modpz = 0;

    if(universe==0)modP = (muonP-true_muon_p)*1.004+true_muon_p;
    else if (universe==1)modP = (muonP-true_muon_p)*0.996+true_muon_p;
    modpt = sin(muonTheta)*modP;
    modpz = cos(muonTheta)*modP;

    double modT = TMath::Sqrt(modP*modP+mass_muon*mass_muon)-mass_muon;


    muPT_shift = modpt-sin(muonTheta)*muonP;
    muPZ_shift = modpz-cos(muonTheta)*muonP;
    muT_shift = modT-muonT;
    emu_shift = muT_shift;//Kinetic energy shift is the same as the full energy shfit

    double etheta_cv = muonTheta*muonTheta*event->CCQENu_leptonE[3]/1000;
    double etheta_sys = (muonTheta+muTheta_shift)*(muonTheta+muTheta_shift)*((event->CCQENu_leptonE[3]+emu_shift)/1000);
    etheta_shift = etheta_sys-etheta_cv;

    double ethetacutoff_cv = (muonTheta*muonTheta*event->CCQENu_leptonE[3]/1000)/(1-event->CCQENu_leptonE[3]/1000/35.0);//Enu IMD cutoff is 35 GeV
    double ethetacutoff_sys = ((muonTheta+muTheta_shift)*(muonTheta+muTheta_shift)*((event->CCQENu_leptonE[3]+emu_shift)/1000))/((1-(event->CCQENu_leptonE[3]+emu_shift)/1000/35.0)); // Enu IMD cutoff is 35 GeV
    ethetacutoff_shift = ethetacutoff_sys-ethetacutoff_cv;


    TLorentzVector lepton4Pp = shiftEnergy( lepton4P, muT_shift/1000. );
    vector<double> transverseSys = geoUtils->GetTransverseVariables(  beam3P ,  lepton4Pp ,  this->nucleon4P , this->NucMass, this->Eb, useDegree );
    TLorentzVector expected4PSys = geoUtils->ComputeExpectedNucleon( beam3P, lepton4Pp, this->isMass, this->fsMass, this->Eb);
    vector<double> neutronSys =  geoUtils->ComputeNeutronAngularVars( beam3P, (TVector3) expected4PSys.Vect(), (TVector3) this->nucleon4P.Vect(), useDegree );
    SubtractArray( transverseCV, transverseSys, transverseShifts );
    SubtractArray( neutronCV, neutronSys, neutronShifts );

    double mass_n = 0.93956536;
    double mass_p = 0.938272013;
    double Q2qe = event->CCQENu_Q2/(1000.0*1000.0);
    double P_proton = event->CCQENu_proton_P_fromdEdx/1000.0;
    double E_proton = event->CCQENu_proton_E_fromdEdx/1000.0;
    double E_neutron = TMath::Sqrt(transverseCV[1]*transverseCV[1]+mass_n*mass_n);
    double E_neutron_mod = TMath::Sqrt(transverseSys[1]*transverseSys[1]+mass_n*mass_n);//[1] should be pn modified

    double thetapn_cv = (Q2qe+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron)/(-2*P_proton*transverseCV[1]);;
    double thetapn_mod = (Q2qe+muQ2_shift/(1000*1000)+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron_mod)/(-2*P_proton*transverseSys[1]);//[1] should be pn modified
    thetapn_shift = thetapn_mod-thetapn_cv;
  }
  else {
    return;// if not one of the systematics this code shifts do nothing
  }
    
  //----------------------------------------------------------------------------------------------------
  // Does the "shifted in value" event pass the Non-Vtx Recoil vs Q2 cut? (shifts in MeV^2 and MeV)
  //----------------------------------------------------------------------------------------------------
  bool passRecoilCut = cutter->passCCQESelection( event, sample, primaryProton_scoreShift, secProtons_scoreShifts, muQ2_shift, recoil_shift, GlobalParameters::Get().m_analysisType );

  // Convert Q2 to GeV^2 and enu GeV
  // recoilshift /= pow(10,3);
  muQ2_shift /= pow(10,6);
  enu_shift /= pow(10,3);
  hadq2_shift /= pow(10,6);
  nu_shift /= pow(10,3);
  W_shift /=pow(10,3);
  q3_shift /=pow(10,3);
  //  cout << hadq2_shift << endl;
  // Filling recoil_lat_shifts not necessary here since they have been initialized to 0.0 
  // and recoilshift here is 0.0 
  //-----------------------------------------------------
  // Fill lateral shifts w.r.t muon kinematics 
  // Systematics with N Universes
  //-----------------------------------------------------
  if( passRecoilCut ){
    (*tmu_lat_shifts)[name]->at(universe) = istrue ? 0.0 : muT_shift; //GeV
    (*theta_lat_shifts)[name]->at(universe) = istrue ? 0.0 : muTheta_shift; //Degrees
    (*pT_lat_shifts)[name]->at(universe) = istrue ? 0.0 : muPT_shift; //GeV
    (*pZ_lat_shifts)[name]->at(universe) = istrue ? 0.0 : muPZ_shift; //GeV
    (*q2_lat_shifts)[name]->at(universe) = istrue ? 0.0 : muQ2_shift; //GeV^2
    (*enu_lat_shifts)[name]->at(universe) = istrue ? 0.0 : enu_shift; //GeV^2
    (*recoil_lat_shifts)[name]->at(universe) = 0.0; // ALWAYS zero because a muon variation cannot change recoil    
    (*emu_lat_shifts)[name]->at(universe) = istrue ? 0.0 : emu_shift; //GeV
    (*etheta_lat_shifts)[name]->at(universe) = istrue? 0.0 : etheta_shift; //GeVradrad
    (*ethetacutoff_lat_shifts)[name]->at(universe) = istrue? 0.0 : ethetacutoff_shift; //GeVradrad
    (*hadq2_lat_shifts)[name]->at(universe) = istrue? 0.0 : hadq2_shift;//GeV
    (*nu_lat_shifts)[name]->at(universe) = 0.0;//GeV (always 0)
    (*W_lat_shifts)[name]->at(universe) = istrue? 0.0 : W_shift;//GeV
    (*q0qe_lat_shifts)[name]->at(universe) = istrue? 0.0: q0qe_shift;//MeV
    (*x_lat_shifts)[name]->at(universe) = istrue? 0.0: x_shift;
    (*y_lat_shifts)[name]->at(universe) = istrue? 0.0: y_shift;
    (*q3_lat_shifts)[name]->at(universe) = istrue? 0.0: q3_shift;
    (*thetapn_lat_shifts)[name]->at(universe) = istrue? 0.0:thetapn_shift;
    for( uint i = 0; i<vEndSTKI; i++ ) (stki_lat_shifts[i])[name]->at(universe) = istrue? 0.0 : transverseShifts[i];
    for( uint i = 0; i<vEndAngular; i++ ) (angular_lat_shifts[i])[name]->at(universe) = istrue? 0.0 : neutronShifts[i];
  } else {
    (*tmu_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*theta_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*pT_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*pZ_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*q2_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*enu_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*recoil_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*emu_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*etheta_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*ethetacutoff_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*hadq2_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*nu_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*W_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*q0qe_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*x_lat_shifts)[name]->at(universe) =  MnvHist::NotPhysicalShiftNumber;
    (*y_lat_shifts)[name]->at(universe) =  MnvHist::NotPhysicalShiftNumber;
    (*q3_lat_shifts)[name]->at(universe) =  MnvHist::NotPhysicalShiftNumber;
    (*thetapn_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;

    for( uint i = 0; i<vEndSTKI; i++ ) (stki_lat_0_shifts[i])[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    for( uint i = 0; i<vEndAngular; i++ ) (angular_lat_0_shifts[i])[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
  }

} // End of method fillLatErrorBandShiftsMuonVar 


void CCQENuUtils::fillLatErrorBandShiftsParticleResponse( CCQENuEvent* event, string name, int universe, string sample, bool istrue ) { 

  double mass_nucleon_avg = (938.272088+939.565420)/2;
  double muQ2_shift    = 0.0; 
  double recoil_shift  = 0.0; 
  double hadq2_shift   = 0.0;
  double nu_shift      = 0.0;
  double W_shift       = 0.0;
  double x_shift       = 0.0;
  double y_shift       = 0.0;
  double thetapn_shift = 0.0;
  double q3_shift      = 0.0;

  double primaryProton_scoreShift = 0.0; 
  double *secProtons_scoreShifts = NULL;  
  double muonTheta = event->CCQENu_muon_theta; //rad 
  double muonE = event->CCQENu_muon_E; // MeV
  double hadronicE = event->recoilE_SplineCorrected;//MeV
  double hadronicQ2 = event->qsquared_recoil;//MeV
  if( name == "Proton_Response" ) {
    
    // Get shift due to proton response
    double recoilError = event->part_response_recoil_proton_id_err;
    // Do not consider cases when the +1 sigma shift is < 0 (-1)
    recoilError = (recoilError>0)? recoilError : 0;
    recoShifter2Uni->GetShift_ccqe_recoilE( recoil_shift, recoilError, universe+1 );
    double newhadQ2 = this->GetTrueQ2(muonE+hadronicE+recoil_shift,muonE,muonTheta);
    double orighadQ2 = this->GetTrueQ2(muonE+hadronicE,muonE,muonTheta);
    hadq2_shift = newhadQ2-orighadQ2;
    nu_shift = recoil_shift;

    //Shift in ehad modifies Q2 and the preterm.
    double newW,origW;
    recoShifter2Uni->Calc_w(newW,muonE,hadronicE+recoil_shift,muonTheta);
    recoShifter2Uni->Calc_w(origW,muonE,hadronicE,muonTheta);
    W_shift = newW-origW;

    double y_cv = hadronicE/(hadronicE+muonE);
    double y_sys = hadronicE/(hadronicE+recoil_shift+muonE);
    y_shift = y_sys-y_cv;//done in MeV, but result is unitless
    double hadQ2_cv = 0.0;
    recoShifter2Uni->Calc_q2(hadQ2_cv,muonE,hadronicE,muonTheta);
    double x_cv = hadQ2_cv/(2*mass_nucleon_avg*hadronicE);
    double x_sys = (hadQ2_cv+hadq2_shift)/(2*mass_nucleon_avg*(hadronicE+recoil_shift));
    x_shift = x_sys-x_cv;//done in MeV, but result is unitless

    double q3_cv = TMath::Sqrt(hadronicQ2+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    double q3_mod = TMath::Sqrt(hadronicQ2-hadq2_shift+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    q3_shift = q3_mod-q3_cv;



  } else if( name == "Low_Neutron_Response" ) {
    
    // Get shift due to low neutron response (KE < 50 MeV)
    double recoilError = event->part_response_recoil_low_neutron_id_err;
    // Do not consider cases when the +1 sigma shift is < 0 (-1)
    recoilError = (recoilError>0)? recoilError : 0;
    recoShifter2Uni->GetShift_ccqe_recoilE( recoil_shift, recoilError, universe+1 );
    double newhadQ2 = this->GetTrueQ2(muonE+hadronicE+recoil_shift,muonE,muonTheta);
    double orighadQ2 = this->GetTrueQ2(muonE+hadronicE,muonE,muonTheta);
    hadq2_shift = newhadQ2-orighadQ2;
    nu_shift = recoil_shift;

    //Shift in ehad modifies Q2 and the preterm.
    double newW,origW;
    recoShifter2Uni->Calc_w(newW,muonE,hadronicE+recoil_shift,muonTheta);
    recoShifter2Uni->Calc_w(origW,muonE,hadronicE,muonTheta);
    W_shift = newW-origW;

    double y_cv = hadronicE/(hadronicE+muonE);
    double y_sys = hadronicE/(hadronicE+recoil_shift+muonE);
    y_shift = y_sys-y_cv;//done in MeV, but result is unitless
    double hadQ2_cv = 0.0;
    recoShifter2Uni->Calc_q2(hadQ2_cv,muonE,hadronicE,muonTheta);
    double x_cv = hadQ2_cv/(2*mass_nucleon_avg*hadronicE);
    double x_sys = (hadQ2_cv+hadq2_shift)/(2*mass_nucleon_avg*(hadronicE+recoil_shift));
    x_shift = x_sys-x_cv;//done in MeV, but result is unitless

    double q3_cv = TMath::Sqrt(hadronicQ2+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    double q3_mod = TMath::Sqrt(hadronicQ2-hadq2_shift+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    q3_shift = q3_mod-q3_cv;



  } else if( name == "Mid_Neutron_Response" ) {

    // Get shift due to  mid neutron response (50 < KE < 150 MeV)
    double recoilError = event->part_response_recoil_mid_neutron_id_err;
    // Do not consider cases when the +1 sigma shift is < 0 (-1)
    recoilError = (recoilError>0)? recoilError : 0;
    recoShifter2Uni->GetShift_ccqe_recoilE( recoil_shift, recoilError, universe+1 );
    double newhadQ2 = this->GetTrueQ2(muonE+hadronicE+recoil_shift,muonE,muonTheta);
    double orighadQ2 = this->GetTrueQ2(muonE+hadronicE,muonE,muonTheta);
    hadq2_shift = newhadQ2-orighadQ2;
    nu_shift = recoil_shift;

    //Shift in ehad modifies Q2 and the preterm.
    double newW,origW;
    recoShifter2Uni->Calc_w(newW,muonE,hadronicE+recoil_shift,muonTheta);
    recoShifter2Uni->Calc_w(origW,muonE,hadronicE,muonTheta);
    W_shift = newW-origW;

    double y_cv = hadronicE/(hadronicE+muonE);
    double y_sys = hadronicE/(hadronicE+recoil_shift+muonE);
    y_shift = y_sys-y_cv;//done in MeV, but result is unitless
    double hadQ2_cv = 0.0;
    recoShifter2Uni->Calc_q2(hadQ2_cv,muonE,hadronicE,muonTheta);
    double x_cv = hadQ2_cv/(2*mass_nucleon_avg*hadronicE);
    double x_sys = (hadQ2_cv+hadq2_shift)/(2*mass_nucleon_avg*(hadronicE+recoil_shift));
    x_shift = x_sys-x_cv;//done in MeV, but result is unitless

    double q3_cv = TMath::Sqrt(hadronicQ2+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    double q3_mod = TMath::Sqrt(hadronicQ2-hadq2_shift+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    q3_shift = q3_mod-q3_cv;


  } else if( name == "High_Neutron_Response" ) {
    
    // Get shift due to high neutron response ( KE > 150 MeV )
    double recoilError = event->part_response_recoil_high_neutron_id_err;
    // Do not consider cases when the +1 sigma shift is < 0 (-1)
    recoilError = (recoilError>0)? recoilError : 0;
    recoShifter2Uni->GetShift_ccqe_recoilE( recoil_shift, recoilError, universe+1 );
    double newhadQ2 = this->GetTrueQ2(muonE+hadronicE+recoil_shift,muonE,muonTheta);
    double orighadQ2 = this->GetTrueQ2(muonE+hadronicE,muonE,muonTheta);
    hadq2_shift = newhadQ2-orighadQ2;
    nu_shift = recoil_shift;

    //Shift in ehad modifies Q2 and the preterm.
    double newW,origW;
    recoShifter2Uni->Calc_w(newW,muonE,hadronicE+recoil_shift,muonTheta);
    recoShifter2Uni->Calc_w(origW,muonE,hadronicE,muonTheta);
    W_shift = newW-origW;

    double y_cv = hadronicE/(hadronicE+muonE);
    double y_sys = hadronicE/(hadronicE+recoil_shift+muonE);
    y_shift = y_sys-y_cv;//done in MeV, but result is unitless
    double hadQ2_cv = 0.0;
    recoShifter2Uni->Calc_q2(hadQ2_cv,muonE,hadronicE,muonTheta);
    double x_cv = hadQ2_cv/(2*mass_nucleon_avg*hadronicE);
    double x_sys = (hadQ2_cv+hadq2_shift)/(2*mass_nucleon_avg*(hadronicE+recoil_shift));
    x_shift = x_sys-x_cv;//done in MeV, but result is unitless

    double q3_cv = TMath::Sqrt(hadronicQ2+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    double q3_mod = TMath::Sqrt(hadronicQ2-hadq2_shift+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    q3_shift = q3_mod-q3_cv;

    
  } else if( name == "Pion_Response" ) {
    
    // Get shift due to a 5% variation of pion response
    double recoilError = event->part_response_recoil_meson_id_err;
    // Do not consider cases when the +1 sigma shift is < 0 (-1)
    recoilError = (recoilError>0)? recoilError : 0;
    recoShifter2Uni->GetShift_ccqe_recoilE( recoil_shift, recoilError, universe+1 );
    double newhadQ2 = this->GetTrueQ2(muonE+hadronicE+recoil_shift,muonE,muonTheta);
    double orighadQ2 = this->GetTrueQ2(muonE+hadronicE,muonE,muonTheta);
    hadq2_shift = newhadQ2-orighadQ2;
    nu_shift = recoil_shift;

    //Shift in ehad modifies Q2 and the preterm.
    double newW,origW;
    recoShifter2Uni->Calc_w(newW,muonE,hadronicE+recoil_shift,muonTheta);
    recoShifter2Uni->Calc_w(origW,muonE,hadronicE,muonTheta);
    W_shift = newW-origW;

    double y_cv = hadronicE/(hadronicE+muonE);
    double y_sys = hadronicE/(hadronicE+recoil_shift+muonE);
    y_shift = y_sys-y_cv;//done in MeV, but result is unitless
    double hadQ2_cv = 0.0;
    recoShifter2Uni->Calc_q2(hadQ2_cv,muonE,hadronicE,muonTheta);
    double x_cv = hadQ2_cv/(2*mass_nucleon_avg*hadronicE);
    double x_sys = (hadQ2_cv+hadq2_shift)/(2*mass_nucleon_avg*(hadronicE+recoil_shift));
    x_shift = x_sys-x_cv;//done in MeV, but result is unitless

    double q3_cv = TMath::Sqrt(hadronicQ2+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    double q3_mod = TMath::Sqrt(hadronicQ2-hadq2_shift+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    q3_shift = q3_mod-q3_cv;


  } else if( name == "Muon_Response" ) {
    
    // Get shift due to a 5% variation of pion response
    double recoilError = event->part_response_recoil_muon_id_err;
    // Do not consider cases when the +1 sigma shift is < 0 (-1)
    recoilError = (recoilError>0)? recoilError : 0;
    recoShifter2Uni->GetShift_ccqe_recoilE( recoil_shift, recoilError, universe+1 );
    double newhadQ2 = this->GetTrueQ2(muonE+hadronicE+recoil_shift,muonE,muonTheta);
    double orighadQ2 = this->GetTrueQ2(muonE+hadronicE,muonE,muonTheta);
    hadq2_shift = newhadQ2-orighadQ2;
    nu_shift = recoil_shift;

    //Shift in ehad modifies Q2 and the preterm.
    double newW,origW;
    recoShifter2Uni->Calc_w(newW,muonE,hadronicE+recoil_shift,muonTheta);
    recoShifter2Uni->Calc_w(origW,muonE,hadronicE,muonTheta);
    W_shift = newW-origW;

    double y_cv = hadronicE/(hadronicE+muonE);
    double y_sys = hadronicE/(hadronicE+recoil_shift+muonE);
    y_shift = y_sys-y_cv;//done in MeV, but result is unitless
    double hadQ2_cv = 0.0;
    recoShifter2Uni->Calc_q2(hadQ2_cv,muonE,hadronicE,muonTheta);
    double x_cv = hadQ2_cv/(2*mass_nucleon_avg*hadronicE);
    double x_sys = (hadQ2_cv+hadq2_shift)/(2*mass_nucleon_avg*(hadronicE+recoil_shift));
    x_shift = x_sys-x_cv;//done in MeV, but result is unitless

    double q3_cv = TMath::Sqrt(hadronicQ2+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    double q3_mod = TMath::Sqrt(hadronicQ2-hadq2_shift+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    q3_shift = q3_mod-q3_cv;

    
  } else if( name == "EM_Response" ) {
    
    // Get shift due to EM response
    double recoilError = event->part_response_recoil_em_id_err;
    // Do not consider cases when the +1 sigma shift is < 0 (-1)
    recoilError = (recoilError>0)? recoilError : 0;
    recoShifter2Uni->GetShift_ccqe_recoilE( recoil_shift, recoilError, universe+1 );
    double newhadQ2 = this->GetTrueQ2(muonE+hadronicE+recoil_shift,muonE,muonTheta);
    double orighadQ2 = this->GetTrueQ2(muonE+hadronicE,muonE,muonTheta);
    hadq2_shift = newhadQ2-orighadQ2;
    nu_shift = recoil_shift;

    //Shift in ehad modifies Q2 and the preterm.
    double newW,origW;
    recoShifter2Uni->Calc_w(newW,muonE,hadronicE+recoil_shift,muonTheta);
    recoShifter2Uni->Calc_w(origW,muonE,hadronicE,muonTheta);
    W_shift = newW-origW;

    double y_cv = hadronicE/(hadronicE+muonE);
    double y_sys = hadronicE/(hadronicE+recoil_shift+muonE);
    y_shift = y_sys-y_cv;//done in MeV, but result is unitless
    double hadQ2_cv = 0.0;
    recoShifter2Uni->Calc_q2(hadQ2_cv,muonE,hadronicE,muonTheta);
    double x_cv = hadQ2_cv/(2*mass_nucleon_avg*hadronicE);
    double x_sys = (hadQ2_cv+hadq2_shift)/(2*mass_nucleon_avg*(hadronicE+recoil_shift));
    x_shift = x_sys-x_cv;//done in MeV, but result is unitless

    double q3_cv = TMath::Sqrt(hadronicQ2+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    double q3_mod = TMath::Sqrt(hadronicQ2-hadq2_shift+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    q3_shift = q3_mod-q3_cv;


  } else if( name == "Other_Response" ) {
    
    // Get shift due to a other particles response
    double recoilError = event->part_response_recoil_other_id_err;
    // Do not consider cases when the +1 sigma shift is < 0 (-1)
    recoilError = (recoilError>0)? recoilError : 0;
    recoShifter2Uni->GetShift_ccqe_recoilE( recoil_shift, recoilError, universe+1 );
    double newhadQ2 = this->GetTrueQ2(muonE+hadronicE+recoil_shift,muonE,muonTheta);
    double orighadQ2 = this->GetTrueQ2(muonE+hadronicE,muonE,muonTheta);
    hadq2_shift = newhadQ2-orighadQ2;
    nu_shift = recoil_shift;

    //Shift in ehad modifies Q2 and the preterm.
    double newW,origW;
    recoShifter2Uni->Calc_w(newW,muonE,hadronicE+recoil_shift,muonTheta);
    recoShifter2Uni->Calc_w(origW,muonE,hadronicE,muonTheta);
    W_shift = newW-origW;

    double y_cv = hadronicE/(hadronicE+muonE);
    double y_sys = hadronicE/(hadronicE+recoil_shift+muonE);
    y_shift = y_sys-y_cv;//done in MeV, but result is unitless
    double hadQ2_cv = 0.0;
    recoShifter2Uni->Calc_q2(hadQ2_cv,muonE,hadronicE,muonTheta);
    double x_cv = hadQ2_cv/(2*mass_nucleon_avg*hadronicE);
    double x_sys = (hadQ2_cv+hadq2_shift)/(2*mass_nucleon_avg*(hadronicE+recoil_shift));
    x_shift = x_sys-x_cv;//done in MeV, but result is unitless

    double q3_cv = TMath::Sqrt(hadronicQ2+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    double q3_mod = TMath::Sqrt(hadronicQ2-hadq2_shift+(hadronicE+recoil_shift)*(hadronicE+recoil_shift));//Mev
    q3_shift = q3_mod-q3_cv;

  }

  else{ 
    return;// if not one of the systematics this code shifts do nothing
  }
    

  //----------------------------------------------------------------------------------------------------
  // Does the "shifted in value" event pass the Non-Vtx Recoil vs Q2 cut? (shifts in MeV^2 and MeV)
  //----------------------------------------------------------------------------------------------------
  bool passRecoilCut = cutter->passCCQESelection( event, sample, primaryProton_scoreShift, secProtons_scoreShifts, muQ2_shift, recoil_shift, GlobalParameters::Get().m_analysisType );


  //-----------------------------------------------
  // Fill recoil lateral shifts (MeV) unless converted
  //-----------------------------------------------
  hadq2_shift/=pow(10,6);
  nu_shift/=pow(10,3);
  W_shift/=pow(10,3);
  q3_shift/=pow(10,3);
  if( passRecoilCut ) { 
    (*recoil_lat_shifts)[name]->at(universe) = istrue ? 0.0 : recoil_shift; 
    (*tmu_lat_shifts)[name]->at(universe) = 0.0; //all muon variables which are not modified by particle response
    (*theta_lat_shifts)[name]->at(universe) = 0.0;
    (*pT_lat_shifts)[name]->at(universe) = 0.0;
    (*pZ_lat_shifts)[name]->at(universe) = 0.0;
    (*q2_lat_shifts)[name]->at(universe) = 0.0;
    (*enu_lat_shifts)[name]->at(universe) = 0.0;
    (*emu_lat_shifts)[name]->at(universe) = 0.0;
    (*etheta_lat_shifts)[name]->at(universe) = 0.0;
    (*ethetacutoff_lat_shifts)[name]->at(universe) = 0.0;
    (*hadq2_lat_shifts)[name]->at(universe) = istrue? 0.0 : hadq2_shift;
    (*nu_lat_shifts)[name]->at(universe) = istrue? 0.0 : nu_shift;
    (*W_lat_shifts)[name]->at(universe) = istrue? 0.0 : W_shift;
    (*q0qe_lat_shifts)[name]->at(universe) = 0.0;
    (*x_lat_shifts)[name]->at(universe) = istrue? 0.0 : x_shift;
    (*y_lat_shifts)[name]->at(universe) = istrue? 0.0 : y_shift;
    (*q3_lat_shifts)[name]->at(universe) = istrue? 0.0 : q3_shift;
    (*thetapn_lat_shifts)[name]->at(universe) = 0.0;
    for( uint i = 0; i<vEndSTKI; i++ ) (stki_lat_shifts[i])[name]->at(universe) = 0.0;
    for( uint i = 0; i<vEndAngular; i++ ) (angular_lat_shifts[i])[name]->at(universe) = 0.0;
  }
  else{
    (*tmu_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*theta_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*pT_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*pZ_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*q2_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*enu_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*recoil_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*emu_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*etheta_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*ethetacutoff_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*hadq2_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*nu_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*W_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*q0qe_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*x_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*y_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*q3_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*thetapn_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;

    for( uint i = 0; i<vEndSTKI; i++ ) (stki_lat_shifts[i])[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    for( uint i = 0; i<vEndAngular; i++ ) (angular_lat_shifts[i])[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
  }

} // End of method fillLatErrorBandShiftsParticleResponse  


void CCQENuUtils::fillLatErrorBandShiftsProtonReconstruction( CCQENuEvent* event, string name, int universe, string sample, bool istrue ) { 

  double primaryProton_scoreShift = 0.0; 
  double *secProtons_scoreShifts = NULL;  
  
  double muQ2_shift    = 0.0; 
  double recoil_shift  = 0.0; 
  double tp_shift = 0.0;
  double ptheta_shift = 0.0;
  double thetapn_shift = 0.0;
  vector<double> transverseShifts(vEndSTKI,0.0);
  vector<double> neutronShifts(vEndAngular,0.0);

  // TO DO !!!!! 
  // What do we do if universe > 1 since this is a void function ? 
  // What to do if +1 sigma shift is <0 ? 



  double mu_px = event->CCQENu_leptonE[0]/1000;
  double mu_py = event->CCQENu_leptonE[1]/1000;
  double mu_pz = event->CCQENu_leptonE[2]/1000;
  double mu_E = event->CCQENu_muon_E/1000;
  // Must have set transverse variables
  TVector3 beam3P = geoUtils->BeamAxisV3(0) ;
  TLorentzVector lepton4P( mu_px, mu_py, mu_pz, mu_E );
  TLorentzVector proton4Pp(0,0,0,0);    

  bool useDegree= true;
  vector<double> transverseCV = geoUtils->GetTransverseVariables(  beam3P ,  lepton4P ,  this->nucleon4P , this->NucMass, this->Eb, useDegree);
  TLorentzVector expected4P = geoUtils->ComputeExpectedNucleon( beam3P, lepton4P, this->isMass, this->fsMass, this->Eb);

  vector<double> neutronCV =  geoUtils->ComputeNeutronAngularVars( beam3P, (TVector3) expected4P.Vect(), (TVector3) this->nucleon4P.Vect(), useDegree );



  if( name == "Bethe_Bloch" ) { 

    // Get shift in proton score from variations in Bethe-Bloch 
    if( universe == 0 ) { 
      primaryProton_scoreShift      = event->CCQENu_proton_score1_BetheBloch_biasUp; 
      secProtons_scoreShifts        = event->CCQENu_sec_protons_score1_BetheBloch_biasUp; 
      proton4Pp = shiftEnergy(this->nucleon4P,event->CCQENu_proton_E_BetheBloch_biasUp/1000.);
      tp_shift = event->CCQENu_proton_E_BetheBloch_biasUp/1000.;//GeV
    } else { 
      primaryProton_scoreShift      = event->CCQENu_proton_score1_BetheBloch_biasDown; 
      secProtons_scoreShifts        = event->CCQENu_sec_protons_score1_BetheBloch_biasDown; 
      proton4Pp = shiftEnergy(this->nucleon4P,event->CCQENu_proton_E_BetheBloch_biasDown/1000.);
      tp_shift = event->CCQENu_proton_E_BetheBloch_biasDown/1000.;//GeV
    }


    vector<double> transverseSys = geoUtils->GetTransverseVariables(  beam3P ,  lepton4P ,  proton4Pp , this->NucMass, this->Eb, useDegree );
    TLorentzVector expected4PSys = geoUtils->ComputeExpectedNucleon( beam3P, lepton4P, this->isMass, this->fsMass, this->Eb);
    vector<double> neutronSys =  geoUtils->ComputeNeutronAngularVars( beam3P, (TVector3) expected4PSys.Vect(), (TVector3) proton4Pp.Vect(), useDegree );
    SubtractArray( transverseCV, transverseSys, transverseShifts );
    SubtractArray( neutronCV, neutronSys, neutronShifts );

    double mass_n = 0.93956536;
    double mass_p = 0.938272013;
    double Q2qe = event->CCQENu_Q2/(1000.0*1000.0);
    double P_proton = event->CCQENu_proton_P_fromdEdx/1000.0;
    double E_proton = event->CCQENu_proton_E_fromdEdx/1000.0;
    double P_proton_mod = proton4Pp.P();
    double E_proton_mod = proton4Pp.E();
    double E_neutron = TMath::Sqrt(transverseCV[1]*transverseCV[1]+mass_n*mass_n);
    double E_neutron_mod = TMath::Sqrt(transverseSys[1]*transverseSys[1]+mass_n*mass_n);//[1] should be pn modified

    double thetapn_cv = (Q2qe+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron)/(-2*P_proton*transverseCV[1]);;
    double thetapn_mod = (Q2qe+muQ2_shift/(1000*1000)+mass_p*mass_p+mass_n*mass_n-2*E_proton_mod*E_neutron_mod)/(-2*P_proton_mod*transverseSys[1]);//[1] should be pn modified
    thetapn_shift = thetapn_mod-thetapn_cv;


  } else if( name == "MEU_Proton" ) { 
    
    // Get shift in proton score from variations in MEU scale  
    if( universe == 0 ) { 
      primaryProton_scoreShift      = event->CCQENu_proton_score1_MEU_biasUp; 
      secProtons_scoreShifts        = event->CCQENu_sec_protons_score1_MEU_biasUp; 
      proton4Pp = shiftEnergy(this->nucleon4P,event->CCQENu_proton_E_MEU_biasUp/1000.);
      tp_shift = event->CCQENu_proton_E_MEU_biasUp/1000.;//GeV
    } else { 
      primaryProton_scoreShift      = event->CCQENu_proton_score1_MEU_biasDown; 
      secProtons_scoreShifts        = event->CCQENu_sec_protons_score1_MEU_biasDown; 
      proton4Pp = shiftEnergy(this->nucleon4P,event->CCQENu_proton_E_MEU_biasDown/1000.);
      tp_shift = event->CCQENu_proton_E_MEU_biasDown/1000.;//GeV
    }    


    vector<double> transverseSys = geoUtils->GetTransverseVariables(  beam3P ,  lepton4P ,  proton4Pp , this->NucMass, this->Eb, useDegree );
    TLorentzVector expected4PSys = geoUtils->ComputeExpectedNucleon( beam3P, lepton4P, this->isMass, this->fsMass, this->Eb);
    vector<double> neutronSys =  geoUtils->ComputeNeutronAngularVars( beam3P, (TVector3) expected4PSys.Vect(), (TVector3) proton4Pp.Vect(), useDegree );
    SubtractArray( transverseCV, transverseSys, transverseShifts );
    SubtractArray( neutronCV, neutronSys, neutronShifts );

    double mass_n = 0.93956536;
    double mass_p = 0.938272013;
    double Q2qe = event->CCQENu_Q2/(1000.0*1000.0);
    double P_proton = event->CCQENu_proton_P_fromdEdx/1000.0;
    double E_proton = event->CCQENu_proton_E_fromdEdx/1000.0;
    double P_proton_mod = proton4Pp.P();
    double E_proton_mod = proton4Pp.E();
    double E_neutron = TMath::Sqrt(transverseCV[1]*transverseCV[1]+mass_n*mass_n);
    double E_neutron_mod = TMath::Sqrt(transverseSys[1]*transverseSys[1]+mass_n*mass_n);//[1] should be pn modified

    double thetapn_cv = (Q2qe+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron)/(-2*P_proton*transverseCV[1]);;
    double thetapn_mod = (Q2qe+muQ2_shift/(1000*1000)+mass_p*mass_p+mass_n*mass_n-2*E_proton_mod*E_neutron_mod)/(-2*P_proton_mod*transverseSys[1]);//[1] should be pn modified
    thetapn_shift = thetapn_mod-thetapn_cv;


  } else if( name == "Mass_Model_Proton" ) { 

    // Get shift in proton score from variations in Mass Model estimates 
    if( universe == 0 ) { 
      primaryProton_scoreShift      = event->CCQENu_proton_score1_Mass_biasUp; 
      secProtons_scoreShifts        = event->CCQENu_sec_protons_score1_Mass_biasUp; 
      proton4Pp = shiftEnergy(this->nucleon4P,event->CCQENu_proton_E_Mass_biasUp/1000.);
      tp_shift = event->CCQENu_proton_E_Mass_biasUp/1000.;//GeV
    } else { 
      primaryProton_scoreShift      = event->CCQENu_proton_score1_Mass_biasDown; 
      secProtons_scoreShifts        = event->CCQENu_sec_protons_score1_Mass_biasDown; 
      proton4Pp = shiftEnergy(this->nucleon4P,event->CCQENu_proton_E_Mass_biasDown/1000.);
      tp_shift = event->CCQENu_proton_E_Mass_biasUp/1000.;//GeV
    }

    vector<double> transverseSys = geoUtils->GetTransverseVariables(  beam3P ,  lepton4P ,  proton4Pp , this->NucMass, this->Eb, useDegree );
    TLorentzVector expected4PSys = geoUtils->ComputeExpectedNucleon( beam3P, lepton4P, this->isMass, this->fsMass, this->Eb);
    vector<double> neutronSys =  geoUtils->ComputeNeutronAngularVars( beam3P, (TVector3) expected4PSys.Vect(), (TVector3) proton4Pp.Vect(), useDegree );
    SubtractArray( transverseCV, transverseSys, transverseShifts );
    SubtractArray( neutronCV, neutronSys, neutronShifts );

    double mass_n = 0.93956536;
    double mass_p = 0.938272013;
    double Q2qe = event->CCQENu_Q2/(1000.0*1000.0);
    double P_proton = event->CCQENu_proton_P_fromdEdx/1000.0;
    double E_proton = event->CCQENu_proton_E_fromdEdx/1000.0;
    double P_proton_mod = proton4Pp.P();
    double E_proton_mod = proton4Pp.E();
    double E_neutron = TMath::Sqrt(transverseCV[1]*transverseCV[1]+mass_n*mass_n);
    double E_neutron_mod = TMath::Sqrt(transverseSys[1]*transverseSys[1]+mass_n*mass_n);//[1] should be pn modified

    double thetapn_cv = (Q2qe+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron)/(-2*P_proton*transverseCV[1]);;
    double thetapn_mod = (Q2qe+muQ2_shift/(1000*1000)+mass_p*mass_p+mass_n*mass_n-2*E_proton_mod*E_neutron_mod)/(-2*P_proton_mod*transverseSys[1]);//[1] should be pn modified
    thetapn_shift = thetapn_mod-thetapn_cv;


  } else if( name == "Birks_Response_Proton" ) { 
    
    // Get shift in proton score from variations in Birk's Response 
    primaryProton_scoreShift        = event->CCQENu_proton_score1_Birks_bias; 
    secProtons_scoreShifts          = event->CCQENu_sec_protons_score1_Birks_bias; 
    proton4Pp = shiftEnergy(this->nucleon4P,event->CCQENu_proton_E_Birks_bias/1000.);
    tp_shift = event->CCQENu_proton_E_Birks_bias/1000.;//GeV

    vector<double> transverseSys = geoUtils->GetTransverseVariables(  beam3P ,  lepton4P ,  proton4Pp , this->NucMass, this->Eb, useDegree );
    TLorentzVector expected4PSys = geoUtils->ComputeExpectedNucleon( beam3P, lepton4P, this->isMass, this->fsMass, this->Eb);
    vector<double> neutronSys =  geoUtils->ComputeNeutronAngularVars( beam3P, (TVector3) expected4PSys.Vect(), (TVector3) proton4Pp.Vect(), useDegree );
    SubtractArray( transverseCV, transverseSys, transverseShifts );
    SubtractArray( neutronCV, neutronSys, neutronShifts );

    double mass_n = 0.93956536;
    double mass_p = 0.938272013;
    double Q2qe = event->CCQENu_Q2/(1000.0*1000.0);
    double P_proton = event->CCQENu_proton_P_fromdEdx/1000.0;
    double E_proton = event->CCQENu_proton_E_fromdEdx/1000.0;
    double P_proton_mod = proton4Pp.P();
    double E_proton_mod = proton4Pp.E();
    double E_neutron = TMath::Sqrt(transverseCV[1]*transverseCV[1]+mass_n*mass_n);
    double E_neutron_mod = TMath::Sqrt(transverseSys[1]*transverseSys[1]+mass_n*mass_n);//[1] should be pn modified

    double thetapn_cv = (Q2qe+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron)/(-2*P_proton*transverseCV[1]);;
    double thetapn_mod = (Q2qe+muQ2_shift/(1000*1000)+mass_p*mass_p+mass_n*mass_n-2*E_proton_mod*E_neutron_mod)/(-2*P_proton_mod*transverseSys[1]);//[1] should be pn modified
    thetapn_shift = thetapn_mod-thetapn_cv;
    
  }
  else if( name == "Proton_Angle"){
    //    double theta_err = 0.4; //Degrees. Based on Tammy 2/0.6*muon_angle unc.
    if(universe==0){
      ptheta_shift = 0.4;//Degrees
      proton4Pp = shiftAngle(this->nucleon4P,0.4*3.14159/180.0);//Do it in radians!!
      vector<double> transverseSys = geoUtils->GetTransverseVariables(  beam3P ,  lepton4P ,  proton4Pp , this->NucMass, this->Eb, useDegree );
      TLorentzVector expected4PSys = geoUtils->ComputeExpectedNucleon( beam3P, lepton4P, this->isMass, this->fsMass, this->Eb);
      vector<double> neutronSys =  geoUtils->ComputeNeutronAngularVars( beam3P, (TVector3) expected4PSys.Vect(), (TVector3) proton4Pp.Vect(), useDegree );
      SubtractArray( transverseCV, transverseSys, transverseShifts );
      SubtractArray( neutronCV, neutronSys, neutronShifts );

      double mass_n = 0.93956536;
      double mass_p = 0.938272013;
      double Q2qe = event->CCQENu_Q2/(1000.0*1000.0);
      double P_proton = event->CCQENu_proton_P_fromdEdx/1000.0;
      double E_proton = event->CCQENu_proton_E_fromdEdx/1000.0;
      double P_proton_mod = proton4Pp.P();
      double E_proton_mod = proton4Pp.E();
      double E_neutron = TMath::Sqrt(transverseCV[1]*transverseCV[1]+mass_n*mass_n);
      double E_neutron_mod = TMath::Sqrt(transverseSys[1]*transverseSys[1]+mass_n*mass_n);//[1] should be pn modified
      
      double thetapn_cv = (Q2qe+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron)/(-2*P_proton*transverseCV[1]);;
      double thetapn_mod = (Q2qe+muQ2_shift/(1000*1000)+mass_p*mass_p+mass_n*mass_n-2*E_proton_mod*E_neutron_mod)/(-2*P_proton_mod*transverseSys[1]);//[1] should be pn modified
      thetapn_shift = thetapn_mod-thetapn_cv;


    }
    else{
      ptheta_shift = -0.4;//Degrees
      proton4Pp = shiftAngle(this->nucleon4P,-0.4*3.14159/180.0);//Do it in radians!!
      vector<double> transverseSys = geoUtils->GetTransverseVariables(  beam3P ,  lepton4P ,  proton4Pp , this->NucMass, this->Eb, useDegree );
      TLorentzVector expected4PSys = geoUtils->ComputeExpectedNucleon( beam3P, lepton4P, this->isMass, this->fsMass, this->Eb);
      vector<double> neutronSys =  geoUtils->ComputeNeutronAngularVars( beam3P, (TVector3) expected4PSys.Vect(), (TVector3) proton4Pp.Vect(), useDegree );
      SubtractArray( transverseCV, transverseSys, transverseShifts );
      SubtractArray( neutronCV, neutronSys, neutronShifts );

      double mass_n = 0.93956536;
      double mass_p = 0.938272013;
      double Q2qe = event->CCQENu_Q2/(1000.0*1000.0);
      double P_proton = event->CCQENu_proton_P_fromdEdx/1000.0;
      double E_proton = event->CCQENu_proton_E_fromdEdx/1000.0;
      double P_proton_mod = proton4Pp.P();
      double E_proton_mod = proton4Pp.E();
      double E_neutron = TMath::Sqrt(transverseCV[1]*transverseCV[1]+mass_n*mass_n);
      double E_neutron_mod = TMath::Sqrt(transverseSys[1]*transverseSys[1]+mass_n*mass_n);//[1] should be pn modified
      
      double thetapn_cv = (Q2qe+mass_p*mass_p+mass_n*mass_n-2*E_proton*E_neutron)/(-2*P_proton*transverseCV[1]);;
      double thetapn_mod = (Q2qe+muQ2_shift/(1000*1000)+mass_p*mass_p+mass_n*mass_n-2*E_proton_mod*E_neutron_mod)/(-2*P_proton_mod*transverseSys[1]);//[1] should be pn modified
      thetapn_shift = thetapn_mod-thetapn_cv;

    }



  }
  else{ 
    return;// if not one of the systematics this code shifts do nothing
  }

  //----------------------------------------------------------------------------------------------------
  // Does the "shifted in value" event pass the Non-Vtx Recoil vs Q2 cut? (shifts in MeV^2 and MeV)
  //----------------------------------------------------------------------------------------------------
  bool passRecoilCut = cutter->passCCQESelection( event, sample, primaryProton_scoreShift, secProtons_scoreShifts, muQ2_shift, recoil_shift, GlobalParameters::Get().m_analysisType );
  
  //-----------------------------------------------------
  // If event does not pass Non-Vtx Recoil vs. Q2 cut 
  //-----------------------------------------------------
  if( passRecoilCut ) { 
    //all muon
    (*tmu_lat_shifts)[name]->at(universe) = 0.0;
    (*theta_lat_shifts)[name]->at(universe) = 0.0;
    (*pT_lat_shifts)[name]->at(universe) = 0.0;
    (*pZ_lat_shifts)[name]->at(universe) = 0.0;
    (*q2_lat_shifts)[name]->at(universe) = 0.0;
    (*enu_lat_shifts)[name]->at(universe) = 0.0;
    (*recoil_lat_shifts)[name]->at(universe) = 0.0;
    (*emu_lat_shifts)[name]->at(universe) = 0.0;
    (*etheta_lat_shifts)[name]->at(universe) = 0.0;
    (*ethetacutoff_lat_shifts)[name]->at(universe) = 0.0;
    (*hadq2_lat_shifts)[name]->at(universe) = 0.0;
    (*nu_lat_shifts)[name]->at(universe) = 0.0;
    (*W_lat_shifts)[name]->at(universe) = 0.0;
    (*q0qe_lat_shifts)[name]->at(universe) = 0.0;
    (*x_lat_shifts)[name]->at(universe) = 0.0;
    (*y_lat_shifts)[name]->at(universe) = 0.0;
    (*thetapn_lat_shifts)[name]->at(universe) = istrue? 0.0:thetapn_shift;

    //Proton
    (*tp_lat_shifts)[name]->at(universe) = istrue? 0.0:tp_shift;
    (*ptheta_lat_shifts)[name]->at(universe) = istrue? 0.0:ptheta_shift;
    for( uint i = 0; i<vEndSTKI; i++ ) (stki_lat_shifts[i])[name]->at(universe) = istrue? 0.0:transverseShifts[i];
    for( uint i = 0; i<vEndAngular; i++ ) (angular_lat_shifts[i])[name]->at(universe) = istrue?0.0:neutronShifts[i];
  }
  else{
    (*tmu_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*theta_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*pT_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*pZ_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*q2_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*enu_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*recoil_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*emu_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*etheta_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*ethetacutoff_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*hadq2_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*nu_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*tp_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*ptheta_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*W_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*q0qe_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*x_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*y_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*thetapn_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;

    for( uint i = 0; i<vEndSTKI; i++ ) (stki_lat_shifts[i])[name]->at(universe) = 0.0;
    for( uint i = 0; i<vEndAngular; i++ ) (angular_lat_shifts[i])[name]->at(universe) = 0.0;
  }

} // End of method fillLatErrorBandShiftsProtonReconstruction 


void CCQENuUtils::fillLatErrorBandShiftsBindingEnergy( CCQENuEvent* event, string name, int universe, string sample, bool istrue ) { 

  double primaryProton_scoreShift = 0.0; 
  double *secProtons_scoreShifts = NULL;  
  
  double muQ2_shift    = 0.0; 
  double recoil_shift  = 0.0; 

  //Is this how we would do it ? Do this and below line with recoShifter ? Hmmm ... not sure  
  getQ2Shift( muQ2_shift, event, name, universe );
  /*
  double bindingE = 0.0; 
  if( event->CCQENu_nuHelicity == 1  ){
    bindingE = 34.;//MeV
  } else if( event->CCQENu_nuHelicity == 2  ){
    bindingE = 30.;//MeV
  } else {
    cout << "Zero binding energy. No reconstructed muon charge?" << endl;
  }
 */
  // get shift due to binding energy  
  double muonP = event->CCQENu_muon_P; // MeV
  double muonTheta = event->CCQENu_muon_theta; //rad
  double bindingE_Err = 5.0; // MeV 

  //if( name == "Binding_Energy" ) { 
  recoShifter->GetShift_ccqe_q2_bindingEnergy( muQ2_shift, muonP, muonTheta, bindingE, bindingE_Err, universe+1 ); 
    //}

  //----------------------------------------------------------------------------------------------------
  // Does the "shifted in value" event pass the Non-Vtx Recoil vs Q2 cut? (shifts in MeV^2)
  //----------------------------------------------------------------------------------------------------
  bool passRecoilCut = cutter->passCCQESelection( event, sample, primaryProton_scoreShift, secProtons_scoreShifts, muQ2_shift, recoil_shift, GlobalParameters::Get().m_analysisType );
  
  // Convert Q2 to GeV^2 
  muQ2_shift /= pow(10,6);

  //-----------------------------------------------
  // Fill Q2 lateral shifts (MeV)
  //-----------------------------------------------
  if( passRecoilCut ) { 
    (*q2_lat_shifts)[name]->at(universe) = istrue ? 0.0 : muQ2_shift; 
  } else {   
    (*tmu_lat_shifts)[name]->at(universe)   = MnvHist::NotPhysicalShiftNumber;
    (*theta_lat_shifts)[name]->at(universe) = MnvHist::NotPhysicalShiftNumber;
    (*pT_lat_shifts)[name]->at(universe)    = MnvHist::NotPhysicalShiftNumber;
    (*pZ_lat_shifts)[name]->at(universe)    = MnvHist::NotPhysicalShiftNumber;
    (*recoil_lat_shifts)[name]->at(universe)    = MnvHist::NotPhysicalShiftNumber;
  }

}  // End of method fillLatErrorBandShiftsBindingEnergy  


void CCQENuUtils::fillLatErrorBandShifts( CCQENuEvent* event, string name, int nUniverse, string sample, bool isTrue ) { 
  //fillLatErrorBandShiftsBindingEnergy( event, name, nUniverse, sample, isTrue ); 

  if( nUniverse < 2 ) { 
    fillLatErrorBandShiftsParticleResponse( event, name, nUniverse, sample, isTrue ); 
    fillLatErrorBandShiftsMuonVar( event, name, nUniverse, sample, isTrue ); 
    fillLatErrorBandShiftsProtonReconstruction( event, name, nUniverse, sample, isTrue ); 

  } 

  //Special method to inject more sigmas into muon energy
  /*  
  if( nUniverse < 10){
    if(name!="Muon_Energy_MINOS"){
      if(nUniverse <2) fillLatErrorBandShiftsMuonVar( event, name, nUniverse, sample, isTrue ); 
    }
    else{
      fillLatErrorBandShiftsMuonVar( event, name, nUniverse, sample, isTrue ); 
    }
  }
  */
  

} // End of method fillLatErrorBandShifts  


void CCQENuUtils::getQ2Shift( double &q2shift, CCQENuEvent *event, string name, int universe ){

  // set binding energy for CCQE-hypothesis Q2
  double bindingE = 0.;
  
  if( event->CCQENu_nuHelicity == 1 ){
    bindingE = 34.;//MeV
  } else if( event->CCQENu_nuHelicity == 2  ){
    bindingE = 30.;//MeV
  } else {
    cout << "Zero binding energy. No reconstructed muon charge?" << endl;
  }

  if( name == "Muon_Energy_MINERvA" ){

    // get shift due to muon momentum 
    double muonP = event->CCQENu_muon_P; // MeV
    double muonTheta = event->CCQENu_muon_theta; //rad
    double muonPErr = event->CCQENu_sys_muon_minerva_energy_shift[1]; // MeV
    recoShifter->GetShift_ccqe_q2_muonP( q2shift, muonP, muonTheta, bindingE, muonPErr, universe+1 );

  }
  else if( name == "Muon_Energy_MINOS" ){

    // get shift due to muon momentum 
    double muonP = event->CCQENu_muon_P; // MeV
    double muonTheta = event->CCQENu_muon_theta; //rad
    double muonPErr_range = event->CCQENu_sys_muon_range_energy_shift[1]; // MeV
    double muonPErr_curve = event->CCQENu_sys_muon_range_energy_shift[1]; // MeV
    double muonPErr = sqrt(muonPErr_range*muonPErr_range+muonPErr_curve*muonPErr_curve);
    recoShifter->GetShift_ccqe_q2_muonP( q2shift, muonP, muonTheta, bindingE, muonPErr, universe+1 );

  } else if( name == "BeamAngleX" ){

    // get shift due to muon angle 
    double muonP = event->CCQENu_muon_P; // MeV
    double muonTheta = event->CCQENu_muon_theta; //rad
    
    //This direct change to polar angle is not desired. Shifts in X and Y components are required  
    //double muonThetaErr = 0.002; //rad
    
    double muonThetaX = event->muon_thetaX; //rad
    double muonThetaY = event->muon_thetaY; //rad
    double muonThetaX_Err = 0.001;  //rad (error on beam angleX correction from Edgar Valencia's DocDB 11550) 
    double muonThetaY_Err = 0; //rad (error on beam angleY correction from Edgar Valencia's DocDB 11550)
   
    recoShifter->GetShift_ccqe_q2_muonThetaXY( q2shift, muonP, muonTheta, bindingE, muonThetaX, muonThetaX_Err, muonThetaY, muonThetaY_Err, universe+1 );
    
  } else if( name == "BeamAngleY" ){

    // get shift due to muon angle 
    double muonP = event->CCQENu_muon_P; // MeV
    double muonTheta = event->CCQENu_muon_theta; //rad
    
    //This direct change to polar angle is not desired. Shifts in X and Y components are required  
    //double muonThetaErr = 0.002; //rad
    
    double muonThetaX = event->muon_thetaX; //rad
    double muonThetaY = event->muon_thetaY; //rad
    double muonThetaX_Err = 0;  //rad (error on beam angleX correction from Edgar Valencia's DocDB 11550) 
    double muonThetaY_Err = 0.0009; //rad (error on beam angleY correction from Edgar Valencia's DocDB 11550)
   
    recoShifter->GetShift_ccqe_q2_muonThetaXY( q2shift, muonP, muonTheta, bindingE, muonThetaX, muonThetaX_Err, muonThetaY, muonThetaY_Err, universe+1 );
    
  } else if( name == "Muon_Energy_Resolution"){


 // Get shift due to muon angle 
    double muonP          = event->CCQENu_muon_P/pow(10,3); // MeV
    double muonTheta      = event->CCQENu_muon_theta; //rad
    double true_muon_px   = event->mc_primFSLepton[0]/pow(10,3);//GeV
    double true_muon_py   = event->mc_primFSLepton[1]/pow(10,3);
    double true_muon_pz   = event->mc_primFSLepton[2]/pow(10,3);
    double true_muon_p    = this->GetTotalMomentum( true_muon_px, true_muon_py, true_muon_pz ); //GeV

    double modP  = 0;
    double perr = 0;
    modP = (muonP-true_muon_p)*1.004+true_muon_p;
    perr = modP-muonP;
    recoShifter->GetShift_ccqe_q2_muonP( q2shift, muonP, muonTheta, bindingE, perr, universe+1 );
  }
}


void CCQENuUtils::getEnuShift( double &enushift, CCQENuEvent *event, string name, int universe, double Eb ){

  // set binding energy for CCQE-hypothesis Q2
  //if( Eb < 0 )
  //{
  //  if( event->CCQENu_nuHelicity == 1 /*neutrino*/ ){
  //    Eb = 34.;//MeV
  //  } else if( event->CCQENu_nuHelicity == 2 /*antineutrino*/ ){
  //    Eb = 30.;//MeV
  //  } else {
  //    cout << "Zero binding energy. No reconstructed muon charge?" << endl;
  //  }
  //}



  if( name == "Muon_Energy_MINERvA" ){

    // get shift due to muon momentum 
    double muonP = event->CCQENu_muon_P; // MeV
    double muonTheta = event->CCQENu_muon_theta; //rad
    double muonPErr = event->CCQENu_sys_muon_minerva_energy_shift[1]; // MeV
    recoShifter->GetShift_ccqe_nuE_muonP( enushift, muonP, muonTheta, Eb, muonPErr, universe+1 );

  } else if( name == "Muon_Energy_MINOS" ){

    // get shift due to muon momentum 
    double muonP = event->CCQENu_muon_P; // MeV
    double muonTheta = event->CCQENu_muon_theta; //rad
    double muonPErr_range = event->CCQENu_sys_muon_range_energy_shift[1]; // MeV
    double muonPErr_curve = event->CCQENu_sys_muon_range_energy_shift[1]; // MeV
    double muonPErr = sqrt(muonPErr_range*muonPErr_range+muonPErr_curve*muonPErr_curve);
    recoShifter->GetShift_ccqe_nuE_muonP( enushift, muonP, muonTheta, Eb, muonPErr, universe+1 );

  } else if( name == "BeamAngleX" ){

    // get shift due to muon angle 
    double muonP = event->CCQENu_muon_P; // MeV
    double muonTheta = event->CCQENu_muon_theta; //rad
    
    //This direct change to polar angle is not desired. Shifts in X and Y components are required  
    double muonTheta_Err = 0.002; //rad
    
    // double muonThetaX = event->muon_thetaX; //rad
    // double muonThetaY = event->muon_thetaY; //rad
    // double muonThetaX_Err = 0.001;  //rad (error on beam angleX correction from Edgar Valencia's DocDB 11550) 
    // double muonThetaY_Err = 0.0009; //rad (error on beam angleY correction from Edgar Valencia's DocDB 11550)
    recoShifter->GetShift_ccqe_nuE_muonTheta( enushift, muonP, muonTheta, Eb, muonTheta_Err, universe+1 );
    
  } else if( name == "BeamAngleY" ){

    // get shift due to muon angle 
    double muonP = event->CCQENu_muon_P; // MeV
    double muonTheta = event->CCQENu_muon_theta; //rad
    
    //This direct change to polar angle is not desired. Shifts in X and Y components are required  
    double muonTheta_Err = 0.002; //rad
    
    // double muonThetaX = event->muon_thetaX; //rad
    // double muonThetaY = event->muon_thetaY; //rad
    // double muonThetaX_Err = 0.001;  //rad (error on beam angleX correction from Edgar Valencia's DocDB 11550) 
    // double muonThetaY_Err = 0.0009; //rad (error on beam angleY correction from Edgar Valencia's DocDB 11550)
    recoShifter->GetShift_ccqe_nuE_muonTheta( enushift, muonP, muonTheta, Eb, muonTheta_Err, universe+1 );
    
  } else if( name == "Muon_Energy_Resolution" ){
 // Get shift due to muon angle 
    double muonP          = event->CCQENu_muon_P/pow(10,3); // MeV
    double muonTheta      = event->CCQENu_muon_theta; //rad
    double true_muon_px   = event->mc_primFSLepton[0]/pow(10,3);//GeV
    double true_muon_py   = event->mc_primFSLepton[1]/pow(10,3);
    double true_muon_pz   = event->mc_primFSLepton[2]/pow(10,3);
    double true_muon_p    = this->GetTotalMomentum( true_muon_px, true_muon_py, true_muon_pz ); //GeV

    double modP  = 0;
    double perr = 0;
    modP = (muonP-true_muon_p)*1.004+true_muon_p;
    perr = modP-muonP;
    recoShifter->GetShift_ccqe_nuE_muonP( enushift, muonP, muonTheta, Eb, perr, universe+1 );

  }
  

}

//============================================================================
// NameHistos
//============================================================================
template<class T>
void CCQENuUtils::nameHistos( T** h,string var_name,string title ){
  //inclusive
  if(GlobalParameters::Get().m_analysisType== kInclusive || GlobalParameters::Get().m_analysisType == k3DInclusive || GlobalParameters::Get().m_analysisType == kIMD){
    for( unsigned int i = 0; i < nHistosInc; i++ ){
      if (h[i] != NULL)
	{
	  h[i]->SetName((var_name+Form("_%s",namesInc[i].c_str())).c_str() );
	  h[i]->SetTitle(title.c_str());
	}
      else
	cout<<Form("CCQENuUtils::nameHistos[Warning]: %s_%s address is NULL",var_name.c_str(), names[i].c_str() ) << endl;
    }
  }//pion
  else if(GlobalParameters::Get().m_analysisType == k2DPion){
    for( unsigned int i = 0; i < nHistosPion; i++ ){
      if (h[i] != NULL)
	{
	  h[i]->SetName((var_name+Form("_%s",namesPion[i].c_str())).c_str() );
	  h[i]->SetTitle(title.c_str());
	}
      else
	cout<<Form("CCQENuUtils::nameHistos[Warning]: %s_%s address is NULL",var_name.c_str(), names[i].c_str() ) << endl;
    }

  }//qelike
  else{
    for( unsigned int i = 0; i < nHistos; i++ ){
      if (h[i] != NULL)
	{
	  h[i]->SetName((var_name+Form("_%s",names[i].c_str())).c_str() );
	  h[i]->SetTitle(title.c_str());
	}
      else
	cout<<Form("CCQENuUtils::nameHistos[Warning]: %s_%s address is NULL",var_name.c_str(), names[i].c_str() ) << endl;
    }
  }
}
template void CCQENuUtils::nameHistos( MnvH1D** h,string var_name,string title );
template void CCQENuUtils::nameHistos( MnvH2D** h,string var_name,string title );

void CCQENuUtils::getResponseObjects(MinervaUnfold::MnvResponse* response, MnvH2D*& h_migration, MnvH2D*& h_reco, MnvH2D*& h_truth)
{
  bool status = false;
  status = response->GetMigrationObjects( h_migration, h_reco, h_truth );
  if (!status){
    if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType !=k2DPion  && GlobalParameters::Get().m_analysisType != kIMD) Error("CCQENuUtils::getResponseObjects", Form("Could not get migration objects for %s histograms", names[kQELike].c_str() ) ); 
    else  Error("CCQENuUtils::getResponseObjects", Form("Could not get migration objects for %s histograms", names[kIncCC].c_str() ) ); 
  }

}

void CCQENuUtils::splitObject(MnvH2D* orig, MnvH2D** histos, bool fullSplit) 
{ 

  if(!fullSplit){
    //loop over vert and transfer
    vector<string> vert_names = orig->GetVertErrorBandNames();
    for(uint i=0;i<vert_names.size();i++){
      histos[i] = new MnvH2D(orig->GetCVHistoWithStatError());
      string name = orig->GetName();
      name+="_vert_";
      name+=vert_names[i];
      histos[i]->SetName(name.c_str());
      cout << "I am transferring " << name << "\t" << endl;
      cout << orig->TransferVertErrorBand(histos[i],vert_names[i],true) << endl;
      //Strip sumw from universes
      cout << "I am working on " << name << "\t" << endl;
      int n_uni = histos[i]->GetVertErrorBand(vert_names[i])->GetNHists();
      cout << name << " has " << n_uni << endl;
      for(int j=0;j<n_uni;j++) histos[i]->GetVertErrorBand(vert_names[i])->GetHist(j)->Sumw2(false);
    }
    
    //loop over lat and transfer
    vector<string> lat_names = orig->GetLatErrorBandNames();
    for(uint i=0;i<lat_names.size();i++){
      histos[i+vert_names.size()] = new MnvH2D(orig->GetCVHistoWithStatError());
      string name = orig->GetName();
      name+="_lat_";
      name+=lat_names[i];
      histos[i+vert_names.size()]->SetName(name.c_str());
      cout << "I am transferring " << name << "\t" << endl;
      cout << orig->TransferLatErrorBand(histos[i+vert_names.size()],lat_names[i],true) << endl;
      cout << "I am working on " << name << endl;
      //Strip sumw from universes
      int n_uni = histos[i+vert_names.size()]->GetLatErrorBand(lat_names[i])->GetNHists();
      cout << name << " has " << n_uni << endl;
      for(int j=0;j<n_uni;j++) histos[i+vert_names.size()]->GetLatErrorBand(lat_names[i])->GetHist(j)->Sumw2(false); 
    }
  }
  else{
    //In this mode every single universe is saved individually.
    vector<string> vert_names = orig->GetVertErrorBandNames();
    vector<string> lat_names = orig->GetLatErrorBandNames();
    int counter = 0;
    //Save the CV histogram!!
    histos[counter] = new MnvH2D(orig->GetCVHistoWithStatError());
    histos[counter]->SetName(orig->GetName());
    counter+=1;
    for(uint i=0;i<vert_names.size();i++){

      MnvVertErrorBand2D *err = orig->GetVertErrorBand(vert_names[i]);
      int n_uni = err->GetNHists();
      for(int j=0;j<n_uni;j++){
	TH2D *uni_hist = err->GetHist(j);
	string name = orig->GetName();
	name+="_vert_";
	name+=vert_names[i];
	name+=Form("_%d",j);
	histos[counter] = new MnvH2D(*uni_hist);
	histos[counter]->SetName(name.c_str());
	histos[counter]->Sumw2(false);
	// vector<TH2D*> simple;
	// simple.push_back(uni_hist);
	// histos[counter]->AddVertErrorBand(vert_names[i],simple);
	counter+=1;
      }//End loop over universes
    }//End loop over vert	

    for(uint i=0;i<lat_names.size();i++){

      MnvLatErrorBand2D *err = orig->GetLatErrorBand(lat_names[i]);
      int n_uni = err->GetNHists();
      for(int j=0;j<n_uni;j++){
	TH2D *uni_hist = err->GetHist(j);
	string name = orig->GetName();
	name+="_lat_";
	name+=lat_names[i];
	name+=Form("_%d",j);
	histos[counter] = new MnvH2D(*uni_hist);
	histos[counter]->SetName(name.c_str());
	histos[counter]->Sumw2(false);
	// vector<TH2D*> simple;
	// simple.push_back(uni_hist);
	// histos[counter]->AddLatErrorBand(vert_names[i],simple);
	counter+=1;
      }//End loop over universes
    }//End loop over vert	


  }
  

}
template < class T >
void CCQENuUtils::combineObject(T* temp, MnvH2D*& target, string prefix, TFile* source_file, bool fullSplit){
  cout << "Start Combining Objects" << endl;
  cout << "prefix\t" << prefix << endl;
  cout << "source_file\t" << source_file << endl;
  cout << "Temp\t" << temp << endl;
  cout << "target\t" << target << endl;
  vector<string> vert_names = temp->GetVertErrorBandNames();
  cout << "Temp verts" << vert_names.size() << endl;
  vector<string> lat_names = temp->GetLatErrorBandNames();
  cout << "Temp latss" << lat_names.size() << endl;
  if(!fullSplit){
    for(uint i=0;i<vert_names.size();i++){
      string name = prefix+"_vert_"+vert_names[i];
      cout << "vert: " << name << endl;
      MnvH2D* src = (MnvH2D*)source_file->Get(name.c_str());
      if(i==0){
	target = new MnvH2D(*src);
	target->SetName(prefix.c_str());
	target->SetTitle(prefix.c_str());
      }
      else src->TransferVertErrorBand(target,vert_names[i],false);
    }
    for(uint i=0;i<lat_names.size();i++){
      string name = prefix+"_lat_"+lat_names[i];
      cout << "lat: " << name << endl;
      MnvH2D* src = (MnvH2D*)source_file->Get(name.c_str());
      src->TransferLatErrorBand(target,lat_names[i],false);
    }
  }
  else{//This block creates vectors of universe histograms
    target = new MnvH2D(*(MnvH2D*)source_file->Get(prefix.c_str()));
    target->SetName(prefix.c_str());
    target->SetTitle(prefix.c_str());
    
    for(uint i=0;i<vert_names.size();i++){
      vector<TH2D*> verthists;
      cout << vert_names[i] << endl;
      //      if(vert_names[i]=="Flux") continue;
      int n_hists = temp->GetVertErrorBand(vert_names[i])->GetNHists();

      for(int j=0;j<n_hists;j++){//Now construct all those histograms and pull them into the vector;
	string name = prefix+"_vert_"+vert_names[i]+Form("_%d",j);
	cout << name << endl;
	MnvH2D *src = (MnvH2D*)source_file->Get(name.c_str());//CV + single universe
	verthists.push_back(new TH2D(src->GetCVHistoWithStatError()));
      }//End loop over universes     
      cout << "DONE with building vector "<<vert_names[i] << "\t" << verthists.size() << " end" << endl;
      target->AddVertErrorBand(vert_names[i],verthists);
      cout << "DONE" << endl;
    }//End loop over verts

    for(uint i=0;i<lat_names.size();i++){
      vector<TH2D*> lathists;
      int n_hists = temp->GetLatErrorBand(lat_names[i])->GetNHists();
      cout << lat_names[i] << endl;
      for(int j=0;j<n_hists;j++){//Now construct all those histograms and pull them into the vector;
	string name = prefix+"_lat_"+lat_names[i]+Form("_%d",j);
	cout << name << endl;
	MnvH2D *src = (MnvH2D*)source_file->Get(name.c_str());//CV + single universe
	cout << src << endl;
	lathists.push_back(new TH2D(src->GetCVHistoWithStatError()));
      }//End loop over universes
      target->AddLatErrorBand(lat_names[i],lathists);
    }//End loop over latss
  }
  
}
template void CCQENuUtils::combineObject(MnvH1D* temp, MnvH2D*& target, string prefix, TFile* source_file, bool fullSplit);
template void CCQENuUtils::combineObject(MnvH2D* temp, MnvH2D*& target, string prefix, TFile* source_file, bool fullSplit);


template < class T >
TVector3 CCQENuUtils::GetTrueRecoilVector( T* event ){

  int n_parts = event->mc_nFSPart;
  
  double glob_px = 0;
  double glob_py = 0;
  double glob_pz = 0;
  double glob_e = 0;

  for(int i=0;i<n_parts;i++){
    int pdg = event->mc_FSPartPDG[i];
    double px = event->mc_FSPartPx[i];
    double py = event->mc_FSPartPy[i];
    double pz = event->mc_FSPartPz[i];
    double energy = event->mc_FSPartE[i];
    TVector3 mom(px,py,pz);
    //    TVector3 unit = mom.Unit();
    if(pdg == 22 || pdg == 111){//Take full energy
      //      TVector3 myE = mom*energy;
      TVector3 myE = mom;
      glob_px+=myE.X()*energy;
      glob_py+=myE.Y()*energy;
      glob_pz+=myE.Z()*energy;
      glob_e+=energy;
    }
    else if(pdg == 211 || pdg == -211){
      energy-=139.570;
      //      TVector3 myE = mom*energy;
      TVector3 myE = mom;
      glob_px+=myE.X()*energy;
      glob_py+=myE.Y()*energy;
      glob_pz+=myE.Z()*energy;
      glob_e+=energy;
    }
    else if(pdg ==2212){
      energy-=938.272;
      //      TVector3 myE = mom*energy;
      TVector3 myE = mom;
      glob_px+=myE.X()*energy;
      glob_py+=myE.Y()*energy;
      glob_pz+=myE.Z()*energy;
      glob_e+=energy;
    }
  }//End loop particles

  if(glob_e!=0){
    TVector3 AvgMom(glob_px/glob_e,glob_py/glob_e,glob_pz/glob_e);
    TVector3 unit = AvgMom.Unit();
    unit*=this->GetEventTrueVisibleEnergy(event,false,0);
    return unit;
  }

  return TVector3(0.0,0.0,0.0);
}
template TVector3 CCQENuUtils::GetTrueRecoilVector( CCQENuEvent *event );
template TVector3 CCQENuUtils::GetTrueRecoilVector( CCQENuTruth *event );

template < class T >
TVector3 CCQENuUtils::GetTrueUnavailableRecoilVector( T* event ){

  int n_parts = event->mc_nFSPart;
  
  double glob_px = 0;
  double glob_py = 0;
  double glob_pz = 0;
  double glob_e = 0;

  for(int i=0;i<n_parts;i++){
    int pdg = event->mc_FSPartPDG[i];
    double px = event->mc_FSPartPx[i];
    double py = event->mc_FSPartPy[i];
    double pz = event->mc_FSPartPz[i];
    double energy = event->mc_FSPartE[i];
    TVector3 mom(px,py,pz);
    if(pdg ==2212){
      energy-=939.565;
      TVector3 myE = mom*energy;
      glob_px+=myE.X()*energy;
      glob_py+=myE.Y()*energy;
      glob_pz+=myE.Z()*energy;
      glob_e+=energy;
    }
    else if( pdg==2112 || pdg == 22 || pdg == -211 || pdg ==211 ||pdg ==111) continue;//Available Recoil
    else if( pdg==13 || pdg == 2000000101) continue; //Muon + "Genie correction"
    else{
      cout << "This shouldn't happen for a QE-like sample: my pdg = " << pdg << endl;
    }
  }//End loop particles

  if(glob_e!=0){
    TVector3 AvgMom(glob_px/glob_e,glob_py/glob_e,glob_pz/glob_e);
    TVector3 unit = AvgMom.Unit();
    unit*=this->GetEventTrueVisibleEnergy(event,false,0);
    return unit;
  }

  return TVector3(0.0,0.0,0.0);
}
template TVector3 CCQENuUtils::GetTrueUnavailableRecoilVector( CCQENuEvent *event );
template TVector3 CCQENuUtils::GetTrueUnavailableRecoilVector( CCQENuTruth *event );

template <class T >
TVector3 CCQENuUtils::GetSummedMomentumVisible(T* event){
  int n_parts = event->mc_nFSPart;
  
  TVector3 summedP(0,0,0);
  for(int i=0;i<n_parts;i++){
    int pdg = event->mc_FSPartPDG[i];
    double px = event->mc_FSPartPx[i];
    double py = event->mc_FSPartPy[i];
    double pz = event->mc_FSPartPz[i];
    //    double energy = event->mc_FSPartE[i];
    TVector3 mom(px,py,pz);
    if(pdg == 22 || pdg == 111){//Take full energy
      summedP +=mom;
    }
    else if(pdg == 211 || pdg == -211){
      summedP+=mom;
    }
    else if(pdg ==2212){
      summedP+=mom;
    }
  }//End loop particles
  return summedP;
}
template TVector3 CCQENuUtils::GetSummedMomentumVisible(CCQENuEvent* event);
template TVector3 CCQENuUtils::GetSummedMomentumVisible(CCQENuTruth* event);

template <class T>
double CCQENuUtils::GetISIPionE(T* event){

  double ret_E = 0;
  for(int i=0; i< event->mc_er_nPart;i++){
    int pdg = event->mc_er_ID[i];
    double E = event->mc_er_E[i];
    int status = event->mc_er_status[i];
    if(status==14){
      if(pdg==-211 || pdg==211 || pdg==111){
	 if(E>ret_E){
	   ret_E=E;
	 }
      }
    }
  }

  return ret_E/1000.0;
}
template double CCQENuUtils::GetISIPionE(CCQENuEvent* event);
template double CCQENuUtils::GetISIPionE(CCQENuTruth* event);


TVector3 CCQENuUtils::GetRecoRecoilVector( CCQENuEvent *event){
  double c_x = event->recoil_centroid_position[0];
  double c_y = event->recoil_centroid_position[1];
  double c_z = event->recoil_centroid_position[2];

  double v_x = event->vtx[0];
  double v_y = event->vtx[1];
  double v_z = event->vtx[2];

  double energy = event->recoil_summed_energy[0];
  
  TVector3 myVector;

  if(c_x>-50000){//Default value if you don't have enough clusters == -999999
    myVector.SetX(c_x-v_x);
    myVector.SetY(c_y-v_y);
    myVector.SetZ(c_z-v_z);
  }
  else{
    myVector.SetX(0);
    myVector.SetY(0);
    myVector.SetZ(0);
  }
  
  TVector3 finalVector = myVector.Unit();
  finalVector*=energy;
  return finalVector;

}

template < class T >
double CCQENuUtils::GetEventTrueVisibleEnergy( T *event, bool UseNeutrons, double fracNeutrons){
  int n_parts = event->mc_nFSPart;
  //  cout << "I'm working on true vis energy with this many particles " << n_parts << endl;
  double Energy = 0.0;
  double mass_pion = 135;
  double mass_proton = 938.27;
  for(int i=0;i<n_parts;i++){
    int pdg = event->mc_FSPartPDG[i];
    //    cout << i <<  "\t" << pdg << endl;
    if(pdg == 22) Energy+=event->mc_FSPartE[i];//total energy
    if(pdg == 211 || pdg == -211) Energy+=event->mc_FSPartE[i]-mass_pion;//kinetic
    if(pdg == 111) Energy+=event->mc_FSPartE[i];//total energy
    if(pdg == 2212) Energy+=event->mc_FSPartE[i]-mass_proton;//kinetic
    if(pdg ==2112 && UseNeutrons) Energy+=event->mc_FSPartE[i]*fracNeutrons;//kinetic*scale
  }
  return Energy;
}
template double CCQENuUtils::GetEventTrueVisibleEnergy(CCQENuEvent *event, bool UseNeutron, double fracNeutrons);
template double CCQENuUtils::GetEventTrueVisibleEnergy(CCQENuTruth *event , bool UseNeutron , double fracNeutrons);


template < class T >
double CCQENuUtils::GetEventTrueSumProtonKineticEnergy( T *event){
  int n_parts = event->mc_nFSPart;
  double Energy = 0.0;
  double mass_proton = 938.27;
  for(int i=0;i<n_parts;i++){
    int pdg = event->mc_FSPartPDG[i];
    if(pdg == 2212) Energy+=event->mc_FSPartE[i]-mass_proton;//kinetic
  }
  return Energy;
}
template double CCQENuUtils::GetEventTrueSumProtonKineticEnergy(CCQENuEvent *event);
template double CCQENuUtils::GetEventTrueSumProtonKineticEnergy(CCQENuTruth *event);

template<class T>
void CCQENuUtils::ModifyVertWeightsToNonCV(T *event){
  for( StrVecMap::iterator it=vert_error_band_wgts->begin(); it!=vert_error_band_wgts->end(); ++it ){
    if(it->first == "Flux") continue;//HighNu flux provides its own correct flux universes
    //else if(it->first == "GENIE_MaCCQE") continue;
    else if(it->first == "GENIE_MaCCQEshape") continue;
    else if(it->first == "GENIE_NormCCQE") continue;
    else if(it->first == "GENIE_NormCCRES") continue;
    else if(it->first == "GENIE_NormDISCC") continue;
    else if(it->first == "Michel_Efficiency") continue;
    else if(it->first == "Proton_TrackEff") continue;
    else if(it->first == "Reweight_Neutron") continue;
    else if(it->first == "Reweight_Pion") continue;
    else if(it->first == "Reweight_Proton") continue;
    else if(it->first == "Target_Mass") continue;

    uint vecsize = (*it->second).size();
    for(uint j=0;j<vecsize;j++){
      double mod = frw->GetSysUniFluxWeightCorrection(event->mc_incomingE/1000.,event->mc_incoming,it->first,j);
      if(m_check_correlation) mod/=(*it->second)[j];
      (*it->second)[j]*=mod;
    }
  }
}
template void CCQENuUtils::ModifyVertWeightsToNonCV(CCQENuTruth *event);
template void CCQENuUtils::ModifyVertWeightsToNonCV(CCQENuEvent *event);

template<class T>
void CCQENuUtils::ModifyLatWeightsToNonCV(T *event){

  for( StrVecMap::iterator it=lat_error_band_wgts->begin(); it!=lat_error_band_wgts->end(); ++it ){
    if(it->first=="Muon_Energy_MINOS") continue;//This particular error band is handled separately
    else if(it->first=="Bethe_Bloch") continue;
    else if(it->first=="Birks_Response_Proton") continue;
    else if(it->first=="Crosstalk") continue;
    // else if(it->first=="EM_Response") continue;
    else if(it->first=="MEU_Proton") continue;
    else if(it->first=="Mass_Model_Proton") continue;
    // else if(it->first=="Other_Response") continue;
    // else if(it->first=="Pion_Response") continue;
    // else if(it->first=="Proton_Response") continue;


    uint vecsize = (*it->second).size();
    for(uint i=0;i<vecsize;i++){

      double mod = frw->GetSysUniFluxWeightCorrection(event->mc_incomingE/1000.,event->mc_incoming,it->first,i);
      if(m_check_correlation) mod/=(*it->second)[i];
      (*it->second)[i]=mod;
    }
  }

}
template void CCQENuUtils::ModifyLatWeightsToNonCV(CCQENuEvent *event);
template void CCQENuUtils::ModifyLatWeightsToNonCV(CCQENuTruth *event);


std::string CCQENuUtils::printArachneLink(const CCQENuEvent *event, bool isData)
{
  std::string arachnelink;

  const int run = isData ? event->ev_run : event->mc_run ;
  const int subrun = isData? event->ev_subrun : event->mc_subrun ;
  const int gate = isData ? event->ev_gate : event->mc_nthEvtInFile+1 ;
  const int slice = event->slice_numbers[0];
  TString filename =  event->GetCurrentFileName();
  filename.ReplaceAll("_Tuple_","_DST_");
  filename.ReplaceAll("/ana/","/dst/");


  if( isData ){
    arachnelink = Form("http://mnvevd1.fnal.gov/Arachne/arachne.html?entry=0&slice=%i&filename=%s&&selection=(ev_run==%i)*(ev_sub_run==%i)*(ev_gate==%i)", slice, filename.Data(), run, subrun, gate);
  }
  else{
    arachnelink = Form("http://mnvevd1.fnal.gov/Arachne/arachne.html?entry=0&slice=%i&filename=%s&&selection=(mc_run==%i)*(mc_subrun==%i)*(mc_spill==%i)", slice, filename.Data(), run, subrun, gate);
  }

  return arachnelink;
}
//Cheryl Style super binning info (table 5.1-->Cheryl Thesis)	 
int CCQENuUtils::GetPTPZFitBinEdges(vector<double> &x_low, vector<double> &x_high,vector<double> &y_low,vector<double> &y_high)	 
{	 
  double xlo[]={1.5, 1.5, 1.5, 1.5, 4.0};	 
  double xhi[]={15., 15., 15., 4.0, 15.};	 
  double ylo[]={0.0, .15, .25, 0.4, 0.4};	 
  double yhi[]={.15, .25, 0.4, 1.5, 1.5};	 
  x_low.insert(x_low.end(), xlo, xlo+ sizeof(xlo)/sizeof(xlo[0]));	 
  x_high.insert(x_high.end(), xhi, xhi + sizeof(xhi)/sizeof(xhi[0]));	 
  y_low.insert(y_low.end(), ylo, ylo + sizeof(ylo)/sizeof(ylo[0]));	 
  y_high.insert(y_high.end(), yhi, yhi + sizeof(yhi)/sizeof(yhi[0])); 	 
  return x_low.size();  	 
}	 

int CCQENuUtils::GetPTPZFitBinEdges_New(vector<double>&x_low,vector<double>&x_high,vector<double>&y_low,vector<double>&y_high)
{
  //x -->pZ bins y -->pT bins
  double xlo[] = {1.5,1.5,1.5,1.5,1.5,1.5,5.0,5.0,5.0,5.0,5.0,5.0,8.0,8.0};
  double xhi[] = {5.0,5.0,5.0,5.0,5.0,5.0,8.0,8.0,8.0,8.0,8.0,8.0,15.0,15.0};
  double ylo[] = {0.0,0.2,0.4,0.65,0.82,1.0,0.0,0.2,0.4,0.65,0.82,1.0,0.0,0.0};
  double yhi[] = {0.2,0.4,0.65,0.82,1.0,1.6,0.2,0.4,0.65,0.82,1.0,1.6,0.5,1.6};
  x_low.insert(x_low.end(), xlo, xlo+ sizeof(xlo)/sizeof(xlo[0]));	 
  x_high.insert(x_high.end(), xhi, xhi + sizeof(xhi)/sizeof(xhi[0]));	 
  y_low.insert(y_low.end(), ylo, ylo + sizeof(ylo)/sizeof(ylo[0]));	 
  y_high.insert(y_high.end(), yhi, yhi + sizeof(yhi)/sizeof(yhi[0])); 	 
  return x_low.size();    

}
int CCQENuUtils::GetPTPZFitBins(double xval,double yval,std::vector<double>x_lo,std::vector<double>x_hi,std::vector<double>y_lo,std::vector<double>y_hi){	 
  int nbins=x_lo.size();	 
  for (int i=0;i<nbins;i++)	 
    {	 
      if ((xval>=x_lo[i]) && (xval< x_hi[i]) && (yval >= y_lo[i]) && (yval < y_hi[i])) return i; //bin matched	 
    }	 
  return -1;	 
}
//Adding this to avoid confusion in binding Energy between neutrino mode and anti neutrino mode....
const double CCQENuUtils::GetBindingEnergy(){

  if(neutrinoMode)return 34.0;
  else{
  return 30.0;
  }
}



//Templated FillHistos

void CCQENuUtils::FillSingleHistoND( MnvH1D *h, double x, double y, double z, double w ){ 
  h->Fill(x,w);
  return ;
};

void CCQENuUtils::FillSingleHistoND( MnvH2D *h, double x, double y, double z, double w ){ 
  h->Fill(x,y,w);
  return ;
}

void CCQENuUtils::FillSingleHistoND( MnvH3D *h, double x, double y, double z, double w ){ 
  h->Fill(x,y,z,w);
  return ;
}

template<class T, class H> 
void CCQENuUtils::fillHistosBaseND( H** h, double var_x, double var_y, double var_z, bool isData, bool isTruth, T* event, double w )
{
  //cout<<"Start fillHistos"<<endl;
  if(isData) 
  {
    if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive){
      FillSingleHistoND( h[kData], var_x, var_y, var_z );
    }
    else{
      FillSingleHistoND( h[kIncData], var_x, var_y, var_z );
    }
    return;
  }

   if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive){

     FillSingleHistoND( h[kMC], var_x, var_y, var_z, w );
     if( !isTruth )
     {
       bool truth_has_michel_electron = event->truth_has_michel_electron;
       bool passTrueCCQELike = cutter->passTrueCCQELike( event );
       bool passTrueCCQE = cutter->passTrueCCQE( event );
       bool passTruePositivePion = cutter->passTruePositivePion( event );
       bool passTrueNegativePion = cutter->passTrueNegativePion( event );
       if( !passTrueCCQELike && passTruePositivePion )
       {
         FillSingleHistoND( h[kQELikeNot_PositivePions], var_x, var_y, var_z, w );
         if( truth_has_michel_electron )
           FillSingleHistoND( h[kQELikeNot_PositivePions_TrueMichel], var_x, var_y, var_z, w );
         else 
           FillSingleHistoND( h[kQELikeNot_PositivePions_TrueMichelNot], var_x, var_y, var_z, w );
        }
      
       if( passTrueCCQELike && (passTruePositivePion || passTrueNegativePion) )
       {
         FillSingleHistoND( h[kQELikeNot_ChargedPions], var_x, var_y, var_z, w );
         if( truth_has_michel_electron )
           FillSingleHistoND( h[kQELikeNot_ChargedPions_TrueMichel], var_x, var_y, var_z, w );
         else 
           FillSingleHistoND( h[kQELikeNot_ChargedPions_TrueMichelNot], var_x, var_y, var_z, w );
       }
     
       if( !passTrueCCQE && passTruePositivePion )
       {
         FillSingleHistoND( h[kQENot_PositivePions], var_x, var_y, var_z, w );
         if( truth_has_michel_electron )
           FillSingleHistoND( h[kQENot_PositivePions_TrueMichel], var_x, var_y, var_z, w );
         else 
           FillSingleHistoND( h[kQENot_PositivePions_TrueMichelNot], var_x, var_y, var_z, w );
       }
     }


     if( cutter->passTrueCCQE( event )  )  
     {
       FillSingleHistoND( h[kQE], var_x, var_y, var_z, w );
       //Fill kQE_H or kQE_OTH
       if(GlobalParameters::Get().m_analysisType == kNeutron )FillSingleHistoND( h[GetTargetZ(event)], var_x, var_y, var_z, w );
     }
     else                                  FillSingleHistoND( h[kQENot], var_x, var_y, var_z, w );
     
     if( cutter->passTrueMEC( event ) )    FillSingleHistoND( h[k2p2h],var_x, var_y, var_z, w );
     if( cutter->passTrueCCRES( event ) )  FillSingleHistoND( h[kRES], var_x, var_y, var_z, w );
     if( cutter->passTrueCCDIS( event ) )  FillSingleHistoND( h[kDIS], var_x, var_y, var_z, w );
     if( !cutter->passTrueCCQE( event ) && !cutter->passTrueCCRES( event ) && !cutter->passTrueCCDIS( event ) && !cutter->passTrueMEC( event ) )
       FillSingleHistoND( h[kOTH], var_x, var_y, var_z, w);
     
     if( cutter->passTrueCCQELike( event ) ) FillSingleHistoND( h[kQELike], var_x, var_y, var_z, w );
     else                                    FillSingleHistoND( h[kQELikeNot], var_x, var_y, var_z, w );
     
     if( cutter->passTrueCCQELike( event ) && cutter->passTrueCCQE( event )  ){
       FillSingleHistoND( h[kQELike_QE], var_x, var_y, var_z, w );
       //Fill kQELike_QE_H or OTH
       if(GlobalParameters::Get().m_analysisType == kNeutron )FillSingleHistoND( h[GetTargetZQELike(event)], var_x, var_y, var_z, w );
       
       if( cutter->passTrueFSProton( event ) ) FillSingleHistoND( h[kQELike_QE_ProtonFSI], var_x, var_y, var_z, w );
       else FillSingleHistoND( h[kQELike_QE_NeutronFSI], var_x, var_y, var_z, w );
     }

     if( cutter->passTrueCCQELike( event ) && cutter->passTrueMEC( event )  )  FillSingleHistoND( h[kQELike_2p2h], var_x, var_y, var_z, w );
     if( cutter->passTrueCCQELike( event ) && cutter->passTrueCCRES( event ) ){
       FillSingleHistoND( h[kQELike_RES], var_x, var_y, var_z, w );
       if( cutter->passTrueFSProton( event ) ) FillSingleHistoND( h[kQELike_RES_ProtonFSI], var_x, var_y, var_z, w );
       else FillSingleHistoND( h[kQELike_RES_NeutronFSI], var_x, var_y, var_z, w );
       if( cutter->passTrueISProton( event ) ) FillSingleHistoND( h[kQELike_RES_ProtonIS], var_x, var_y, var_z, w );
       else FillSingleHistoND( h[kQELike_RES_NeutronIS], var_x, var_y, var_z, w );
     }
     if( cutter->passTrueCCQELike( event ) && cutter->passTrueCCDIS( event ) )  FillSingleHistoND( h[kQELike_DIS], var_x, var_y, var_z, w ); 
     if( cutter->passTrueCCQELike( event ) && (!cutter->passTrueCCQE( event ) && !cutter->passTrueCCRES( event ) && !cutter->passTrueCCDIS( event ) && ! cutter->passTrueMEC( event ) ) )
       FillSingleHistoND( h[kQELike_OTH], var_x, var_y, var_z, w );
     
         if( !cutter->passTrueCCQELike( event ) && cutter->passTrueNegativePion( event ) )  FillSingleHistoND( h[kQELikeNot_NegativePions], var_x, var_y, var_z, w );
     if( !cutter->passTrueCCQELike( event ) && cutter->passTrueNeutralPion( event ) )   FillSingleHistoND( h[kQELikeNot_NeutralPions], var_x, var_y, var_z, w );
     if( !cutter->passTrueCCQELike( event ) && !cutter->passTruePion( event ) )         FillSingleHistoND( h[kQELikeNot_NoPions], var_x, var_y, var_z, w );
     
     if( !cutter->passTrueCCQELike( event ) &&  !cutter->passTruePositivePion( event ) && !cutter->passTrueNegativePion( event ) )
       FillSingleHistoND( h[kQELikeNot_ChargedPionsNot], var_x, var_y, var_z, w );
     
     if( !cutter->passTrueCCQE( event ) && cutter->passTrueNegativePion( event ) )  FillSingleHistoND( h[kQENot_NegativePions], var_x, var_y, var_z, w );
     if( !cutter->passTrueCCQE( event ) && cutter->passTrueNeutralPion( event ) )   FillSingleHistoND( h[kQENot_NeutralPions], var_x, var_y, var_z, w );
     if( !cutter->passTrueCCQE( event ) && !cutter->passTruePion( event ) )         FillSingleHistoND( h[kQENot_NoPions], var_x, var_y, var_z, w );
     
     if( cutter->passTrueCCQELike( event ) && !cutter->passTrueCCQE( event ) )  FillSingleHistoND( h[kQELike_QENot], var_x, var_y, var_z, w );
     if( !cutter->passTrueCCQELike( event ) && cutter->passTrueCCQE( event ) )  FillSingleHistoND( h[kQELikeNot_QE], var_x, var_y, var_z, w );
     if( !cutter->passTrueCCQELike( event ) && !cutter->passTrueCCQE( event ) )  FillSingleHistoND( h[kQELikeNot_QENot], var_x, var_y, var_z, w );
     
     if( !cutter->passTrueCCQELike( event ) && cutter->passTrueSingleChargedPion( event ) )  FillSingleHistoND( h[kQELikeNot_SingleChargedPion], var_x, var_y, var_z, w );
     if( !cutter->passTrueCCQELike( event ) && cutter->passTrueSingleNeutralPion( event ) )  FillSingleHistoND( h[kQELikeNot_SingleNeutralPion], var_x, var_y, var_z, w );
     if( !cutter->passTrueCCQELike( event ) && ( cutter->passTrueSingleChargedPion( event ) || cutter->passTrueSingleNeutralPion( event ) ) )  FillSingleHistoND( h[kQELikeNot_SinglePion], var_x, var_y, var_z, w );
     if( !cutter->passTrueCCQELike( event ) && cutter->passTrueMultiPion( event ) )  FillSingleHistoND( h[kQELikeNot_MultiPion], var_x, var_y, var_z, w );
     if( !cutter->passTrueCCQELike( event ) && !cutter->passTrueSingleChargedPion( event ) && !cutter->passTrueSingleNeutralPion( event ) && !cutter->passTrueMultiPion( event ) )  FillSingleHistoND(h[kQELikeNot_Other], var_x, var_y, w );
     
     if( !cutter->passTrueCCQELike( event ) && cutter->passTrueMEC( event ) )  FillSingleHistoND( h[kQELikeNot_2p2h], var_x, var_y, var_z, w );	 
     if( !cutter->passTrueCCQELike( event ) && cutter->passTrueCCDIS( event ) )  FillSingleHistoND( h[kQELikeNot_DIS], var_x, var_y, var_z, w );	 
     if( !cutter->passTrueCCQELike( event ) && cutter->passTrueCCRES( event ) )  FillSingleHistoND( h[kQELikeNot_RES], var_x, var_y, var_z, w );	 
     if( !cutter->passTrueCCQELike( event ) && cutter->passTrueCoh( event ) )  FillSingleHistoND( h[kQELikeNot_Coh], var_x, var_y, var_z, w );
   }
   else{
     FillSingleHistoND( h[kIncMC], var_x, var_y, var_z, w );
     if( cutter->passTrueCCQE( event )  )  FillSingleHistoND( h[kIncQE], var_x, var_y, var_z, w );
     if( cutter->passTrueMEC( event ) )    FillSingleHistoND( h[kInc2p2h],var_x, var_y, var_z, w );
     if( cutter->passTrueCCRES( event ) )  FillSingleHistoND( h[kIncRES], var_x, var_y, var_z, w );
     if( cutter->passTrueCCDIS( event ) ){
       FillSingleHistoND( h[kIncDIS], var_x, var_y, var_z, w );
       if(cutter->passTrueCCTrueDIS( event ) ) FillSingleHistoND( h[kIncDIS_DIS], var_x, var_y, var_z, w);
       if(cutter->passTrueCCTrueSIS( event ) ) FillSingleHistoND( h[kIncDIS_SIS], var_x, var_y, var_z, w);
     }
     if( !cutter->passTrueCCQE( event ) && !cutter->passTrueCCRES( event ) && !cutter->passTrueCCDIS( event ) && !cutter->passTrueMEC( event ) && cutter->passTrueCC( event) ){
       FillSingleHistoND( h[kIncOth], var_x, var_y, var_z, w);
     }
     if( cutter->passTrueCC( event )){
       FillSingleHistoND( h[kIncCC], var_x, var_y, var_z, w);
     }
     else{
       FillSingleHistoND( h[kIncNC], var_x, var_y, var_z, w);
     }
   }
}




template void CCQENuUtils::fillHistosBaseND( MnvH1D** h, double x, double y, double z, bool isData, bool isTruth, CCQENuEvent* event, double w  );
template void CCQENuUtils::fillHistosBaseND( MnvH1D** h, double x, double y, double z, bool isData, bool isTruth, CCQENuTruth* event, double w  );
template void CCQENuUtils::fillHistosBaseND( MnvH2D** h, double x, double y, double z, bool isData, bool isTruth, CCQENuEvent* event, double w  );
template void CCQENuUtils::fillHistosBaseND( MnvH2D** h, double x, double y, double z, bool isData, bool isTruth, CCQENuTruth* event, double w  );
template void CCQENuUtils::fillHistosBaseND( MnvH3D** h, double x, double y, double z, bool isData, bool isTruth, CCQENuEvent* event, double w  );
template void CCQENuUtils::fillHistosBaseND( MnvH3D** h, double x, double y, double z, bool isData, bool isTruth, CCQENuTruth* event, double w  );
 

void CCQENuUtils::fillHistosByPID( MnvH1D** h, double var, bool isData, CCQENuEvent* event, double w)
{
  if(isData)
  {
    h[pData]->Fill( var );
    return;
  }
  h[pMC]->Fill( var, w );
  if( abs(event->proton_prong_PDG) == 2212) 
    h[pProton]->Fill( var, w );
  else if( abs(event->proton_prong_PDG) == 211)
    h[pPion]->Fill( var, w);
  else{
    h[pOther]->Fill(var, w);
  }
}
void CCQENuUtils::fillHistosByPID( MnvH2D** h, double var_x, double var_y, bool isData, CCQENuEvent* event, double w)
{
  if(isData)
  {
    h[pData]->Fill( var_x, var_y );
    return;
  }
  h[pMC]->Fill( var_x, var_y, w );
  if( abs(event->proton_prong_PDG) == 2212) 
    h[pProton]->Fill( var_x, var_y, w );
  else if( abs(event->proton_prong_PDG) == 211)
    h[pPion]->Fill( var_x, var_y, w);
  else{
    h[pOther]->Fill(var_x, var_y, w);
  }
}

//==============================================================
//  Setup transverse variables
//==============================================================

void CCQENuUtils::setTransverseParticle( TVector3 &nucleon3P, double Eb, bool fsIsProton )
{
  double Enuc = sqrt( nucleon3P.Mag2()+fsMass*fsMass );
  this->nucleon4P = TLorentzVector( nucleon3P.X(),nucleon3P.Y(),nucleon3P.Z(), Enuc );
  this->fsMass = (fsIsProton)?  0.93827231: 0.9395654133;
  this->isMass = (!fsIsProton)? 0.93827231: 0.9395654133;
  this->Eb = Eb;
  this->NucMass = 6*this->fsMass+6*this->isMass-92.163/1E3;
}

XYZTVector CCQENuUtils::convertVec( TLorentzVector v )
{ 
  return XYZTVector( v.X(), v.Y(), v.Z(), v.E() ); 
}
XYZVector CCQENuUtils::convertVec( TVector3 v )
{ 
  return XYZVector( v.X(), v.Y(), v.Z()); 
}
TLorentzVector CCQENuUtils::convertVec( XYZTVector v )
{ 
  return TLorentzVector( v.X(), v.Y(), v.Z(), v.E() ); 
}
TVector3 CCQENuUtils::convertVec( XYZVector v )
{ 
  return TVector3( v.X(), v.Y(), v.Z()); 
}

void CCQENuUtils::SubtractArray( vector<double> &cv, vector<double> &sys, vector<double> &shift )
{
  assert( cv.size() == sys.size() );
  //shift.clear();
  //shift.resize(cv.size(),0);
  for( uint i = 0; i< cv.size(); i++ )
  {
    shift[i]=(sys[i]-cv[i]);
  }
  return;
}


TLorentzVector CCQENuUtils::shiftEnergy( TLorentzVector& vec, double dE )
{
  double e = vec.E();
  double p = vec.P();
  double m = vec.Mag();
  double eprime = e+dE;
  if(eprime <= m ) return TLorentzVector(0,0,0,m);
  
  double pprime = sqrt(eprime*eprime - m*m);
  double mult = pprime/p;
  TLorentzVector ret;
  ret.SetXYZM( vec.X()*mult, vec.Y()*mult, vec.Z()*mult, m );
  return ret;
}

TVector3 CCQENuUtils::shiftAngleX( TVector3& vec, double dA )
{
  TVector3 ret = vec;
  ret.RotateY(dA);
  return ret;
}

TVector3 CCQENuUtils::shiftAngleY( TVector3& vec, double dA )
{
  TVector3 ret = vec;
  ret.RotateX(dA);
  return ret;
}

TLorentzVector CCQENuUtils::shiftAngle( TLorentzVector& vec, double dA)
{
  TLorentzVector ret = vec;
  ret.RotateX(dA);
  return ret;
}

template<class T>
vector<int> CCQENuUtils::getErrorBandTypeVector( T* event )
{
  vector<int>types;
  if(GlobalParameters::Get().m_analysisType!= kInclusive && GlobalParameters::Get().m_analysisType != k3DInclusive && GlobalParameters::Get().m_analysisType != k2DPion  && GlobalParameters::Get().m_analysisType != kIMD){

    types.push_back( kMC );
    if( cutter->passTrueCCQE( event ) ){ 
      types.push_back(kQE);
      if(GlobalParameters::Get().m_analysisType == kNeutron )  types.push_back( GetTargetZ(event) );
    } else {
      types.push_back( kQENot );
    }
    if( cutter->passTrueCCQELike( event ) ){ 
      types.push_back( kQELike );
      if(GlobalParameters::Get().m_analysisType == kNeutron )
      {
        int type = -1;
        if ( cutter->passTrueCCQE( event ) ) type=GetTargetZQELike(event);
        else if( cutter->passTrueCCDIS( event ) )  type = kQELike_DIS;
        else if( cutter->passTrueCCRES( event ) )  type = kQELike_RES;
        else if( cutter->passTrueMEC( event ) )  type = kQELike_2p2h;
        else  type = kQELike_OTH;
        types.push_back( type );
      }
      else{
	int type = -1;
        if ( cutter->passTrueCCQE( event ) ) type=kQELike_QE;
        else if( cutter->passTrueCCDIS( event ) )  type = kQELike_DIS;
        else if( cutter->passTrueCCRES( event ) )  type = kQELike_RES;
        else if( cutter->passTrueMEC( event ) )  type = kQELike_2p2h;
        else  type = kQELike_OTH;
        types.push_back( type );
      }
    } else {
      if(!cutter->passTruePion( event )) types.push_back( kQELikeNot_NoPions );
      if(cutter->passTrueSingleNeutralPion( event )) types.push_back( kQELikeNot_SingleNeutralPion );
      if(cutter->passTrueSingleChargedPion( event )) types.push_back( kQELikeNot_SingleChargedPion );
      if(cutter->passTrueSingleChargedPion( event ) || cutter->passTrueSingleNeutralPion( event ) ) types.push_back( kQELikeNot_SinglePion );
      if(cutter->passTrueMultiPion( event ))  types.push_back( kQELikeNot_MultiPion );
      if(!cutter->passTrueSingleChargedPion( event ) && !cutter->passTrueSingleNeutralPion( event ) && !cutter->passTrueMultiPion( event ) ) types.push_back( kQELikeNot_Other);
      types.push_back( kQELikeNot );
    }
  } //end if(CCQE)
  else if(GlobalParameters::Get().m_analysisType == k2DPion){
    types.push_back(kPionMC);
    if( cutter->passTrueSingleChargedPion( event ) ) types.push_back(kPionSingleChargedPion);
    else if( cutter->passTrueSingleNeutralPion( event ) ) types.push_back(kPionSingleNeutralPion);
    else if( cutter->passTrueMultiPion( event ) ) types.push_back(kPionMultiPion);
    else types.push_back(kPionOth);
  }
  else{
    types.push_back(kIncMC);
    if( cutter->passTrueCCQE( event )  )  types.push_back(kIncQE);
    if( cutter->passTrueMEC( event ) )    types.push_back(kInc2p2h);
    if( cutter->passTrueCCRES( event ) )  types.push_back(kIncRES);
    if( cutter->passTrueCCDIS( event ) ){
      types.push_back(kIncDIS);
      if(cutter->passTrueCCTrueDIS( event ) ) types.push_back(kIncDIS_DIS);
      if(cutter->passTrueCCTrueSIS( event ) ) types.push_back(kIncDIS_SIS);
    }
    if( !cutter->passTrueCCQE( event ) && !cutter->passTrueCCRES( event ) && !cutter->passTrueCCDIS( event ) && !cutter->passTrueMEC( event ) && cutter->passTrueCC( event) ){
      types.push_back(kIncOth);
      if(event->mc_intType==6) types.push_back(kIncIMD);
      else types.push_back(kIncIMDNot);
    }
    if( cutter->passTrueCC( event )){
      types.push_back(kIncCC);
    }
    else{
      types.push_back(kIncNC);
    }
  }

  return types;
}

template vector<int> CCQENuUtils::getErrorBandTypeVector( CCQENuEvent* event );
template vector<int> CCQENuUtils::getErrorBandTypeVector( CCQENuTruth* event );
//==============================================================
// Parse hydrogen histo code
//==============================================================
template<class T>
int CCQENuUtils::GetTargetZBase( T* event )
{
  if ( event->mc_targetZ == 1 ) return kQE_H;
  else return kQE_OTH;
}

template<class T>
int CCQENuUtils::GetTargetZQELikeBase( T* event )
{
  if ( event->mc_targetZ == 1 ) return kQELike_QE_H;
  else return kQELike_QE_OTH;
}


//LE Style
void CCQENuUtils::updatePlaylistNorm(const CCQENuEvent *event)
{
  //Update playlist corrections according to respective run numbers
  //This is currently available for playlists 1, 7, 9 and 13 (LE-FHC) 

  //Will store values for low and high momenta 
  //Lookup using dummy values for minos track momentum 
  const double lowP  = MnvNorm::minosP_minos_trk_eff_threshP / 2.0; 
  const double highP = MnvNorm::minosP_minos_trk_eff_threshP * 2.0; 
  string local_playlist = *myPlaylist;
  if(local_playlist.find("minerva13C")!=std::string::npos) local_playlist="minerva13C";//I call the special eroica 2p2h 13C_2p2h, but needs to be 13C.
  mnvNormalizer->LoadPlaylist( local_playlist );
  c_normWgt_low  = mnvNormalizer->GetCorrection( lowP ); 
  c_normWgt_high = mnvNormalizer->GetCorrection( highP ); 
  c_normWgtErr_low  = mnvNormalizer->GetCorrectionErr( lowP ); 
  c_normWgtErr_high = mnvNormalizer->GetCorrectionErr( highP ); 
}

#endif 
