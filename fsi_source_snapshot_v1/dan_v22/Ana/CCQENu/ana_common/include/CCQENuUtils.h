#ifndef MNV_CCQENUUTILS_h
#define MNV_CCQENUUTILS_h 1

#include "assert.h"

#include "include/CCQENuEvent.h"
#include "include/CCQENuTruth.h" 
#include "include/GlobalIncludes.h"
#include "include/GlobalParameters.h" 
#include "include/CCQENuCuts.h"
#include "include/CCQENuBinning.h"

#include "include/ComputeUtils.h"
#include "include/NeutronBlob.h"
#include "include/NeutronBlob.h"
#include "include/NeutronBlobBinning.h"
#include "include/NeutronBlobCuts.h"

#include "PlotUtils/MnvH1D.h"
#include "PlotUtils/MnvH2D.h"
#include "PlotUtils/MnvH3D.h"
#include "PlotUtils/AnaBinning.h"
#include "PlotUtils/MnvNormalization.h"
#include "PlotUtils/MnvRecoShifter.h"
#include "PlotUtils/HistogramUtils.h"
#include "MinervaUnfold/MnvUnfold.h"
#include "MinervaUnfold/MnvResponse.h"
#include "PlotUtils/MnvFluxConstraint.h" 
#include "PlotUtils/FluxReweighter.h"
#include "PlotUtils/HyperDimLinearizer.h"
#include "PlotUtils/MinosMuonEfficiencyCorrection.h"

#include "PlotUtils/weightRPA.h"
#include "PlotUtils/weight_2p2h.h"
#include "PlotUtils/weightZExp.h"
#include "PlotUtils/weightDIS.h"
#include "PlotUtils/weight_fsi.h"
#include "PlotUtils/weight_fsi_cai.h"
#include "PlotUtils/weightMK.h"
#include "PlotUtils/weightLowQ2Pi.h"
#include "PlotUtils/weight_minervaq2qe.h"
#include "PlotUtils/weightNuclearScreening.h"

using namespace PlotUtils;

// HadronReweight
namespace PlotUtils{
  class MnvHadronReweight;
  class FluxReweighter;
}

namespace CCQENU_ANA{

  class CCQENuUtils {

    typedef std::map<std::string,std::vector<double>*> StrVecMap;
    //! string-MnvND type for persistent map definition  
    //outside event loop
    typedef std::map<std::string, MnvH1D**> StrMnvH1DMap;
    typedef std::map<std::string, MnvH2D**> StrMnvH2DMap;
    typedef std::map<std::string, MnvH3D**> StrMnvH3DMap;
    typedef std::map<std::string, HyperDimLinearizer*> StrHDLMap;
    typedef std::map<std::string, MinervaUnfold::MnvResponse*> StrResponseMap;

    public:
    //! Default Constructor
    CCQENuUtils();

    //! Constructor with parameters
    CCQENuUtils( bool use_mergedFiles );

    CCQENuUtils( bool use_mergedFiles, bool useFluxConstraint );

    //! Default Destructor
    ~CCQENuUtils();

    //! singleton gettor
    static CCQENuUtils& Get();

    public:
    // Some units
    //MinervaUnits::numi_beam_angle_rad
    static constexpr double numi_beam_angle_rad =  -0.05887;

    static constexpr double M_mu    = 105.6583;
    //CLHEP/Units/PhysicalConstants.h
    static constexpr double M_p     = 938.272013;
    static constexpr double M_n     = 939.56536; 
    static constexpr double M_nucleon  = ( 1.5*M_n + M_p ) / 2.5;

    static constexpr int PROTON_PDG = 2212;
    static constexpr int NEUTRON_PDG = 2112;

    //Genie tune variables - default is on!//
    bool   doGenieTuning;
    bool   doFullBubbleConstraint;//modifies the CV due to mares and ccresnorm as well as the uncertainties
    static constexpr double genieMaRes              = 1.12;
    static constexpr double genieMaRes1sig          = 0.2 * 1.12;
    // GENIE central value MvRES from electroproduction data fit
    static constexpr double genieMvRes              = 0.84;
    static constexpr double genieMvRes1sig          = 0.1 * 0.84;
    // Reduced MvRES error from electroproduction data fit
    static constexpr double electroProdMvRes1sig    = 0.03 * 0.84;
    // Pion production parameters and errors from deuterium fit
    static constexpr double deuteriumMaRes          = 0.94;
    static constexpr double deuteriumMaRes1sig      = 0.05;
    static constexpr double deuteriumNonResNorm     = 0.43; //See docdb 11524 and 11567 for central value and error band modification values
    static constexpr double deuteriumNonResNorm1sig = 0.04;
    static constexpr double deuteriumResNorm        = 1.15;
    static constexpr double deuteriumResNorm1sig    = 0.07;

    HyperDimLinearizer *m_hyperDim;
    void SetHyperDim(HyperDimLinearizer *dim);
    HyperDimLinearizer* GetHyperDim();
    std::vector<double> RemapShifts(double cvval_x,std::vector<double> vals,std::vector<double> mypzshift,std::vector<double> myrecoil,HyperDimLinearizer *dim);
    //RPA CV modification
    bool doRPA;
    bool isNX=true;//Determines the offset for the RPA correct 27 or 10 MeV, NX/Eroica.
    //Low recoil modification
    bool do2p2h;
    //RPA method 1 (use Nieves on Resonant)
    bool doRPA_Nieves_Resonant;
    //RPA method 2 (use MINOS parameterization)
    bool doRPA_MINOS_Resonant;
    //z-expansion reweighting
    bool doZExp;
    //nCTEQ15 reweight
    bool doDIS_nCTEQ15;
    //AMU reweight
    bool doDIS_AMU;
    //nCTEQ15nu reweight
    bool doDIS_nCTEQnu;
    //do elastic fsi reweight
    bool doElasticFSIQE;
    //do elastic fsi reweight for non QE events
    bool doElasticFSINotQE;
    //do absorption fsi reweight
    bool doAbsFSIRES;
    //do MK model
    bool doMK;
    //do MINERvA Low Q2 suppression
    bool doMINERVALowQ2;
    //do MINERvA q2qe
    bool doMINERVAQ2QE;
    //do ptrecoil reweight of pion states based on 3D analysis background
    bool doPtRecoilReweight;
    //do qsqkf reweight of carbon CCQE Fermi Gas model into nuwro SF model
    bool doQ2Kf_nuwroSF;
    bool doQ2Kf_nuwroLFG;

    bool doQ0Q3Kf_nuwroSF;
    bool doQ0Q3Kf_nuwroLFG;

    bool doNeutronCVRW;
    bool doNeutronCVRW2;

    bool doNuclearScreen;

    bool doLESim;
    MnvH1D *ME_Flux;
    MnvH1D *LE_Flux;
    double GetLEToMEReweight(double enu);

    bool useGENIE_MaCCQE=false;

    FluxReweighter::EFluxVersion fluxtype;
    bool m_check_correlation = false;
    bool m_runHighNu;
    //Remove Signal errors (genie, rpa, 2p2h);
    static const bool removeSignalError = false;

    //Fit parameters from low recoild
    //2D gaussian so 6 parameters. 3 variations
    double low_recoil_fit_parameters[4][6];
    std::string *myPlaylist; 
    std::string *myAnalysis; 
    std::string *myProcessing;


   
    private:
      // HadronReweight
      MnvHadronReweight *mnvHadronReweight;
      //Flux
      PlotUtils::FluxReweighter *frw;
      PlotUtils::FluxReweighter *frw_leme;
      //2p2h and rpa classes
      weight_2p2h *weight_cv_2p2h;
      weight_2p2h *weight_nn_2p2h;
      weight_2p2h *weight_np_2p2h;
      weight_2p2h *weight_qe_2p2h;
      weightRPA *weight_cv_and_var_RPA;
      weightZExp *weight_cv_zexp;
      weightDIS *weight_cv_DIS;
      weight_fsi *weight_fsi_ccqenu;
      weight_fsi_cai *weight_fsi_ccqenu_cai;
      weightMK *weight_MK;
      weightLowQ2Pi *weight_minerva_lowq2;
      weight_minervaq2qe *weight_minerva_q2qe;
      weightNuclearScreening *weight_nuclearscreening;
      TH2D *weight_PtRecoil;
      TH2D *weight_PtRecoil_signal;
      TH2D *weight_PtRecoil_michel;
      TH2D *weight_PtRecoil_blob;
      TH2D *weight_PtRecoil_micblob;

      TH2D *weight_qsqkf_sf;
      TH2D *weight_qsqkf_lfg;
      TH3D *weight_q0q3kf_sf;
      TH3D *weight_q0q3kf_lfg;

      TH3D *weight_MELECorr;


      TH1D *weight_hybridCut_eff;

      static constexpr double POT_per_MC_file = 1.0e+17;
  
      // Keep a count of the Data and MC pot after the first call
      bool loaded_pot_data;
      bool loaded_pot_mc;
 
      double global_pot_data;
      double global_total_pot_mc;
      double global_used_pot_mc;
 
      //use merged ntuples?
      bool use_merged_files;
      
      //Do we split GENIE?
      bool use_genie_split;

      //How many universes per error band?
      static const int m_nUniverses = 100;
      static const int m_nFluxUniverses = 100;

      //Get cutter object
      CCQENuCuts *cutter;
      
      //Get RecoShifter object
      MnvRecoShifter *recoShifter;
      MnvRecoShifter *recoShifter2Uni;
      
      //Neutrino or Antineutrino 
      int incoming_pdg;
      
      //Correction factors
      MnvNormalizer *mnvNormalizer;
      bool use_norm_wgt;

      //Vertical/Lateral error maps
      StrVecMap *vert_error_band_wgts;
      StrVecMap *lat_error_band_wgts;
      
      //CV Weights
      double wgt_CV;
      double wgt_CV_truth;

      // shift containers 
      StrVecMap *recoil_lat_shifts, *recoil_lat_0_shifts;
      StrVecMap *tmu_lat_shifts, *tmu_lat_0_shifts;
      StrVecMap *theta_lat_shifts, *theta_lat_0_shifts;
      StrVecMap *pT_lat_shifts, *pT_lat_0_shifts;
      StrVecMap *pZ_lat_shifts, *pZ_lat_0_shifts; 
      StrVecMap *q2_lat_shifts, *q2_lat_0_shifts; 
      StrVecMap *enu_lat_shifts,*enu_lat_0_shifts;
      StrVecMap *emu_lat_shifts,*emu_lat_0_shifts;
      StrVecMap *etheta_lat_shifts,*etheta_lat_0_shifts;
      StrVecMap *ethetacutoff_lat_shifts,*ethetacutoff_lat_0_shifts;
      StrVecMap *tp_lat_shifts,*tp_lat_0_shifts;
      StrVecMap *ptheta_lat_shifts,*ptheta_lat_0_shifts;
      StrVecMap *hadq2_lat_shifts,*hadq2_lat_0_shifts;
      StrVecMap *nu_lat_shifts,*nu_lat_0_shifts;
      StrVecMap *W_lat_shifts,*W_lat_0_shifts;
      StrVecMap *q0qe_lat_shifts,*q0qe_lat_0_shifts;
      StrVecMap *x_lat_shifts,*x_lat_0_shifts;
      StrVecMap *y_lat_shifts,*y_lat_0_shifts;
      StrVecMap *q3_lat_shifts,*q3_lat_0_shifts;
      StrVecMap *thetapn_lat_shifts,*thetapn_lat_0_shifts;

      vector<StrVecMap> stki_lat_shifts, stki_lat_0_shifts;
      vector<StrVecMap> angular_lat_shifts, angular_lat_0_shifts;

      map<string, StrVecMap*> lat_shifts_map;
      map<string, StrVecMap*> lat_0_shifts_map;
      vector<string>  lat_shifts_var_names;

      //Normalization weights for different playlists 
      double c_normWgt_low, c_normWgt_high; 
      // ... and the errors on the weights 
      double c_normWgtErr_low, c_normWgtErr_high; 

      //Michel Weights 
      std::vector<double> michel_weights; 

      //Target Mass Weights 
      std::vector<double> target_mass_weights; 

     //Proton Tracking Efficiency Weights 
      std::vector<double> track_eff_weights; 

    public:
      void   getPOT( double& total_pot_data, double& total_pot_mc, bool single_nu_mc = true );
      void   writePOT( TFile *f );
      void setmnvHadronReweightTruthTree(TChain *tree);
      void setmnvHadronReweightDataTree(TChain *tree);
      double getPOTData();
      double getPOTMC( bool single_nu_mc = true );
      double GetPOTWeight();
      void   updatePlaylistNorm(const CCQENuEvent *event);

      FluxReweighter::EFluxVersion getFluxType();
      void setFluxType(FluxReweighter::EFluxVersion myflux);
      void setRunHighNu(bool runhighnu, int fluxType);

      std::string printArachneLink(const CCQENuEvent *event, bool isMC);
  
      TChain* getMCTree( string name="CCQENu", int files_to_read = 0 );
      TChain* getDataTree( string name="CCQENu", int files_to_read = 0, int first_file = 0);

      double GetCVWeight( CCQENuEvent *event , string sample="Signal", bool isTrue=false);      
      double GetCVWeight( CCQENuTruth *truth ); 

      double GetNormWeight( CCQENuEvent *event ); 
      double GetNormWeightErr( CCQENuEvent *event ); 

      double GetHybridCutEff(CCQENuEvent *event, int uni);

      double GetHighestTrueProtonMomentum( CCQENuEvent *event );
      double GetHighestTrueProtonMomentum( CCQENuTruth *truth );
      TVector3 GetHighestTrueProtonMomentumComp( CCQENuEvent *event);
      TVector3 GetHighestTrueProtonMomentumComp( CCQENuTruth *truth);
      template<class T>
	TVector3 GetHighestTrueProtonInTKIWindowComp(T *event);
      template<class T> 
	TLorentzVector GetHighestTruePart4P( T *event, int pdg );

      TVector3 GetRecoPavailable(CCQENuEvent *event, double mass);
      TVector3 GetTruePavailable(CCQENuEvent *event);
      TVector3 GetTruePavailable(CCQENuTruth *event);

      double GetTransverseMomentumWRTBeam( double px, double py, double pz, double bias=0.0 );
      double GetLongitudinalMomentumWRTBeam( double px, double py, double pz, double bias=0.0 );
      double GetThetaXWRTBeam(double px, double py, double pz, double bias=0.0);
      double GetThetaYWRTBeam(double px, double py, double pz, double bias=0.0);

      double GetTotalMomentum( double px, double py, double pz );
      double GetTheta( double px, double py, double pz );
      double GetTrueCCQENeutrinoEnergy(double muonP, double muonTheta, const double bindingE);
      double GetTrueCCQEQ2(double muonP, double muonTheta, const double bindingE);
      
      double GetDeltaPt(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias = 0.0);
      double GetDeltaPl(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias = 0.0);
      double GetDeltaPhiT(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias = 0.0);
      double GetDeltaAlphaT(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias = 0.0);

      double GetMuonProtonSign(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias = 0.0);
      double GetSignedDeltaPhiT(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias = 0.0);
      double GetSignedDeltaAlphaT(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias = 0.0);

      double GetPn(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias = 0.0);
      double GetDeltaPtx(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias = 0.0);
      double GetDeltaPty(double proton_px, double proton_py, double proton_pz, double muon_px, double muon_py, double muon_pz, double bias = 0.0);
      
      
      double GetRPAWeight(CCQENuEvent *event, int variation);
      double GetRPAWeight(CCQENuTruth *event, int variation);

      double Get2p2hWeight(CCQENuEvent *event, int variation);
      double Get2p2hWeight(CCQENuTruth *event, int variation);

      double GetZExpWeight(CCQENuEvent *event, int variation);
      double GetZExpWeight(CCQENuTruth *event, int variation);

      double GetDISWeight(CCQENuEvent *event);
      double GetDISWeight(CCQENuTruth *event);

      double GetElasticWeight(CCQENuEvent *event);
      double GetElasticWeight(CCQENuTruth *event);

      double GetElasticWeightCai(CCQENuEvent *event);
      double GetElasticWeightCai(CCQENuTruth *event);

      double GetAbsorptionWeight(CCQENuEvent *event);
      double GetAbsorptionWeight(CCQENuTruth *event);

      double GetMKWeight(CCQENuEvent *event);
      double GetMKWeight(CCQENuTruth *event);

      double GetMINERvALowQ2(CCQENuEvent *event);
      double GetMINERvALowQ2(CCQENuTruth *event);

      double GetRPANievesResonantWeight(CCQENuEvent *event, int variation);
      double GetRPANievesResonantWeight(CCQENuTruth *event, int variation);

      double GetRPAMINOSResonantWeight(CCQENuEvent *event, int variation);
      double GetRPAMINOSResonantWeight(CCQENuTruth *event, int variation);

      double GetMINERVAQ2QEWeight(CCQENuEvent *event);
      double GetMINERVAQ2QEWeight(CCQENuTruth *event);

      double GetNuclearScreeningWeight(double nu, double Q2);
      double GetNuclearScreeningWeight(CCQENuEvent *event);
      double GetNuclearScreeningWeight(CCQENuTruth *event);

      void SetNeutronReweight();
      double GetNeutronCVRW( CCQENuEvent *event, int mode=0); //0 default mode, 1 reweight low ke neutron only
      double GetNeutronCVRW( CCQENuTruth *event, int mode=0);
      double GetNeutronCVTest( CCQENuEvent *event, int mode=0, double rw = 1, TH1D* weights = NULL);

      double GetTrueQ0(CCQENuEvent *event);
      double GetTrueQ0(CCQENuTruth *event);

      double GetTrueQ3(CCQENuEvent *event);
      double GetTrueQ3(CCQENuTruth *event);

      double GetTrueQ2(CCQENuEvent *event);
      double GetTrueQ2(CCQENuTruth *event);
      double GetTrueQ2(double Enu, double Emu, double muon_theta);

      double GetTrueW(CCQENuEvent *event);
      double GetTrueW(CCQENuTruth *event);
      double GetTrueW(double Enu, double Emu, double m_nucleon, double Q2);

      double GetTruex(CCQENuEvent *event);
      double GetTruex(CCQENuTruth *event);
      double GetTruex(double Q2, double nu);

      double GetTruey(CCQENuEvent *event);
      double GetTruey(CCQENuTruth *event);
      double GetTruey(double enu, double nu);

      


      double GetPtRecoilBkgWeight(CCQENuEvent *event);
      double GetPtRecoilQELikeWeight(CCQENuEvent *event, string sample);


      template<class T> double GetQ2KfWeight( T *event, int model );

      double GetNeutronIntWeight( const CCQENuEvent* event, double dropRate = 0.3, double dropThreshold = 10 /*MeV*/ );
      double GetNeutronIntWeight( const CCQENuTruth* event, double dropRate = 0.3, double dropThreshold = 10 /*MeV*/ );

      //GetCheryl's superbins from Bkg Constraint (Thesis table 5.1)	       
      int GetPTPZFitBinEdges(vector<double> &x_low, vector<double> &x_high,vector<double> &y_low,vector<double> &y_high);	 
      int GetPTPZFitBinEdges_New(vector<double> &x_low, vector<double> &x_high,vector<double> &y_low,vector<double> &y_high);      	 
      int GetPTPZFitBins(double xvar,double yvar,std::vector<double>x_low,std::vector<double>x_hi,std::vector<double>y_low,std::vector<double>y_hi);
      const double GetBindingEnergy();
      void setPlaylist(std::string playlist);
      void setFluxReweighterPlaylist();
      FluxReweighter* getFluxReweighter();
      void setAnalysisType(kAnalysis val);
      void setCorrelatedSystematicsCheck(bool check_correlation);
      MnvH1D* getReweightedFluxHist();
      MnvH1D* getUnweightedFluxHist();
      MnvH1D* getIntegratedFluxReweighted(int nuPDG, MnvH1D* temp_hist,double min_energy,double max_energy, bool use_muon_correlation);
      void CheckAndFixFluxErrorBand(MnvH2D*);
    private:
      void setPOTMC( TChain *mc );
      void setPOTData( TChain *data );
      std::vector< std::string > split_line( std::string line, const char* split_var );

      double GetEventCVWeight(CCQENuTruth *truth){return wgt_CV_truth;};
      double GetEventCVWeight(CCQENuEvent *event){return wgt_CV;};

      void ApplyRecoSys(CCQENuTruth *truth,double wgt,Long64_t entry_number);
      void ApplyRecoSys(CCQENuEvent *event,double wgt,Long64_t entry_number);


    public:
    //==============================================================
    // BookHistos (to be used int make_hists macros)
    //==============================================================
      void bookHistos( MnvH1D** h, string var_name, string title, int nbins, double min, double max );
      void bookHistos( MnvH1D** h, string var_name, string title, axis_binning xbins );
      void bookHistosByPID( MnvH1D** h, string var_name, string title, int nbins, double min, double max );
      void bookHistosByPID( MnvH1D** h, string var_name, string title, axis_binning xbins );
      void bookHistos( MnvH2D** h,string var_name,string title,axis_binning xbins, axis_binning ybins );
      void bookHistos( MnvH2D** h,string var_name,string title,int xnbins,double xmin,double xmax, int ynbins, double ymin, double ymax );
      void bookHistosByPID( MnvH2D** h,string var_name,string title,axis_binning xbins, axis_binning ybins );
      void bookHistosByPID( MnvH2D** h,string var_name,string title,int xnbins,double xmin,double xmax, int ynbins, double ymin, double ymax );
      void bookHistos( MnvH3D** h,string var_name,string title, axis_binning xbins, axis_binning ybins, axis_binning zbins );
      void bookHistos( MnvH3D** h,string var_name,string title,int xnbins,double xmin,double xmax, int ynbins, double ymin, double ymax, int znbins, double zmin, double zmax );
      void bookDataHisto( MnvH2D** h,string var_name,string title,axis_binning xbins, axis_binning ybins );
      void bookHistos( TFile* file, TH1D** h, string var_name );
      void bookHistos( TFile* file, TH2D** h, string var_name );
      void bookHistos( TFile* file, MnvH1D** h, string var_name );
      void bookHistos( TFile* file, MnvH2D** h, string var_name );
      
      //Response object functions
      void addVertErrorBands( MinervaUnfold::MnvResponse* response );
      void addLatErrorBands( MinervaUnfold::MnvResponse* response );
      void setupResponse( MinervaUnfold::MnvResponse*& response, string var_name, string title, axis_binning x_reco, axis_binning y_reco, axis_binning x_truth, axis_binning y_truth );
      void fillResponse( MinervaUnfold::MnvResponse* response, double var_x, double var_y, double var_xt, double var_yt, CCQENuEvent* event, double w );
      void fillVertErrorBands( MinervaUnfold::MnvResponse* response, double cvval_x, double cvval_y, double cvval_xtrue, double cvval_ytrue,  CCQENuEvent* event );
      void fillVertErrorBands( MinervaUnfold::MnvResponse* response, double cvval_x, double cvval_xtrue, CCQENuEvent* event );

      void fillLatErrorBands( MinervaUnfold::MnvResponse* response, string var_x, string var_y, double cvval_x, double cvval_y, double cvval_xtrue, double cvval_ytrue, CCQENuEvent* event, bool passcv = true ); 
      void fillLatErrorBands( MinervaUnfold::MnvResponse* response, string var_x, string var_y, double cvval_x, double cvval_y, double cvval_xtrue, double cvval_ytrue, CCQENuEvent* event, std::vector<double> vals, bool passcv = true ); 
      void fillLatErrorBands( MinervaUnfold::MnvResponse* response, string var_x, string var_y, double cvval_x, double cvval_y, double cvval_xtrue, double cvval_ytrue, bool passcv = true ); 
      void getResponseObjects(MinervaUnfold::MnvResponse* response, MnvH2D*& h_migration, MnvH2D*& h_reco, MnvH2D*& h_truth);
      void splitObject(MnvH2D* orig, MnvH2D** histos, bool fullSplit=false);
      template<class T> void combineObject(T* temp, MnvH2D*& target, string prefix, TFile* source_file, bool fullSplit=false);  

      template<class T> TVector3 GetTrueRecoilVector( T *event );
      template<class T> TVector3 GetTrueUnavailableRecoilVector( T *event );
      template<class T> TVector3 GetSummedMomentumVisible( T *event );
      template<class T> double GetISIPionE(T *event );
      TVector3 GetRecoRecoilVector(CCQENuEvent *event);


      template<class T > double GetEventTrueVisibleEnergy( T *event, bool UseNeutrons, double fracNeutrons);
      template<class T > double GetEventTrueSumProtonKineticEnergy( T *event);

      
      template<class T> void ModifyVertWeightsToNonCV(T* event);
      template<class T> void ModifyLatWeightsToNonCV(T* event);

    //==============================================================
    // Fill Histos
    //==============================================================

      void fillHistos( MnvH1D** h, double var ); //fill data
      void fillHistos( MnvH2D** h, double var_x, double var_y ); //fill data
      void fillHistos( MnvH3D** h, double var_x, double var_y, double var_z ); //fill data

      template<class T > void fillHistos(MnvH1D** h, double var, T* event, double w);
      template<class T > void fillHistos(MnvH2D** h, double var_x, double var_y, T* event, double w);
      template<class T > void fillHistos(MnvH3D** h, double var_x, double var_y, double var_z, T* event, double w);

      
      template<class T, class H > void fillQELikeHist(H** h, double var_x, double var_y, double var_z, T* event, double w=1.0);
      template<class T, class H > void fillPionHist(H** h, double var_x, double var_y, double var_z, T* event, double w=1.0);
      template<class T, class H > void fillInclusiveHist(H** h, double var_x, double var_y, double var_z, T* event, double w=1.0);

      template<class T, class H > void fillBlobHist(H** h, double var_x, double var_y, double var_z, T* event, double w=1.0);
      
      void fillHistosByPID( MnvH1D** h, double var ); //fill data
      void fillHistosByPID( MnvH1D** h, double var, CCQENuEvent* event, double w = 1.0 );
      void fillHistosByPID( MnvH2D** h, double var_x, double var_y ); //fill data
      void fillHistosByPID( MnvH2D** h, double var_x, double var_y, CCQENuEvent* event, double w = 1.0 );

      template<class T > void nameHistos( T** h,string var_name,string title );



    //=============================================================
    // Templated Fill Histos
    //=============================================================
      // MnvHiD containers
      // -----------------------> this saves pointers of the histogram, 
      // which can be passed to an external for-loop function
      StrMnvH1DMap histos1D;
      StrMnvH2DMap histos2D;
      StrMnvH3DMap histos3D;
      StrHDLMap HDLMap;
      StrResponseMap ResponseMap;

      //===========================================================
      //Further thoughts on templating:
      // create a generic Fill( MnvHiD *h, x, y, z, w ,NDim =1,2,3)
      // to make one templated function instead of 3.... private?
      //===========================================================

      //======================================================
      //Version 3: I like this better because 1 function rule them all 
      //======================================================
    public:
      void FillSingleHistoND( MnvH1D *h, double x, double y, double z, double w=1 );
      void FillSingleHistoND( MnvH2D *h, double x, double y, double z, double w=1 );
      void FillSingleHistoND( MnvH3D *h, double x, double y, double z, double w=1 );

      //-----------> ONE RING 
      template<class T, class H> 
        void fillHistosBaseND( H** h, double x, double y, double z, bool isData, bool isTruth, T* event=0, double w = 1.0 );
     //-----------> to rule them all, and in the darkness bind them 



    public:
      //--- implementation with current parameters
      void fillHistosV3( MnvH1D** h, double x ){ CCQENuEvent* evt = 0; fillHistosBaseND( h, x, 0., 0., true, false, evt, 1 ); };
      void fillHistosV3( MnvH1D** h, double x, CCQENuEvent* event=0, double w = 1.0 ){ fillHistosBaseND( h, x, 0., 0., false, false, event, w ); fillBlobHist(h,x,0,0,event,w); };
      void fillHistosV3( MnvH1D** h, double x, CCQENuTruth* event=0, double w = 1.0 ){ fillHistosBaseND( h, x, 0., 0., false, true, event, w ); };
     
      void fillHistosV3( MnvH2D** h, double x, double y ){ CCQENuEvent* evt = 0;fillHistosBaseND( h, x, y, 0., true, false, evt, 1 ); };
      void fillHistosV3( MnvH2D** h, double x, double y, CCQENuEvent* event=0, double w = 1.0 ){ fillHistosBaseND( h, x, y, 0., false, false, event, w ); fillBlobHist(h,x,y,0,event,w); };
      void fillHistosV3( MnvH2D** h, double x, double y, CCQENuTruth* event=0, double w = 1.0 ){ fillHistosBaseND( h, x, y, 0., false, true, event, w ); };
      
      void fillHistosV3( MnvH3D** h, double x, double y, double z ){ CCQENuEvent* evt = 0;fillHistosBaseND( h, x, y, 0., true, false, evt, 1); };
      void fillHistosV3( MnvH3D** h, double x, double y, double z, CCQENuEvent* event=0, double w = 1.0 ){ fillHistosBaseND( h, x, y, z, false, false, event, w ); fillBlobHist(h,x,y,z,event,w);};
      void fillHistosV3( MnvH3D** h, double x, double y, double z, CCQENuTruth* event=0, double w = 1.0 ){ fillHistosBaseND( h, x, y, z, false, true, event, w ); };

      //--- implementation with same parameters for Data, MC and Truth, useful for implementing a single for loop function on all 3 class types. 
 
      void fillHistosV3( MnvH1D** h, double x, bool isData, CCQENuEvent* event=0, double w = 1.0 ){ fillHistosBaseND( h, x, 0, 0, isData, false, event, w ); fillBlobHist(h,x,0,0,event,w); };
      void fillHistosV3( MnvH1D** h, double x, bool isData, CCQENuTruth* event=0, double w = 1.0 ){ fillHistosBaseND( h, x, 0, 0, false, true, event, w ); };
      void fillHistosV3( MnvH2D** h, double x, double y, bool isData, CCQENuEvent* event=0, double w = 1.0 ){ fillHistosBaseND( h, x, y, 0, isData, false, event, w ); fillBlobHist(h,x,y,0,event,w); };
      void fillHistosV3( MnvH2D** h, double x, double y, bool isData, CCQENuTruth* event=0, double w = 1.0 ){ fillHistosBaseND( h, x, y, 0, false, true, event, w ); };
      void fillHistosV3( MnvH3D** h, double x, double y, double z, bool isData, CCQENuEvent* event=0, double w = 1.0 ){ fillHistosBaseND( h, x, y, z, isData, false, event, w ); fillBlobHist(h,x,y,z,event,w); };
      void fillHistosV3( MnvH3D** h, double x, double y, double z, bool isData, CCQENuTruth* event=0, double w = 1.0 ){ fillHistosBaseND( h, x, y, z, false, true, event, w ); };

      void fillHistosByPID( MnvH1D** h, double var, bool isData , CCQENuEvent* event=0, double w=1);
      void fillHistosByPID( MnvH2D** h, double var_x, double var_y, bool isData, CCQENuEvent* event=0, double w=1);
      
      //=====================================================
      // parse histo codes
      //=====================================================
    private:
      template<class T> int GetTargetZBase( T* event );
      template<class T> int GetTargetZQELikeBase( T* event );
    public:
      int GetTargetZ( CCQENuEvent* event ){ return GetTargetZBase( event );};
      int GetTargetZ( CCQENuTruth* event ){ return GetTargetZBase( event );};
      int GetTargetZQELike( CCQENuEvent* event ){ return GetTargetZQELikeBase( event );};
      int GetTargetZQELike( CCQENuTruth* event ){ return GetTargetZQELikeBase( event );};

      bool m_debug;

    //==============================================================
    // Create and Get Error Band functions
    //==============================================================
    public:
      std::vector<string> GetGenieKnobNames(); 
      void createVertErrorBandWgts();
      void createLatErrorBandWgts();
      StrVecMap* GetVertErrorBandWgts(){ return vert_error_band_wgts; };
      StrVecMap* GetLatErrorBandWgts(){ return lat_error_band_wgts; };

    //==============================================================
    // Add error bands
    //==============================================================
    private:
      
      template<class T> void addVertErrorBands( T* h );
      template<class T> void addLatErrorBands( T* h );

      template<class T> void addQELikeVertErrorBands( T** h);
      template<class T> void addPionVertErrorBands( T** h);
      template<class T> void addInclusiveVertErrorBands( T** h);
      template<class T> void addNeutronVertErrorBands( T** h);

      template<class T> void addQELikeLatErrorBands( T** h);
      template<class T> void addPionLatErrorBands( T** h);
      template<class T> void addInclusiveLatErrorBands( T** h);
      template<class T> void addNeutronLatErrorBands( T** h);
      
    public:
      template<class T> void addVertErrorBands( T** h );
      template<class T> void addLatErrorBands( T** h );

    //==============================================================
    // Fill error bands 
    //==============================================================
    public:
      void fillVertErrorBands( MnvH1D** h, double cvval, CCQENuTruth* event );
      void fillVertErrorBands( MnvH1D** h, double cvval, CCQENuEvent* event );
      void fillLatErrorBands( MnvH1D** h, string var, double cvval, CCQENuEvent* event, bool passcv = true, bool doShift = true );
      void fillVertErrorBands( MnvH2D** h, double cvval_x, double cvval_y, CCQENuTruth* event );
      void fillVertErrorBands( MnvH2D** h, double cvval_x, double cvval_y, CCQENuEvent* event );
      void fillLatErrorBands( MnvH2D** h, string var_x, string var_y, double cvval_x, double cvval_y, CCQENuEvent* event, bool passcv = true, bool doShift = true );
      void fillLatErrorBands( MnvH2D** h, string var_x, string var_y, double cvval_x, double cvval_y, CCQENuEvent* event, std::vector<double> vals, bool passcv = true, bool doShift = true );

      void fillLatErrorBands( MnvH2D** h, string var_x, string var_y, string var_z, double cvval_x, double cvval_y, double cvval_z,CCQENuEvent*event, HyperDimLinearizer*hdl, bool passcv = true, bool doShift = true );

      void fillLatErrorBandsMigration1D( MnvH2D** h, string var, double reco_x, double truth_x, CCQENuEvent* event, bool passcv = true, bool doShift = true );

      void setTransverseParticle( TVector3 &nucleon3P, double Eb, bool fsIsProton = true );
      void setNucMass( double mass ){ this->NucMass = mass; };
      double getNucMass( ){ return this->NucMass; };

    private:
      //void fillVertErrorBands( MnvH1D* h, double cvval, double wgt_CV_NA49 );
      void fillVertErrorBands( MnvH1D* h, double cvval, CCQENuEvent *event );
      void fillVertErrorBands( MnvH1D* h, double cvval, CCQENuTruth *event );
      void fillLatErrorBands( MnvH1D* h, string error_band_name, double cvval, bool passcv = true, bool doShift = true );
      //void fillVertErrorBands( MnvH2D* h, double cvval_x, double cvval_y, double wgt_CV_NA49 );
      void fillVertErrorBands( MnvH2D* h, double cvval_x, double cvval_y, CCQENuEvent *event );
      void fillVertErrorBands( MnvH2D* h, double cvval_x, double cvval_y, CCQENuTruth *event );
      void fillLatErrorBands( MnvH2D* h, string var_x, string var_y, double cvval_x, double cvval_y,std::vector<double> vals, bool passcv = true, bool doShift = true );
      void fillLatErrorBands( MnvH2D* h, string var_x, string var_y, double cvval_x, double cvval_y, bool passcv = true, bool doShift = true );

      void fillLatErrorBands( MnvH2D* h, string var_x, string var_y, string var_z, double cvval_x, double cvval_y, double cvval_z, HyperDimLinearizer*hdl, bool passcv = true, bool doShift = true );

      void fillLatErrorBandsMigration1D( MnvH2D* h, string var, double reco_x, double truth_x, bool passcv = true, bool doShift = true );

      //Functions to get the weights of each universe
      template<class T> void fillVertErrorBandWgts(const T* event);
      /* void fillVertErrorBandWgts( const CCQENuTruth* event ); */
      /* void fillVertErrorBandWgts( const CCQENuEvent* event ); */
      // HadronReweight
      //void fillHadronReweightVertErrorBandWgts( int entry_number, bool usetruth = false, double wgt=1);
      void fillHadronReweightVertErrorBandWgts( Long64_t entry_number, bool usetruth = false, double wgt=1 );
      void fillLatErrorBandWgts( CCQENuEvent* event, string sample = "Signal", bool istrue = false );
      void fillLatErrorBandShifts( CCQENuEvent* event, string name, int universe, string sample, bool istrue );
      void getQ2Shift( double &q2shift, CCQENuEvent *event, string name, int universe );
      void getEnuShift( double &enushift, CCQENuEvent *event, string name, int universe, double Eb=0 );
      
      void fillLatErrorBandShiftsMuonVar( CCQENuEvent* event, string name, int universe, string sample, bool istrue ); 
      void fillLatErrorBandShiftsParticleResponse( CCQENuEvent* event, string name, int universe, string sample, bool istrue ); 
      void fillLatErrorBandShiftsProtonReconstruction( CCQENuEvent* event, string name, int universe, string sample, bool istrue ); 
      void fillLatErrorBandShiftsBindingEnergy( CCQENuEvent* event, string name, int universe, string sample, bool istrue );  

      TLorentzVector nucleon4P;
      double isMass, fsMass, Eb, NucMass;
      XYZTVector convertVec( TLorentzVector v );
      XYZVector convertVec( TVector3 v );
      TLorentzVector convertVec( XYZTVector v );
      TVector3 convertVec( XYZVector v );

      void SubtractArray( vector<double> &cv, vector<double> &sys, vector<double> &shift );
      TLorentzVector shiftEnergy( TLorentzVector& vec, double dE );
      TVector3 shiftAngleX( TVector3& vec, double dA );
      TVector3 shiftAngleY( TVector3& vec, double dA );
      TLorentzVector shiftAngle( TLorentzVector& vec, double dA );

    public: 
      void loadFluxConstraint(); 

      //The input pointer is passed by reference for the function to replace the input histogram, hence the "&" 
      template<class MnvHistoType, class MnvVertErrbandType> 
      void applyFluxConstraint( MnvHistoType*& histo ); 

    private: 
      MnvHistoConstrainer* m_fluxConstrainer; 
      GeoUtils* geoUtils;

      template<class T>
      vector<int> getErrorBandTypeVector( T* event );//Return vector of kTypes to be filled.
  };
}
#endif
