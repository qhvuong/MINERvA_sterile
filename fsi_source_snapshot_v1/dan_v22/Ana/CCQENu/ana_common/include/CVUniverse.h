#ifndef CVUNIVERSE_H
#define CVUNIVERSE_H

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
#include "include/CCQENuUtils.h"
#include "PlotUtils/weightRPA.h"
#include "PlotUtils/weight_2p2h.h"
#include "PlotUtils/weightZExp.h"
#include "PlotUtils/weightDIS.h"
#include "PlotUtils/weight_fsi.h"
#include "PlotUtils/weightMK.h"
#include "PlotUtils/weightLowQ2Pi.h"
#include "PlotUtils/weight_minervaq2qe.h"
#include "PlotUtils/DefaultCVUniverse.h"
#include "PlotUtils/ChainWrapper.h"
#include <iostream>


using namespace PlotUtils;


namespace CCQENU_ANA{

class CVUniverse : public PlotUtils::DefaultCVUniverse  {
   public:
   
     CVUniverse(PlotUtils::ChainWrapper *chw, double nsigma=0)
     : PlotUtils::DefaultCVUniverse(chw,nsigma)
     {}
     
     
     //Destructor
     virtual ~CVUniverse(){}
     
     
    virtual double GetWeight()const{}
    static constexpr double M_mu    = 105.6583;
    //CLHEP/Units/PhysicalConstants.h
    static constexpr double M_p     = 938.272013;
    static constexpr double M_n     = 939.56536; 
    static constexpr double M_nucleon  = ( 1.5*M_n + M_p ) / 2.5;

    static constexpr int PROTON_PDG = 2212;
    static constexpr int NEUTRON_PDG = 2112;

    //Genie tune variables - default is on!//
    bool   doGenieTuning;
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
    


        //RPA CV modification
    bool doRPA;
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
    //do elastic fsi reweight
    bool doElasticFSIQE;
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
    
    //do the normalization weight......
    bool use_norm_wgt;
  
    virtual std::vector<double> GetLeptonE()const{return GetVecDouble("CCQENu_leptonE");}
    virtual double GetMuonE()const{return 0.0;}
    virtual double GetMuon_Theta()const{return GetDouble("CCQENu_muon_theta");}
    virtual double GetRecoilEnergy()const{return GetDouble("recoil_energy_nonmuon_nonvtx150mm");}
    private:
      // HadronReweight
      MnvHadronReweight *mnvHadronReweight;
      //Flux
      PlotUtils::FluxReweighter *frw;
      //2p2h and rpa classes
      weight_2p2h *weight_cv_2p2h;
      weight_2p2h *weight_nn_2p2h;
      weight_2p2h *weight_np_2p2h;
      weight_2p2h *weight_qe_2p2h;
      weightRPA *weight_cv_and_var_RPA;
      weightZExp *weight_cv_zexp;
      weightDIS *weight_cv_DIS;
      weight_fsi *weight_fsi_ccqenu;
      weightMK *weight_MK;
      weightLowQ2Pi *weight_minerva_lowq2;
      weight_minervaq2qe *weight_minerva_q2qe;
      TH2D *weight_PtRecoil;    
      
      
    public:
       virtual double GetRPAWeight()const {};


       virtual double Get2p2hWeight()const {};

       virtual double GetZExpWeight()const {};

       virtual double GetDISWeight()const {};

       virtual double GetElasticWeight()const {};

       virtual double GetAbsorptionWeight()const {};

       virtual double GetMKWeight()const {};

       virtual double GetMINERvALowQ2()const {};

       virtual double GetRPANievesResonantWeight()const {};

       virtual double GetRPAMINOSResonantWeight()const {};

       virtual double GetMINERVAQ2QEWeight()const {};
       
       virtual double GetNormWeight() const {};
       
       virtual double GetNormWeightErr() const {};
       
       virtual double GetTrueQ0() const {};
       
       virtual double GetTrueQ3() const {};  
       
       virtual std::vector<double>GetIncomingPartVec()const{};
       
       virtual std::vector<double>Getmc_primFSLepton()const{};
            
    private:

       
    };   
}
#endif   
