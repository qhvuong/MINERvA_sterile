#ifndef CVUNIVERSE_H
#define CVUNIVERSE_H


#include "include/CVUniverse.h"
#include "include/playlists/playlist_minerva.h"
#include "PlotUtils/MnvHadronReweight.h" 
#include "PlotUtils/FluxReweighter.h"
#include "PlotUtils/HyperDimLinearizer.h"
#include "PlotUtils/MinosMuonEfficiencyCorrection.h"
#include "PlotUtils/MinosMuonPlusEfficiencyCorrection.h"



using namespace CCQENU_ANA;
//again the constructor.....
CVUniverse::CVUniverse(PlotUtils::ChainWrapper *chw,double nsigma)
{
  use_norm_wgt = true;
  doGenieTuning = getenv("DOPIONTUNE")!=NULL? true:false; // This just means you do it, go look at .cxx for which of the parameters below are used!!
  doRPA = getenv("DOCCQERPA")!=NULL? true:false;
  do2p2h = getenv("DO2P2HTUNE")!=NULL? true:false;
  doRPA_Nieves_Resonant = getenv("DORPARESNIEVES")!=NULL? true:false;
  doRPA_MINOS_Resonant = getenv("DORPARESMINOS")!=NULL? true:false;
  doZExp = getenv("DOZEXP")!=NULL? true:false;
  doDIS_nCTEQ15 = getenv("DONCTEQ")!=NULL?true:false;
  doDIS_AMU = getenv("AMU")!=NULL?true:false;
  doElasticFSIQE = getenv("DOELASTICFSIQE")!=NULL? true:false;
  doAbsFSIRES = getenv("DOABSFSIRES")!=NULL? true:false;
  doMK = getenv("DOMINOOPION")!=NULL? true:false;
  doMINERVALowQ2 = getenv("DOMINERVALOWQ2")!=NULL? true:false;
  doMINERVAQ2QE = getenv("DOMINERVAQ2QE")!=NULL? true:false;
  doPtRecoilReweight = getenv("DOPTRECOILREWEIGHT")!=NULL? true:false;

}

virtual double CVUniverse::GetWeight()const{
     
      double final_wgt = 1.0;  
      //std::string playlist("minervame5A");
      double Enu = GetDouble("mc_incomingE")*1e-3;
      int nu_type = GetInt("mc_incoming");
      final_wgt *= GetFluxAndCVWeight(Enu,nu_type);
      
     if(doGenieTuning) final_wgt*= GetGenieWeight();
     
      final_wgt *= GetNonResPiWeight();
      double q0 = GetTrueQ0();
      double q3 = GetTrueQ3();
     if(do2p2h) final_wgt *= Get2p2hWeight(q0,q3);
}

virtual std::vector<double>GetIncomingPartVec()const{
    return GetVecDouble("mc_incomingPartVec");
}


virtual std::vector<double>Getmc_primFSLepton()const{
   return GetVecDouble("mc_primFSLepton");

}


virtual double CVUniverse::GetTrueQ0()const{
   double q0=-1.0;
   std::vector<double> mc_incomingPartVec = GetIncomingPartVec();
   std::vector<double>mc_primFSLepton = Getmc_primFSLepton();
   
   q0 = mc_incomingPartVec.at(0)-mc_primFSLepton.at(0);
   
   delete mc_incomingPartVec;
   delete mc_primFSLepton;
   return q0;   


}

virtual double CVUniverse::GetTrueQ3()const{
  std::vector<double> mc_incomingPartVec = GetIncomingPartVec();
  std::vector<double>mc_primFSLepton = Getmc_primFSLepton();  

  double px = mc_primFSLepton.at(0) - mc_incomingPartVec.at(0);
  double py = mc_primFSLepton.at(1) - mc_incomingPartVec.at(1);
  double pz = mc_primFSLepton.at(2) - mc_incomingPartVec.at(2);
  double q3 = sqrt(px*px+py*py+pz*pz);
  
  delete mc_incomingPartVec;
  delete mc_primFSLepton;

  return q3/1000.0;
  
}
