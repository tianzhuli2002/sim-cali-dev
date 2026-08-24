#include "Calibrator/ZllCalibrationFrame.h"
#include "FastFrames/DefineHelpers.h"
#include "FastFrames/UniqueSampleID.h"
#include "Calibrator/SelectionCuts.h"
#include "Calibrator/Variables.h"
// #include "Math/Vector4D.h"
// #include "Math/VectorUtil.h"
// //#include "MyFrame/SelectionCuts.h"
// #include "Math/LorentzVector.h"


ROOT::RDF::RNode ZllCalibrationFrame::defineVariables(ROOT::RDF::RNode mainNode,
                                              const std::shared_ptr<Sample>& sample,
                                              const UniqueSampleID& id) {

  // Current calibration ntuples expose either explicit loose masks or only
  // the maintained tight masks.  Preserve the loose-mask selection whenever
  // present; make the fallback visible and deterministic for the latter ABI.
  for (const auto& lepton : {std::string("el"), std::string("mu")}) {
    const std::string loose = lepton + "_select_loose_NOSYS";
    const std::string tight = lepton + "_select_tight_NOSYS";
    if (!mainNode.HasColumn(loose)) {
      LOG(WARNING) << "Missing " << loose << "; using explicit alias to " << tight << "\n";
      mainNode = m_Calibrator->systematicDefine(
          mainNode, loose,
          [](const ROOT::VecOps::RVec<char>& mask) { return mask; },
          {tight});
    }
  }

  // You can also use the UniqueSampleID object to apply a custom define
  // based on the sample:
  //   id.dsid() returns sample DSID
  //   id.campaign() returns sample campaign
  //   id.simulation() return simulation flavour
  // You can use it in your functions to apply only per sample define

  // Add all the variables needed for the analysisx
//    LOG(INFO) << "Adding variable: weight_beamspot_NOSYS\n";
// mainNode = m_Calibrator->systematicDefine(
//   mainNode,
//   "weight_beamspot_NOSYS",
//   []() { return 1.0; },
//   {}
// );


//    if (!sample->isData() && sample->hasBranch("weight_beamspot")) {
//   mainNode = m_Calibrator->systematicDefine(
//     mainNode,
//     "weight_beamspot_NOSYS",
//     [](double w) { return w; },
//     {"weight_beamspot"}
//   );
// }
// if (sample->isEmpty())  {
//   std::cout << "No input files for this job index, skipping." << std::endl;
//   //return mainNode;  // or early-exit the frame
//   mainNode = m_Calibrator->systematicDefine(
//     mainNode,
//     "weight_beamspot_NOSYS",
//     [](){ return 1.0f; },
//     {}
//   );
// }
// else {
auto PASS_ee = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& electrons,
        const std::vector<char>& elLHwpPassed,
        const std::vector<float>& el_charge,
        const std::vector<ROOT::Math::PtEtaPhiEVector>& muons,
        const std::vector<char>& muonLHwpPassed,
        const std::vector<float>& mu_charge){
            return CommonVariables::passes_ee(electrons,elLHwpPassed,el_charge,muons,muonLHwpPassed,mu_charge);
    };

    auto PASS_mumu = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& electrons,
        const std::vector<char>& elLHwpPassed,
        const std::vector<float>& el_charge,
        const std::vector<ROOT::Math::PtEtaPhiEVector>& muons,
        const std::vector<char>& muonLHwpPassed,
        const std::vector<float>& mu_charge){
            return CommonVariables::passes_ee(muons,muonLHwpPassed,mu_charge,electrons,elLHwpPassed,el_charge);
    };
    
    auto GetLeadingJet_index= [](const std::vector<float>& pt, const std::vector<float>& eta, const std::vector<char>& passed){
      return CommonVariables::sortedPassedIndex(pt, eta, passed);
    };

    auto sorteta = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& electrons, const std::vector<char>& elLHwpPassed){
            auto sortedElectrons = DefineHelpers::sortedPassedVector(electrons, elLHwpPassed);
            std::vector<float> sortedEta;
            for (const auto& e : sortedElectrons) {
                sortedEta.push_back(e.eta());
            }
            return sortedEta;
    };


  auto LeadingJetPt = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& jets,
                         const std::vector<char>& passed) {
    auto sortedJets = DefineHelpers::sortedPassedVector(jets, passed);
    if (sortedJets.empty()) return -1.;
    return sortedJets.at(0).pt()/1e3;
  };

  auto LeadingJetSV1Mass = [GetLeadingJet_index](const std::vector<float>& pt, const std::vector<float>& eta, const std::vector<char>& passed, const std::vector<float>& sv1mass) {
    auto const leadingJetIndex = GetLeadingJet_index(pt, eta, passed);
    return CommonVariables::sVMass(sv1mass, leadingJetIndex);
  };

  auto GetPtBin= [](double pt){
      return CommonVariables::getPtBin(pt);
    };

  auto GetLeptons = [PASS_ee, PASS_mumu](const std::vector<ROOT::Math::PtEtaPhiEVector>& electrons,
                                   const std::vector<char>& elLHwpPassed,
                                   const std::vector<float>& el_charge,
                                   const std::vector<ROOT::Math::PtEtaPhiEVector>& muons,
                                   const std::vector<char>& muonLHwpPassed,
                                   const std::vector<float>& mu_charge) {



    std::vector<ROOT::Math::PtEtaPhiEVector> leptonPair;

    if (PASS_ee(electrons, elLHwpPassed, el_charge, muons, muonLHwpPassed, mu_charge)) {
      auto sortedElectrons = DefineHelpers::sortedPassedVector(electrons, elLHwpPassed);
      if (!sortedElectrons.empty()) {
        leptonPair.push_back(sortedElectrons.at(0));
        leptonPair.push_back(sortedElectrons.at(1));
      }
    } else if (PASS_mumu(electrons, elLHwpPassed, el_charge, muons, muonLHwpPassed, mu_charge)) {
      auto sortedMuons = DefineHelpers::sortedPassedVector(muons, muonLHwpPassed);
      if (!sortedMuons.empty()) {
        leptonPair.push_back(sortedMuons.at(0));
        leptonPair.push_back(sortedMuons.at(1));
      }
    }

    return leptonPair;

  };

  auto Lepton1Pt = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& leptonPair) {
    return leptonPair.at(0).pt()/1e3;
  };

  auto Lepton2Pt = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& leptonPair) {
    return leptonPair.at(1).pt()/1e3;
  };

  auto Lepton1Eta = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& leptonPair) {
    return leptonPair.at(0).eta();
  };

  auto Lepton2Eta = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& leptonPair) {
    return leptonPair.at(1).eta();
  };

  auto ZMass = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& leptonPair) {
    if (leptonPair.size() < 2) return -1.;
    ROOT::Math::PtEtaPhiEVector z = leptonPair.at(0) + leptonPair.at(1);
    return z.M()/1e3; // return in GeV
  };

  auto ZPt = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& leptonPair) {
    if (leptonPair.size() < 2) return -1.;
    ROOT::Math::PtEtaPhiEVector z = leptonPair.at(0) + leptonPair.at(1);
    return z.Pt()/1e3; // return in GeV
  };

  LOG(INFO) << "Adding variable: leading_jet_pt_NOSYS\n";
  // add leading jet pT
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "leading_jet_pt_NOSYS", // name of the new column
                                         LeadingJetPt, // functor (function that is called)
                                         {"jet_TLV_NOSYS", "jet_select_baselineJvt_NOSYS"}); // what it depends on

//   mainNode = m_Calibrator->systematicDefine(mainNode,
//                                          "passed_4j50GeV_1btag_NOSYS",
//                                          Select,
//                                          {"jet_TLV_NOSYS", "jet_select_baselineJvt_NOSYS", "jet_DL1dv01_FixedCutBEff_77_select"});
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "pass_ee_NOSYS", // name of the new column
                                          PASS_ee, // functor (function that is called)
                                         {"el_TLV_NOSYS", "el_select_loose_NOSYS","el_charge","mu_TLV_NOSYS", "mu_select_loose_NOSYS","mu_charge" }); // what it depends on


  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "pass_mumu_NOSYS", // name of the new column
                                          PASS_mumu, // functor (function that is called)
                                         {"el_TLV_NOSYS", "el_select_loose_NOSYS","el_charge","mu_TLV_NOSYS", "mu_select_loose_NOSYS","mu_charge" }); // what it depends on
   mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "LeadingJet_index_NOSYS",
                                          GetLeadingJet_index,
                                          {"jet_pt_NOSYS","jet_eta","jet_select_baselineJvt_NOSYS"});
   mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "PtBin_NOSYS",
                                          GetPtBin,
                                          {"leading_jet_pt_NOSYS"});


  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "sorted_el_eta_NOSYS", 
                                         sorteta,
                                          {"el_TLV_NOSYS", "el_select_loose_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "sorted_mu_eta_NOSYS", 
                                         sorteta,
                                          {"mu_TLV_NOSYS", "mu_select_loose_NOSYS"});
  
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "leading_jet_SV1mass_NOSYS",
                                         LeadingJetSV1Mass,
                                         {"jet_pt_NOSYS", "jet_eta", "jet_select_baselineJvt_NOSYS", "jet_SV1_masssvx"});

  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "LeptonPair_NOSYS",
                                          GetLeptons,
                                          {"el_TLV_NOSYS", "el_select_loose_NOSYS", "el_charge", "mu_TLV_NOSYS", "mu_select_loose_NOSYS", "mu_charge"}); //CHECK INPUTS

  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Lepton1Pt_NOSYS",
                                         Lepton1Pt,
                                         {"LeptonPair_NOSYS"}); 

  mainNode = m_Calibrator->systematicDefine(mainNode, 
                                        "Lepton2Pt_NOSYS",
                                        Lepton2Pt,
                                        {"LeptonPair_NOSYS"}); 

  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Lepton1Eta_NOSYS",
                                          Lepton1Eta,
                                          {"LeptonPair_NOSYS"}); 
                                          
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Lepton2Eta_NOSYS",
                                          Lepton2Eta,
                                          {"LeptonPair_NOSYS"}); 
  
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "ZMass_NOSYS",
                                          ZMass,
                                          {"LeptonPair_NOSYS"});
                                          
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "ZPt_NOSYS",
                                          ZPt,
                                          {"LeptonPair_NOSYS"});

                                        

bool hasBeamspot = false;

try {
  const auto cols = mainNode.GetColumnNames();
  hasBeamspot =
    std::find(cols.begin(), cols.end(), "weight_beamspot") != cols.end();
} catch (...) {
  // Empty sample: do NOT touch the tree any further
  std::cout << "Empty sample, skipping beamspot logic." << std::endl;
  mainNode = m_Calibrator->systematicDefine(
    mainNode,
    "weight_beamspot_NOSYS",
    [](){ return 1.0f; },
    {}
  );
  return mainNode;
}

if (!sample->isData() && hasBeamspot) {
  mainNode = m_Calibrator->systematicDefine(
    mainNode,
    "weight_beamspot_NOSYS",
    [](float w){ return w; },
    {"weight_beamspot"}
  );
} else {
  mainNode = m_Calibrator->systematicDefine(
    mainNode,
    "weight_beamspot_NOSYS",
    [](){ return 1.0f; },
    {}
  );
}

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Object multiplicity ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

//mainNode = m_partonMatcher->systematicDefine(
  LOG(INFO) << "Adding variable: nElectrons_tight_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "nElectrons_tight_NOSYS",
                                         CommonVariables::nGoodLeptons,
                                         {"el_pt_NOSYS", "el_select_tight_NOSYS","el_select_tight_NOSYS",});

  LOG(INFO) << "Adding variable: nMuons_tight_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "nMuons_tight_NOSYS",
                                         CommonVariables::nGoodLeptons,
                                         {"mu_pt_NOSYS", "mu_select_tight_NOSYS","mu_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: nJets_good_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "nJets_good_NOSYS",
                                         CommonVariables::nGoodJets,
                                         {"jet_pt_NOSYS", "jet_select_baselineJvt_NOSYS","jet_select_baselineJvt_NOSYS"});

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Transverse mass of leptons ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


  LOG(INFO) << "Adding variable: el_transMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el_transMass_NOSYS",
                                         CommonVariables::transverseMass,
                                         {"el_pt_NOSYS", "el_phi","met_met_NOSYS","met_phi_NOSYS"});           

  LOG(INFO) << "Adding variable: mu_transMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu_transMass_NOSYS",
                                         CommonVariables::transverseMass,
                                         {"mu_pt_NOSYS", "mu_phi", "met_met_NOSYS","met_phi_NOSYS"});  

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Pt indices ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


  LOG(INFO) << "Adding variable: jets_ptOrderIndex_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jets_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodOneSelec,
                                         {"jet_pt_NOSYS", "jet_select_baselineJvt_NOSYS"});  

    LOG(INFO) << "Adding variable: mu_ptOrderIndex_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                       "mu_ptOrderIndex_NOSYS",
                       CommonVariables::indexPtOrderedGoodOneSelec,
                       {"mu_pt_NOSYS", "mu_select_tight_NOSYS"});
    
    
  LOG(INFO) << "Adding variable: el_ptOrderIndex_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodOneSelec,
                                         {"el_pt_NOSYS", "el_select_tight_NOSYS"});

  // LOG(INFO) << "Adding variable: mu_ptOrderIndex_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "mu_ptOrderIndex_NOSYS",
  //                                        CommonVariables::indexPtOrderedGoodOneSelec,
  //                                        {"mu_pt_NOSYS", "mu_select_tight_NOSYS"});                    
    // Provide RVec aliases for consumers that require RVec inputs
    mainNode = mainNode.Define(
      "jets_ptOrderIndex_RVEC_NOSYS",
      [](const std::vector<unsigned long>& v) {
        return ROOT::VecOps::RVec<unsigned long>(v.begin(), v.end());
      },
      {"jets_ptOrderIndex_NOSYS"});

   
                                      
   
   mainNode = mainNode.Define(
      "el_ptOrderIndex_RVEC_NOSYS",
      [](const std::vector<unsigned long>& v) {
        return ROOT::VecOps::RVec<unsigned long>(v.begin(), v.end());
      },
      {"el_ptOrderIndex_NOSYS"});

    mainNode = mainNode.Define(
      "mu_ptOrderIndex_RVEC_NOSYS",
      [](const std::vector<unsigned long>& v) {
        return ROOT::VecOps::RVec<unsigned long>(v.begin(), v.end());
      },
      {"mu_ptOrderIndex_NOSYS"});                                       
  mainNode = m_Calibrator->systematicDefine(
    mainNode,
    "mu_TLV_NOSYS_rvec",
    [](const std::vector<TLV>& v) {
        return ROOT::VecOps::RVec<TLV>(v.begin(), v.end());
    },
    {"mu_TLV_NOSYS"}
);
  mainNode = m_Calibrator->systematicDefine(
    mainNode,
    "el_TLV_NOSYS_rvec",
    [](const std::vector<TLV>& v) {
        return ROOT::VecOps::RVec<TLV>(v.begin(), v.end());
    },
    {"el_TLV_NOSYS"}
);                         
 mainNode = m_Calibrator->systematicDefine(
    mainNode,
    "jet_TLV_NOSYS_rvec",
    [](const std::vector<TLV>& v) {
        return ROOT::VecOps::RVec<TLV>(v.begin(), v.end());
    },
    {"jet_TLV_NOSYS"}
);       
  /////
//   mainNode = mainNode.Define(
//     "mu_TLV_rvec_NOSYS",
//     [](const std::vector<TLV>& v) {
//         return ROOT::VecOps::RVec<TLV>(v.begin(), v.end());
//     },
//     {"mu_TLV_NOSYS"}
// );
//   mainNode = mainNode.Define(
//     "el_TLV_rvec_NOSYS",
//     [](const std::vector<TLV>& v) {
//         return ROOT::VecOps::RVec<TLV>(v.begin(), v.end());
//     },
//     {"el_TLV_NOSYS"}         );                              
  /////
  using sorted_particle_1sel = ROOT::VecOps::RVec<TLV>(*)(const ROOT::VecOps::RVec<TLV>&,const ROOT::VecOps::RVec<char>&);

  // Muons
  LOG(INFO) << "Adding variable: sorted_mu_TLV_NOSYS" << std::endl;
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "sorted_mu_TLV_NOSYS",
                                          static_cast<sorted_particle_1sel>(DefineHelpers::sortedPassedVector),
                                          {"mu_TLV_NOSYS_rvec", "mu_select_tight_NOSYS"});

  // Electrons
  LOG(INFO) << "Adding variable: sorted_el_TLV_NOSYS" << std::endl;
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "sorted_el_TLV_NOSYS",
                                          static_cast<sorted_particle_1sel>(DefineHelpers::sortedPassedVector),
                                          {"el_TLV_NOSYS_rvec", "el_select_tight_NOSYS"});
  // Jets
  LOG(INFO) << "Adding variable: sorted_jet_TLV_NOSYS" << std::endl;
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "sorted_jet_TLV_NOSYS",
                                          static_cast<sorted_particle_1sel>(DefineHelpers::sortedPassedVector),
                                          {"jet_TLV_NOSYS_rvec", "jet_select_baselineJvt_NOSYS"});                                        
                                        

  // b-tagged jets.
  //using sorted_particle_2sel = ROOT::VecOps::RVec<TLV>(*)(const ROOT::VecOps::RVec<TLV>&,const ROOT::VecOps::RVec<char>&, const ROOT::VecOps::RVec<char>&);
  // LOG(INFO) << "Adding variable: sorted_bjet_TLV_NOSYS" << std::endl;
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "sorted_bjet_TLV_NOSYS",
  //                                         static_cast<sorted_particle_2sel>(DefineHelpers::sortedPassedVector),
  //                                         {"jet_TLV_NOSYS", "jet_select_baselineJvt_NOSYS","jet_GN2v01_FixedCutBEff_77_select"});

  // Lepton charges
  LOG(INFO) << "Adding variable: sorted_mu_charge_NOSYS" << std::endl;
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "sorted_mu_charge_NOSYS",
                                         CommonVariables::sortedPassedChargeVector25,
                                         {"mu_charge", "mu_pt_NOSYS", "mu_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: sorted_el_charge_NOSYS" << std::endl;
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "sorted_el_charge_NOSYS",
                                         CommonVariables::sortedPassedChargeVector25,
                                         {"el_charge", "el_pt_NOSYS", "el_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: region_name_NOSYS" << std::endl;
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "region_name_NOSYS",
                                          CommonVariables::regionName,
                                          {"sorted_el_TLV_NOSYS", "sorted_mu_TLV_NOSYS","sorted_el_charge_NOSYS","sorted_mu_charge_NOSYS"});
  LOG(INFO) << "Adding variable: mll_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mll_NOSYS",
                                         CommonVariables::mll,
                                         {"sorted_el_TLV_NOSYS", "sorted_mu_TLV_NOSYS","sorted_el_charge_NOSYS","sorted_mu_charge_NOSYS"});
  LOG(INFO) << "Adding variable: pTZ_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "pTZ_NOSYS",
                                         CommonVariables::pTZ,
                                         {"sorted_el_TLV_NOSYS", "sorted_mu_TLV_NOSYS","sorted_el_charge_NOSYS","sorted_mu_charge_NOSYS"});
  LOG(INFO) << "Adding variable: mZjet1_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mZjet1_NOSYS",
                                         CommonVariables::mZjet1,
                                         {"sorted_el_TLV_NOSYS", "sorted_mu_TLV_NOSYS","sorted_el_charge_NOSYS","sorted_mu_charge_NOSYS", "sorted_jet_TLV_NOSYS"});
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Jet KLFitter indices ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  // LOG(INFO) << "Adding variable: topHad_indexKLF_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "topHad_indexKLF_NOSYS",
  //                                        CommonVariables::fromKLFToNtupleIndex,
  //                                        {"b_from_tophad_jetIndex_NOSYS"});
    
  // LOG(INFO) << "Adding variable: topLep_indexKLF_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "topLep_indexKLF_NOSYS",
  //                                        CommonVariables::fromKLFToNtupleIndex,
  //                                        {"b_from_toplep_jetIndex_NOSYS"});

  // LOG(INFO) << "Adding variable: W1_indexKLF_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "W1_indexKLF_NOSYS",
  //                                        CommonVariables::fromKLFToNtupleIndex,
  //                                        {"jet1_from_W_jetIndex_NOSYS"});

  // LOG(INFO) << "Adding variable: W2_indexKLF_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "W2_indexKLF_NOSYS",
  //                                        CommonVariables::fromKLFToNtupleIndex,
  //                                        {"jet2_from_W_jetIndex_NOSYS"});


  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Electron + Muon kinematics ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


  LOG(INFO) << "Adding variable: el1_pt_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_pt_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-1.f,1000.0f),
                                         {"el_pt_NOSYS", "el_ptOrderIndex_NOSYS"});
  
  LOG(INFO) << "Adding variable: el1_eta_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_eta_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-10.f,1.0f),
                                         {"el_eta", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el1_phi_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_phi_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,4.f,1.0f),
                                         {"el_phi", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el1_transMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_transMass_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-1.f,1.0f),
                                         {"el_transMass_NOSYS", "el_ptOrderIndex_NOSYS"});


  LOG(INFO) << "Adding variable: el2_pt_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el2_pt_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(1,-1.f,1000.0f),
                                         {"el_pt_NOSYS", "el_ptOrderIndex_NOSYS"});
  
  LOG(INFO) << "Adding variable: el2_eta_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el2_eta_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(1,-10.f,1.0f),
                                         {"el_eta", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el2_phi_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el2_phi_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(1,4.f,1.0f),
                                         {"el_phi", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el2_transMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el2_transMass_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(1,-1.f,1.0f),
                                         {"el_transMass_NOSYS", "el_ptOrderIndex_NOSYS"});
                                       
  // if (!sample->isData()){
  // LOG(INFO) << "Adding variable: el1_passOR_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "el1_passOR_NOSYS",
  //                                        CommonVariables::variableAtPtIndex<char>(0,2,1),
  //                                        {el_OR_flag, "el_ptOrderIndex_NOSYS"});
  
  if (!sample->isData()){
  LOG(INFO) << "Adding variable: el1_idSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_idSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"el_id_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el1_recoSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_recoSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"el_reco_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el1_isolSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el1_isolSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"el_isol_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});   
  LOG(INFO) << "Adding variable: el2_idSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el2_idSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(1,1.0),
                                         {"el_id_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el2_recoSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el2_recoSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(1,1.0),
                                         {"el_reco_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el2_isolSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "el2_isolSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(1,1.0),
                                         {"el_isol_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});                                         
  }                                   
  
  LOG(INFO) << "Adding variable: mu1_pt_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_pt_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-1.f,1000.0f),
                                         {"mu_pt_NOSYS", "mu_ptOrderIndex_NOSYS"});
  
  LOG(INFO) << "Adding variable: mu1_eta_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_eta_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-10.f,1.0f),
                                         {"mu_eta", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu1_phi_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_phi_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,4.f,1.0f),
                                         {"mu_phi", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu1_transMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_transMass_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-1.f,1.0f),
                                         {"mu_transMass_NOSYS", "mu_ptOrderIndex_NOSYS"});


  LOG(INFO) << "Adding variable: mu2_pt_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu2_pt_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(1,-1.f,1000.0f),
                                         {"mu_pt_NOSYS", "mu_ptOrderIndex_NOSYS"});
  
  LOG(INFO) << "Adding variable: mu2_eta_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu2_eta_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(1,-10.f,1.0f),
                                         {"mu_eta", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu2_phi_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu2_phi_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(1,4.f,1.0f),
                                         {"mu_phi", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu2_transMass_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu2_transMass_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(1,-1.f,1.0f),
                                         {"mu_transMass_NOSYS", "mu_ptOrderIndex_NOSYS"});
                                       
  if (!sample->isData()){
  LOG(INFO) << "Adding variable: mu1_recoSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_recoSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"mu_reco_effSF_tight_NOSYS", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu1_isolSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_isolSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"mu_isol_effSF_tight_NOSYS", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu1_ttvaSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu1_ttvaSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"mu_TTVA_effSF_tight_NOSYS", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu2_recoSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu2_recoSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(1,1.0),
                                         {"mu_reco_effSF_tight_NOSYS", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu2_isolSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu2_isolSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(1,1.0),
                                         {"mu_isol_effSF_tight_NOSYS", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu2_ttvaSF_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "mu2_ttvaSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(1,1.0),
                                         {"mu_TTVA_effSF_tight_NOSYS", "mu_ptOrderIndex_NOSYS"});                                       
  }

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Jet kinematics + additional WPs ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  


   auto BDiscriminant = [](const std::vector<float> pu, const std::vector<float> pb, const std::vector<float> pc, const std::vector<float> ptau) {
    const double f_c = 0.2;
    const double f_tau = 0.01; //Alex, June 2025: The values of f_c and f_tau recommended as per the FTAG docs for b-tagging discriminant score
    std::vector<float> D_b;
    for (int i = 0; i < pu.size(); i++){
      float D_b_jet;
      D_b_jet = std::log( pb.at(i)/( f_c * pc.at(i) + f_tau * ptau.at(i) + (1 - f_c - f_tau) * pu.at(i)) );
      D_b.push_back(D_b_jet);
    }

    // std::vector<float> D_b = std::log( pu_flip/( f_c * pc_flip + f_tau * ptau_flip + (1 - f_c - f_tau) * pu_flip) );

    return D_b;
  };

  auto CDiscriminant = [](const std::vector<float> pu, const std::vector<float> pb, const std::vector<float> pc, const std::vector<float> ptau) {
    const double f_b = 0.3;
    const double f_tau = 0.05; //Alex, June 2025: The values of f_c and f_tau recommended as per the FTAG docs for b-tagging discriminant score
    std::vector<float> D_c;
    for (int i = 0; i < pu.size(); i++){
      float D_c_jet;
      D_c_jet = std::log( pc.at(i)/( f_b * pb.at(i) + f_tau * ptau.at(i) + (1 - f_b - f_tau) * pu.at(i)) );
      D_c.push_back(D_c_jet);
    }

    return D_c;
  };


  auto GN2ContinuousQuantile = [](const std::vector<float> D_b) {
    std::vector<int> TagBin;
    for (int i = 0; i < D_b.size(); i++){
      int tagbin_jet = -1;

      if (D_b.at(i) <= -1.34){
        tagbin_jet = 1;
      }
      if (D_b.at(i) > -1.34 && D_b.at(i) <= -0.378){
        tagbin_jet = 2;
      }
      if (D_b.at(i) > -0.378 && D_b.at(i) <= 0.844){
        tagbin_jet = 3;
      }
      if (D_b.at(i) > 0.844 && D_b.at(i) <= 1.892){
        tagbin_jet = 4;
      }
      if (D_b.at(i) > 1.892 && D_b.at(i) <= 2.669){
        tagbin_jet = 5;
      }
      if (D_b.at(i) > 2.669){
        tagbin_jet = 6;
      }
      TagBin.push_back(tagbin_jet);
    }
    return TagBin;
  };

  auto GN2Continuous2DQuantile = [](const std::vector<float> D_b, const std::vector<float> D_c) {
    std::vector<int> TagBin;
    for (int i = 0; i < D_b.size(); i++){
      int tagbin_jet = -1;

      if (D_b.at(i) > 0.844 && D_b.at(i) <= 1.892){
        tagbin_jet =  4;
      }
      if (D_b.at(i) > 1.892 && D_b.at(i) <= 2.669){
        tagbin_jet =  5;
      }
      if (D_b.at(i) > 2.669){
        tagbin_jet =  6;
      }
      if (D_c.at(i) >= 3.958 && D_b.at(i)<0.844){
        tagbin_jet = 3;    
      }
      if (D_c.at(i) >= 2.09 && D_c.at(i) < 3.958 && D_b.at(i)<0.844){
        tagbin_jet = 2;
      }
      if (D_c.at(i) >= 0.503 && D_c.at(i) < 2.09 && D_b.at(i)<0.844){
        tagbin_jet = 1;
      }
      if (D_c.at(i)<0.503 && D_b.at(i)<0.844){
        tagbin_jet = 0;
      }
      TagBin.push_back(tagbin_jet);
    }
    return TagBin;
  };


  // Calculate b and c discriminants
  LOG(INFO) << "Adding variable: jet_GN2v01_b_discriminant_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_GN2v01_b_discriminant_NOSYS",
                                          BDiscriminant,
                                          {"jet_GN2v01_pu", "jet_GN2v01_pb", "jet_GN2v01_pc", "jet_GN2v01_ptau"});

  LOG(INFO) << "Adding variable: jet_GN2v01_c_discriminant_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_GN2v01_c_discriminant_NOSYS",
                                          CDiscriminant,
                                          {"jet_GN2v01_pu", "jet_GN2v01_pb", "jet_GN2v01_pc", "jet_GN2v01_ptau"});

  // Calculate quantiles from discriminants
  LOG(INFO) << "Adding variable: jet_GN2v01_Continuous_quantile_int_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_GN2v01_Continuous_quantile_int_NOSYS",
                                          GN2ContinuousQuantile,
                                          {"jet_GN2v01_b_discriminant_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2v01_b_discriminant_sorted_NOSYS\n";             
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_GN2v01_b_discriminant_sorted_NOSYS",
                                         CommonVariables::CreatePtOrderedContainer<float>(),
                                         {"jet_GN2v01_b_discriminant_NOSYS" , "jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet1_GN2v01_b_discriminant_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(
      mainNode,
      "jet1_GN2v01_b_discriminant_NOSYS",
      [](const std::vector<float>& v) -> float {
          return v.empty() ? 0.0f : v[0];
      },
      {"jet_GN2v01_b_discriminant_sorted_NOSYS"}
  );

  LOG(INFO) << "Adding variable: jet_GN2Flip_b_discriminant_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_GN2Flip_b_discriminant_NOSYS",
                                          BDiscriminant,
                                          {"jet_GN2Flip_pu", "jet_GN2Flip_pb", "jet_GN2Flip_pc", "jet_GN2Flip_ptau"});

  LOG(INFO) << "Adding variable: jet_GN2Flip_c_discriminant_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet_GN2Flip_c_discriminant_NOSYS",
                                          CDiscriminant,
                                          {"jet_GN2Flip_pu", "jet_GN2Flip_pb", "jet_GN2Flip_pc", "jet_GN2Flip_ptau"});

  // GN2 Flip continuous quantile
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                        "jet_GN2Flip_Continuous_quantile_int_NOSYS",
                                        GN2ContinuousQuantile,
                                        {"jet_GN2Flip_b_discriminant_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2Flip_b_discriminant_sorted_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_GN2Flip_b_discriminant_sorted_NOSYS",
                                         CommonVariables::CreatePtOrderedContainer<float>(),
                                         {"jet_GN2Flip_b_discriminant_NOSYS" , "jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet1_GN2Flip_b_discriminant_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(
      mainNode,
      "jet1_GN2Flip_b_discriminant_NOSYS",
      [](const std::vector<float>& v) -> float {
          return v.empty() ? 0.0f : v[0];
      },
      {"jet_GN2Flip_b_discriminant_sorted_NOSYS"}
  );
                                        

  // Convert to double for downstream consistency
  mainNode = m_Calibrator->systematicDefine(
    mainNode,
    "jet_GN2v01_Continuous_quantile_double_NOSYS",
    [](const std::vector<int>& v){ return std::vector<double>(v.begin(), v.end()); },
    {"jet_GN2v01_Continuous_quantile_int_NOSYS"});

  mainNode = m_Calibrator->systematicDefine(
    mainNode,
    "jet_GN2Flip_Continuous_quantile_double_NOSYS",
    [](const std::vector<int>& v){ return std::vector<double>(v.begin(), v.end()); },
    {"jet_GN2Flip_Continuous_quantile_int_NOSYS"});


    ///GN2v01 continuous quantile as double for use in defining WPs as well as for consumers that expect doubles (e.g. BDTs)

  const char* jetGN2v01Quantile = "jet_GN2v01_Continuous_quantile_double_NOSYS";

  
  LOG(INFO) << "Adding variable: jet_GN2v01_Continuous_quantile_NOSYS\n";
  // Use the double-cast alias as the source so downstream consumers expecting doubles stay consistent
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_GN2v01_Continuous_quantile_NOSYS",
                                         CommonVariables::CreatePtOrderedContainer<double>(),
                                         {"jet_GN2v01_Continuous_quantile_double_NOSYS" , "jets_ptOrderIndex_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "jet1_GN2v01_Continuous_quantile_NOSYS",
  [](const std::vector<double>& v) {
    return v.empty() ? 0.0 : v[0];
  },
  {"jet_GN2v01_Continuous_quantile_NOSYS"});
  
    mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "jet2_GN2v01_Continuous_quantile_NOSYS",
  [](const std::vector<double>& v) {
    return v.empty() ? 0.0 : v[1];
  },
  {"jet_GN2v01_Continuous_quantile_NOSYS"});

    mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "jet3_GN2v01_Continuous_quantile_NOSYS",
  [](const std::vector<double>& v) {
    return v.empty() ? 0.0 : v[2];
  },
  {"jet_GN2v01_Continuous_quantile_NOSYS"});

    mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "jet4_GN2v01_Continuous_quantile_NOSYS",
  [](const std::vector<double>& v) {
    return v.empty() ? 0.0 : v[3];
  },
  {"jet_GN2v01_Continuous_quantile_NOSYS"});


  
  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_100_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_100_select",
  //                                        CommonVariables::definePCBTagWP<double>({-0.5,0.5},),
  //                                        {jetGN2v01Quantile});
  
  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_100_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_100_select",
                                         CommonVariables::definePCBTagWP<double>({0.5,1.5}),
                                         {jetGN2v01Quantile});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_90_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_90_select",
                                         CommonVariables::definePCBTagWP<double>({1.5,2.5}),
                                         {jetGN2v01Quantile});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_85_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_85_select",
                                         CommonVariables::definePCBTagWP<double>({2.5,3.5}),
                                         {jetGN2v01Quantile});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_77_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_77_select",
                                         CommonVariables::definePCBTagWP<double>({3.5,4.5}),
                                         {jetGN2v01Quantile});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_70_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_70_select",
                                         CommonVariables::definePCBTagWP<double>({4.5,5.5}),
                                         {jetGN2v01Quantile});
  
  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_65_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_65_select",
                                         CommonVariables::definePCBTagWP<double>({5.5,6.5}),
                                         {jetGN2v01Quantile});                                       
                                       

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_100_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_100_select",
  //                                        CommonVariables::definePCBTagWP<double>({-1.351},'L'),
  //                                        {jetGN2Score});
  
  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_90_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_90_select",
  //                                        CommonVariables::definePCBTagWP<double>({-1.351,-0.396}),
  //                                        {jetGN2Score});

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_85_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_85_select",
  //                                        CommonVariables::definePCBTagWP<double>({-0.396,0.828}),
  //                                        {jetGN2Score});

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_77_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_77_select",
  //                                        CommonVariables::definePCBTagWP<double>({0.828,1.877}),
  //                                        {jetGN2Score});

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_70_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_70_select",
  //                                        CommonVariables::definePCBTagWP<double>({1.877,2.658}),
  //                                        {jetGN2Score});

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_65_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_65_select",
  //                                        CommonVariables::definePCBTagWP<double>({2.658},'G'),
  //                 
  // 
                         //'{jetGN2Score});
  LOG(INFO) << "Adding variable: Zll_jet1_pass_PCBTWP100_NOSYS\n";                       
  mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Zll_jet1_pass_PCBTWP100_NOSYS",
  [](const std::vector<double>& q) -> char {
    if (q.empty()) return 0;
    return static_cast<int>(q[0]) == 1;
  },
  {"jet_GN2v01_Continuous_quantile_NOSYS"}
);

LOG(INFO) << "Adding variable: Zll_jet1_pass_PCBTWP90_NOSYS\n";
mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Zll_jet1_pass_PCBTWP90_NOSYS",
  [](const std::vector<double>& q) -> char {
    if (q.empty()) return 0;
    return static_cast<int>(q[0]) == 2;
  },
  {"jet_GN2v01_Continuous_quantile_NOSYS"}
);
LOG(INFO) << "Adding variable: Zll_jet1_pass_PCBTWP85_NOSYS\n";
mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Zll_jet1_pass_PCBTWP85_NOSYS",
  [](const std::vector<double>& q) -> char {
    if (q.empty()) return 0;
    return static_cast<int>(q[0]) == 3;
  },
  {"jet_GN2v01_Continuous_quantile_NOSYS"}
);
LOG(INFO) << "Adding variable: Zll_jet1_pass_PCBTWP77_NOSYS\n";
mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Zll_jet1_pass_PCBTWP77_NOSYS",
  [](const std::vector<double>& q) -> char {
    if (q.empty()) return 0;
    return static_cast<int>(q[0]) == 4;
  },
  {"jet_GN2v01_Continuous_quantile_NOSYS"}
); 
LOG(INFO) << "Adding variable: Zll_jet1_pass_PCBTWP70_NOSYS\n";
mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Zll_jet1_pass_PCBTWP70_NOSYS",
  [](const std::vector<double>& q) -> char {
    if (q.empty()) return 0;
    return static_cast<int>(q[0]) == 5;
  },
  {"jet_GN2v01_Continuous_quantile_NOSYS"}
);  
LOG(INFO) << "Adding variable: Zll_jet1_pass_PCBTWP65_NOSYS\n";
mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Zll_jet1_pass_PCBTWP65_NOSYS",
  [](const std::vector<double>& q) -> char {
    if (q.empty()) return 0;
    return static_cast<int>(q[0]) == 6;
  },
  {"jet_GN2v01_Continuous_quantile_NOSYS"}
);                   


///GN2Flip continuous quantile as double for use in defining WPs as well as for consumers that expect doubles (e.g. BDTs)

  const char* jetGN2FlipQuantile = "jet_GN2Flip_Continuous_quantile_double_NOSYS";

  
  LOG(INFO) << "Adding variable: jet_GN2Flip_Continuous_quantile_NOSYS\n";
  // Use the double-cast alias as the source so downstream consumers expecting doubles stay consistent
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_GN2Flip_Continuous_quantile_NOSYS",
                                         CommonVariables::CreatePtOrderedContainer<double>(),
                                         {"jet_GN2Flip_Continuous_quantile_double_NOSYS" , "jets_ptOrderIndex_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "jet1_GN2Flip_Continuous_quantile_NOSYS",
  [](const std::vector<double>& v) {
    return v.empty() ? 0.0 : v[0];
  },
  {"jet_GN2Flip_Continuous_quantile_NOSYS"});
  
    mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "jet2_GN2Flip_Continuous_quantile_NOSYS",
  [](const std::vector<double>& v) {
    return v.empty() ? 0.0 : v[1];
  },
  {"jet_GN2Flip_Continuous_quantile_NOSYS"});

    mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "jet3_GN2Flip_Continuous_quantile_NOSYS",
  [](const std::vector<double>& v) {
    return v.empty() ? 0.0 : v[2];
  },
  {"jet_GN2Flip_Continuous_quantile_NOSYS"});

    mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "jet4_GN2Flip_Continuous_quantile_NOSYS",
  [](const std::vector<double>& v) {
    return v.empty() ? 0.0 : v[3];
  },
  {"jet_GN2Flip_Continuous_quantile_NOSYS"});

  // LOG(INFO) << "Adding variable: jet_GN2Flip_PCBT_100_select\n";
  // mainNode = mainNode.Define("jet_GN2Flip_PCBT_100_select",
  //                                        CommonVariables::definePCBTagWP<double>({-0.5,0.5},),
  //                                        {jetGN2FlipQuantile});
  
  LOG(INFO) << "Adding variable: jet_GN2Flip_PCBT_100_select\n";
  mainNode = mainNode.Define("jet_GN2Flip_PCBT_100_select",
                                         CommonVariables::definePCBTagWP<double>({0.5,1.5}),
                                         {jetGN2FlipQuantile});

  LOG(INFO) << "Adding variable: jet_GN2Flip_PCBT_90_select\n";
  mainNode = mainNode.Define("jet_GN2Flip_PCBT_90_select",
                                         CommonVariables::definePCBTagWP<double>({1.5,2.5}),
                                         {jetGN2FlipQuantile});

  LOG(INFO) << "Adding variable: jet_GN2Flip_PCBT_85_select\n";
  mainNode = mainNode.Define("jet_GN2Flip_PCBT_85_select",
                                         CommonVariables::definePCBTagWP<double>({2.5,3.5}),
                                         {jetGN2FlipQuantile});

  LOG(INFO) << "Adding variable: jet_GN2Flip_PCBT_77_select\n";
  mainNode = mainNode.Define("jet_GN2Flip_PCBT_77_select",
                                         CommonVariables::definePCBTagWP<double>({3.5,4.5}),
                                         {jetGN2FlipQuantile});

  LOG(INFO) << "Adding variable: jet_GN2Flip_PCBT_70_select\n";
  mainNode = mainNode.Define("jet_GN2Flip_PCBT_70_select",
                                         CommonVariables::definePCBTagWP<double>({4.5,5.5}),
                                         {jetGN2FlipQuantile});
  
  LOG(INFO) << "Adding variable: jet_GN2Flip_PCBT_65_select\n";
  mainNode = mainNode.Define("jet_GN2Flip_PCBT_65_select",
                                         CommonVariables::definePCBTagWP<double>({5.5,6.5}),
                                         {jetGN2FlipQuantile});                                       
                                       

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_100_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_100_select",
  //                                        CommonVariables::definePCBTagWP<double>({-1.351},'L'),
  //                                        {jetGN2Score});
  
  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_90_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_90_select",
  //                                        CommonVariables::definePCBTagWP<double>({-1.351,-0.396}),
  //                                        {jetGN2Score});

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_85_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_85_select",
  //                                        CommonVariables::definePCBTagWP<double>({-0.396,0.828}),
  //                                        {jetGN2Score});

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_77_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_77_select",
  //                                        CommonVariables::definePCBTagWP<double>({0.828,1.877}),
  //                                        {jetGN2Score});

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_70_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_70_select",
  //                                        CommonVariables::definePCBTagWP<double>({1.877,2.658}),
  //                                        {jetGN2Score});

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_65_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_65_select",
  //                                        CommonVariables::definePCBTagWP<double>({2.658},'G'),
  //                 
  // 
                         //'{jetGN2Score});
  LOG(INFO) << "Adding variable: Zll_jet1_pass_GN2Flip_PCBTWP100_NOSYS\n";                       
  mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Zll_jet1_pass_GN2Flip_PCBTWP100_NOSYS",
  [](const std::vector<double>& q) -> char {
    if (q.empty()) return 0;
    return static_cast<int>(q[0]) == 1;
  },
  {"jet_GN2Flip_Continuous_quantile_NOSYS"}
);

LOG(INFO) << "Adding variable: Zll_jet1_pass_GN2Flip_PCBTWP90_NOSYS\n";
mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Zll_jet1_pass_GN2Flip_PCBTWP90_NOSYS",
  [](const std::vector<double>& q) -> char {
    if (q.empty()) return 0;
    return static_cast<int>(q[0]) == 2;
  },
  {"jet_GN2Flip_Continuous_quantile_NOSYS"}
);
LOG(INFO) << "Adding variable: Zll_jet1_pass_GN2Flip_PCBTWP85_NOSYS\n";
mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Zll_jet1_pass_GN2Flip_PCBTWP85_NOSYS",
  [](const std::vector<double>& q) -> char {
    if (q.empty()) return 0;
    return static_cast<int>(q[0]) == 3;
  },
  {"jet_GN2Flip_Continuous_quantile_NOSYS"}
);
LOG(INFO) << "Adding variable: Zll_jet1_pass_GN2Flip_PCBTWP77_NOSYS\n";
mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Zll_jet1_pass_GN2Flip_PCBTWP77_NOSYS",
  [](const std::vector<double>& q) -> char {
    if (q.empty()) return 0;
    return static_cast<int>(q[0]) == 4;
  },
  {"jet_GN2Flip_Continuous_quantile_NOSYS"}
); 
LOG(INFO) << "Adding variable: Zll_jet1_pass_GN2Flip_PCBTWP70_NOSYS\n";
mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Zll_jet1_pass_GN2Flip_PCBTWP70_NOSYS",
  [](const std::vector<double>& q) -> char {
    if (q.empty()) return 0;
    return static_cast<int>(q[0]) == 5;
  },
  {"jet_GN2Flip_Continuous_quantile_NOSYS"}
);  
LOG(INFO) << "Adding variable: Zll_jet1_pass_GN2Flip_PCBTWP65_NOSYS\n";
mainNode = m_Calibrator->systematicDefine(
  mainNode,
  "Zll_jet1_pass_GN2Flip_PCBTWP65_NOSYS",
  [](const std::vector<double>& q) -> char {
    if (q.empty()) return 0;
    return static_cast<int>(q[0]) == 6;
  },
  {"jet_GN2Flip_Continuous_quantile_NOSYS"}
);                   


  LOG(INFO) << "Adding variable: jet_GN2v01_pb_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_GN2v01_pb_NOSYS",
                                         CommonVariables::CreatePtOrderedContainer<float>(),
                                         {"jet_GN2v01_pb", "jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2v01_pc_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_GN2v01_pc_NOSYS",
                                         CommonVariables::CreatePtOrderedContainer<float>(),
                                         {"jet_GN2v01_pc", "jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2v01_pu_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "jet_GN2v01_pu_NOSYS",
                                         CommonVariables::CreatePtOrderedContainer<float>(),
                                         {"jet_GN2v01_pu", "jets_ptOrderIndex_NOSYS"});

  // The Zll probe is exactly the leading baseline-JVT jet used by jet1_SVMass.
  mainNode = mainNode.Define(
      "jet_Zll_probe_index_NOSYS",
      [](const std::vector<unsigned long>& indices) {
        return indices.empty() ? -1 : static_cast<int>(indices.front());
      },
      {"jets_ptOrderIndex_NOSYS"});
  mainNode = mainNode.Define(
      "jet_Zll_probe_pt_interval",
      [](int index, const std::vector<float>& pt) {
        if (index < 0 || static_cast<std::size_t>(index) >= pt.size()) return -1;
        const float value = pt[static_cast<std::size_t>(index)] / 1000.f;
        if (value >= 20.f && value < 50.f) return 1;
        if (value >= 50.f && value < 100.f) return 2;
        if (value >= 100.f && value < 150.f) return 3;
        if (value >= 150.f && value < 300.f) return 4;
        return -1;
      },
      {"jet_Zll_probe_index_NOSYS", "jet_pt_NOSYS"});
  mainNode = mainNode.Define(
      "jet_Zll_probe_GN2_pcbt_rank",
      [](const std::vector<double>& ranks) {
        return ranks.empty() ? -1 : static_cast<int>(ranks.front());
      },
      {"jet_GN2v01_Continuous_quantile_NOSYS"});

  for (const auto* probability : {"pb", "pc", "pu", "ptau"}) {
    const std::string output = std::string("jet_Zll_probe_GN2_") + probability;
    const std::string input = std::string("jet_GN2v01_") + probability;
    mainNode = mainNode.Define(
        output, CommonVariables::gn2ProbabilityAtIndex,
        {input, "jet_Zll_probe_index_NOSYS"});
  }
  mainNode = mainNode.Define(
      "jet_Zll_probe_GN2_plight", CommonVariables::gn2LightProbability,
      {"jet_Zll_probe_GN2_pu", "jet_Zll_probe_GN2_ptau"});
  mainNode = mainNode.Define(
      "jet_Zll_probe_GN2_probability_sum", CommonVariables::gn2ProbabilitySum,
      {"jet_Zll_probe_GN2_pb", "jet_Zll_probe_GN2_pc",
       "jet_Zll_probe_GN2_pu", "jet_Zll_probe_GN2_ptau"});
  mainNode = mainNode.Define(
      "jet_Zll_probe_GN2_probability_status", CommonVariables::gn2ProbabilityStatus,
      {"jet_Zll_probe_index_NOSYS", "jet_GN2v01_pb", "jet_GN2v01_pc",
       "jet_GN2v01_pu", "jet_GN2v01_ptau"});
  mainNode = mainNode.Define(
      "jet_Zll_probe_GN2_c_vs_u", CommonVariables::gn2CVsU,
      {"jet_Zll_probe_GN2_pc", "jet_Zll_probe_GN2_pu"});
  mainNode = mainNode.Define(
      "jet_Zll_probe_GN2_c_vs_light", CommonVariables::gn2CVsLight,
      {"jet_Zll_probe_GN2_pc", "jet_Zll_probe_GN2_plight"});
  mainNode = mainNode.Define(
      "jet_Zll_probe_GN2_log_c_over_light", CommonVariables::gn2LogCOverLight,
      {"jet_Zll_probe_GN2_pc", "jet_Zll_probe_GN2_plight"});
                                       
                                       
  // Since datasets were produced in different runs and this WP was later added check if the column exists and if not add it.
  // auto colNames = mainNode.GetColumnNames();
  // if (std::find(colNames.begin(), colNames.end(), "jet_GN2v01_FixedCutBEff_90_select") == colNames.end()){
  //   LOG(INFO) << "Adding variable: jet_GN2v01_FixedCutBEff_90_select\n";
  //   mainNode = mainNode.Define("jet_GN2v01_FixedCutBEff_90_select",
  //                                          CommonVariables::defineBTagWP<double>(-1.351f),
  //                                          {jetGN2Score});
  // }

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_100_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_100_select",
  //                                        CommonVariables::definePCBTagWP<double>({-1.351},'L'),
  //                                        {jetGN2Score});
  
  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_90_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_90_select",
  //                                        CommonVariables::definePCBTagWP<double>({-1.351,-0.396}),
  //                                        {jetGN2Score});

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_85_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_85_select",
  //                                        CommonVariables::definePCBTagWP<double>({-0.396,0.828}),
  //                                        {jetGN2Score});

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_77_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_77_select",
  //                                        CommonVariables::definePCBTagWP<double>({0.828,1.877}),
  //                                        {jetGN2Score});

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_70_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_70_select",
  //                                        CommonVariables::definePCBTagWP<double>({1.877,2.658}),
  //                                        {jetGN2Score});

  // LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_65_select\n";
  // mainNode = mainNode.Define("jet_GN2v01_PCBT_65_select",
  //                                        CommonVariables::definePCBTagWP<double>({2.658},'G'),
  //                                        {jetGN2Score});
  
  //std::string jet_SVMass = jet_SV1_masssvx //"jet_SV1Mass_NOSYS"; //"jet_SVMass"

  LOG(INFO) << "Adding variable: jet1_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet1_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(0),
                                         {"jet_SV1_masssvx","jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet2_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet2_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(1),
                                         {"jet_SV1_masssvx","jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet3_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet3_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(2),
                                         {"jet_SV1_masssvx","jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet4_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet4_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(3),
                                         {"jet_SV1_masssvx","jets_ptOrderIndex_NOSYS"});
  
                                                                            

  MultipleVariables::addVariableForNObjectsOrderedPt<float>(m_Calibrator,mainNode,"jet_pt_NOSYS","jets_ptOrderIndex_NOSYS",-1.f,1000.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(m_Calibrator,mainNode,"jet_eta","jets_ptOrderIndex_NOSYS",-10.f,1.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(m_Calibrator,mainNode,"jet_phi","jets_ptOrderIndex_NOSYS",4.f,1.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<double>(m_Calibrator,mainNode,jetGN2v01Quantile,"jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);
  
  // MultipleVariables::addVariableForNObjectsOrderedPt<double>(m_Calibrator,mainNode,"jet_GN2v01_PCBT_100_select","jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);
  // MultipleVariables::addVariableForNObjectsOrderedPt<double>(m_Calibrator,mainNode,"jet_GN2v01_PCBT_90_select","jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);
  // MultipleVariables::addVariableForNObjectsOrderedPt<double>(m_Calibrator,mainNode,"jet_GN2v01_PCBT_85_select","jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);
  // MultipleVariables::addVariableForNObjectsOrderedPt<double>(m_Calibrator,mainNode,"jet_GN2v01_PCBT_77_select","jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);
  // MultipleVariables::addVariableForNObjectsOrderedPt<double>(m_Calibrator,mainNode,"jet_GN2v01_PCBT_65_select","jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);

  //MultipleVariables::addVariableForNObjectsOrderedPt<double>(m_Calibrator,mainNode,jetGN2Score,"jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);
  // GN2 probabilities are float branches; keep per-jet projections in float to avoid reader mismatches
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(m_Calibrator,mainNode,"jet_GN2v01_pb","jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(m_Calibrator,mainNode,"jet_GN2v01_pc","jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(m_Calibrator,mainNode,"jet_GN2v01_pu","jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);


  // LOG(INFO) << "Adding variable: jet_topHad_SVMass_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "jet_topHad_SVMass_NOSYS",
  //                                        CommonVariables::variableFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
  //                                        {jet_SVMass, "topHad_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: jet_topLep_SVMass_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "jet_topLep_SVMass_NOSYS",
  //                                        CommonVariables::variableFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
  //                                        {jet_SVMass, "topLep_indexKLF_NOSYS"});
                                         
  // LOG(INFO) << "Adding variable: jet_W1_SVMass_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "jet_W1_SVMass_NOSYS",
  //                                        CommonVariables::variableFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
  //                                        {jet_SVMass, "W1_indexKLF_NOSYS"});    

  // LOG(INFO) << "Adding variable: jet_W2_SVMass_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "jet_W2_SVMass_NOSYS",
  //                                        CommonVariables::variableFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
  //                                        {jet_SVMass, "W2_indexKLF_NOSYS"}); 

  // LOG(INFO) << "Adding variable: KLFitter_llh_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "KLFitter_llh_NOSYS",
  //                                        CommonVariables::variableFromStaticIndex<float>(0,1.f,1.0f),
  //                                        {"klfitter_logLikelihood_NOSYS"});                                                                                                                

  if (!sample->isData()){
    LOG(INFO) << "Adding variable: jet1_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet1_Flavour_NOSYS",
                                          CommonVariables::variableAtPtIndex<int>(0,-1,1),
                                          {"jet_TruthFlavour", "jets_ptOrderIndex_NOSYS"});
    mainNode = mainNode.Define(
        "jet_Zll_probe_fit_flavour",
        [](int flavour) {
          if (flavour == 5) return 2;
          if (flavour == 4) return 1;
          return 0;
        },
        {"jet1_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: jet2_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet2_Flavour_NOSYS",
                                          CommonVariables::variableAtPtIndex<int>(1,-1,1),
                                          {"jet_TruthFlavour", "jets_ptOrderIndex_NOSYS"});

    LOG(INFO) << "Adding variable: jet3_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet3_Flavour_NOSYS",
                                          CommonVariables::variableAtPtIndex<int>(2,-1,1),
                                          {"jet_TruthFlavour", "jets_ptOrderIndex_NOSYS"});

    LOG(INFO) << "Adding variable: jet4_Flavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "jet4_Flavour_NOSYS",
                                          CommonVariables::variableAtPtIndex<int>(3,-1,1),
                                          {"jet_TruthFlavour", "jets_ptOrderIndex_NOSYS"}); }

    // LOG(INFO) << "Adding variable: jet_topHad_Flavour_NOSYS\n";
    // mainNode = m_Calibrator->systematicDefine(mainNode,
    //                                       "jet_topHad_Flavour_NOSYS",
    //                                       CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
    //                                       {"jet_TruthFlavour","topHad_indexKLF_NOSYS"});
    
    // LOG(INFO) << "Adding variable: jet_topLep_Flavour_NOSYS\n";
    // mainNode = m_Calibrator->systematicDefine(mainNode,
    //                                       "jet_topLep_Flavour_NOSYS",
    //                                       CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
    //                                       {"jet_TruthFlavour","topLep_indexKLF_NOSYS"});

    // LOG(INFO) << "Adding variable: jet_W1_Flavour_NOSYS\n";
    // mainNode = m_Calibrator->systematicDefine(mainNode,
    //                                       "jet_W1_Flavour_NOSYS",
    //                                       CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
    //                                       {"jet_TruthFlavour","W1_indexKLF_NOSYS"});

    // LOG(INFO) << "Adding variable: jet_W2_Flavour_NOSYS\n";
    // mainNode = m_Calibrator->systematicDefine(mainNode,
    //                                       "jet_W2_Flavour_NOSYS",
    //                                       CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
    //                                       {"jet_TruthFlavour","W2_indexKLF_NOSYS"});
  //   // }

  // MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_topHad",
  //                       "topHad_indexKLF_NOSYS",
  //                       "jet_pt_NOSYS", "jet_eta", "jet_phi");

  // MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_topLep",
  //                       "topLep_indexKLF_NOSYS",
  //                       "jet_pt_NOSYS", "jet_eta", "jet_phi");

  // MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_W1",
  //                       "W1_indexKLF_NOSYS",
  //                       "jet_pt_NOSYS", "jet_eta", "jet_phi");

  // MultipleVariables::addKinematics(m_Calibrator, mainNode, "jet_W2",
  //                       "W2_indexKLF_NOSYS",
  //                       "jet_pt_NOSYS", "jet_eta", "jet_phi");

  // LOG(INFO) << "Adding variable: ljets_SV_Mass_average_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "ljets_SV_Mass_average_NOSYS",
  //                                        MuonVariables::averageLightJetsSVMass,
  //                                        {jet_SVMass,"W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: three_jet_Mass_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "three_jet_Mass_NOSYS",
  //                                        CommonVariables::threeJetMass,
  //                                        {"jet_TLV_NOSYS","mu_TLV_NOSYS","el_TLV_NOSYS","pass_mujets_NOSYS","pass_ejets_NOSYS"});

  // LOG(INFO) << "Adding variable: nJets_bTagDl1d77_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "nJets_bTagDl1d77_NOSYS",
  //                                        CommonVariables::nBJets,
  //                                        {"jets_ptOrderIndex_NOSYS", "jet_DL1dv01_FixedCutBEff_77_select"});
                                
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define the common selection cuts ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  // LOG(INFO) << "Adding variable: Common_pass_3jet_mass_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Common_pass_3jet_mass_NOSYS",
  //                                        CommonCuts::isGreater<float,120>,
  //                                         {"three_jet_Mass_NOSYS"});

  LOG(INFO) << "Adding variable: Common_pass_met_NOSYS\n";
  mainNode = m_Calibrator->systematicDefine(mainNode,
                                         "Common_pass_met_NOSYS",
                                         CommonCuts::met,
                                         {"met_met_NOSYS"});
  
  // LOG(INFO) << "Adding variable: Common_pass_klf_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Common_pass_klf_NOSYS",
  //                                        CommonCuts::klfitterLH,
  //                                        {"klfitter_logLikelihood_NOSYS"});

  //   LOG(INFO) << "Adding variable: Common_pass_nbjets_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Common_pass_nbjets_NOSYS",
  //                                        CommonCuts::isEqual<int,2>,
  //                                         {"nJets_bTagDl1d77_NOSYS"});
        
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define the electron selection cuts ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  // Since datasets were produced in different runs and 2023 data has not yet good trigger SFs, etc we define this variable for this datasets.
  // Lambda funtion to return just true
  // If the trigger match branch exists (as char) create a bool alias for consumers expecting bool
  if (mainNode.HasColumn("globalTriggerMatch_NOSYS")){
    LOG(INFO) << "Adding variable: globalTriggerMatch_NOSYS_bool alias\\n";
    mainNode = m_Calibrator->systematicDefine(
      mainNode,
      "globalTriggerMatch_NOSYS_bool",
      [](const char& v){ return static_cast<bool>(v); },
      {"globalTriggerMatch_NOSYS"}); }
  // } else {
  //   LOG(INFO) << "globalTriggerMatch_NOSYS not found; adding default true bool\\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "globalTriggerMatch_NOSYS_bool",
  //                                        CommonCuts::returnTrue,
  //                                        {"pass_ejets_NOSYS"});
  // }

  // LOG(INFO) << "Adding variable: Electron_pass_triggers_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_triggers_NOSYS",
  //                                        ElectronSelection::triggers,
  //                                        {"trigPassed_HLT_e60_lhmedium_L1EM22VHI", "trigPassed_HLT_e140_lhloose_L1EM22VHI","trigPassed_HLT_e26_lhtight_ivarloose_L1EM22VHI",
  //                                        "trigPassed_HLT_e26_lhtight_nod0_ivarloose","trigPassed_HLT_e140_lhloose_nod0","trigPassed_HLT_e60_lhmedium_nod0"});

  // LOG(INFO) << "Adding variable: Electron_pass_basic_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_basic_NOSYS",
  //                                        ZllSelection::basic,
  //                                        {"pass_OSee_NOSYS", "nElectrons_tight_NOSYS","nJets_good_NOSYS","Electron_pass_triggers_NOSYS","globalTriggerMatch_NOSYS_bool"});

  // LOG(INFO) << "Adding variable: Electron_pass_transverseMass_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_transverseMass_NOSYS",
  //                                        CommonCuts::transverseMass,
  //                                        {"el_transMass_NOSYS", "el_ptOrderIndex_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_pt_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_pt_NOSYS",
  //                                        ElectronSelection::electronPt,
  //                                        {"el_pt_NOSYS", "el_ptOrderIndex_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_bleptag_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_bleptag_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_65_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_bhadtag_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_bhadtag_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_65_select","topHad_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_probetag_WP65_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_probetag_WP65_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_65_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP65_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_probetag_PCBTWP65_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_PCBT_65_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_probetag_WP70_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_probetag_WP70_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_70_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP70_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_probetag_PCBTWP70_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_PCBT_70_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_probetag_WP77_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_probetag_WP77_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_77_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP77_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_probetag_PCBTWP77_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_PCBT_77_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_probetag_WP85_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_probetag_WP85_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_85_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP85_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_probetag_PCBTWP85_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_PCBT_85_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_probetag_WP90_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_probetag_WP90_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_90_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP90_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_probetag_PCBTWP90_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_PCBT_90_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP100_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Electron_pass_probetag_PCBTWP100_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_PCBT_100_select","topLep_indexKLF_NOSYS"});

  // if (!sample->isData()){
  //   LOG(INFO) << "Adding variable: Electron_pass_lFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Electron_pass_lFlavour_NOSYS",
  //                                         CommonCuts::lFlavour,
  //                                         {"jet_topLep_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Electron_pass_cFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Electron_pass_cFlavour_NOSYS",
  //                                         CommonCuts::cFlavour,
  //                                         {"jet_topLep_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Electron_pass_bFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Electron_pass_bFlavour_NOSYS",
  //                                         CommonCuts::bFlavour,
  //                                         {"jet_topLep_Flavour_NOSYS"});
  // }

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define the muon selection cuts ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

// LOG(INFO) << "Adding variable: Muon_pass_triggers_NOSYS\n";
//   mainNode = m_Calibrator->systematicDefine(mainNode,
//                                          "Muon_pass_triggers_NOSYS",
//                                          MuonSelection::triggers,
//                                          {"trigPassed_HLT_e60_lhmedium_L1EM22VHI", "trigPassed_HLT_e140_lhloose_L1EM22VHI","trigPassed_HLT_e26_lhtight_ivarloose_L1EM22VHI",
//                                          "trigPassed_HLT_e26_lhtight_nod0_ivarloose","trigPassed_HLT_e140_lhloose_nod0","trigPassed_HLT_e60_lhmedium_nod0"});
//   LOG(INFO) << "Adding variable: Muon_pass_triggers_NOSYS\n";
//   mainNode = m_Calibrator->systematicDefine(mainNode,
//                                          "Muon_pass_triggers_NOSYS",
//                                          MuonSelection::triggers,
//                                          {"trigPassed_HLT_mu24_ivarmedium_L1MU14FCH", "trigPassed_HLT_mu50_L1MU14FCH",
//                                          "trigPassed_HLT_mu50","trigPassed_HLT_mu26_ivarmedium"});

//   LOG(INFO) << "Adding variable: Muon_pass_basic_NOSYS\n";
//   mainNode = m_Calibrator->systematicDefine(mainNode,
//                                          "Muon_pass_basic_NOSYS",
//                                          ZllSelection::basic,
//                                          {"pass_OSmumu_NOSYS", "nMuons_tight_NOSYS","nJets_good_NOSYS","Muon_pass_triggers_NOSYS","globalTriggerMatch_NOSYS_bool"});

//   LOG(INFO) << "Adding variable: Muon_pass_transverseMass_NOSYS\n";
//   mainNode = m_Calibrator->systematicDefine(mainNode,
//                                          "Muon_pass_transverseMass_NOSYS",
//                                          CommonCuts::transverseMass,
//                                          {"mu_transMass_NOSYS", "mu_ptOrderIndex_NOSYS"});

//   LOG(INFO) << "Adding variable: Muon_pass_pt_NOSYS\n";
//   mainNode = m_Calibrator->systematicDefine(mainNode,
//                                          "Muon_pass_pt_NOSYS",
//                                          MuonSelection::muonPt,
//                                          {"mu_pt_NOSYS", "mu_ptOrderIndex_NOSYS"});

//   LOG(INFO) << "Adding variable: Zll_pass_basic_NOSYS\n";

//   mainNode = m_Calibrator->systematicDefine(
//     mainNode,
//     "Zll_pass_basic_NOSYS",
//     [](bool mu_basic, bool mu_pt, char os_mumu,
//       bool el_basic, bool el_pt, char os_ee
//       ) {

//       bool pass_mumu = os_mumu && mu_basic && mu_pt;
//       bool pass_ee   = os_ee   && el_basic && el_pt;

//       return (pass_mumu || pass_ee);
//     },
//     {
//       "Muon_pass_basic_NOSYS",
//       "Muon_pass_pt_NOSYS",
//       "pass_OSmumu_NOSYS",
//       "Electron_pass_basic_NOSYS",
//       "Electron_pass_pt_NOSYS",
//       "pass_OSee_NOSYS"
//     }
// );
// LOG(INFO) << "Adding variable: pass_OSll_NOSYS\n";

//   mainNode = m_Calibrator->systematicDefine(
//     mainNode,
//     "pass_OSll_NOSYS",
//     [](char os_mumu,
//       char os_ee
//       ) {
//       return bool (os_mumu || os_ee);
//     },
//     {
//       "pass_OSmumu_NOSYS",
//       "pass_OSee_NOSYS"
//     }
// );

//   LOG(INFO) << "Adding variable: Zll_pass_dilepton_mass_NOSYS\n";
//   mainNode = m_Calibrator->systematicDefine(mainNode,
//                                          "Zll_pass_dilepton_mass_NOSYS",
//                                           ZllSelection::dileptonMass,
//                                          {"sorted_el_TLV_NOSYS","sorted_mu_TLV_NOSYS"});

//   LOG(INFO) << "Adding variable: Zll_pass_Zpt_NOSYS\n";
//   mainNode = m_Calibrator->systematicDefine(mainNode,
//                                          "Zll_pass_Zpt_NOSYS",
//                                           ZllSelection::Zpt,
//                                          {"sorted_el_TLV_NOSYS","sorted_mu_TLV_NOSYS"});                                       

  if (!sample->isData()){
    LOG(INFO) << "Adding variable: Zll_pass_jet1_lFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Zll_pass_jet1_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet1_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Zll_pass_jet1_cFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Zll_pass_jet1_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet1_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Zll_pass_jet1_bFlavour_NOSYS\n";
    mainNode = m_Calibrator->systematicDefine(mainNode,
                                          "Zll_pass_jet1_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet1_Flavour_NOSYS"});
  }                                       
  // LOG(INFO) << "Adding variable: SingleLepton_pass_triggers_NOSYS\n";

  // auto orTriggers = [](bool e_pass, bool mu_pass) {
  //     return bool (e_pass || mu_pass);
  // };

  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                           "SingleLepton_pass_triggers_NOSYS",
  //                           orTriggers,
  //                           {"Electron_pass_triggers_NOSYS", "Muon_pass_triggers_NOSYS"});                                        

  // LOG(INFO) << "Adding variable: Muon_pass_bleptag_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_bleptag_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_65_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_bhadtag_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_bhadtag_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_65_select","topHad_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_bleptag70_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_bleptag70_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_70_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_bhadtag70_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_bhadtag70_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_70_select","topHad_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_bleptag77_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_bleptag77_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_77_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_bhadtag77_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_bhadtag77_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_77_select","topHad_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_bleptag85_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_bleptag85_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_85_select","topLep_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_bhadtag85_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_bhadtag85_NOSYS",
  //                                        CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
  //                                        {"jet_GN2v01_FixedCutBEff_85_select","topHad_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_2bT_WP65_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_2bT_WP65_NOSYS",
  //                                        MuonSelection::bothLightJetsTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_2bT_WP70_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_2bT_WP70_NOSYS",
  //                                        MuonSelection::bothLightJetsTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_2bT_WP77_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_2bT_WP77_NOSYS",
  //                                        MuonSelection::bothLightJetsTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_2bT_WP85_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_2bT_WP85_NOSYS",
  //                                        MuonSelection::bothLightJetsTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_2bT_WP90_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_2bT_WP90_NOSYS",
  //                                        MuonSelection::bothLightJetsTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_1bT_WP65_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_1bT_WP65_NOSYS",
  //                                        MuonSelection::exactlyOneLightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_1bT_WP70_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_1bT_WP70_NOSYS",
  //                                        MuonSelection::exactlyOneLightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_1bT_WP77_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_1bT_WP77_NOSYS",
  //                                        MuonSelection::exactlyOneLightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_1bT_WP85_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_1bT_WP85_NOSYS",
  //                                        MuonSelection::exactlyOneLightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_1bT_WP90_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_1bT_WP90_NOSYS",
  //                                        MuonSelection::exactlyOneLightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});
                                         
  // LOG(INFO) << "Adding variable: Muon_pass_0bT_WP65_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_0bT_WP65_NOSYS",
  //                                        MuonSelection::noLightJetsTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_0bT_WP70_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_0bT_WP70_NOSYS",
  //                                        MuonSelection::noLightJetsTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_0bT_WP77_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_0bT_WP77_NOSYS",
  //                                        MuonSelection::noLightJetsTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_0bT_WP85_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_0bT_WP85_NOSYS",
  //                                        MuonSelection::noLightJetsTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_0bT_WP90_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_0bT_WP90_NOSYS",
  //                                        MuonSelection::noLightJetsTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});                                      

  // if (!sample->isData()){

  //   LOG(INFO) << "Adding variable: Muon_pass_jetW1_lFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_jetW1_lFlavour_NOSYS",
  //                                         CommonCuts::lFlavour,
  //                                         {"jet_W1_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Muon_pass_jetW1_cFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_jetW1_cFlavour_NOSYS",
  //                                         CommonCuts::cFlavour,
  //                                         {"jet_W1_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Muon_pass_jetW1_bFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_jetW1_bFlavour_NOSYS",
  //                                         CommonCuts::bFlavour,
  //                                         {"jet_W1_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Muon_pass_jetW2_lFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_jetW2_lFlavour_NOSYS",
  //                                         CommonCuts::lFlavour,
  //                                         {"jet_W2_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Muon_pass_jetW2_cFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_jetW2_cFlavour_NOSYS",
  //                                         CommonCuts::cFlavour,
  //                                         {"jet_W2_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Muon_pass_jetW2_bFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_jetW2_bFlavour_NOSYS",
  //                                         CommonCuts::bFlavour,
  //                                         {"jet_W2_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Muon_pass_llFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_llFlavour_NOSYS",
  //                                         MuonSelection::llFlavour,
  //                                         {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Muon_pass_lcFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_lcFlavour_NOSYS",
  //                                         MuonSelection::lcFlavour,
  //                                         {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Muon_pass_clFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_clFlavour_NOSYS",
  //                                         MuonSelection::clFlavour,
  //                                         {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Muon_pass_lbFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_lbFlavour_NOSYS",
  //                                         MuonSelection::lbFlavour,
  //                                         {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"}); 

  //   LOG(INFO) << "Adding variable: Muon_pass_blFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_blFlavour_NOSYS",
  //                                         MuonSelection::blFlavour,
  //                                         {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});      

  //   LOG(INFO) << "Adding variable: Muon_pass_bcFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_bcFlavour_NOSYS",
  //                                         MuonSelection::bcFlavour,
  //                                         {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Muon_pass_cbFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_cbFlavour_NOSYS",
  //                                         MuonSelection::cbFlavour,
  //                                         {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Muon_pass_ccFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_ccFlavour_NOSYS",
  //                                         MuonSelection::ccFlavour,
  //                                         {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

  //   LOG(INFO) << "Adding variable: Muon_pass_bbFlavour_NOSYS\n";
  //   mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                         "Muon_pass_bbFlavour_NOSYS",
  //                                         MuonSelection::bbFlavour,
  //                                         {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});
  // }
  
  // LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP65_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W1Tag_WP65_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP65_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W2Tag_WP65_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_65_select","W2_indexKLF_NOSYS"});           

  // LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP70_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W1Tag_WP70_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP70_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W2Tag_WP70_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_70_select","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP77_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W1Tag_WP77_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP77_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W2Tag_WP77_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_77_select","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP85_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W1Tag_WP85_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP85_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W2Tag_WP85_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_85_select","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP90_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W1Tag_WP90_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP90_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W2Tag_WP90_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_FixedCutBEff_90_select","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP65_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W1Tag_PCBTWP65_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_PCBT_65_select","W1_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP65_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W2Tag_PCBTWP65_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_PCBT_65_select","W2_indexKLF_NOSYS"});           

  // LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP70_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W1Tag_PCBTWP70_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_PCBT_70_select","W1_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP70_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W2Tag_PCBTWP70_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_PCBT_70_select","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP77_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W1Tag_PCBTWP77_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_PCBT_77_select","W1_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP77_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W2Tag_PCBTWP77_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_PCBT_77_select","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP85_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W1Tag_PCBTWP85_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_PCBT_85_select","W1_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP85_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W2Tag_PCBTWP85_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_PCBT_85_select","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP90_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W1Tag_PCBTWP90_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_PCBT_90_select","W1_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP90_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W2Tag_PCBTWP90_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_PCBT_90_select","W2_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP100_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W1Tag_PCBTWP100_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_PCBT_100_select","W1_indexKLF_NOSYS"});

  // LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP100_NOSYS\n";
  // mainNode = m_Calibrator->systematicDefine(mainNode,
  //                                        "Muon_pass_W2Tag_PCBTWP100_NOSYS",
  //                                        MuonSelection::lightJetTagged,
  //                                        {"jet_GN2v01_PCBT_100_select","W2_indexKLF_NOSYS"});
  
  return mainNode;
}

ROOT::RDF::RNode ZllCalibrationFrame::defineVariablesNtuple(ROOT::RDF::RNode mainNode,
                                                    const std::shared_ptr<Sample>& sample,
                                                    const UniqueSampleID& id) {
  mainNode = this->defineVariables(mainNode, sample, id);
  return mainNode;
}

ROOT::RDF::RNode ZllCalibrationFrame::defineVariablesTruth(ROOT::RDF::RNode node,
                                                   const std::string& treeName,
                                                   const std::shared_ptr<Sample>& /*sample*/,
                                                   const UniqueSampleID& /*sampleID*/) {

  if (treeName != "parton") return node; // do not do anything for other trees ("truth" = parton truth)

  return node;
}

// Custom functions and variables
