#include "MyFrame/MyFrame.h"

#include "FastFrames/DefineHelpers.h"
#include "FastFrames/UniqueSampleID.h"

ROOT::RDF::RNode MyFrame::defineVariables(ROOT::RDF::RNode mainNode,
                                              const UniqueSampleID& /*id*/) {

  // You can also use the UniqueSampleID object to apply a custom define
  // based on the sample:
  //   id.dsid() returns sample DSID
  //   id.campaign() returns sample campaign
  //   id.simulation() return simulation flavour
  // You can use it in your functions to apply only per sample define

  auto LeadingJetPt = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& jets,
                         const std::vector<char>& passed) {
    auto sortedJets = DefineHelpers::sortedPassedVector(jets, passed);
    if (sortedJets.empty()) return -1.;
    return sortedJets.at(0).pt();    
  };

  // we just wrap around the function into a lambda
  auto Select = [this](const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                       const std::vector<char>& selected,
                       const std::vector<char>& btagged) {

    return this->passes4Jets50GeV1Btag(fourVec, selected, btagged);

  }; 

  auto nGoodLeptons = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                       const std::vector<char>& selected){
    return DefineHelpers::numberOfObjects(fourVec,25000,selected);
  };

  auto nGoodJets = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                       const std::vector<char>& selected1,
                       const std::vector<char>& selected2){
    return DefineHelpers::numberOfObjects(fourVec,25000,selected1,selected2);
  };

  auto indexPtOrderedGoodOneSelec = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                                    const std::vector<char>& selection){
    return DefineHelpers::sortedPassedIndices(fourVec,selection);
  };

  auto indexPtOrderedGoodTwoSelec = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                                    const std::vector<char>& selection1,
                                    const std::vector<char>& selection2){
    return DefineHelpers::sortedPassedIndices(fourVec,selection1,selection2);
  };

  auto transverseMass = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                         const float met_pt,
                         const float met_phi){
    
    std::vector<float> transverseMassVector{};
    for (auto& particle : fourVec){
      float particle_pt = particle.Pt();
      float particle_phi = particle.Phi();
      float deltaPhi = met_phi - particle_phi;
      float transverseMass = sqrt(2.0*particle_pt*met_pt*cos(1.0-deltaPhi));
      transverseMassVector.push_back(transverseMass);
    }

    return transverseMassVector;
  };

  auto sizeOfObjectPtVector = [](const std::vector<float>& ptVec,
                                 const std::vector<char>& selection){
    if (ptVec.size()==2) {
      std::cout<<"pt(0) = "<< ptVec[0] <<" pt(1) = "<< ptVec[1] <<std::endl;
      bool oneSelected = selection[0]==1;
      bool twoSelected = selection[1]==1;
      std::cout<<"selected(0) = "<< oneSelected <<" selected(1) = "<< twoSelected <<std::endl;
    }
    return ptVec.size();
  };

  LOG(INFO) << "Adding variable: leading_jet_pt_NOSYS\n";
  // add leading jet pT
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "leading_jet_pt_NOSYS", // name of the new column
                                         LeadingJetPt, // functor (function that is called)
                                         {"jet_TLV_NOSYS", "jet_select_or_NOSYS"}); // what it depends on

  LOG(INFO) << "Adding variable: nElectrons_tight_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nElectrons_tight_NOSYS",
                                         nGoodLeptons,
                                         {"el_TLV_NOSYS", "el_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: nMuons_tight_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nMuons_tight_NOSYS",
                                         nGoodLeptons,
                                         {"mu_TLV_NOSYS", "mu_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: nJets_good_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nJets_good_NOSYS",
                                         nGoodJets,
                                         {"jet_TLV_NOSYS", "jet_select_jvt_NOSYS","jet_select_or_NOSYS"});

  LOG(INFO) << "Adding variable: el_transMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el_transMass_NOSYS",
                                         transverseMass,
                                         {"el_TLV_NOSYS", "met_met_NOSYS","met_phi_NOSYS"});           

  LOG(INFO) << "Adding variable: mu_transMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu_transMass_NOSYS",
                                         transverseMass,
                                         {"mu_TLV_NOSYS", "met_met_NOSYS","met_phi_NOSYS"});  

  LOG(INFO) << "Adding variable: jets_ptOrderIndex_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jets_ptOrderIndex_NOSYS",
                                         indexPtOrderedGoodTwoSelec,
                                         {"jet_TLV_NOSYS", "jet_select_jvt_NOSYS","jet_select_or_NOSYS"});  
  
  LOG(INFO) << "Adding variable: el_ptOrderIndex_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el_ptOrderIndex_NOSYS",
                                         indexPtOrderedGoodOneSelec,
                                         {"el_TLV_NOSYS", "el_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: mu_ptOrderIndex_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu_ptOrderIndex_NOSYS",
                                         indexPtOrderedGoodOneSelec,
                                         {"mu_TLV_NOSYS", "mu_select_tight_NOSYS"});                                       
                                        
  LOG(INFO) << "Adding variable: el_vecSize_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el_vecSize_NOSYS",
                                         sizeOfObjectPtVector,
                                         {"el_pt_NOSYS","el_select_tight_NOSYS"});  

  LOG(INFO) << "Adding variable: passed_4j50GeV_1btag_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "passed_4j50GeV_1btag_NOSYS",
                                         Select,
                                         {"jet_TLV_NOSYS", "jet_select_or_NOSYS", "jet_GN2v01_FixedCutBEff_85_select"});

  return mainNode;
}

ROOT::RDF::RNode MyFrame::defineVariablesNtuple(ROOT::RDF::RNode mainNode,
                                                    const UniqueSampleID& /*id*/) {

  auto LeadingElectronPtTight = [](const std::vector<ROOT::Math::PtEtaPhiEVector>& electrons,
                                   const std::vector<char>& passed,
                                   const std::vector<char>& passedTight) {
    
    auto sortedElectrons = DefineHelpers::sortedPassedVector(electrons, passed, passedTight);
    if (sortedElectrons.empty()) return -1.;
    return sortedElectrons.at(0).pt();    
  };

  LOG(INFO) << "Adding variable: leading_tight_electron_pt_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "leading_tight_electron_pt_NOSYS", // name of the new column
                                         LeadingElectronPtTight, // functor (function that is called)
                                         {"el_TLV_NOSYS", "el_select_or_NOSYS", "el_select_tight_NOSYS"}); // what it depends on

  return mainNode;
}

ROOT::RDF::RNode MyFrame::defineVariablesTruth(ROOT::RDF::RNode node,
                                                   const std::shared_ptr<Truth>& truth,
                                                   const UniqueSampleID& /*sampleID*/) {

  if (truth->name() != "parton") return node; // do not do anything for other trees ("truth" = parton truth)
  // no systematics for truth
  // as i nany Define, we can pass as a simple string that will be Just-In-Time compiled
  LOG(INFO) << "Adding truth variable: Ttbar_MC_ttbar_beforeFSR_pt_GeV\n"; 
  node = node.Define("Ttbar_MC_ttbar_beforeFSR_pt_GeV", "Ttbar_MC_ttbar_beforeFSR_pt/1e3");

  return node;
}

bool MyFrame::passes4Jets50GeV1Btag(const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                                        const std::vector<char>& selected,
                                        const std::vector<char>& btagged) const {

  // we only want to select events where we have at least 4 jets, each with 50 GeV and at least one btag

  // first get the ordered indices of the selected jets (that passed the current selection)

  std::vector<std::size_t> sortedIndices = DefineHelpers::sortedPassedIndices(fourVec, selected);

  // now get the ordered vectors for four momentum and btagging
  std::vector<ROOT::Math::PtEtaPhiEVector> sortedTLV = DefineHelpers::vectorFromIndices(fourVec, sortedIndices);
  std::vector<char> sortedTag = DefineHelpers::vectorFromIndices(btagged, sortedIndices);

  // now we can loop over them and count number of correct indices
  std::size_t nJets(0);
  std::size_t nTags(0);
  for (std::size_t i = 0; i < sortedTLV.size(); ++i) {
    if (sortedTLV.at(i).pt() < 50e3) continue;
  
    nJets++;
    if (sortedTag.at(i)) nTags++;
  }

  return (nJets >= 4) && (nTags > 0);
}

// Custom functions and variables
