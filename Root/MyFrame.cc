#include "MyFrame/MyFrame.h"

#include "FastFrames/DefineHelpers.h"
#include "FastFrames/UniqueSampleID.h"
#include "MyFrame/SelectionCuts.h"
#include "MyFrame/Variables.h"

ROOT::RDF::RNode MyFrame::defineVariables(ROOT::RDF::RNode mainNode,
                                              const UniqueSampleID& /*id*/) {

  // You can also use the UniqueSampleID object to apply a custom define
  // based on the sample:
  //   id.dsid() returns sample DSID
  //   id.campaign() returns sample campaign
  //   id.simulation() return simulation flavour
  // You can use it in your functions to apply only per sample define

  // we just wrap around the function into a lambda
  auto Select = [this](const std::vector<ROOT::Math::PtEtaPhiEVector>& fourVec,
                       const std::vector<char>& selected,
                       const std::vector<char>& btagged) {

    return this->passes4Jets50GeV1Btag(fourVec, selected, btagged);

  }; 

  // Add all the variables needed for the analysisx

  LOG(INFO) << "Adding variable: nElectrons_tight_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nElectrons_tight_NOSYS",
                                         CommonVariables::nGoodLeptons,
                                         {"el_TLV_NOSYS", "el_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: nMuons_tight_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nMuons_tight_NOSYS",
                                         CommonVariables::nGoodLeptons,
                                         {"mu_TLV_NOSYS", "mu_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: nJets_good_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nJets_good_NOSYS",
                                         CommonVariables::nGoodJets,
                                         {"jet_TLV_NOSYS", "jet_select_jvt_NOSYS","jet_select_or_NOSYS"});

  LOG(INFO) << "Adding variable: el_transMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el_transMass_NOSYS",
                                         CommonVariables::transverseMass,
                                         {"el_TLV_NOSYS", "met_met_NOSYS","met_phi_NOSYS"});           

  LOG(INFO) << "Adding variable: mu_transMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu_transMass_NOSYS",
                                         CommonVariables::transverseMass,
                                         {"mu_TLV_NOSYS", "met_met_NOSYS","met_phi_NOSYS"});  

  LOG(INFO) << "Adding variable: jets_ptOrderIndex_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jets_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodTwoSelec,
                                         {"jet_TLV_NOSYS", "jet_select_jvt_NOSYS","jet_select_or_NOSYS"});  
  
  LOG(INFO) << "Adding variable: el_ptOrderIndex_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodOneSelec,
                                         {"el_TLV_NOSYS", "el_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: mu_ptOrderIndex_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodOneSelec,
                                         {"mu_TLV_NOSYS", "mu_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: passed_atLeastOneBFromTopTagged_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "passed_atLeastOneBFromTopTagged_NOSYS",
                                         ElectronSelection::atLeastOneBFromTopTagged,
                                         {"b_from_tophad_jetIndex_NOSYS", "b_from_toplep_jetIndex_NOSYS","jets_ptOrderIndex_NOSYS",
                                         "jet_GN2v01_FixedCutBEff_65_select"});

  LOG(INFO) << "Adding variable: passed_atLeastOneBFromTopTaggedAlternative_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "passed_atLeastOneBFromTopTaggedAlternative_NOSYS",
                                         ElectronSelection::atLeastOneBFromTopTaggedAlternative,
                                         {"b_from_tophad_jetIndex_NOSYS", "b_from_toplep_jetIndex_NOSYS",
                                         "jet_GN2v01_FixedCutBEff_65_select"});

  LOG(INFO) << "Adding variable: tagJet_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "tagJet_SVMass_NOSYS",
                                         ElectronVariables::SVMassTaggedJet,
                                         {"passed_atLeastOneBFromTopTagged_NOSYS", "b_from_tophad_jetIndex_NOSYS", "b_from_toplep_jetIndex_NOSYS","jets_ptOrderIndex_NOSYS",
                                         "jet_GN2v01_FixedCutBEff_65_select","jet_SVMass_NOSYS"}); 

  LOG(INFO) << "Adding variable: testJet_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "testJet_SVMass_NOSYS",
                                         ElectronVariables::SVMassTestJet,
                                         {"passed_atLeastOneBFromTopTagged_NOSYS", "b_from_tophad_jetIndex_NOSYS", "b_from_toplep_jetIndex_NOSYS","jets_ptOrderIndex_NOSYS",
                                         "jet_GN2v01_FixedCutBEff_65_select","jet_SVMass_NOSYS"}); 

  LOG(INFO) << "Adding variable: testJetAlternative_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "testJetAlternative_SVMass_NOSYS",
                                         ElectronVariables::SVMassTestJetFromNtuple,
                                         {"passed_atLeastOneBFromTopTaggedAlternative_NOSYS", "b_from_tophad_jetIndex_NOSYS", "b_from_toplep_jetIndex_NOSYS",
                                         "jet_GN2v01_FixedCutBEff_65_select","jet_SVMass_NOSYS"});                                       

  LOG(INFO) << "Adding variable: passed_4j50GeV_1btag_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "passed_4j50GeV_1btag_NOSYS",
                                         Select,
                                         {"jet_TLV_NOSYS", "jet_select_or_NOSYS", "jet_GN2v01_FixedCutBEff_85_select"});

  // Define the electron selection cuts

  LOG(INFO) << "Adding variable: Electron_pass_triggers_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_triggers_NOSYS",
                                         ElectronSelection::triggers,
                                         {"trigPassed_HLT_e60_lhmedium_L1EM22VHI", "trigPassed_HLT_e140_lhloose_L1EM22VHI","trigPassed_HLT_e26_lhtight_ivarloose_L1EM22VHI",
                                         "trigPassed_HLT_e26_lhtight_nod0_ivarloose","trigPassed_HLT_e140_lhloose_nod0","trigPassed_HLT_e60_lhmedium_nod0"});

  LOG(INFO) << "Adding variable: Electron_pass_basic_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_basic_NOSYS",
                                         ElectronSelection::basic,
                                         {"pass_ejets_NOSYS", "nElectrons_tight_NOSYS","nJets_good_NOSYS","Electron_pass_triggers_NOSYS","globalTriggerMatch"});

  LOG(INFO) << "Adding variable: Electron_pass_transverseMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_transverseMass_NOSYS",
                                         ElectronSelection::transverseMass40,
                                         {"el_transMass_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_pt_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_pt_NOSYS",
                                         ElectronSelection::electronPt30,
                                         {"el_pt_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_met_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_met_NOSYS",
                                         ElectronSelection::met20,
                                         {"met_met_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_btag_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_btag_NOSYS",
                                         ElectronSelection::leadingJetBtag,
                                         {"jet_GN2v01_FixedCutBEff_85_select","jets_ptOrderIndex_NOSYS"});
  
  LOG(INFO) << "Adding variable: Electron_pass_klf_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_klf_NOSYS",
                                         ElectronSelection::klfitterLH,
                                         {"klfitter_logLikelihood_NOSYS"});
  

  // Define the muon selection cuts

  LOG(INFO) << "Adding variabMuon_pass_triggers_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_triggers_NOSYS",
                                         MuonSelection::triggers,
                                         {"trigPassed_HLT_mu24_ivarmedium_L1MU14FCH", "trigPassed_HLT_mu50_L1MU14FCH",
                                         "trigPassed_HLT_mu50","trigPassed_HLT_mu26_ivarmedium"});

  LOG(INFO) << "Adding variabMuon_pass_basic_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_basic_NOSYS",
                                         MuonSelection::basic,
                                         {"pass_mujets_NOSYS", "nMuons_tight_NOSYS","nJets_good_NOSYS","Muon_pass_triggers_NOSYS","globalTriggerMatch"});

  LOG(INFO) << "Adding variabMuon_pass_transverseMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_transverseMass_NOSYS",
                                         MuonSelection::transverseMass40,
                                         {"mu_transMass_NOSYS", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variabMuon_pass_pt_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_pt_NOSYS",
                                         MuonSelection::muonPt30,
                                         {"mu_pt_NOSYS", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variabMuon_pass_met_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_met_NOSYS",
                                         MuonSelection::met20,
                                         {"met_met_NOSYS"});

  LOG(INFO) << "Adding variabMuon_pass_btag_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_btag_NOSYS",
                                         MuonSelection::leadingJetBtag,
                                         {"jet_GN2v01_FixedCutBEff_85_select","jets_ptOrderIndex_NOSYS"});
  
  LOG(INFO) << "Adding variable: Muon_pass_klf_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_klf_NOSYS",
                                         MuonSelection::klfitterLH,
                                         {"klfitter_logLikelihood_NOSYS"});
  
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
