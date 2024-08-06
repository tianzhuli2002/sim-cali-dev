#include "MyFrame/MyFrame.h"
#include "FastFrames/DefineHelpers.h"
#include "FastFrames/UniqueSampleID.h"
#include "MyFrame/SelectionCuts.h"
#include "MyFrame/Variables.h"

ROOT::RDF::RNode MyFrame::defineVariables(ROOT::RDF::RNode mainNode,
                                              const std::shared_ptr<Sample>& /*sample*/,
                                              const UniqueSampleID& id) {

  // You can also use the UniqueSampleID object to apply a custom define
  // based on the sample:
  //   id.dsid() returns sample DSID
  //   id.campaign() returns sample campaign
  //   id.simulation() return simulation flavour
  // You can use it in your functions to apply only per sample define

  // Add all the variables needed for the analysisx
  LOG(INFO) << "You are running custom class: MyFrame"<<std::endl;

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Object multiplicity ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


  LOG(INFO) << "Adding variable: nElectrons_tight_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nElectrons_tight_NOSYS",
                                         CommonVariables::nGoodLeptons,
                                         {"el_pt_NOSYS", "el_select_tight_NOSYS","el_select_or_NOSYS"});

  LOG(INFO) << "Adding variable: nMuons_tight_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nMuons_tight_NOSYS",
                                         CommonVariables::nGoodLeptons,
                                         {"mu_pt_NOSYS", "mu_select_tight_NOSYS","mu_select_or_NOSYS"});

  LOG(INFO) << "Adding variable: nJets_good_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nJets_good_NOSYS",
                                         CommonVariables::nGoodJets,
                                         {"jet_pt_NOSYS", "jet_select_baselineJvt_NOSYS","jet_select_or_NOSYS"});

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Transverse mass of leptons ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


  LOG(INFO) << "Adding variable: el_transMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el_transMass_NOSYS",
                                         CommonVariables::transverseMass,
                                         {"el_pt_NOSYS", "el_phi","met_met_NOSYS","met_phi_NOSYS"});           

  LOG(INFO) << "Adding variable: mu_transMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu_transMass_NOSYS",
                                         CommonVariables::transverseMass,
                                         {"mu_pt_NOSYS", "mu_phi", "met_met_NOSYS","met_phi_NOSYS"});  

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Pt indices ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


  LOG(INFO) << "Adding variable: jets_ptOrderIndex_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jets_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodTwoSelec,
                                         {"jet_pt_NOSYS", "jet_select_baselineJvt_NOSYS","jet_select_or_NOSYS"});  
  
  LOG(INFO) << "Adding variable: el_ptOrderIndex_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodTwoSelec,
                                         {"el_pt_NOSYS", "el_select_tight_NOSYS","el_select_or_NOSYS"});

  LOG(INFO) << "Adding variable: mu_ptOrderIndex_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodTwoSelec,
                                         {"mu_pt_NOSYS", "mu_select_tight_NOSYS","mu_select_or_NOSYS"});

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Jet KLFitter indices ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  LOG(INFO) << "Adding variable: topHad_indexKLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "topHad_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"b_from_tophad_jetIndex_NOSYS"});
    
  LOG(INFO) << "Adding variable: topLep_indexKLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "topLep_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"b_from_toplep_jetIndex_NOSYS"});

  LOG(INFO) << "Adding variable: W1_indexKLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "W1_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"jet1_from_W_jetIndex_NOSYS"});

  LOG(INFO) << "Adding variable: W2_indexKLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "W2_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"jet2_from_W_jetIndex_NOSYS"});


  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Electron + Muon kinematics ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


  LOG(INFO) << "Adding variable: el1_pt_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el1_pt_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-1.f,1000.0f),
                                         {"el_pt_NOSYS", "el_ptOrderIndex_NOSYS"});
  
  LOG(INFO) << "Adding variable: el1_eta_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el1_eta_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-10.f,1.0f),
                                         {"el_eta", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el1_phi_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el1_phi_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,4.f,1.0f),
                                         {"el_phi", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el1_transMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el1_transMass_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-1.f,1.0f),
                                         {"el_transMass_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el1_passOR_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el1_passOR_NOSYS",
                                         CommonVariables::variableAtPtIndex<char>(0,2,1),
                                         {"el_select_or_NOSYS", "el_ptOrderIndex_NOSYS"});

  if (!id.isData()){
  LOG(INFO) << "Adding variable: el1_idSF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el1_idSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"el_id_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el1_recoSF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el1_recoSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"el_reco_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: el1_isolSF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el1_isolSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"el_isol_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});   
  }                                   

  LOG(INFO) << "Adding variable: mu1_pt_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu1_pt_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-1.f,1000.0f),
                                         {"mu_pt_NOSYS", "mu_ptOrderIndex_NOSYS"});
  
  LOG(INFO) << "Adding variable: mu1_eta_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu1_eta_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-10.f,1.0f),
                                         {"mu_eta", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu1_phi_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu1_phi_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,4.f,1.0f),
                                         {"mu_phi", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu1_transMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu1_transMass_NOSYS",
                                         CommonVariables::variableAtPtIndex<float>(0,-1.f,1.0f),
                                         {"mu_transMass_NOSYS", "mu_ptOrderIndex_NOSYS"});

  if (!id.isData()){
  LOG(INFO) << "Adding variable: mu1_recoSF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu1_recoSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"mu_reco_effSF_tight_NOSYS", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu1_isolSF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu1_isolSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"mu_isol_effSF_tight_NOSYS", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: mu1_ttvaSF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu1_ttvaSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"mu_TTVA_effSF_tight_NOSYS", "mu_ptOrderIndex_NOSYS"});
  }

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Jet kinematics + additional WPs ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  LOG(INFO) << "Adding variable: jet_GN2v01_FixedCutBEff_90_select\n";
  mainNode = mainNode.Define("jet_GN2v01_FixedCutBEff_90_select",
                                         CommonVariables::defineBTagWP<double>(-1.351),
                                         {"jet_btagScore_GN2v01_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_100_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_100_select",
                                         CommonVariables::definePCBTagWP<float>({-1.351},'L'),
                                         {"jet_btagScore_GN2v01_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_90_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_90_select",
                                         CommonVariables::definePCBTagWP<float>({-1.351,-0.396}),
                                         {"jet_btagScore_GN2v01_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_85_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_85_select",
                                         CommonVariables::definePCBTagWP<float>({-0.396,0.828}),
                                         {"jet_btagScore_GN2v01_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_77_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_77_select",
                                         CommonVariables::definePCBTagWP<float>({0.828,1.877}),
                                         {"jet_btagScore_GN2v01_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_70_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_70_select",
                                         CommonVariables::definePCBTagWP<float>({1.877,2.658}),
                                         {"jet_btagScore_GN2v01_NOSYS"});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_65_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_65_select",
                                         CommonVariables::definePCBTagWP<float>({2.658},'G'),
                                         {"jet_btagScore_GN2v01_NOSYS"});

  LOG(INFO) << "Adding variable: jet1_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet1_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(0),
                                         {"jet_SVMass_NOSYS","jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet2_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet2_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(1),
                                         {"jet_SVMass_NOSYS","jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet3_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet3_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(2),
                                         {"jet_SVMass_NOSYS","jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet4_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet4_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(3),
                                         {"jet_SVMass_NOSYS","jets_ptOrderIndex_NOSYS"});

  MultipleVariables::addVariableForNObjectsOrderedPt<float>(this,mainNode,"jet_pt_NOSYS","jets_ptOrderIndex_NOSYS",-1.f,1000.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(this,mainNode,"jet_eta","jets_ptOrderIndex_NOSYS",-10.f,1.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(this,mainNode,"jet_phi","jets_ptOrderIndex_NOSYS",4.f,1.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<double>(this,mainNode,"jet_btagScore_GN2v01_NOSYS","jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);

  LOG(INFO) << "Adding variable: jet_topHad_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jet_topHad_SVMass_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {"jet_SVMass_NOSYS", "topHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: jet_topLep_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jet_topLep_SVMass_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {"jet_SVMass_NOSYS", "topLep_indexKLF_NOSYS"});
                                         
  LOG(INFO) << "Adding variable: jet_W1_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jet_W1_SVMass_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {"jet_SVMass_NOSYS", "W1_indexKLF_NOSYS"});    

  LOG(INFO) << "Adding variable: jet_W2_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jet_W2_SVMass_NOSYS",
                                         CommonVariables::variableFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {"jet_SVMass_NOSYS", "W2_indexKLF_NOSYS"}); 

  LOG(INFO) << "Adding variable: KLFitter_llh_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "KLFitter_llh_NOSYS",
                                         CommonVariables::variableFromStaticIndex<float>(0,1.f,1.0f),
                                         {"klfitter_logLikelihood_NOSYS"});                                                                                                                

  if (!id.isData()){
    LOG(INFO) << "Adding variable: jet1_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet1_Flavour_NOSYS",
                                          CommonVariables::variableAtPtIndex<int>(0,-1,1),
                                          {"jet_TruthFlavour", "jets_ptOrderIndex_NOSYS"});

    LOG(INFO) << "Adding variable: jet2_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet2_Flavour_NOSYS",
                                          CommonVariables::variableAtPtIndex<int>(1,-1,1),
                                          {"jet_TruthFlavour", "jets_ptOrderIndex_NOSYS"});

    LOG(INFO) << "Adding variable: jet3_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet3_Flavour_NOSYS",
                                          CommonVariables::variableAtPtIndex<int>(2,-1,1),
                                          {"jet_TruthFlavour", "jets_ptOrderIndex_NOSYS"});

    LOG(INFO) << "Adding variable: jet4_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet4_Flavour_NOSYS",
                                          CommonVariables::variableAtPtIndex<int>(3,-1,1),
                                          {"jet_TruthFlavour", "jets_ptOrderIndex_NOSYS"}); 

    LOG(INFO) << "Adding variable: jet_topHad_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_topHad_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {"jet_TruthFlavour","topHad_indexKLF_NOSYS"});
    
    LOG(INFO) << "Adding variable: jet_topLep_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_topLep_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {"jet_TruthFlavour","topLep_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W1_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_W1_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {"jet_TruthFlavour","W1_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W2_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_W2_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {"jet_TruthFlavour","W2_indexKLF_NOSYS"});
    }

  MultipleVariables::addKinematics(this, mainNode, "jet_topHad",
                        "topHad_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(this, mainNode, "jet_topLep",
                        "topLep_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(this, mainNode, "jet_W1",
                        "W1_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(this, mainNode, "jet_W2",
                        "W2_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  LOG(INFO) << "Adding variable: ljets_SV_Mass_average_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "ljets_SV_Mass_average_NOSYS",
                                         MuonVariables::averageLightJetsSVMass,
                                         {"jet_SVMass_NOSYS","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: three_jet_Mass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "three_jet_Mass_NOSYS",
                                         CommonVariables::threeJetMass,
                                         {"jet_TLV_NOSYS","mu_TLV_NOSYS","el_TLV_NOSYS","pass_mujets_NOSYS","pass_ejets_NOSYS"});

  LOG(INFO) << "Adding variable: nJets_bTagDl1d77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nJets_bTagDl1d77_NOSYS",
                                         CommonVariables::nBJets,
                                         {"jets_ptOrderIndex_NOSYS", "jet_DL1dv01_FixedCutBEff_77_select"});
                                
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define the common selection cuts ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  LOG(INFO) << "Adding variable: Common_pass_3jet_mass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Common_pass_3jet_mass_NOSYS",
                                         CommonCuts::isGreater<float,120>,
                                          {"three_jet_Mass_NOSYS"});

  LOG(INFO) << "Adding variable: Common_pass_met_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Common_pass_met_NOSYS",
                                         CommonCuts::met,
                                         {"met_met_NOSYS"});
  
  LOG(INFO) << "Adding variable: Common_pass_klf_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Common_pass_klf_NOSYS",
                                         CommonCuts::klfitterLH,
                                         {"klfitter_logLikelihood_NOSYS"});

    LOG(INFO) << "Adding variable: Common_pass_nbjets_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Common_pass_nbjets_NOSYS",
                                         CommonCuts::isEqual<int,2>,
                                          {"nJets_bTagDl1d77_NOSYS"});
        
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define the electron selection cuts ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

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
                                         {"pass_ejets_NOSYS", "nElectrons_tight_NOSYS","nJets_good_NOSYS","Electron_pass_triggers_NOSYS","globalTriggerMatch_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_transverseMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_transverseMass_NOSYS",
                                         CommonCuts::transverseMass,
                                         {"el_transMass_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_pt_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_pt_NOSYS",
                                         ElectronSelection::electronPt,
                                         {"el_pt_NOSYS", "el_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_bleptag_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_bleptag_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_bhadtag_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_bhadtag_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","topHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP65_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP65_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP65_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP65_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_65_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP70_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_70_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP70_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_70_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP77_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_77_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP77_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_77_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP85_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_85_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP85_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_85_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP90_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP90_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_90_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP90_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP90_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_90_select","topLep_indexKLF_NOSYS"});

  if (!id.isData()){
    LOG(INFO) << "Adding variable: Electron_pass_lFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Electron_pass_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_topLep_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Electron_pass_cFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Electron_pass_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_topLep_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Electron_pass_bFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Electron_pass_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_topLep_Flavour_NOSYS"});
  }

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define the muon selection cuts ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  LOG(INFO) << "Adding variable: Muon_pass_triggers_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_triggers_NOSYS",
                                         MuonSelection::triggers,
                                         {"trigPassed_HLT_mu24_ivarmedium_L1MU14FCH", "trigPassed_HLT_mu50_L1MU14FCH",
                                         "trigPassed_HLT_mu50","trigPassed_HLT_mu26_ivarmedium"});

  LOG(INFO) << "Adding variable: Muon_pass_basic_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_basic_NOSYS",
                                         MuonSelection::basic,
                                         {"pass_mujets_NOSYS", "nMuons_tight_NOSYS","nJets_good_NOSYS","Muon_pass_triggers_NOSYS","globalTriggerMatch_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_transverseMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_transverseMass_NOSYS",
                                         CommonCuts::transverseMass,
                                         {"mu_transMass_NOSYS", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_pt_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_pt_NOSYS",
                                         MuonSelection::muonPt,
                                         {"mu_pt_NOSYS", "mu_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bleptag_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bhadtag_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","topHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bleptag70_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_70_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bhadtag70_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_70_select","topHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bleptag77_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_77_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bhadtag77_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_77_select","topHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bleptag85_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_85_select","topLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bhadtag85_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_85_select","topHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP65_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP65_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP70_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP77_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP85_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP90_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP90_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_PCBTWP65_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_PCBTWP65_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_PCBT_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_PCBTWP70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_PCBTWP70_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_PCBT_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_PCBTWP77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_PCBTWP77_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_PCBT_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_PCBTWP85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_PCBTWP85_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_PCBT_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_PCBTWP90_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_PCBTWP90_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_PCBT_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP65_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP65_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP70_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP77_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP85_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP90_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP90_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_PCBTWP65_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_PCBTWP65_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_PCBT_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_PCBTWP70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_PCBTWP70_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_PCBT_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_PCBTWP77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_PCBTWP77_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_PCBT_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_PCBTWP85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_PCBTWP85_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_PCBT_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_PCBTWP90_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_PCBTWP90_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_PCBT_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});
                                         
  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP65_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP65_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP70_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP77_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP85_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP90_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP90_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_PCBTWP65_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_PCBTWP65_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_PCBT_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_PCBTWP70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_PCBTWP70_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_PCBT_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_PCBTWP77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_PCBTWP77_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_PCBT_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_PCBTWP85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_PCBTWP85_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_PCBT_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_PCBTWP90_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_PCBTWP90_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_PCBT_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});                                       

  if (!id.isData()){

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_lFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW1_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_W1_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_cFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW1_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_W1_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_bFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW1_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_W1_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_lFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW2_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_cFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW2_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_bFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW2_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_llFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_llFlavour_NOSYS",
                                          MuonSelection::llFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_lcFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_lcFlavour_NOSYS",
                                          MuonSelection::lcFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_clFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_clFlavour_NOSYS",
                                          MuonSelection::clFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_lbFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_lbFlavour_NOSYS",
                                          MuonSelection::lbFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"}); 

    LOG(INFO) << "Adding variable: Muon_pass_blFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_blFlavour_NOSYS",
                                          MuonSelection::blFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});      

    LOG(INFO) << "Adding variable: Muon_pass_bcFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_bcFlavour_NOSYS",
                                          MuonSelection::bcFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_cbFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_cbFlavour_NOSYS",
                                          MuonSelection::cbFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_ccFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_ccFlavour_NOSYS",
                                          MuonSelection::ccFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_bbFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_bbFlavour_NOSYS",
                                          MuonSelection::bbFlavour,
                                          {"jet_W1_Flavour_NOSYS","jet_W2_Flavour_NOSYS"});
  }
  
  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP65_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP65_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP65_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP65_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W2_indexKLF_NOSYS"});           

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP70_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP70_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP77_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP77_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP85_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP85_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP90_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP90_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP90_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP90_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP65_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP65_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_65_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP65_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP65_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_65_select","W2_indexKLF_NOSYS"});           

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP70_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_70_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP70_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP70_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_70_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP77_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_77_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP77_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP77_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_77_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP85_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_85_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP85_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP85_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_85_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP90_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP90_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_90_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP90_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP90_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_90_select","W2_indexKLF_NOSYS"});

  return mainNode;
}

ROOT::RDF::RNode MyFrame::defineVariablesNtuple(ROOT::RDF::RNode mainNode,
                                                    const std::shared_ptr<Sample>& sample,
                                                    const UniqueSampleID& id) {
  mainNode = this->defineVariables(mainNode, sample, id);
  return mainNode;
}

ROOT::RDF::RNode MyFrame::defineVariablesTruth(ROOT::RDF::RNode node,
                                                   const std::string& treeName,
                                                   const std::shared_ptr<Sample>& /*sample*/,
                                                   const UniqueSampleID& /*sampleID*/) {

  if (treeName != "parton") return node; // do not do anything for other trees ("truth" = parton truth)

  return node;
}

// Custom functions and variables
