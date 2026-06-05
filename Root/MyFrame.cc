#include "MyFrame/MyFrame.h"
#include "FastFrames/DefineHelpers.h"
#include "FastFrames/UniqueSampleID.h"
#include "MyFrame/SelectionCuts.h"
#include "MyFrame/Variables.h"

ROOT::RDF::RNode MyFrame::defineVariables(ROOT::RDF::RNode mainNode,
                                              const std::shared_ptr<Sample>& sample,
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
  ////////////////////////////////////////////////////////////// Char to bool ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  auto colNames = mainNode.GetColumnNames();                                             
  if (std::find(colNames.begin(), colNames.end(), "globalTriggerMatch_NOSYS") != colNames.end()){
    LOG(INFO) << "Adding variable: globalTriggerMatch_bool_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "globalTriggerMatch_bool_NOSYS",
                                          CommonVariables::charToBool,
                                          {"globalTriggerMatch_NOSYS"}); 
  }else{
    LOG(INFO) << "Adding variable: globalTriggerMatch_bool_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "globalTriggerMatch_bool_NOSYS",
                                          CommonVariables::dummyBool,
                                          {}); 
  }
  
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Object multiplicity ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  LOG(INFO) << "Adding variable: nElectrons_tight_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nElectrons_tight_NOSYS",
                                         CommonVariables::nGoodLeptons,
                                         {"el_pt_NOSYS", "el_select_tight_NOSYS","el_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: nMuons_tight_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nMuons_tight_NOSYS",
                                         CommonVariables::nGoodLeptons,
                                         {"mu_pt_NOSYS", "mu_select_tight_NOSYS","mu_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: nJets_good_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "nJets_good_NOSYS",
                                         CommonVariables::nGoodJets,
                                         {"jet_pt_NOSYS", "jet_select_baselineJvt_NOSYS","jet_select_baselineJvt_NOSYS"});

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
                                         {"jet_pt_NOSYS", "jet_select_baselineJvt_NOSYS","jet_select_baselineJvt_NOSYS"});  
  
  LOG(INFO) << "Adding variable: el_ptOrderIndex_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodTwoSelec,
                                         {"el_pt_NOSYS", "el_select_tight_NOSYS","el_select_tight_NOSYS"});

  LOG(INFO) << "Adding variable: mu_ptOrderIndex_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "mu_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodTwoSelec,
                                         {"mu_pt_NOSYS", "mu_select_tight_NOSYS","mu_select_tight_NOSYS"});

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Jet KLFitter indices ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  LOG(INFO) << "Adding variable: bHad_indexKLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "bHad_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"KLFitter_bhad_jetIndex_NOSYS"});
    
  LOG(INFO) << "Adding variable: bLep_indexKLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "bLep_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"KLFitter_blep_jetIndex_NOSYS"});

  LOG(INFO) << "Adding variable: W1_indexKLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "W1_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"KLFitter_lq1_jetIndex_NOSYS"});

  LOG(INFO) << "Adding variable: W2_indexKLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "W2_indexKLF_NOSYS",
                                         CommonVariables::fromKLFToNtupleIndex,
                                         {"KLFitter_lq2_jetIndex_NOSYS"});

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Jet HyPER indices ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


  LOG(INFO) << "Adding variable: bHad_indexHyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "bHad_indexHyPER_NOSYS",
                                         CommonVariables::getHyPERbHadIndex,
                                         {"hyper_TtbarLJets_TopHad_Indices_NOSYS", "hyper_TtbarLJets_WHad_Indices_NOSYS"});
    
  LOG(INFO) << "Adding variable: bLep_indexHyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "bLep_indexHyPER_NOSYS",
                                         CommonVariables::getHyPERbLepIndex,
                                         {"hyper_TtbarLJets_TopLep_Indices_NOSYS"});

  LOG(INFO) << "Adding variable: W1_indexHyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "W1_indexHyPER_NOSYS",
                                         CommonVariables::getHyPERW1Index,
                                         {"hyper_TtbarLJets_WHad_Indices_NOSYS", "jet_pt_NOSYS"});

  LOG(INFO) << "Adding variable: W2_indexHyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "W2_indexHyPER_NOSYS",
                                         CommonVariables::getHyPERW2Index,
                                         {"hyper_TtbarLJets_WHad_Indices_NOSYS", "jet_pt_NOSYS"}); 


    //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Custom HyPER scores ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
      
  LOG(INFO) << "Adding variable: hyper_TtbarLJets_sumMult2_Score_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "hyper_TtbarLJets_sumMult2_Score_NOSYS",
                                         CommonVariables::sumMult2,
                                         {"hyper_TtbarLJets_TopHad_Score_NOSYS", "hyper_TtbarLJets_TopLep_Score_NOSYS", "hyper_TtbarLJets_WHad_Score_NOSYS"}); 

  LOG(INFO) << "Adding variable: hyper_TtbarLJets_mult3_Score_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "hyper_TtbarLJets_mult3_Score_NOSYS",
                                         CommonVariables::mult3,
                                         {"hyper_TtbarLJets_TopHad_Score_NOSYS", "hyper_TtbarLJets_TopLep_Score_NOSYS", "hyper_TtbarLJets_WHad_Score_NOSYS"}); 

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

  //passOR was a redundant variable, it was removed from the ntuples
  /*LOG(INFO) << "Adding variable: el1_passOR_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el1_passOR_NOSYS",
                                         CommonVariables::variableAtPtIndex<char>(0,2,1),
                                         {el_OR_flag, "el_ptOrderIndex_NOSYS"});*/
  
  //if (!id.isData()){
  //el1_id_effSF_tight_NOSYS not in the tuples
  /*LOG(INFO) << "Adding variable: el1_idSF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "el1_idSF_NOSYS",
                                         CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
                                         {"el_id_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});*/

  //el1_reco_effSF_tight_NOSYS not in the tuples                                        
  // LOG(INFO) << "Adding variable: el1_recoSF_NOSYS\n";
  // mainNode = MainFrame::systematicDefine(mainNode,
  //                                        "el1_recoSF_NOSYS",
  //                                        CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
  //                                        {"el_reco_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});

  // LOG(INFO) << "Adding variable: el1_isolSF_NOSYS\n";
  // mainNode = MainFrame::systematicDefine(mainNode,
  //                                        "el1_isolSF_NOSYS",
  //                                        CommonVariables::leptonSFAtPtIndex<float, float>(0,1.0),
  //                                        {"el_isol_effSF_tight_NOSYS", "el_ptOrderIndex_NOSYS"});   
  // }                                   
  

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


  if (!(sample->isData())){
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

  const char* jetGN2Score = "jet_GN2v01";
  // Since datasets were produced in different runs and this WP was later added check if the column exists and if not add it.
  
  if (std::find(colNames.begin(), colNames.end(), "jet_GN2v01_FixedCutBEff_90_select") == colNames.end()){
    LOG(INFO) << "Adding variable: jet_GN2v01_FixedCutBEff_90_select\n";
    mainNode = mainNode.Define("jet_GN2v01_FixedCutBEff_90_select",
                                           CommonVariables::defineBTagWP<float>(-1.340f),
                                           {jetGN2Score});
  }

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_100_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_100_select",
                                         CommonVariables::definePCBTagWP<float>({-1.340},'L'),
                                         {jetGN2Score});
  
  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_90_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_90_select",
                                         CommonVariables::definePCBTagWP<float>({-1.340,-0.378}),
                                         {jetGN2Score});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_85_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_85_select",
                                         CommonVariables::definePCBTagWP<float>({-0.378,0.844}),
                                         {jetGN2Score});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_77_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_77_select",
                                         CommonVariables::definePCBTagWP<float>({0.844,1.892}),
                                         {jetGN2Score});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_70_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_70_select",
                                         CommonVariables::definePCBTagWP<float>({1.892,2.669}),
                                         {jetGN2Score});

  LOG(INFO) << "Adding variable: jet_GN2v01_PCBT_65_select\n";
  mainNode = mainNode.Define("jet_GN2v01_PCBT_65_select",
                                         CommonVariables::definePCBTagWP<float>({2.669},'G'),
                                         {jetGN2Score});
  
  std::string jet_SVMass = "jet_SV1_masssvx"; //"jet_SVMass_NOSYS"

  LOG(INFO) << "Adding variable: jet1_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet1_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(0),
                                         {jet_SVMass,"jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet2_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet2_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(1),
                                         {jet_SVMass,"jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet3_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet3_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(2),
                                         {jet_SVMass,"jets_ptOrderIndex_NOSYS"});

  LOG(INFO) << "Adding variable: jet4_SVMass_NOSYS\n";
  mainNode = mainNode.Define("jet4_SVMass_NOSYS",
                                         CommonVariables::svMassAtPtIndex(3),
                                         {jet_SVMass,"jets_ptOrderIndex_NOSYS"});

  MultipleVariables::addVariableForNObjectsOrderedPt<float>(this,mainNode,"jet_pt_NOSYS","jets_ptOrderIndex_NOSYS",-1.f,1000.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(this,mainNode,"jet_eta","jets_ptOrderIndex_NOSYS",-10.f,1.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(this,mainNode,"jet_phi","jets_ptOrderIndex_NOSYS",4.f,1.0f,4);
  MultipleVariables::addVariableForNObjectsOrderedPt<float>(this,mainNode,jetGN2Score,"jets_ptOrderIndex_NOSYS",-30.f,1.0f,4);

  LOG(INFO) << "Adding variable: jet_bHad_KLF_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jet_bHad_KLF_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "bHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: jet_bHad_HyPER_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jet_bHad_HyPER_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "bHad_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: jet_bLep_KLF_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jet_bLep_KLF_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "bLep_indexKLF_NOSYS"});
  
  LOG(INFO) << "Adding variable: jet_bLep_HyPER_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jet_bLep_HyPER_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "bLep_indexHyPER_NOSYS"});                                       

  LOG(INFO) << "Adding variable: jet_W1_KLF_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jet_W1_KLF_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "W1_indexKLF_NOSYS"});    

  LOG(INFO) << "Adding variable: jet_W1_HyPER_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jet_W1_HyPER_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "W1_indexHyPER_NOSYS"}); 

  LOG(INFO) << "Adding variable: jet_W2_KLF_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jet_W2_KLF_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "W2_indexKLF_NOSYS"}); 

  LOG(INFO) << "Adding variable: jet_W2_HyPER_SVMass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "jet_W2_HyPER_SVMass_NOSYS",
                                         ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f,1.0f),
                                         {jet_SVMass, "W2_indexHyPER_NOSYS"}); 

  LOG(INFO) << "Adding variable: KLFitter_llh_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "KLFitter_llh_NOSYS",
                                         CommonVariables::variableFromStaticIndex<float>(0,1.f,1.0f),
                                         {"KLFitter_logLikelihood_NOSYS"});   
                                         
  LOG(INFO) << "Adding variable: HyPER_class_score_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                              "HyPER_class_score_NOSYS",
                              CommonVariables::returnValue,
                              {"hyper_TtbarLJets_Classification_Score_NOSYS"});

  
                                
  if (!(sample->isData())){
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

    LOG(INFO) << "Adding variable: jet_bHad_KLF_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_bHad_KLF_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {"jet_TruthFlavour","bHad_indexKLF_NOSYS"});
    
    LOG(INFO) << "Adding variable: jet_bLep_KLF_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_bLep_KLF_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {"jet_TruthFlavour","bLep_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W1_KLF_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_W1_KLF_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {"jet_TruthFlavour","W1_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W2_KLF_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_W2_KLF_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {"jet_TruthFlavour","W2_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_bHad_HyPER_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_bHad_HyPER_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {"jet_TruthFlavour","bHad_indexHyPER_NOSYS"});
    
    LOG(INFO) << "Adding variable: jet_bLep_HyPER_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_bLep_HyPER_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {"jet_TruthFlavour","bLep_indexHyPER_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W1_HyPER_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_W1_HyPER_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {"jet_TruthFlavour","W1_indexHyPER_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W2_HyPER_Flavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_W2_HyPER_Flavour_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1,1),
                                          {"jet_TruthFlavour","W2_indexHyPER_NOSYS"});
    }

    // Add GN2 scores
    LOG(INFO) << "Adding variable: jet_bHad_KLF_GN2_score_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_bHad_KLF_GN2_score_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<float,int>(-100,1),
                                          {jetGN2Score,"bHad_indexKLF_NOSYS"});
    
    LOG(INFO) << "Adding variable: jet_bLep_KLF_GN2_score_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_bLep_KLF_GN2_score_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<float,int>(-100,1),
                                          {jetGN2Score,"bLep_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W1_KLF_GN2_score_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_W1_KLF_GN2_score_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<float,int>(-100,1),
                                          {jetGN2Score,"W1_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W2_KLF_GN2_score_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_W2_KLF_GN2_score_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<float,int>(-100,1),
                                          {jetGN2Score,"W2_indexKLF_NOSYS"});

    LOG(INFO) << "Adding variable: jet_bHad_HyPER_GN2_score_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_bHad_HyPER_GN2_score_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<float,int>(-100,1),
                                          {jetGN2Score,"bHad_indexHyPER_NOSYS"});
    
    LOG(INFO) << "Adding variable: jet_bLep_HyPER_GN2_score_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_bLep_HyPER_GN2_score_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<float,int>(-100,1),
                                          {jetGN2Score,"bLep_indexHyPER_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W1_HyPER_GN2_score_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_W1_HyPER_GN2_score_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<float,int>(-100,1),
                                          {jetGN2Score,"W1_indexHyPER_NOSYS"});

    LOG(INFO) << "Adding variable: jet_W2_HyPER_GN2_score_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "jet_W2_HyPER_GN2_score_NOSYS",
                                          CommonVariables::variableFromIndexStoredInColumn<float,int>(-100,1),
                                          {jetGN2Score,"W2_indexHyPER_NOSYS"});
    


  MultipleVariables::addKinematics(this, mainNode, "jet_bHad_KLF",
                        "bHad_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(this, mainNode, "jet_bLep_KLF",
                        "bLep_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(this, mainNode, "jet_W1_KLF",
                        "W1_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(this, mainNode, "jet_W2_KLF",
                        "W2_indexKLF_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(this, mainNode, "jet_bHad_HyPER",
                        "bHad_indexHyPER_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(this, mainNode, "jet_bLep_HyPER",
                        "bLep_indexHyPER_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(this, mainNode, "jet_W1_HyPER",
                        "W1_indexHyPER_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  MultipleVariables::addKinematics(this, mainNode, "jet_W2_HyPER",
                        "W2_indexHyPER_NOSYS",
                        "jet_pt_NOSYS", "jet_eta", "jet_phi");

  LOG(INFO) << "Adding variable: ljets_SV_Mass_average_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "ljets_SV_Mass_average_KLF_NOSYS",
                                         MuonVariables::averageLightJetsSVMass,
                                         {jet_SVMass,"W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: ljets_SV_Mass_average_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "ljets_SV_Mass_average_HyPER_NOSYS",
                                         MuonVariables::averageLightJetsSVMass,
                                         {jet_SVMass,"W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: three_jet_Mass_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "three_jet_Mass_NOSYS",
                                         CommonVariables::threeJetMass,
                                         {"jet_TLV_NOSYS","mu_TLV_NOSYS","el_TLV_NOSYS","pass_mujets_NOSYS","pass_ejets_NOSYS"});

  //Dl1 info not in the tuples                                       
  // LOG(INFO) << "Adding variable: nJets_bTagDl1d77_NOSYS\n";
  // mainNode = MainFrame::systematicDefine(mainNode,
  //                                        "nJets_bTagDl1d77_NOSYS",
  //                                        CommonVariables::nBJets,
  //                                        {"jets_ptOrderIndex_NOSYS", "jet_DL1dv01_FixedCutBEff_77_select"});
           
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define the truth indices ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  if (!(sample->isData())){
    LOG(INFO) << "Adding variable: parton_truth_down_index_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "parton_truth_down_index_NOSYS",
                                          CommonVariables::getPartonTruthDown,
                                          {"event_jet_truth_idx"});
    
    LOG(INFO) << "Adding variable: parton_truth_up_index_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "parton_truth_up_index_NOSYS",
                                          CommonVariables::getPartonTruthUp,
                                          {"event_jet_truth_idx"});

    LOG(INFO) << "Adding variable: parton_truth_had_b_index_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "parton_truth_had_b_index_NOSYS",
                                          CommonVariables::getPartonTruthBHad,
                                          {"event_jet_truth_idx"});
    
    LOG(INFO) << "Adding variable: parton_truth_lep_b_index_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "parton_truth_lep_b_index_NOSYS",
                                          CommonVariables::getPartonTruthBLep,
                                          {"event_jet_truth_idx"});
  }

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define m(bl) ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  LOG(INFO) << "Adding variable: mass_bl_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                        "mass_bl_KLF_NOSYS",
                                        CommonVariables::massJetLepton,
                                        {"jet_TLV_NOSYS",
                                          "mu_TLV_NOSYS",
                                          "el_TLV_NOSYS",
                                          "bLep_indexKLF_NOSYS",
                                          "pass_mujets_NOSYS",
                                          "pass_ejets_NOSYS"});

  LOG(INFO) << "Adding variable: mass_bl_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                        "mass_bl_HyPER_NOSYS",
                                        CommonVariables::massJetLepton,
                                        {"jet_TLV_NOSYS",
                                          "mu_TLV_NOSYS",
                                          "el_TLV_NOSYS",
                                          "bLep_indexHyPER_NOSYS",
                                          "pass_mujets_NOSYS",
                                          "pass_ejets_NOSYS"});
  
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
                                         {"KLFitter_logLikelihood_NOSYS"});

  LOG(INFO) << "Adding variable: Common_pass_hyper_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Common_pass_hyper_NOSYS",
                                         CommonCuts::hyperScore,
                                         {"hyper_TtbarLJets_Classification_Score_NOSYS"});

  LOG(INFO) << "Adding variable: isTtbarSL_NOSYS\n";   
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "isTtbarSL_NOSYS",
                                         CommonVariables::isSampleTTbarSL(id.dsid()),
                                         {});
  
  if (!(sample->isData())){
    LOG(INFO) << "Adding variable: FM_events_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "FM_events_NOSYS",
                                          CommonCuts::fullyMatched,
                                          {"parton_truth_down_index_NOSYS", "parton_truth_up_index_NOSYS",
                                          "parton_truth_had_b_index_NOSYS","parton_truth_lep_b_index_NOSYS", "isTtbarSL_NOSYS"});
  } else {
    LOG(INFO) << "Adding variable: FM_events_NOSYS\n";
    auto dummySF = [](const char& dummy){(void)(dummy); return 1.0f;};                             
    mainNode = MainFrame::systematicDefine(mainNode,
                                         "FM_events_NOSYS",
                                         dummySF,
                                         {"pass_ejets_NOSYS"}); 
  }

  

  //   LOG(INFO) << "Adding variable: Common_pass_nbjets_NOSYS\n";
  // mainNode = MainFrame::systematicDefine(mainNode,
  //                                        "Common_pass_nbjets_NOSYS",
  //                                        CommonCuts::isEqual<int,2>,
  //                                         {"nJets_bTagDl1d77_NOSYS"});
        
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////// Define the electron selection cuts ////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

  // Since datasets were produced in different runs and 2023 data has not yet good trigger SFs, etc we define this variable for this datasets.
  // Lambda funtion to return just true
  if (std::find(colNames.begin(), colNames.end(), "globalTriggerEffSF_NOSYS") == colNames.end()){

    auto dummySF = [](const char& dummy){(void)(dummy); return 1.0f;};                             
    LOG(INFO) << "Adding variable: globalTriggerEffSF_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                         "globalTriggerEffSF_NOSYS",
                                         dummySF,
                                         {"pass_ejets_NOSYS"}); 
  }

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
                                         {"pass_ejets_NOSYS", "nElectrons_tight_NOSYS","nJets_good_NOSYS","Electron_pass_triggers_NOSYS","globalTriggerMatch_bool_NOSYS"});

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

  LOG(INFO) << "Adding variable: Electron_pass_bleptag_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_bleptag_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_bhadtag_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_bhadtag_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","bHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP65_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP65_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP65_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP65_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_65_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP70_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP70_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_70_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP70_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP70_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_70_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP77_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP77_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_77_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP77_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP77_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_77_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP85_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP85_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_85_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP85_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP85_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_85_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP90_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP90_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_90_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP90_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP90_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_90_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP100_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP100_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_100_select","bLep_indexKLF_NOSYS"});

  if (!(sample->isData())){
    LOG(INFO) << "Adding variable: Electron_pass_KLF_lFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Electron_pass_KLF_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_bLep_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Electron_pass_KLF_cFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Electron_pass_KLF_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_bLep_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Electron_pass_KLF_bFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Electron_pass_KLF_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_bLep_KLF_Flavour_NOSYS"});
    
  }

  LOG(INFO) << "Adding variable: Electron_pass_bleptag_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_bleptag_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_bhadtag_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_bhadtag_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","bHad_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP65_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP65_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP65_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP65_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_65_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP70_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP70_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_70_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP70_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP70_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_70_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP77_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP77_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_77_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP77_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP77_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_77_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP85_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP85_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_85_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP85_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP85_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_85_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_WP90_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_WP90_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_90_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP90_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP90_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_90_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Electron_pass_probetag_PCBTWP100_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Electron_pass_probetag_PCBTWP100_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_PCBT_100_select","bLep_indexHyPER_NOSYS"});

  if (!(sample->isData())){
    LOG(INFO) << "Adding variable: Electron_pass_HyPER_lFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Electron_pass_HyPER_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_bLep_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Electron_pass_HyPER_cFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Electron_pass_HyPER_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_bLep_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Electron_pass_HyPER_bFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Electron_pass_HyPER_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_bLep_HyPER_Flavour_NOSYS"});

    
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
                                         {"pass_mujets_NOSYS", "nMuons_tight_NOSYS","nJets_good_NOSYS","Muon_pass_triggers_NOSYS","globalTriggerMatch_bool_NOSYS"});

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

  LOG(INFO) << "Adding variable: Muon_pass_bleptag_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bleptag_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bhadtag_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","bHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag70_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bleptag70_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_70_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag70_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bhadtag70_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_70_select","bHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag77_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bleptag77_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_77_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag77_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bhadtag77_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_77_select","bHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag85_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bleptag85_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_85_select","bLep_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag85_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bhadtag85_KLF_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_85_select","bHad_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP65_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP65_KLF_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP70_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP70_KLF_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP77_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP77_KLF_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP85_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP85_KLF_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP90_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP90_KLF_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP65_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP65_KLF_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP70_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP70_KLF_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP77_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP77_KLF_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP85_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP85_KLF_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP90_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP90_KLF_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});
                                         
  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP65_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP65_KLF_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP70_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP70_KLF_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP77_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP77_KLF_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP85_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP85_KLF_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP90_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP90_KLF_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS","W2_indexKLF_NOSYS"});                                      

  if (!(sample->isData())){

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_KLF_lFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW1_KLF_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_KLF_cFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW1_KLF_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_KLF_bFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW1_KLF_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_KLF_lFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW2_KLF_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_W2_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_KLF_cFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW2_KLF_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_W2_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_KLF_bFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW2_KLF_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_W2_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_KLF_llFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_KLF_llFlavour_NOSYS",
                                          MuonSelection::llFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS","jet_W2_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_KLF_lcFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_KLF_lcFlavour_NOSYS",
                                          MuonSelection::lcFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS","jet_W2_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_KLF_clFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_KLF_clFlavour_NOSYS",
                                          MuonSelection::clFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS","jet_W2_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_KLF_lbFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_KLF_lbFlavour_NOSYS",
                                          MuonSelection::lbFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS","jet_W2_KLF_Flavour_NOSYS"}); 

    LOG(INFO) << "Adding variable: Muon_pass_KLF_blFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_KLF_blFlavour_NOSYS",
                                          MuonSelection::blFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS","jet_W2_KLF_Flavour_NOSYS"});      

    LOG(INFO) << "Adding variable: Muon_pass_KLF_bcFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_KLF_bcFlavour_NOSYS",
                                          MuonSelection::bcFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS","jet_W2_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_KLF_cbFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_KLF_cbFlavour_NOSYS",
                                          MuonSelection::cbFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS","jet_W2_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_KLF_ccFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_KLF_ccFlavour_NOSYS",
                                          MuonSelection::ccFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS","jet_W2_KLF_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_KLF_bbFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_KLF_bbFlavour_NOSYS",
                                          MuonSelection::bbFlavour,
                                          {"jet_W1_KLF_Flavour_NOSYS","jet_W2_KLF_Flavour_NOSYS"});
  }
  
  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP65_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP65_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP65_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP65_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W2_indexKLF_NOSYS"});           

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP70_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP70_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP70_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP70_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP77_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP77_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP77_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP77_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP85_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP85_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP85_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP85_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP90_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP90_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP90_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP90_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP65_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP65_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_65_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP65_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP65_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_65_select","W2_indexKLF_NOSYS"});           

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP70_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP70_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_70_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP70_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP70_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_70_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP77_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP77_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_77_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP77_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP77_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_77_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP85_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP85_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_85_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP85_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP85_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_85_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP90_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP90_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_90_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP90_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP90_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_90_select","W2_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP100_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP100_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_100_select","W1_indexKLF_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP100_KLF_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP100_KLF_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_100_select","W2_indexKLF_NOSYS"});

LOG(INFO) << "Adding variable: Muon_pass_bleptag_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bleptag_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bhadtag_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_65_select","bHad_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag70_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bleptag70_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_70_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag70_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bhadtag70_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_70_select","bHad_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag77_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bleptag77_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_77_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag77_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bhadtag77_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_77_select","bHad_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bleptag85_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bleptag85_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_85_select","bLep_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_bhadtag85_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_bhadtag85_HyPER_NOSYS",
                                         CommonCuts::selectedByAlgorithmFromIndexStoredInColumn,
                                         {"jet_GN2v01_FixedCutBEff_85_select","bHad_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP65_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP65_HyPER_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP70_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP70_HyPER_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP77_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP77_HyPER_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP85_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP85_HyPER_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_2bT_WP90_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_2bT_WP90_HyPER_NOSYS",
                                         MuonSelection::bothLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP65_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP65_HyPER_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP70_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP70_HyPER_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP77_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP77_HyPER_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP85_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP85_HyPER_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_1bT_WP90_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_1bT_WP90_HyPER_NOSYS",
                                         MuonSelection::exactlyOneLightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});
                                         
  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP65_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP65_HyPER_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP70_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP70_HyPER_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP77_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP77_HyPER_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP85_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP85_HyPER_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_0bT_WP90_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_0bT_WP90_HyPER_NOSYS",
                                         MuonSelection::noLightJetsTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexHyPER_NOSYS","W2_indexHyPER_NOSYS"});                                      

  if (!(sample->isData())){

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_HyPER_lFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW1_HyPER_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_HyPER_cFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW1_HyPER_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW1_HyPER_bFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW1_HyPER_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_HyPER_lFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW2_HyPER_lFlavour_NOSYS",
                                          CommonCuts::lFlavour,
                                          {"jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_HyPER_cFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW2_HyPER_cFlavour_NOSYS",
                                          CommonCuts::cFlavour,
                                          {"jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_jetW2_HyPER_bFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_jetW2_HyPER_bFlavour_NOSYS",
                                          CommonCuts::bFlavour,
                                          {"jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_llFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_HyPER_llFlavour_NOSYS",
                                          MuonSelection::llFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_lcFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_HyPER_lcFlavour_NOSYS",
                                          MuonSelection::lcFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_clFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_HyPER_clFlavour_NOSYS",
                                          MuonSelection::clFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_lbFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_HyPER_lbFlavour_NOSYS",
                                          MuonSelection::lbFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"}); 

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_blFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_HyPER_blFlavour_NOSYS",
                                          MuonSelection::blFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});      

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_bcFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_HyPER_bcFlavour_NOSYS",
                                          MuonSelection::bcFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_cbFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_HyPER_cbFlavour_NOSYS",
                                          MuonSelection::cbFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_ccFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_HyPER_ccFlavour_NOSYS",
                                          MuonSelection::ccFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});

    LOG(INFO) << "Adding variable: Muon_pass_HyPER_bbFlavour_NOSYS\n";
    mainNode = MainFrame::systematicDefine(mainNode,
                                          "Muon_pass_HyPER_bbFlavour_NOSYS",
                                          MuonSelection::bbFlavour,
                                          {"jet_W1_HyPER_Flavour_NOSYS","jet_W2_HyPER_Flavour_NOSYS"});
  }
  
  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP65_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP65_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP65_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP65_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_65_select","W2_indexHyPER_NOSYS"});           

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP70_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP70_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP70_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP70_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_70_select","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP77_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP77_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP77_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP77_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_77_select","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP85_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP85_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP85_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP85_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_85_select","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_WP90_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_WP90_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_WP90_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_WP90_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_FixedCutBEff_90_select","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP65_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP65_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_65_select","W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP65_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP65_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_65_select","W2_indexHyPER_NOSYS"});           

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP70_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP70_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_70_select","W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP70_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP70_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_70_select","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP77_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP77_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_77_select","W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP77_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP77_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_77_select","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP85_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP85_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_85_select","W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP85_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP85_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_85_select","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP90_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP90_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_90_select","W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP90_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP90_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_90_select","W2_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W1Tag_PCBTWP100_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W1Tag_PCBTWP100_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_100_select","W1_indexHyPER_NOSYS"});

  LOG(INFO) << "Adding variable: Muon_pass_W2Tag_PCBTWP100_HyPER_NOSYS\n";
  mainNode = MainFrame::systematicDefine(mainNode,
                                         "Muon_pass_W2Tag_PCBTWP100_HyPER_NOSYS",
                                         MuonSelection::lightJetTagged,
                                         {"jet_GN2v01_PCBT_100_select","W2_indexHyPER_NOSYS"});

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
