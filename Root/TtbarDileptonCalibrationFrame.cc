#include <algorithm>
#include <stdexcept>
#include "Calibrator/TtbarDileptonCalibrationFrame.h"
#include "FastFrames/DefineHelpers.h"
#include "FastFrames/UniqueSampleID.h"
#include "Calibrator/SelectionCuts.h"
#include "Calibrator/Variables.h"

ROOT::RDF::RNode TtbarDileptonCalibrationFrame::defineVariables(ROOT::RDF::RNode mainNode,
                                              const std::shared_ptr<Sample>& /*sample*/,
                                              const UniqueSampleID& id) {

  LOG(INFO) << "You are running custom class: TtbarDileptonCalibrationFrame" << std::endl;

  auto colNames = mainNode.GetColumnNames();
  const auto hasColumn = [&](const std::string& name) {
    return std::find(colNames.begin(), colNames.end(), name) != colNames.end();
  };

  // Trigger behaviour per campaign, as in TtbarSingleLeptonCalibrationFrame.
  const bool useGlobalTriggerMatch =
      id.campaign() == "mc23e" || (id.isData() && id.campaign() == "2024");
  const bool useGlobalTriggerEffSF =
      !id.isData() && id.campaign() == "mc23e";
  if (useGlobalTriggerMatch && !hasColumn("globalTriggerMatch_NOSYS")) {
    throw std::runtime_error("Campaign " + id.campaign() + " requires globalTriggerMatch_NOSYS");
  }
  if (useGlobalTriggerEffSF && !hasColumn("globalTriggerEffSF_NOSYS")) {
    throw std::runtime_error("Campaign " + id.campaign() + " requires globalTriggerEffSF_NOSYS");
  }

  const bool isMC = !id.isData();
  mainNode = m_Calibrator->systematicDefine(mainNode, "Common_isMC_NOSYS", [isMC]() { return isMC; }, {});
  if (useGlobalTriggerMatch) {
    mainNode = m_Calibrator->systematicDefine(mainNode, "globalTriggerMatch_bool_NOSYS",
                                           CommonVariables::charToBool, {"globalTriggerMatch_NOSYS"});
  } else {
    mainNode = m_Calibrator->systematicDefine(mainNode, "globalTriggerMatch_bool_NOSYS",
                                           CommonVariables::dummyBool, {});
  }
  if (useGlobalTriggerEffSF) {
    mainNode = m_Calibrator->systematicDefine(mainNode, "ttbar_triggerEffSF_NOSYS",
                                           [](float sf) { return sf; }, {"globalTriggerEffSF_NOSYS"});
  } else {
    mainNode = m_Calibrator->systematicDefine(mainNode, "ttbar_triggerEffSF_NOSYS", []() { return 1.0f; }, {});
  }

  if (id.campaign() == "mc23d" || id.campaign() == "mc23e"
      || (id.isData() && (id.campaign() == "2023" || id.campaign() == "2024"))) {
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "Electron_pass_triggers_NOSYS", ElectronSelection::triggers2024,
        {"trigPassed_HLT_e26_lhtight_ivarloose_L1eEM26M", "trigPassed_HLT_e60_lhmedium_L1eEM26M",
         "trigPassed_HLT_e140_lhloose_L1eEM26M", "trigPassed_HLT_e26_lhtight_nod0_ivarloose",
         "trigPassed_HLT_e60_lhmedium_nod0", "trigPassed_HLT_e140_lhloose_nod0"});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "Muon_pass_triggers_NOSYS", MuonSelection::triggers2024,
        {"trigPassed_HLT_mu24_ivarmedium_L1MU14FCH", "trigPassed_HLT_mu50_L1MU14FCH",
         "trigPassed_HLT_mu26_ivarmedium", "trigPassed_HLT_mu50"});
  } else {
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "Electron_pass_triggers_NOSYS", ElectronSelection::triggers,
        {"trigPassed_HLT_e60_lhmedium_L1EM22VHI", "trigPassed_HLT_e140_lhloose_L1EM22VHI",
         "trigPassed_HLT_e26_lhtight_ivarloose_L1EM22VHI", "trigPassed_HLT_e26_lhtight_nod0_ivarloose",
         "trigPassed_HLT_e140_lhloose_nod0", "trigPassed_HLT_e60_lhmedium_nod0"});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "Muon_pass_triggers_NOSYS", MuonSelection::triggers,
        {"trigPassed_HLT_mu24_ivarmedium_L1MU14FCH", "trigPassed_HLT_mu50_L1MU14FCH",
         "trigPassed_HLT_mu50", "trigPassed_HLT_mu26_ivarmedium"});
  }

  // Object multiplicities (tight leptons pT >= 25 GeV, good jets pT >= 20 GeV) and jet pT order.
  mainNode = m_Calibrator->systematicDefine(mainNode, "nElectrons_tight_NOSYS", CommonVariables::nGoodLeptons,
                                         {"el_pt_NOSYS", "el_select_tight_NOSYS", "el_select_tight_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode, "nMuons_tight_NOSYS", CommonVariables::nGoodLeptons,
                                         {"mu_pt_NOSYS", "mu_select_tight_NOSYS", "mu_select_tight_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode, "nJets_good_NOSYS", CommonVariables::nGoodJets,
                                         {"jet_pt_NOSYS", "jet_select_baselineJvt_NOSYS", "jet_select_baselineJvt_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode, "jets_ptOrderIndex_NOSYS",
                                         CommonVariables::indexPtOrderedGoodTwoSelec,
                                         {"jet_pt_NOSYS", "jet_select_baselineJvt_NOSYS", "jet_select_baselineJvt_NOSYS"});

  mainNode = m_Calibrator->systematicDefine(mainNode, "dilepton_leptons_NOSYS", DileptonVariables::tightLeptons,
                                         {"el_TLV_NOSYS", "el_select_tight_NOSYS", "el_charge",
                                          "mu_TLV_NOSYS", "mu_select_tight_NOSYS", "mu_charge"});
  mainNode = m_Calibrator->systematicDefine(mainNode, "dilepton_charge_product_NOSYS",
                                         DileptonVariables::chargeProduct, {"dilepton_leptons_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode, "dilepton_leading_pt_NOSYS",
                                         DileptonVariables::leadingPt, {"dilepton_leptons_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(mainNode, "dilepton_mll_NOSYS",
                                         DileptonVariables::dileptonMass, {"dilepton_leptons_NOSYS"});

  mainNode = m_Calibrator->systematicDefine(
      mainNode, "Dilepton_pass_basic_NOSYS", DileptonSelection::basic,
      {"nElectrons_tight_NOSYS", "nMuons_tight_NOSYS", "nJets_good_NOSYS", "Electron_pass_triggers_NOSYS",
       "Muon_pass_triggers_NOSYS", "globalTriggerMatch_bool_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "Dilepton_pass_kinematics_NOSYS", DileptonSelection::kinematics,
      {"nElectrons_tight_NOSYS", "nMuons_tight_NOSYS", "dilepton_charge_product_NOSYS", "dilepton_leading_pt_NOSYS",
       "dilepton_mll_NOSYS", "met_met_NOSYS"});

  // GN2v01 77 % WP decision of the tag jet and PCBT category of the probe.
  const std::string wp77 = hasColumn("jet_GN2v01_FixedCutBEff_77_select") ? "jet_GN2v01_FixedCutBEff_77_select"
                                                                          : "jet_select_GN2v01_FixedCutBEff_77";
  mainNode = m_Calibrator->systematicDefine(mainNode, "jet_GN2v01_b_discriminant_NOSYS",
                                         CommonVariables::GN2BDiscriminant,
                                         {"jet_GN2v01_pu", "jet_GN2v01_pb", "jet_GN2v01_pc", "jet_GN2v01_ptau"});
  mainNode = m_Calibrator->systematicDefine(mainNode, "jet_GN2v01_Continuous_quantile_int_NOSYS",
                                         CommonVariables::GN2ContinuousQuantile,
                                         {"jet_GN2v01_b_discriminant_NOSYS"});
  mainNode = m_Calibrator->systematicDefine(
      mainNode, "jet_GN2v01_Continuous_quantile_double_NOSYS",
      [](const std::vector<int>& v){ return std::vector<double>(v.begin(), v.end()); },
      {"jet_GN2v01_Continuous_quantile_int_NOSYS"});

  std::string jetTruthFlavour = "jet_TruthFlavour";
  if (isMC) {
    if (!hasColumn(jetTruthFlavour)) throw std::runtime_error("MC input without jet_TruthFlavour");
    if (mainNode.GetColumnType(jetTruthFlavour).find("float") != std::string::npos) {
      jetTruthFlavour = "jet_TruthFlavour_int_NOSYS";
      mainNode = m_Calibrator->systematicDefine(
          mainNode, jetTruthFlavour,
          [](const std::vector<float>& flavours) { return std::vector<int>(flavours.begin(), flavours.end()); },
          {"jet_TruthFlavour"});
    }
  }

  for (std::size_t rank = 0; rank < 2; ++rank) {
    const std::string probe = "jet_probe" + std::to_string(rank + 1);
    const std::string index = probe + "_index_NOSYS";
    mainNode = m_Calibrator->systematicDefine(mainNode, index, DileptonVariables::probeIndex(rank),
                                           {"jets_ptOrderIndex_NOSYS", wp77});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, "Dilepton_pass_probe" + std::to_string(rank + 1) + "_NOSYS",
        [](bool basic, bool kinematics, int jet) { return basic && kinematics && jet >= 0; },
        {"Dilepton_pass_basic_NOSYS", "Dilepton_pass_kinematics_NOSYS", index});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, probe + "_pt_NOSYS", CommonVariables::variableFromIndexStoredInColumn<float,int>(-100.f, 1000.0f),
        {"jet_pt_NOSYS", index});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, probe + "_SVMass_NOSYS", ElectronVariables::SVFromIndexStoredInColumn<float,int>(-1000.f, 1.0f),
        {"jet_SV1_masssvx", index});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, probe + "_GN2_quantile_NOSYS",
        CommonVariables::variableFromIndexStoredInColumn<double,int>(-1.0, 1.0),
        {"jet_GN2v01_Continuous_quantile_double_NOSYS", index});
    mainNode = m_Calibrator->systematicDefine(
        mainNode, probe + "_m_lj_NOSYS", DileptonVariables::minLeptonJetMass,
        {"jet_TLV_NOSYS", "dilepton_leptons_NOSYS", index});
    if (isMC) {
      mainNode = m_Calibrator->systematicDefine(
          mainNode, probe + "_Flavour_NOSYS",
          CommonVariables::variableFromIndexStoredInColumn<int,int>(-1, 1), {jetTruthFlavour, index});
      mainNode = m_Calibrator->systematicDefine(
          mainNode, probe + "_fit_flavour_NOSYS",
          [](int flavour) { return CommonVariables::fitFlavourCategory(flavour); }, {probe + "_Flavour_NOSYS"});
    }
  }

  return mainNode;
}

ROOT::RDF::RNode TtbarDileptonCalibrationFrame::defineVariablesNtuple(ROOT::RDF::RNode mainNode,
                                                    const std::shared_ptr<Sample>& sample,
                                                    const UniqueSampleID& id) {
  return this->defineVariables(mainNode, sample, id);
}

ROOT::RDF::RNode TtbarDileptonCalibrationFrame::defineVariablesTruth(ROOT::RDF::RNode node,
                                                   const std::string& /*treeName*/,
                                                   const std::shared_ptr<Sample>& /*sample*/,
                                                   const UniqueSampleID& /*sampleID*/) {
  return node;
}
