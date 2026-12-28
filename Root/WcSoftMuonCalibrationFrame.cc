#include "Calibrator/WcSoftMuonCalibrationFrame.h"
#include "FastFrames/DefineHelpers.h"
#include "FastFrames/UniqueSampleID.h"
#include "Calibrator/Variables.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

// Tight lepton of the event's channel (0 electron, 1 muon; -1: neither). pT in GeV.
struct WcLepton {
  int channel = -1;
  double pt = 0., eta = 0., phi = 0., charge = 0.;
};

WcLepton tightLepton(char passMuJets, char passEJets,
                     const std::vector<float>& elPt, const std::vector<float>& elEta, const std::vector<float>& elPhi,
                     const std::vector<float>& elCharge, const std::vector<char>& elTight,
                     const std::vector<float>& muPt, const std::vector<float>& muEta, const std::vector<float>& muPhi,
                     const std::vector<float>& muCharge, const std::vector<char>& muTight) {
  if (!passMuJets && !passEJets) return {};
  if (passMuJets && passEJets) throw std::runtime_error("W+c event passes both pass_mujets and pass_ejets");
  const bool muon = passMuJets;
  const std::vector<char>& tight = muon ? muTight : elTight;
  if (std::count_if(tight.begin(), tight.end(), [](char t) { return t != 0; }) != 1) {
    throw std::runtime_error(std::string("W+c ") + (muon ? "pass_mujets" : "pass_ejets")
                             + " event without exactly one tight lepton of that flavour");
  }
  const std::size_t i = std::find_if(tight.begin(), tight.end(), [](char t) { return t != 0; }) - tight.begin();
  return {muon ? 1 : 0, (muon ? muPt : elPt).at(i) / 1e3, (muon ? muEta : elEta).at(i), (muon ? muPhi : elPhi).at(i),
          (muon ? muCharge : elCharge).at(i)};
}

// Leading tight soft muon with pT > 6 GeV within dR < 0.4 of a jet; -1 without one.
int leadingSoftMuonInJet(const std::vector<float>& pt, const std::vector<char>& tight, const std::vector<float>& dR) {
  int leading = -1;
  for (std::size_t i = 0; i < pt.size(); ++i) {
    if (tight.at(i) && pt[i] > 6000.f && dR.at(i) < 0.4f && (leading < 0 || pt[i] > pt[leading])) {
      leading = static_cast<int>(i);
    }
  }
  return leading;
}

float atSoftMuon(const std::vector<float>& values, int index) { return index < 0 ? 0.f : values.at(index); }

}  // namespace

ROOT::RDF::RNode WcSoftMuonCalibrationFrame::defineVariables(ROOT::RDF::RNode mainNode,
                                              const std::shared_ptr<Sample>& /*sample*/,
                                              const UniqueSampleID& id) {

  LOG(INFO) << "You are running custom class: WcSoftMuonCalibrationFrame" << std::endl;

  const bool isMC = !id.isData();
  mainNode = mainNode.Define("Common_isMC_NOSYS", [isMC]() { return isMC; });

  mainNode = mainNode.Define("Wc_lepton_NOSYS", tightLepton,
      {"pass_mujets_NOSYS", "pass_ejets_NOSYS",
       "el_pt_NOSYS", "el_eta", "el_phi", "el_charge", "el_select_tight_NOSYS",
       "mu_pt_NOSYS", "mu_eta", "mu_phi", "mu_charge", "mu_select_tight_NOSYS"});
  mainNode = mainNode.Define("Wc_channel_NOSYS", [](const WcLepton& l) { return l.channel; }, {"Wc_lepton_NOSYS"});
  mainNode = mainNode.Define("Wc_lepton_pt_NOSYS", [](const WcLepton& l) { return l.pt; }, {"Wc_lepton_NOSYS"});

  mainNode = mainNode.Define("Wc_softmu_index_NOSYS", leadingSoftMuonInJet,
      {"softmu_pt_NOSYS", "softmu_select_softtight_NOSYS", "softmu_nearestJet_dR_NOSYS"});
  mainNode = mainNode.Define("Wc_softmu_pt_NOSYS",
      [](const std::vector<float>& pt, int i) { return atSoftMuon(pt, i) / 1e3; },
      {"softmu_pt_NOSYS", "Wc_softmu_index_NOSYS"});
  mainNode = mainNode.Define("Wc_probe_index_NOSYS",
      [](const std::vector<int>& jet, int i) { return i < 0 ? -1 : jet.at(i); },
      {"softmu_nearestJet_Index_NOSYS", "Wc_softmu_index_NOSYS"});

  // Lepton, missing momentum and lepton-soft-muon system (massless leptons), GeV.
  mainNode = mainNode.Define("Wc_sign_NOSYS",
      [](const WcLepton& l, const std::vector<float>& charge, int i) {
        return l.charge * atSoftMuon(charge, i) < 0. ? 1 : -1;
      },
      {"Wc_lepton_NOSYS", "softmu_charge", "Wc_softmu_index_NOSYS"});
  mainNode = mainNode.Define("Wc_MET_NOSYS", [](float met) { return met / 1000.f; }, {"met_met_NOSYS"});
  mainNode = mainNode.Define("Wc_mT_NOSYS",
      [](const WcLepton& l, float met, float metPhi) {
        return static_cast<float>(std::sqrt(2. * l.pt * met * (1. - std::cos(l.phi - metPhi))));
      },
      {"Wc_lepton_NOSYS", "Wc_MET_NOSYS", "met_phi_NOSYS"});
  mainNode = mainNode.Define("Wc_pTW_NOSYS",
      [](const WcLepton& l, float met, float metPhi) {
        return std::hypot(l.pt * std::cos(l.phi) + met * std::cos(metPhi),
                          l.pt * std::sin(l.phi) + met * std::sin(metPhi));
      },
      {"Wc_lepton_NOSYS", "Wc_MET_NOSYS", "met_phi_NOSYS"});
  mainNode = mainNode.Define("Wc_mll_NOSYS",
      [](const WcLepton& l, double softPt, const std::vector<float>& eta, const std::vector<float>& phi, int i) {
        return std::sqrt(2. * l.pt * softPt
                         * (std::cosh(l.eta - atSoftMuon(eta, i)) - std::cos(l.phi - atSoftMuon(phi, i))));
      },
      {"Wc_lepton_NOSYS", "Wc_softmu_pt_NOSYS", "softmu_eta", "softmu_phi", "Wc_softmu_index_NOSYS"});

  // Probe jet. PCBT ranks as in the other frames: from the GN2v01 b-discriminant.
  mainNode = mainNode.Define("Wc_jet_GN2v01_b_discriminant_NOSYS", CommonVariables::GN2BDiscriminant,
      {"jet_GN2v01_pu", "jet_GN2v01_pb", "jet_GN2v01_pc", "jet_GN2v01_ptau"});
  mainNode = mainNode.Define("Wc_jet_GN2v01_quantile_NOSYS", CommonVariables::GN2ContinuousQuantile,
      {"Wc_jet_GN2v01_b_discriminant_NOSYS"});
  mainNode = mainNode.Define("Wc_probe_pt_NOSYS",
      [](const std::vector<float>& pt, int i) { return i < 0 ? -1.f : pt.at(i) / 1000.f; },
      {"jet_pt_NOSYS", "Wc_probe_index_NOSYS"});
  mainNode = mainNode.Define("Wc_probe_abs_eta_NOSYS",
      [](const std::vector<float>& eta, int i) { return i < 0 ? -1.f : std::abs(eta.at(i)); },
      {"jet_eta", "Wc_probe_index_NOSYS"});
  mainNode = mainNode.Define("Wc_probe_SV_mass_NOSYS", CommonVariables::svMassFromIndexStoredInColumn(),
      {"jet_SV1_masssvx", "Wc_probe_index_NOSYS"});
  mainNode = mainNode.Define("Wc_probe_GN2_pcbt_rank_NOSYS",
      [](const std::vector<int>& rank, int i) { return i < 0 ? -1 : rank.at(i); },
      {"Wc_jet_GN2v01_quantile_NOSYS", "Wc_probe_index_NOSYS"});
  for (const auto* probability : {"pc", "pu", "ptau"}) {
    mainNode = mainNode.Define(std::string("Wc_probe_GN2_") + probability + "_NOSYS",
        CommonVariables::gn2ProbabilityAtIndex,
        {std::string("jet_GN2v01_") + probability, "Wc_probe_index_NOSYS"});
  }
  mainNode = mainNode.Define("Wc_probe_GN2_plight_NOSYS", CommonVariables::gn2LightProbability,
      {"Wc_probe_GN2_pu_NOSYS", "Wc_probe_GN2_ptau_NOSYS"});
  mainNode = mainNode.Define("Wc_probe_GN2_c_vs_light_NOSYS", CommonVariables::gn2CVsLight,
      {"Wc_probe_GN2_pc_NOSYS", "Wc_probe_GN2_plight_NOSYS"});

  // Jet multiplicity and other jets passing the 85 % point (rank >= 3); *_axis are the booked, saturating values.
  mainNode = mainNode.Define("Wc_njets_NOSYS",
      [](const std::vector<float>& pt) { return static_cast<int>(pt.size()); }, {"jet_pt_NOSYS"});
  mainNode = mainNode.Define("Wc_nother_tag85_NOSYS",
      [](const std::vector<int>& rank, int probe) {
        int n = 0;
        for (std::size_t i = 0; i < rank.size(); ++i) n += static_cast<int>(i) != probe && rank[i] >= 3;
        return n;
      },
      {"Wc_jet_GN2v01_quantile_NOSYS", "Wc_probe_index_NOSYS"});
  mainNode = mainNode.Define("Wc_njets_axis_NOSYS", [](int n) { return std::min(n, 4); }, {"Wc_njets_NOSYS"});
  mainNode = mainNode.Define("Wc_nother_tag85_axis_NOSYS", [](int n) { return std::min(n, 1); },
      {"Wc_nother_tag85_NOSYS"});

  mainNode = mainNode.Define("Wc_softmu_fraction_NOSYS",
      [](double softPt, float probePt) { return probePt > 0.f ? softPt / probePt : -1.; },
      {"Wc_softmu_pt_NOSYS", "Wc_probe_pt_NOSYS"});

  mainNode = mainNode.Define("Wc_pass_reco_NOSYS",
      [](int channel, int softmu, char match, double leptonPt, float probePt, double fraction, double mll) {
        const bool resonance = std::abs(mll - 3.1) <= 0.3 || std::abs(mll - 9.8) <= 1.0 || std::abs(mll - 91.) <= 12.;
        return channel >= 0 && softmu >= 0 && match != 0 && leptonPt > 27. && probePt > 0.f && fraction < 0.6
               && !(channel == 1 && resonance);
      },
      {"Wc_channel_NOSYS", "Wc_softmu_index_NOSYS", "globalTriggerMatch_NOSYS", "Wc_lepton_pt_NOSYS",
       "Wc_probe_pt_NOSYS", "Wc_softmu_fraction_NOSYS", "Wc_mll_NOSYS"});

  if (isMC) {
    // Soft-muon efficiency scale factor (reconstruction x TTVA) of the selected soft muon.
    mainNode = mainNode.Define("Wc_softmu_SF_NOSYS",
        [](const std::vector<float>& reco, const std::vector<float>& ttva, int i) {
          return i < 0 ? 1.f : reco.at(i) * ttva.at(i);
        },
        {"softmu_reco_effSF_softtight_NOSYS", "softmu_TTVA_effSF_softtight_NOSYS", "Wc_softmu_index_NOSYS"});
    // Fit flavour of the probe (0 light with tau, 1 charm, 2 bottom), with double charm (charm label and extended
    // label 44: two charm hadrons) as its own category 3.
    mainNode = mainNode.Define("Wc_probe_truth_category_NOSYS",
        [](const std::vector<int>& flavour, const std::vector<int>& extended, int i) {
          if (i < 0) return -1;
          if (flavour.at(i) == 4 && extended.at(i) == 44) return 3;
          return CommonVariables::fitFlavourCategory(flavour.at(i));
        },
        {"jet_TruthFlavour", "jet_TruthFlavourExtended", "Wc_probe_index_NOSYS"});
    // 0 other, 1 charm hadron without bottom ancestor, 2 bottom ancestor.
    mainNode = mainNode.Define("Wc_softmu_origin_NOSYS",
        [](const std::vector<int>& charm, const std::vector<int>& bottom, int i) {
          if (i < 0) return -1;
          if (bottom.at(i) != 0) return 2;
          return charm.at(i) != 0 ? 1 : 0;
        },
        {"softmu_truthCAncestor_pdgId", "softmu_truthBAncestor_pdgId", "Wc_softmu_index_NOSYS"});
  }

  return mainNode;
}

ROOT::RDF::RNode WcSoftMuonCalibrationFrame::defineVariablesNtuple(ROOT::RDF::RNode mainNode,
                                                    const std::shared_ptr<Sample>& sample,
                                                    const UniqueSampleID& id) {
  return this->defineVariables(mainNode, sample, id);
}

ROOT::RDF::RNode WcSoftMuonCalibrationFrame::defineVariablesTruth(ROOT::RDF::RNode node,
                                                   const std::string& /*treeName*/,
                                                   const std::shared_ptr<Sample>& /*sample*/,
                                                   const UniqueSampleID& /*sampleID*/) {
  return node;
}
