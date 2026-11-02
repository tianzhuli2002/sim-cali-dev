#include <TFile.h>
#include <TKey.h>
#include <TObject.h>
#include <RooWorkspace.h>
#include <RooRealVar.h>
#include <RooArgSet.h>
#include <RooAbsArg.h>
#include <RooStats/HistFactory/FlexibleInterpVar.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {
std::string job(const std::string& gen) {
  return "SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_" + gen + "_cvslall_hier3_sf65_start_1p0";
}
std::string srcPath(const std::string& gen) {
  return "/data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit/exact_" + gen +
      "/trex/" + job(gen) + "/RooStats/" + job(gen) + "_combined_" + job(gen) + "_model.root";
}
std::string dstPath(const std::string& gen) {
  return "/data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit/exact_" + gen +
      "_rate_linear_root636/trex/" + job(gen) + "/RooStats/" + job(gen) + "_combined_" + job(gen) + "_model.root";
}
void dumpKeys(TFile& f, const std::string& prefix, std::ofstream& report) {
  TIter next(f.GetListOfKeys());
  while (auto* key = dynamic_cast<TKey*>(next())) {
    report << prefix << "," << key->GetName() << "," << key->GetClassName() << "\n";
  }
}
}

void patch_charm_cv_workspace_root636() {
  const std::string reportPath = "/home/leet/FF/sim_cali_test/Fit/2026-10-20-causal-integration/z/results/ZLL_CHARM_POWHEG_LOGIT_ROOT636_CLONE_KEYS.csv";
  std::ofstream report(reportPath, std::ios::out | std::ios::trunc);
  if (!report) throw std::runtime_error("Cannot create clone key audit report");
  report << "generator,file_state,key_name,class_name\n";
  for (const auto& gen : {std::string("madgraph"), std::string("powheg")}) {
    const auto src = srcPath(gen);
    const auto dst = dstPath(gen);
    if (!std::filesystem::is_regular_file(src)) throw std::runtime_error("Missing source workspace: " + src);
    if (std::filesystem::exists(dst)) throw std::runtime_error("Refusing to overwrite clone: " + dst);
    std::filesystem::copy_file(src, dst);
    {
      TFile source(src.c_str(), "READ");
      if (source.IsZombie()) throw std::runtime_error("Cannot read source workspace: " + src);
      auto* measurement = source.Get("measurement");
      if (!measurement) throw std::runtime_error("Source file missing measurement key: " + src);
      dumpKeys(source, gen + ":source", report);
    }
    {
      TFile target(dst.c_str(), "UPDATE");
      if (target.IsZombie()) throw std::runtime_error("Cannot update cloned workspace: " + dst);
      auto* measurement = target.Get("measurement");
      auto* ws = dynamic_cast<RooWorkspace*>(target.Get("combined"));
      if (!measurement || !ws) throw std::runtime_error("Clone missing measurement or combined workspace: " + dst);
      auto* alpha = ws->var("alpha_Zll_CharmCV_PowhegLogit");
      if (!alpha) throw std::runtime_error("Clone missing candidate nuisance: " + dst);
      RooArgSet functions = ws->allFunctions();
      int rates = 0;
      int shapes = 0;
      for (auto* arg : functions) {
        if (!arg->dependsOn(*alpha)) continue;
        if (auto* rate = dynamic_cast<RooStats::HistFactory::FlexibleInterpVar*>(arg)) {
          rate->setAllInterpCodes(0);
          if (rate->interpolationCodes().size() != 1 || rate->interpolationCodes().at(0) != 0)
            throw std::runtime_error("Failed code0 rate update: " + std::string(rate->GetName()));
          ++rates;
        } else if (std::string(arg->ClassName()) == "PiecewiseInterpolation") {
          ++shapes;
        }
      }
      if (rates != 40 || shapes != 40)
        throw std::runtime_error("Expected 40 candidate rates and 40 candidate shape terms, got " +
            std::to_string(rates) + " and " + std::to_string(shapes));
      if (ws->Write("combined", TObject::kOverwrite) <= 0)
        throw std::runtime_error("Failed writing combined workspace clone: " + dst);
      target.Flush();
      dumpKeys(target, gen + ":clone_after_write", report);
    }
    {
      TFile check(dst.c_str(), "READ");
      if (check.IsZombie()) throw std::runtime_error("Cannot reopen clone: " + dst);
      auto* measurement = check.Get("measurement");
      auto* ws = dynamic_cast<RooWorkspace*>(check.Get("combined"));
      if (!measurement || !ws) throw std::runtime_error("Reopened clone missing measurement/combined: " + dst);
      auto* alpha = ws->var("alpha_Zll_CharmCV_PowhegLogit");
      RooArgSet functions = ws->allFunctions();
      int rates = 0;
      int shapes = 0;
      for (auto* arg : functions) {
        if (!arg->dependsOn(*alpha)) continue;
        if (auto* rate = dynamic_cast<RooStats::HistFactory::FlexibleInterpVar*>(arg)) {
          if (rate->interpolationCodes().size() != 1 || rate->interpolationCodes().at(0) != 0)
            throw std::runtime_error("Reopened rate not code0: " + std::string(rate->GetName()));
          ++rates;
        } else if (std::string(arg->ClassName()) == "PiecewiseInterpolation") {
          ++shapes;
        }
      }
      if (rates != 40 || shapes != 40) throw std::runtime_error("Reopened clone morph count mismatch");
      report << gen << ",reopened_summary,measurement," << measurement->ClassName() << "\n";
      report << gen << ",reopened_summary,combined," << ws->ClassName() << "\n";
      std::cout << gen << ": cloned complete ROOT file; measurement=" << measurement->ClassName()
                << "; candidate rates=" << rates << " code0; shapes=" << shapes << " unchanged; " << dst << std::endl;
    }
  }
  report.close();
}
