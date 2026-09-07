#include "Calibrator/Variables.h"

#include <cassert>
#include <cmath>
#include <limits>
#include <vector>

int main() {
  using namespace CommonVariables;

  const auto no_index = static_cast<std::size_t>(-1);
  assert(sortedPassedIndex({19999.0f}, {0.0f}, {1}) == no_index);
  assert(sortedPassedIndex({20000.0f}, {0.0f}, {1}) == 0);
  assert(sortedPassedIndex({20001.0f}, {0.0f}, {1}) == 0);
  assert(sortedPassedIndex({30000.0f}, {2.5f}, {1}) == no_index);
  assert(sortedPassedIndex({30000.0f}, {-2.5f}, {1}) == no_index);
  assert(sortedPassedIndex({30000.0f}, {0.0f}, {0}) == no_index);
  assert(sortedPassedIndex(
      {25000.0f, 40000.0f, 30000.0f}, {0.0f, 0.0f, 0.0f}, {1, 1, 1}) == 1);
  assert(sortedPassedIndex(
      {40000.0f, 40000.0f}, {0.0f, 0.0f}, {1, 1}) == 0);

  assert(acceptedLeadingIndexFromOrder(
      {0, 1}, {50000.0f, 40000.0f}, {0.0f, 0.0f}, {0, 1}) == 1);
  assert(acceptedLeadingIndexFromOrder(
      {0, 1}, {50000.0f, 40000.0f}, {2.6f, 0.0f}, {1, 1}) == 1);
  assert(acceptedLeadingIndexFromOrder(
      {0}, {19999.0f}, {0.0f}, {1}) == no_index);
  assert(acceptedLeadingIndexFromOrder(
      {0}, {20000.0f}, {0.0f}, {1}) == 0);
  assert(acceptedLeadingIndexFromOrder(
      {0}, {20001.0f}, {0.0f}, {1}) == 0);
  assert(acceptedLeadingIndexFromOrder(
      {0, 1}, {40000.0f, 40000.0f}, {0.0f, 0.0f}, {1, 1}) == 0);
  assert(acceptedLeadingIndexFromOrder(
      {}, {40000.0f}, {0.0f}, {1}) == no_index);
  assert(acceptedLeadingIndexFromOrder(
      {0}, {40000.0f}, {0.0f}, {1}) == 0);

  const std::vector<float> pt{40.0f, 80.0f, 80.0f};
  assert(getHyPERW1Index({0, 1}, pt) == 1);
  assert(getHyPERW2Index({0, 1}, pt) == 0);
  assert(getHyPERW1Index({1, 2}, pt) == 1);
  assert(getHyPERW2Index({1, 2}, pt) == 2);
  assert(getHyPERW1Index({}, pt) == -1);
  assert(getHyPERW2Index({0, 4}, pt) == -1);

  const std::vector<float> pb{0.6f};
  const std::vector<float> pc{0.2f};
  const std::vector<float> pu{0.15f};
  const std::vector<float> ptau{0.05f};
  assert(std::abs(gn2ProbabilityAtIndex(pc, 0) - 0.2f) < 1e-6f);
  assert(gn2ProbabilityAtIndex(pc, -1) < 0.0f);
  assert(gn2ProbabilityAtIndex(pc, 2) < 0.0f);
  assert(std::abs(gn2LightProbability(0.15f, 0.05f) - 0.2f) < 1e-6f);
  assert(std::abs(gn2ProbabilitySum(0.6f, 0.2f, 0.15f, 0.05f) - 1.0f) < 1e-6f);
  assert(gn2ProbabilityStatus(0, pb, pc, pu, ptau) == 0);
  assert(gn2ProbabilityStatus(-1, pb, pc, pu, ptau) == 1);
  assert(gn2ProbabilityStatus(1, pb, pc, pu, ptau) == 2);
  const std::vector<float> nan{std::numeric_limits<float>::quiet_NaN()};
  assert(gn2ProbabilityStatus(0, nan, pc, pu, ptau) == 3);
  assert(std::abs(gn2CvsB(0.6f, 0.2f) - 0.25f) < 1e-6f);
  assert(gn2CvsB(0.0f, 0.0f) < 0.0f);
  assert(std::abs(gn2LogCOverB(0.5f, 0.5f)) < 1e-6f);
  assert(gn2LogCOverB(0.0f, 0.5f) < -100.0f);
  assert(std::abs(gn2CVsLight(0.2f, 0.2f) - 0.5f) < 1e-6f);
  assert(std::abs(gn2CVsU(0.2f, 0.3f) - 0.4f) < 1e-6f);
  assert(std::abs(gn2LogCOverLight(0.2f, 0.4f) - std::log(0.5f)) < 1e-6f);
  assert(gn2CVsU(0.0f, 0.0f) < 0.0f);
  assert(gn2LogCOverLight(0.2f, 0.0f) < 0.0f);
  const std::vector<float> outside{1.2f};
  const std::vector<float> zero{0.0f};
  assert(gn2ProbabilityStatus(0, outside, pc, pu, ptau) == 4);
  assert(gn2ProbabilityStatus(0, zero, zero, zero, zero) == 5);
  const std::vector<float> one{1.0f};
  assert(gn2ProbabilityStatus(0, one, zero, zero, zero) == 5);

  assert(std::abs(wProbeD1c(0.2f, 0, 0.7f, 0) - 0.7f) < 1e-6f);
  assert(std::abs(wProbeD1c(0.8f, 0, 0.3f, 0) - 0.8f) < 1e-6f);
  assert(wProbeD1c(0.2f, 1, 0.7f, 0) < 0.0f);
  assert(wProbeD1c(0.2f, 0, 0.7f, 2) < 0.0f);
  assert(wProbeD1cStatus(0, 0) == 0);
  assert(wProbeD1cStatus(1, 0) == 1);
  assert(wProbeD1cStatus(0, 2) == 2);
  assert(wProbeD1cStatus(1, 2) == 3);
  assert(std::abs(wProbePll(0.2f, 0, 0.7f, 0) - 0.24f) < 1e-6f);
  assert(std::abs(wProbePlc(0.2f, 0, 0.7f, 0) - 0.56f) < 1e-6f);
  assert(std::abs(wProbePcl(0.2f, 0, 0.7f, 0) - 0.06f) < 1e-6f);
  assert(std::abs(wProbePcc(0.2f, 0, 0.7f, 0) - 0.14f) < 1e-6f);
  assert(std::abs(wProbeExact1c(0.2f, 0, 0.7f, 0) - 0.62f) < 1e-6f);
  assert(std::abs(wProbeExact1cVsLl(0.2f, 0, 0.7f, 0) - (0.62f / 0.86f)) < 1e-6f);
  assert(wProbeExact1c(0.2f, 1, 0.7f, 0) < 0.0f);
  assert(wProbeExact1cVsLl(1.0f, 0, 1.0f, 0) < 0.0f);

  assert(wDaughterMatchCount(3, 4, 3, 4) == 2);
  assert(wDaughterMatchCount(3, 8, 3, 4) == 1);
  assert(wDaughterMatchCount(8, 9, 3, 4) == 0);
  assert(wDaughterMatchCount(8, 9, -1, 4) == -1);
  const int clear = static_cast<int>(WProbeAmbiguityReason::NotAmbiguous);
  assert(wPairPrimaryOrigin(3, 4, 3, 4, 5, 6, 0, 4, clear) == 0);
  assert(wPairPrimaryOrigin(3, 6, 3, 4, 5, 6, 0, 5, clear) == 1);
  assert(wPairPrimaryOrigin(6, 8, 3, 4, 5, 6, 5, 0, clear) == 2);
  assert(wPairPrimaryOrigin(5, 8, 3, 4, 5, 6, 5, 0, clear) == 3);
  assert(wPairPrimaryOrigin(7, 8, 3, 4, 5, 6, 5, 0, clear) == 4);
  assert(wPairPrimaryOrigin(7, 8, 3, 4, 5, 6, 4, 0, clear) == 5);
  assert(wPairPrimaryOrigin(7, 8, 3, 4, 5, 6, 0, 0, clear) == 6);
  assert(wPairPrimaryOrigin(7, 8, -1, 4, 5, 6, 0, 0,
                            static_cast<int>(WProbeAmbiguityReason::UnavailableDownWDaughter)) == 7);
  assert(wProbeAmbiguityReason(-1, 8, 3, 4, 5, 6, true, false) == 1);
  assert(wProbeAmbiguityReason(7, -1, 3, 4, 5, 6, true, false) == 2);
  assert(wProbeAmbiguityReason(7, 8, -1, 4, 5, 6, true, false) == 3);
  assert(wProbeAmbiguityReason(7, 8, 3, -1, 5, 6, true, false) == 4);
  assert(wProbeAmbiguityReason(7, 8, 3, 3, 5, 6, true, false) == 5);
  assert(wProbeAmbiguityReason(7, 8, 3, 4, -1, 6, true, false) == 6);
  assert(wProbeAmbiguityReason(7, 8, 3, 4, 5, -1, true, false) == 7);
  assert(wProbeAmbiguityReason(7, 8, 3, 4, 3, 6, true, false) == 8);
  assert(wProbeAmbiguityReason(7, 8, -1, -1, -1, -1, false, false) == 9);
  assert(wProbeAmbiguityReason(7, 8, -1, -1, -1, -1, false, true) == 10);
  return 0;
}
