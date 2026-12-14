#include "Calibrator/Variables.h"

#include <cassert>
#include <cmath>
#include <limits>
#include <vector>

namespace {

constexpr float missing = -1000.0f;

void checkEncoded(float value, float low, float high) {
    assert(std::isfinite(value));
    assert(value >= low);
    assert(value < high);
    assert(value != 35000.0f);
}

} // namespace

int main() {
    const float nan = std::numeric_limits<float>::quiet_NaN();
    const float inf = std::numeric_limits<float>::infinity();
    const std::vector<float> masses{nan, inf, -inf, -1000.0f, -1.0f, 0.0f, 2500.0f};

    for (std::size_t index = 0; index < 6; ++index) {
        assert(CommonVariables::sVMass(masses, index) == missing);
    }
    assert(CommonVariables::sVMass(masses, 6) == 2500.0f);
    assert(CommonVariables::sVMass(masses, masses.size()) == missing);

    ElectronVariables::SVFromIndexStoredInColumn<float, int> electronSV(missing, 1.0f);
    assert(electronSV(masses, -1) == missing);
    assert(electronSV(masses, 99) == missing);
    for (int index : {0, 3, 4, 5}) assert(electronSV(masses, index) == missing);
    assert(electronSV(masses, 6) == 2500.0f);

    auto encoded = [](float first, float second) {
        return MuonVariables::averageLightJetsSVMass({first, second}, 0, 1);
    };
    checkEncoded(encoded(2000.0f, 4000.0f), 0.0f, 10000.0f);
    checkEncoded(encoded(2000.0f, 0.0f), 10000.0f, 20000.0f);
    checkEncoded(encoded(0.0f, 2000.0f), 20000.0f, 30000.0f);
    checkEncoded(encoded(2000.0f, nan), 10000.0f, 20000.0f);
    checkEncoded(encoded(nan, 2000.0f), 20000.0f, 30000.0f);
    assert(encoded(nan, nan) == missing);
    assert(encoded(0.0f, 0.0f) == missing);
    checkEncoded(encoded(-1.0f, 2000.0f), 20000.0f, 30000.0f);
    checkEncoded(encoded(2000.0f, inf), 10000.0f, 20000.0f);
    assert(MuonVariables::averageLightJetsSVMass({1.0f, 2.0f}, -1, 1) == missing);
    assert(MuonVariables::averageLightJetsSVMass({1.0f, 2.0f}, 0, 2) == missing);

    assert(encoded(50000.0f, 50000.0f) == 9900.0f);
    assert(encoded(50000.0f, 0.0f) == 19900.0f);
    assert(encoded(0.0f, 50000.0f) == 29900.0f);

    for (float first : {nan, inf, -inf, -1.0f, 0.0f, 1.0f, 50000.0f}) {
        for (float second : {nan, inf, -inf, -1.0f, 0.0f, 1.0f, 50000.0f}) {
            const float value = encoded(first, second);
            assert(std::isfinite(value));
            assert(value < 30000.0f);
            assert(value != -1.0f);
            assert(value != 35000.0f);
        }
    }
}
