#include "Calibrator/Variables.h"

#include <algorithm>
#include <cassert>
#include <stdexcept>
#include <vector>

namespace {

bool passesVeto(int rank, int thresholdRank) {
    return rank >= 0 && rank < thresholdRank;
}

bool passesRawAntiTag(float maximum, float threshold) {
    return maximum != CommonVariables::GN2_INVALID_DISCRIMINANT
        && maximum <= threshold;
}

}  // namespace

int main() {
    // Jets 0--3 occupy the four monotonic b-likeness ranks.
    const std::vector<char> wp77{0, 0, 0, 1};
    const std::vector<char> wp85{0, 0, 1, 1};
    const std::vector<char> wp90{0, 1, 1, 1};

    for (int index = 0; index < 4; ++index) {
        assert(CommonVariables::maxWTagRank(wp77, wp85, wp90, index, index) == index);
    }
    for (int w1 = 0; w1 < 4; ++w1) {
        for (int w2 = 0; w2 < 4; ++w2) {
            const int rank = CommonVariables::maxWTagRank(
                wp77, wp85, wp90, w1, w2
            );
            assert(rank == std::max(w1, w2));
            assert(passesVeto(rank, 1) == (!wp90[w1] && !wp90[w2]));
            assert(passesVeto(rank, 2) == (!wp85[w1] && !wp85[w2]));
            assert(passesVeto(rank, 3) == (!wp77[w1] && !wp77[w2]));
        }
    }

    const int failAll = CommonVariables::maxWTagRank(wp77, wp85, wp90, 0, 0);
    assert(passesVeto(failAll, 1));
    assert(passesVeto(failAll, 2));
    assert(passesVeto(failAll, 3));

    const int pass90 = CommonVariables::maxWTagRank(wp77, wp85, wp90, 0, 1);
    assert(!passesVeto(pass90, 1));
    assert(passesVeto(pass90, 2));
    assert(passesVeto(pass90, 3));

    const int pass85 = CommonVariables::maxWTagRank(wp77, wp85, wp90, 0, 2);
    assert(!passesVeto(pass85, 1));
    assert(!passesVeto(pass85, 2));
    assert(passesVeto(pass85, 3));

    assert(CommonVariables::maxWTagRank(wp77, wp85, wp90, -1, 0) == -1);
    assert(CommonVariables::maxWTagRank(wp77, wp85, wp90, 0, 4) == -1);
    assert(!passesVeto(-1, 1));
    assert(!passesVeto(-1, 2));
    assert(!passesVeto(-1, 3));

    bool threw = false;
    try {
        CommonVariables::maxWTagRank(
            std::vector<char>{1},
            std::vector<char>{0},
            std::vector<char>{1},
            0,
            0
        );
    } catch (const std::runtime_error&) {
        threw = true;
    }
    assert(threw);

    // The continuous variables use the same larger-is-more-b-like
    // orientation as the established strict `score > threshold` decisions.
    constexpr float wp90Threshold = -1.34f;
    constexpr float wp85Threshold = -0.378f;
    constexpr float wp77Threshold = 0.844f;
    for (float threshold : {wp90Threshold, wp85Threshold, wp77Threshold}) {
        for (float w1 : {threshold - 0.01f, threshold, threshold + 0.01f}) {
            for (float w2 : {threshold - 0.01f, threshold, threshold + 0.01f}) {
                const float minimum = CommonVariables::minValidGN2Discriminant(w1, w2);
                const float maximum = CommonVariables::maxValidGN2Discriminant(w1, w2);
                assert(minimum <= maximum);
                const bool bothFailFixedDecision = !(w1 > threshold) && !(w2 > threshold);
                assert(passesRawAntiTag(maximum, threshold) == bothFailFixedDecision);
            }
        }
    }

    const float invalid = CommonVariables::GN2_INVALID_DISCRIMINANT;
    assert(CommonVariables::minValidGN2Discriminant(invalid, 0.0f) == invalid);
    assert(CommonVariables::maxValidGN2Discriminant(0.0f, invalid) == invalid);
    assert(!passesRawAntiTag(invalid, wp90Threshold));
    return 0;
}
