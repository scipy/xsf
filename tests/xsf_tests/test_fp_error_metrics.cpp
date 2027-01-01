#include "../testing_utils.h"

TEST_CASE("extended_relative_error complex<float>", "[fp_error_metrics][xsf_tests]") {
    // abs(desired) overflows although both components are finite.
    const float m = std::numeric_limits<float>::max();
    const std::complex<float> actual{m / 2, m}, desired{m, m};
    REQUIRE(std::abs(xsf::extended_relative_error(actual, desired) - std::sqrt(0.125f)) < 1e-6f);
}
