#include "../testing_utils.h"
#include <tuple>
#include <xsf/cpu/bessel.h>

TEST_CASE("cyl_bessel_ie accuracy for real x", "[cyl_bessel_ie][xsf_tests]") {
    // The relative errors were 7.7e-14, 2.5e-14, and 1.8e-14.
    // Reference values from mpmath, with mp.dps = 50:
    // float(besseli(v, mpf(x)) * exp(-mpf(x)))
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double>;
    auto [v, x, desired] = GENERATE(
        test_case{48.0, 0.01, 2.833405266379751e-172}, test_case{4.5, 20.0, 0.05352651117851462},
        test_case{20.5, 100.0, 0.004870052418599917}
    );
    const double rtol = 3e-15;

    const double out = xsf::cyl_bessel_ie(v, x);
    const double error = xsf::extended_relative_error(out, desired);
    CAPTURE(v, x, out, desired, error, rtol);
    CHECK(error <= rtol);

    // I_{-v}(x) differs by 2/pi sin(pi v) K_v(x), which is 0 or negligible here
    CHECK(xsf::extended_relative_error(xsf::cyl_bessel_ie(-v, x), desired) <= rtol);
}
