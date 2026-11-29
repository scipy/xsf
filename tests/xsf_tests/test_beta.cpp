#include "../testing_utils.h"

#include <xsf/beta.h>

TEST_CASE("beta at the Gamma overflow threshold", "[beta][xsf_tests]") {
    // Regression test: Gamma(MAXGAM) overflows, so beta returned 0 or -inf when a + b or a was MAXGAM.

    /*
    from mpmath import mp, mpf, beta
    mp.dps = 50
    for a, b in [(170.3743769563027, 1.25), (171.6243769563027, -0.5)]:
        print(repr(float(beta(mpf(a), mpf(b)))))
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double>;
    auto [a, b, desired] = GENERATE(
        test_case{170.3743769563027, 1.25, 0.001471187499158437},
        test_case{171.6243769563027, -0.5, -46.338677662334405}
    );

    const double out = xsf::beta(a, b);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 5e-13;
    CAPTURE(a, b, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
