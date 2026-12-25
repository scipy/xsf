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

TEST_CASE("beta, betaln rounding of a + b", "[beta][betaln][xsf_tests]") {
    // Regression test: Gamma(a + b) amplified the rounding error of a + b.

    /*
    from mpmath import mp, mpf, beta, log
    mp.dps = 50
    for a, b in [(1e-10, 171.0), (0.1, 150.3), (171.0, -1e-10), (1.0, 1.01)]:
        res = beta(mpf(a), mpf(b))
        print(repr(float(res)), repr(float(log(abs(res)))))
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, double>;
    auto [a, b, desired, desired_log] = GENERATE(
        test_case{1e-10, 171.0, 9999999994.284048, 23.02585092936886},
        test_case{0.1, 150.3, 5.764676217509082, 1.7517489886588133},
        test_case{171.0, -1e-10, -10000000005.715952, 23.025850930512053},
        test_case{1.0, 1.01, 0.9900990099009901, -0.009950330853168092}
    );

    const double out = xsf::beta(a, b);
    const double out_log = xsf::betaln(a, b);
    const double rtol = 1e-15;
    CAPTURE(a, b, out, desired, out_log, desired_log, rtol);
    CHECK(xsf::extended_relative_error(out, desired) <= rtol);
    CHECK(xsf::extended_relative_error(out_log, desired_log) <= rtol);
}
