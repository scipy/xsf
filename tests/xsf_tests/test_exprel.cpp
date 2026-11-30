#include "../testing_utils.h"

#include <xsf/log_exp.h>

TEST_CASE("exprel -eps < x < -eps/2", "[exprel][xsf_tests]") {
    // Regression test: exprel(x) returned 1 for -eps < x < -eps/2, instead of the
    // correctly rounded 1 - eps/2. The error is 1 ulp, so compare exactly.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import sys
    import mpmath

    mpmath.mp.dps = 50
    eps = sys.float_info.epsilon
    for x in [-0.9 * eps, -0.5000000000000001 * eps, -0.5 * eps]:
        print(f"exprel({x!r}) = {float(mpmath.expm1(x) / x)!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double>;
    auto [x, desired] = GENERATE(
        test_case{-1.9984014443252818e-16, 0.9999999999999999}, test_case{-1.1102230246251568e-16, 0.9999999999999999},
        test_case{-1.1102230246251565e-16, 1.0}
    );

    const double out = xsf::exprel(x);
    CAPTURE(x, out, desired);
    REQUIRE(out == desired);
}
