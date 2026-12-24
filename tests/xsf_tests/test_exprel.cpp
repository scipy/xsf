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

TEST_CASE("exprel 709 < x < 717", "[exprel][xsf_tests]") {
    // Regression test for gh-680: exprel(x) returned inf for 709.78 < x <= 716.356
    // because expm1(x) overflows before the division by x.

    /*
    import mpmath

    mpmath.mp.dps = 50
    for x in [709.5, 710.0, 712.5, 715.0, 716.356]:
        print(f"exprel({x!r}) = {float(mpmath.expm1(x) / x)!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double>;
    auto [x, desired] = GENERATE(
        test_case{709.5, 1.909776348575945e+305}, test_case{710.0, 3.1464715016362125e+305},
        test_case{712.5, 3.819737227650275e+306}, test_case{715.0, 4.637121967338202e+307},
        test_case{716.356, 1.7960936420298844e+308}
    );

    const double out = xsf::exprel(x);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 5e-16;
    CAPTURE(x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

TEST_CASE("exprel overflow", "[exprel][xsf_tests]") {
    SET_FP_FORMAT()
    REQUIRE(std::isinf(xsf::exprel(716.357)));
    REQUIRE(std::isinf(xsf::exprel(717.0)));
    REQUIRE(std::isinf(xsf::exprel(800.0)));
}
