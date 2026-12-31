#include "../testing_utils.h"

#include <xsf/stats.h>

TEST_CASE("bdtrc 0 < k < 1", "[bdtrc][xsf_tests]") {
    // Regression test for gh-679: non-integer k in (0, 1) missed the accurate floor(k) == 0 branch.

    /*
    Reference values from mpmath:

    import mpmath

    mpmath.mp.dps = 50

    for n, p in [(10**6, 1e-15), (1000, 1e-5), (50, 0.005)]:
        ref = -mpmath.expm1(n * mpmath.log1p(-mpmath.mpf(p)))
        print(f"bdtrc(0, {n}, {p!r}) = {float(ref)!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<int, double, double>;
    auto [n, p, desired] = GENERATE(
        test_case{1000000, 1e-15, 9.999999995000006e-10}, test_case{1000, 1e-5, 0.009950215753652417},
        test_case{50, 0.005, 0.22168744293135795}
    );
    const double k = GENERATE(0.0, 0.5, 0.999);

    const double out = xsf::bdtrc(k, n, p);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 5e-16;
    CAPTURE(k, n, p, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

TEST_CASE("bdtrc negative n", "[bdtrc][xsf_tests]") {
    // Regression test for gh-679: floor(k) <= n < 0 returned 1 instead of NaN.
    const auto [k, n] = GENERATE(
        std::tuple{-1.0, -1}, std::tuple{-0.5, -1}, std::tuple{-10.0, -5}, std::tuple{-1.5, -2}, std::tuple{0.0, -1}
    );
    const double p = GENERATE(0.0, 0.5, 1.0);
    CAPTURE(k, n, p);
    REQUIRE(std::isnan(xsf::bdtrc(k, n, p)));
}

TEST_CASE("bdtrc negative k and n >= 0", "[bdtrc][xsf_tests]") {
    const double k = GENERATE(-0.5, -1.0, -10.0, -std::numeric_limits<double>::infinity());
    const int n = GENERATE(0, 1, 10);
    const double p = GENERATE(0.0, 0.5, 1.0);
    CAPTURE(k, n, p);
    REQUIRE(xsf::bdtrc(k, n, p) == 1.0);
}

TEST_CASE("bdtrc n = 0", "[bdtrc][xsf_tests]") {
    const double k = GENERATE(0.0, 0.5);
    const double p = GENERATE(0.0, 0.5, 1.0);
    CAPTURE(k, p);
    REQUIRE(xsf::bdtrc(k, 0, p) == 0.0);
}

TEST_CASE("bdtrc NaN input", "[bdtrc][xsf_tests]") {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const int n = GENERATE(-1, 0, 5);
    CAPTURE(n);
    REQUIRE(std::isnan(xsf::bdtrc(nan, n, 0.5)));
    REQUIRE(std::isnan(xsf::bdtrc(-1.0, n, nan)));
}
