#include "../testing_utils.h"
#include <cmath>
#include <tuple>
#include <xsf/cpu/specfun/specfun.h>

TEST_CASE("lpmv endpoint x=-1 gives signed infinity for m=0 gh-82", "[lpmv][xsf_tests]") {
    const double m = 0.0;
    const double x = -1.0;
    constexpr double HUGE_NEG = -0.5 * std::numeric_limits<double>::max();
    constexpr double HUGE_POS = 0.5 * std::numeric_limits<double>::max();

    SECTION("nu = 0.5 -> -inf") {
        const double nu = 0.5;
        const double w = xsf::specfun::lpmv(x, m, nu);

        CAPTURE(x, m, nu, w);
        REQUIRE(w < -1e298);
        REQUIRE(std::signbit(w)); // negative infinity
    }

    SECTION("nu = 1.5 -> +inf") {
        const double nu = 1.5;
        const double w = xsf::specfun::lpmv(x, m, nu);

        CAPTURE(x, m, nu, w);
        REQUIRE(w > 1e298);
        REQUIRE(!std::signbit(w)); // positive infinity
    }
}

TEST_CASE("lpmv non-integer degree with large order near x = -0.35", "[lpmv][xsf_tests]") {
    // Regression test: the series for x >= -0.35 was capped at 100 terms, too few for m >= 5.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for m, v, x in [(10, 0.3, -0.35), (30, -1.3, -0.35), (20, 40.7, -0.3)]:
        print(f"lpmv({x!r}, {m}, {v}) = {float(mpmath.legenp(v, m, x, type=2))!r}")
    */
    const double rtol = 1e-13;
    REQUIRE(xsf::extended_relative_error(xsf::specfun::lpmv(-0.35, 10, 0.3), -3660700.2257050737) <= rtol);
    REQUIRE(xsf::extended_relative_error(xsf::specfun::lpmv(-0.35, 30, -1.3), -1.3198650374603321e+35) <= rtol);
    REQUIRE(xsf::extended_relative_error(xsf::specfun::lpmv(-0.3, 20, 40.7), 9.981574017765641e+30) <= rtol);
}

TEST_CASE("lpmv negative order, large degree", "[lpmv][xsf_tests]") {
    // Regression test: Gamma(v + |m| + 1) overflowed in DLMF 14.9.3, giving nan.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for m, v, x in [(-3, 500.0, 0.3), (-5, 300.25, 0.7)]:
        print(f"lpmv({x!r}, {m}, {v}) = {float(mpmath.legenp(v, m, mpmath.mpf(x), type=2))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, int, double, double>;
    auto [x, m, v, desired] = GENERATE(
        test_case{0.3, -3, 500.0, 2.888494441055426e-10}, test_case{0.7, -5, 300.25, -6.3274797484635586e-15}
    );

    const double out = xsf::specfun::lpmv(x, m, v);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 5e-14;
    CAPTURE(x, m, v, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
