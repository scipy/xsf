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

TEST_CASE("lpmv integer degree near x = 0", "[lpmv][xsf_tests]") {
    // Regression test: the series for P_{m+1}^m cancelled near x = 0, e.g. lpmv(1e-30, 0, 1) was -0.0.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for m, v, x in [(0, 1, 1e-30), (1, 2, 1e-8), (5, 10, 1e-30), (5, -11, 1e-6), (-1, 2, 1e-20)]:
        print(f"lpmv({x!r}, {m}, {v}) = {float(mpmath.legenp(v, m, mpmath.mpf(x), type=2))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, int, double, double>;
    auto [x, m, v, desired] = GENERATE(
        test_case{1e-30, 0, 1.0, 1e-30}, test_case{1e-8, 1, 2.0, -3e-08},
        test_case{1e-30, 5, 10.0, -2.5337812500000003e-25}, test_case{1e-6, 5, -11.0, -0.2533781249964949},
        test_case{1e-20, -1, 2.0, 5e-21}
    );

    const double out = xsf::specfun::lpmv(x, m, v);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 5e-16;
    CAPTURE(x, m, v, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
