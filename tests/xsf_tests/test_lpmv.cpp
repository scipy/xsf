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

TEST_CASE("lpmv large order", "[lpmv][xsf_tests]") {
    // Regression test: (2m)! overflowed and 1/m! underflowed for large m, e.g. lpmv(0.1, 86, 86) was inf.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for m, v, x in [(86, 86, 0.1), (150, 150, 0.1), (85, 88, -0.011235955056179775)]:
        print(f"lpmv({x!r}, {m}, {v}) = {float(mpmath.legenp(v, m, mpmath.mpf(x), type=2))!r}")

    # legenp does not converge here, so use P_m^m(x) = (-1)^m (2m - 1)!! (1 - x^2)^(m/2)
    x = mpmath.mpf(1 - 2**-23)
    print(f"lpmv({float(x)!r}, 150, 150) = {float(mpmath.fac2(299) * (1 - x * x) ** 75)!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, int, double, double>;
    auto [x, m, v, desired] = GENERATE(
        test_case{0.1, 86, 86.0, 7.391608284726503e+154}, test_case{0.1, 150, 150.0, 1.7662406591149976e+306},
        test_case{0.9999998807907104, 150, 150.0, 7.49748311276964e-191},
        test_case{-0.011235955056179775, 85, 88.0, -1.0927257580663914e+155}
    );

    const double out = xsf::specfun::lpmv(x, m, v);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 5e-14;
    CAPTURE(x, m, v, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

TEST_CASE("lpmv large negative order", "[lpmv][xsf_tests]") {
    // Regression test: Gamma(v + |m| + 1) overflowed, giving 0, and |P_v^|m|| >= 1e300 skipped DLMF 14.9.3.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for m, v, x in [(-100, 100.0, 0.1), (-101, 101.0, 0.1), (-160, 20.5, -0.3)]:
        print(f"lpmv({x!r}, {m}, {v}) = {float(mpmath.legenp(v, m, mpmath.mpf(x), type=2))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, int, double, double>;
    auto [x, m, v, desired] = GENERATE(
        test_case{0.1, -100, 100.0, 5.113950367707648e-189}, test_case{0.1, -101, 101.0, 2.518968499928658e-191},
        test_case{-0.3, -160, 20.5, 1.137045835246654e-264}
    );

    const double out = xsf::specfun::lpmv(x, m, v);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-13;
    CAPTURE(x, m, v, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

TEST_CASE("lpmv non-integer degree near an integer", "[lpmv][xsf_tests]") {
    // Regression test: sin(pi * v), tan(pi * v), v * v - j * j, Gamma(v - |m| + 1), and -v - 1 lost digits near
    // integer v.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for m, v, x in [
        (1, 2.9999999999999996, -0.5), (3, 3.0000000000000004, -0.5), (0, 2.999999, -0.5),
        (-4, 3.0000000000000004, 0.5), (-1, 1e-15, 0.5), (2, -1e-15, -0.5),
    ]:
        print(f"lpmv({x!r}, {m}, {v}) = {float(mpmath.legenp(v, m, x, type=2))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, int, double, double>;
    auto [x, m, v, desired] = GENERATE(
        test_case{-0.5, 1, 2.9999999999999996, -0.324759526419163},
        test_case{-0.5, 3, 3.0000000000000004, -9.742785792574923}, test_case{-0.5, 0, 2.999999, 0.43750032525287746},
        test_case{0.5, -4, 3.0000000000000004, 0.0023892195767195763}, test_case{0.5, -1, 1e-15, 0.5773502691896257},
        test_case{-0.5, 2, -1e-15, 3e-15}
    );

    const double out = xsf::specfun::lpmv(x, m, v);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-14;
    CAPTURE(x, m, v, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
