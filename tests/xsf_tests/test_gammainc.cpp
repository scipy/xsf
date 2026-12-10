#include "../testing_utils.h"

#include <xsf/gamma.h>

/*
If you want to check the expected values below with mpmath, this is the script.
It prints log(x^a e^-x / Gamma(a)): this factor (and so gammainc if x < a, or
gammaincc if x > a) underflows to 0.

import mpmath

mpmath.mp.dps = 50

for a, x in [(1.7976931348623157e308, 3.0), (4.4e306, 3.7e180), (2.54e305, 1e308)]:
    print(f"({a!r}, {x!r}): {mpmath.mpf(a) * mpmath.log(x) - x - mpmath.loggamma(a)}")
*/

TEST_CASE("gammainc huge a", "[gammainc][gammaincc][xsf_tests]") {
    // Regression test for gh-462: these were NaN.
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double>;
    auto [a, x, desired] = GENERATE(
        test_case{std::numeric_limits<double>::max(), 3.0, 0.0}, test_case{4.4e306, 3.7e180, 0.0},
        test_case{2.54e305, 1e308, 1.0}
    );

    const double p = xsf::gammainc(a, x);
    const double q = xsf::gammaincc(a, x);
    CAPTURE(a, x, p, q, desired);
    REQUIRE(p == desired);
    REQUIRE(q == 1.0 - desired);
}

/*
If you want to check the expected values below with mpmath, this is the script:

import mpmath

mpmath.mp.dps = 50

for a, x in [(1e-300, 0.5), (1e-310, 0.5), (1e-300, 5.0)]:
    p = mpmath.gammainc(a, 0, x, regularized=True)
    q = mpmath.gammainc(a, x, mpmath.inf, regularized=True)
    print(f"({a!r}, {x!r}): gammainc = {float(p)!r}, gammaincc = {float(q)!r}")
*/

TEST_CASE("gammainc tiny a", "[gammainc][xsf_tests]") {
    // Regression test for gh-456: this exceeded 1 by 2e-14, or returned 0 for a < 1e-308.
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double>;
    auto [a, x, desired] = GENERATE(test_case{1e-300, 0.5, 1.0}, test_case{1e-310, 0.5, 1.0});

    const double out = xsf::gammainc(a, x);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 2e-15;
    CAPTURE(a, x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

TEST_CASE("gammaincc tiny a", "[gammaincc][xsf_tests]") {
    // Regression test for gh-456: relative error 2e-14.
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double>;
    auto [a, x, desired] =
        GENERATE(test_case{1e-300, 0.5, 5.597735947761608e-301}, test_case{1e-300, 5.0, 1.1482955912753257e-303});

    const double out = xsf::gammaincc(a, x);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 2e-15;
    CAPTURE(a, x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

/*
If you want to check the expected values below with mpmath, this is the script.
It uses the uniform expansion of DLMF 8.12 up to c_1, as
mpmath.gammainc is too slow for these a.

from mpmath import mp, mpf, sqrt, log, exp, erfc, pi

mp.dps = 60

for a, x in [(1e16, 1.00000006e16), (1e18, 1.000000005e18)]:
    a, x = mpf(a), mpf(x)
    lam = x / a
    mu = lam - 1
    eta = sqrt(2 * (mu - log(lam)))
    c0 = 1 / mu - 1 / eta
    c1 = 1 / eta**3 - 1 / mu**3 - 1 / mu**2 - 1 / (12 * mu)
    q = erfc(eta * sqrt(a / 2)) / 2 + exp(-a * eta**2 / 2) / sqrt(2 * pi * a) * (c0 + c1 / a)
    print(f"({float(a)!r}, {float(x)!r}): {float(q)!r}")
*/

TEST_CASE("gammaincc huge a continued fraction", "[gammaincc][xsf_tests]") {
    // Regression test: the continued fraction lost the 1 in 1 - a for a > 2^53 (relative error 2e-9).
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double>;
    auto [a, x, desired] = GENERATE(
        test_case{1e16, 1.00000006e16, 9.8658835389092e-10}, test_case{1e18, 1.000000005e18, 2.8665158377295024e-07}
    );

    const double out = xsf::gammaincc(a, x);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-13;
    CAPTURE(a, x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

/*
Reference values from scipy/scipy#26535, computed with mpmath at high precision:

import mpmath
mpmath.mp.dps = 100
for a, x in [
    (4539.614661308867, 2638.6378101262785),
    (5965.501074765158, 3523.3376721550385),
    (4532.911009098821, 2712.1745705964317),
    (4600.0208596645925, 2684.1106365520723),
]:
    p = mpmath.gammainc(a, 0, x, regularized=True)
    print(repr(float(p)))
*/
TEST_CASE("gammainc large-a lower-tail gh-26535 repro points", "[gammainc][xsf_tests]") {
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double>;
    auto [a, x, desired] = GENERATE(
        test_case{4539.614661308867, 2638.6378101262785, 1.0535831861145413e-246},
        test_case{5965.501074765158, 3523.3376721550385, 2.8344710632721627e-306},
        test_case{4532.911009098821, 2712.1745705964317, 6.239827729196435e-223},
        test_case{4600.0208596645925, 2684.1106365520723, 1.001757841288208e-246}
    );

    const double out = xsf::gammainc(a, x);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-12;
    CAPTURE(a, x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

/*
Reference values computed with mpmath at 120 digits:

import mpmath
mpmath.mp.dps = 120
for a, x in [(262.75, 15.5), (275.5, 16.25)]:
    p = mpmath.gammainc(a, 0, x, regularized=True)
    print(repr(float(p)))
*/
TEST_CASE("gammainc moderate-a lower-tail non-regression points", "[gammainc][xsf_tests]") {
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double>;
    auto [a, x, desired] = GENERATE(
        test_case{262.75, 15.5, 6.62843826487638e-218},
        test_case{275.5, 16.25, 2.1600365487770085e-228}
    );

    const double out = xsf::gammainc(a, x);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 5e-13;
    CAPTURE(a, x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
