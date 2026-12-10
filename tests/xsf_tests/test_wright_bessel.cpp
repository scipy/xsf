#include "../testing_utils.h"

#include <xsf/wright_bessel.h>

TEST_CASE("log_wright_bessel result close to 0", "[log_wright_bessel][xsf_tests]") {
    // Test that log_wright_bessel keeps the precision when Phi is close to 1, i.e.
    // when the result is close to 0. The last three cases have b one ulp below 1,
    // where log(Gamma(b)) is close to 0 as well.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 60

    def log_wright_bessel(a, b, x):
        a, b, x = map(mpmath.mpf, (a, b, x))
        t0 = mpmath.rgamma(b)
        # sum over k >= 1, so that log1p keeps the small terms
        tail = mpmath.nsum(lambda k: x**k / mpmath.factorial(k) * mpmath.rgamma(a * k + b), [1, mpmath.inf])
        return mpmath.log(t0) + mpmath.log1p(tail / t0)

    b1 = 0.9999999999999999
    for a, b, x in [
        (20, 1, 2.5), (100, 1, 1.5), (10, 2, 1e-3), (1e-4, 1, 1e-10),
        (10, b1, 3.63e-10), (100, b1, 2.5), (1e-4, b1, 1e-20),
    ]:
        print(f"log_wright_bessel({a}, {b}, {x}) = {float(log_wright_bessel(a, b, x))!r}")
    */
    SET_FP_FORMAT()
    static constexpr double b1 = 0.9999999999999999; // the largest double below 1
    using test_case = std::tuple<double, double, double, double>;
    auto [a, b, x, desired] = GENERATE(
        test_case{20, 1, 2.5, 1.0275794058280412e-18}, test_case{100, 1, 1.5, 1.6072654321882003e-158},
        test_case{10, 2, 1e-3, 2.5052108385127925e-11}, test_case{1e-4, 1, 1e-10, 1.0000577150076675e-10},
        test_case{10, b1, 3.63e-10, 3.594925664826874e-17}, test_case{100, b1, 2.5, -6.408381213480008e-17},
        test_case{1e-4, b1, 1e-20, -6.407381155765e-17}
    );

    const double out = xsf::log_wright_bessel(a, b, x);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-12;
    CAPTURE(a, b, x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

TEST_CASE("wright_bessel a * x overflow", "[wright_bessel][xsf_tests]") {
    // Regression test: in the large-x asymptotic expansion, Z = (a*x)^(1/(1+a)) was inf
    // when a * x overflowed, so log_wright_bessel returned NaN or inf.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 40

    def log_wright_bessel(a, b, x):
        # leading terms of the asymptotic expansion; the O(1/Z) terms are far below eps here
        a, b, x = map(mpmath.mpf, (a, b, x))
        Z = (a * x) ** (1 / (1 + a))
        return (1 + a) / a * Z + (0.5 - b) * mpmath.log(Z) - mpmath.log(2 * mpmath.pi * (1 + a)) / 2

    for a, b, x in [(2, 30, 1e308), (1.5, 0.3, 1.5e308)]:
        print(f"log_wright_bessel({a}, {b}, {x}) = {float(log_wright_bessel(a, b, x))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, double>;
    auto [a, b, x, desired] = GENERATE(
        test_case{2, 30, 1e308, 8.772053214638599e+102}, test_case{1.5, 0.3, 1.5e308, 3.6536063790548135e+123}
    );

    const double out = xsf::log_wright_bessel(a, b, x);
    // Z has a relative error of about log(a*x) * eps from the rounded exponent 1/(1+a)
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-12;
    CAPTURE(a, b, x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
    REQUIRE(xsf::wright_bessel(a, b, x) == INFINITY);
}

TEST_CASE("wright_bessel asymptotic overflow", "[wright_bessel][xsf_tests]") {
    // Regression test: in the large-x asymptotic expansion, pow(Z, 0.5 - b) * exp(.../a * Z)
    // overflowed in exp (or underflowed in pow) before the product was formed, so the
    // finite results below were returned as inf. The last case overflows: it was NaN.
    // The asymptotic expansion has a relative error of up to ~1e-7 here.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 40

    def wright_bessel(a, b, x):
        # direct series, terms are log-concave in k
        a, b, x = map(mpmath.mpf, (a, b, x))
        s, k, peak = mpmath.mpf(0), 0, mpmath.mpf(0)
        while True:
            t = mpmath.exp(k * mpmath.log(x) - mpmath.loggamma(k + 1) - mpmath.loggamma(a * k + b))
            s, peak, k = s + t, max(peak, t), k + 1
            if k > 20 and t < peak * mpmath.mpf(10) ** -40:
                return s

    for a, b, x in [(0.75, 20, 10**4.5), (2, 30, 1e8), (2, 30, 1.077e8), (4.9, 80, 5e15)]:
        print(f"wright_bessel({a!r}, {b!r}, {x!r}) = {float(wright_bessel(a, b, x))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, double>;
    auto [a, b, x, desired] = GENERATE(
        test_case{0.75, 20.0, std::pow(10.0, 4.5), 1.1535485239328934e271},
        test_case{2.0, 30.0, 1e8, 3.9803565273026949e298}, test_case{2.0, 30.0, 1.077e8, 6.652307057991812e307},
        test_case{4.9, 80.0, 5e15, 3.3341486964665926e91}, test_case{4.9, 150.0, 4.9e18, INFINITY}
    );

    const double out = xsf::wright_bessel(a, b, x);
    CAPTURE(a, b, x, out, desired);
    if (std::isinf(desired)) {
        REQUIRE(out == desired);
    } else {
        const double error = xsf::extended_relative_error(out, desired);
        const double rtol = 1e-6;
        CAPTURE(error, rtol);
        REQUIRE(error <= rtol);
    }
}

TEST_CASE("wright_bessel failed quadrature", "[wright_bessel][xsf_tests]") {
    // Regression test: the quadrature of the integral representation summed to a
    // non-positive number, so log_wright_bessel returned NaN or -inf, and
    // wright_bessel -inf or 0.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 40

    def log_wright_bessel(a, b, x):
        # log-sum-exp of the series terms around the largest one
        a, b, x = map(mpmath.mpf, (a, b, x))
        k = int(x)
        for _ in range(50):
            k = int(x * (a * k + b) ** -a)
        w = 30 * int(k**0.5) + 100
        t = lambda j: j * mpmath.log(x) - mpmath.loggamma(j + 1) - mpmath.loggamma(a * j + b)
        ts = [t(j) for j in range(max(k - w, 0), k + w)]
        m = max(ts)
        return m + mpmath.log(mpmath.fsum(mpmath.exp(s - m) for s in ts))

    for a, b, x in [(0.001, 100, 1e5), (0.05, 178.47, 2.01), (0.5, 100, 1e4)]:
        print(f"log_wright_bessel({a}, {b}, {x}) = {float(log_wright_bessel(a, b, x))!r}")
    for a, b, x in [(0.5, 100, 1e4), (0.1, 50, 3000)]:
        print(f"wright_bessel({a}, {b}, {x}) = {float(mpmath.exp(log_wright_bessel(a, b, x)))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<bool, double, double, double, double>;
    auto [log_wb, a, b, x, desired] = GENERATE(
        test_case{true, 0.001, 100, 1e5, 99143.46519165653}, test_case{true, 0.05, 178.47, 2.01, -743.5695142661981},
        test_case{true, 0.5, 100, 1e4, 300.2960914058538}, test_case{false, 0.5, 100, 1e4, 2.6117730406790956e+130},
        test_case{false, 0.1, 50, 3000, INFINITY}
    );

    const double out = log_wb ? xsf::log_wright_bessel(a, b, x) : xsf::wright_bessel(a, b, x);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-11;
    CAPTURE(log_wb, a, b, x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
