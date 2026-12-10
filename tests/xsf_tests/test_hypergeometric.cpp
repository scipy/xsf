#include "../testing_utils.h"
#include <cmath>
#include <limits>
#include <tuple>
#include <xsf/cpu/specfun.h>
#include <xsf/hyp2f1.h>

TEST_CASE("hyp2f1(-1, b, c, z) / gh-4446", "[hyp2f1][xsf_tests]") {
    constexpr double rtol = 1e-14;
    constexpr double atol = 1e-14; // absolute tolerance
    constexpr int size = 41;
    constexpr double start = -10.0;
    constexpr double end = 10.0;

    const std::vector<double> test_values = linspace(start, end, size);

    for (double b : test_values) {
        for (double c : test_values) {
            if (c == 0.0)
                continue;

            for (double z : test_values) {
                double expected = 1 - (b / c) * z;
                double result = xsf::hyp2f1(-1.0, b, c, z);

                double error;
                if (std::abs(expected) < atol) {
                    error = std::abs(result - expected);
                } else {
                    error = xsf::extended_relative_error(result, expected);
                }

                CAPTURE(b, c, z, result, expected, rtol, atol, error);
                REQUIRE(error <= std::max(rtol * std::abs(expected), atol));
            }
        }
    }
}

TEST_CASE("hyp2f1(nan, nan, nan, complex('nan')) / gh-94", "[hyp2f1][xsf_tests]") {
    double a = std::numeric_limits<double>::quiet_NaN();
    std::complex<double> z = {std::numeric_limits<double>::quiet_NaN(), 0.0};

    std::complex<double> result = xsf::hyp2f1(a, a, a, z);
    REQUIRE(std::isnan(result.real()));
    REQUIRE(std::isnan(result.imag()));
}

TEST_CASE("hyp1f1(nan, nan, complex('nan')) / gh-94", "[hyp1f1][xsf_tests]") {
    double a = std::numeric_limits<double>::quiet_NaN();
    std::complex<double> z = {std::numeric_limits<double>::quiet_NaN(), 0.0};

    std::complex<double> result = xsf::hyp1f1(a, a, z);
    REQUIRE(std::isnan(result.real()));
    REQUIRE(std::isnan(result.imag()));
}

TEST_CASE("hyp1f1(a, b, z) large |z| with ph z < 0 after Kummer", "[hyp1f1][xsf_tests]") {
    // Regression test for gh-398: the asymptotic expansion used e^{+pi i a}
    // for Im z < 0 (after Kummer's transformation).
    /*
    import mpmath

    mpmath.mp.dps = 50

    for a, b, z in [(0.5, 1.5, 5 - 25j), (0.5, 1.0, -5 + 25j), (2.5, 4.0, 1 - 40j)]:
        print(complex(mpmath.hyp1f1(a, b, z)))
    */
    SET_FP_FORMAT()
    using cd = std::complex<double>;
    using test_case = std::tuple<double, double, cd, cd>;
    auto [a, b, z, desired] = GENERATE(
        test_case{0.5, 1.5, {5, -25}, {0.24299529873403347, 2.780418451436882}},
        test_case{0.5, 1.0, {-5, 25}, {0.08623955921134369, 0.07114671464042453}},
        test_case{2.5, 4.0, {1, -40}, {0.047946430070203216, -0.001373279980288495}}
    );

    const cd out = xsf::hyp1f1(a, b, z);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 2e-8; // limited by the 8-term asymptotic series
    CAPTURE(a, b, z, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

TEST_CASE("hyp1f1(a, b, z) tiny a and b", "[hyp1f1][xsf_tests]") {
    // Regression test for gh-454: the series rounded `a + j - 1.0` and `b + j - 1.0`.
    /*
    import mpmath

    mpmath.mp.dps = 50

    for a, b, z in [(1e-17, 2e-17, 1 + 1j), (0.5, 1e-10, 2 + 1j), (-2.0, 1e-17, 1 + 1j)]:
        print(complex(mpmath.hyp1f1(a, b, z)))
    for a, b, x in [(1e-17, 2e-17, 1.0), (0.5, 1e-10, 2.0)]:
        print(float(mpmath.hyp1f1(a, b, x)))
    */
    SET_FP_FORMAT()
    using cd = std::complex<double>;
    using test_case = std::tuple<double, double, cd, cd>;
    auto [a, b, z, desired] = GENERATE(
        test_case{1e-17, 2e-17, {1, 1}, {1.2343469699579426, 1.1436776435894211}},
        test_case{0.5, 1e-10, {2, 1}, {14042459676.44257, 52867238789.94098}},
        test_case{-2.0, 1e-17, {1, 1}, {-2e+17, -2.0}}, test_case{1e-17, 2e-17, {1, 0}, {1.8591409142295225, 0.0}},
        test_case{0.5, 1e-10, {2, 0}, {49777855912.16767, 0.0}}
    );

    const cd out = xsf::hyp1f1(a, b, z);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-14;
    CAPTURE(a, b, z, out, desired, error, rtol);
    REQUIRE(error <= rtol);
    if (z.imag() == 0.0) {
        const double out_real = xsf::hyp1f1(a, b, z.real());
        const double error_real = xsf::extended_relative_error(out_real, desired.real());
        CAPTURE(out_real, error_real);
        REQUIRE(error_real <= rtol);
    }
}

TEST_CASE("hyp1f1(1, 2, z) complex z near 0: exp(z) - 1 cancels", "[hyp1f1][xsf_tests]") {
    // Regression test for the (exp(z) - 1) / z shortcut for a = 1, b = 2.
    /*
    import mpmath

    mpmath.mp.dps = 50

    for z in [1e-10 + 1e-10j, 1e-5 - 2e-5j, 1e-10j]:
        print(f"hyp1f1(1, 2, {z!r}) = {complex(mpmath.hyp1f1(1, 2, mpmath.mpc(z)))!r}")
    */
    SET_FP_FORMAT()
    using cd = std::complex<double>;
    using test_case = std::tuple<cd, cd>;
    auto [z, desired] = GENERATE(
        test_case{{1e-10, 1e-10}, {1.00000000005, 5.000000000333333e-11}},
        test_case{{1e-5, -2e-5}, {1.0000049999499996, -1.0000066666583331e-05}}, test_case{{0.0, 1e-10}, {1.0, 5e-11}}
    );

    const cd out = xsf::hyp1f1(1.0, 2.0, z);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 5e-15;
    CAPTURE(z, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

TEST_CASE("hyp1f1(-m, b, z) complex z, b > 0: the sum cancels", "[hyp1f1][xsf_tests]") {
    // Regression test: the terminating sum lost all digits (first case) or overflowed to NaN (second case).
    // The third case guards against overflow in the recurrence, the last against using it near a zero,
    // where the series is more accurate (its looser tolerance allows for one ulp of sensitivity in z).
    /*
    import mpmath

    mpmath.mp.dps = 80

    cases = [
        (100, 1.5, 50 + 0j),
        (300, 30, 1200 + 800j),
        (300, 1e6, -6500000 - 7086000j),
        (100000, 1, 1.445789e-05 + 0j),
    ]
    for m, b, z in cases:
        print(f"hyp1f1({-m}, {b}, {z!r}) = {complex(mpmath.hyp1f1(-m, b, mpmath.mpc(z)))!r}")
    */
    SET_FP_FORMAT()
    using cd = std::complex<double>;
    using test_case = std::tuple<double, double, cd, cd, double>;
    auto [a, b, z, desired, rtol] = GENERATE(
        test_case{-100.0, 1.5, {50.0, 0.0}, {349028945.61076254, 0.0}, 1e-13},
        test_case{-300.0, 30.0, {1200.0, 800.0}, {-1.2301245913118903e+266, 3.150150746329649e+266}, 1e-13},
        test_case{-300.0, 1e6, {-6500000.0, -7086000.0}, {7.112436050717468e+303, 9.083421027027172e+303}, 1e-13},
        test_case{-100000.0, 1.0, {1.445789e-05, 0.0}, {1.13035570491024e-07, 0.0}, 1e-9}
    );

    const cd out = xsf::hyp1f1(a, b, z);
    const double error = xsf::extended_relative_error(out, desired);
    CAPTURE(a, b, z, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
