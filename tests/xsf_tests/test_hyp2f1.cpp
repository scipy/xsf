#include "../testing_utils.h"

#include <xsf/cephes/hyp2f1.h>
#include <xsf/hyp2f1.h>

TEST_CASE("cephes::hyp2f1 with b == -a", "[cephes::hyp2f1][xsf_tests]") {
    // Regression test for gh-460 (https://github.com/scipy/xsf/issues/460):
    // hyp2f1(n, -n, c, x) lost all digits because `a` and `b` were not swapped.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for a, c, x in [(195, 1, 0.9), (13, 0.5, 0.9), (195, -200.5, 0.01)]:
        print(f"hyp2f1({a}, {-a}, {c}, {x}) = {float(mpmath.hyp2f1(a, -a, c, x))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, double, double>;
    auto [a, b, c, x, desired] = GENERATE(
        test_case{195.0, -195.0, 1.0, 0.9, -0.019154323187421253}, test_case{13.0, -13.0, 0.5, 0.9, 0.4895143985151992},
        test_case{195.0, -195.0, -200.5, 0.01, 6.722964015601578}
    );

    const double out = xsf::cephes::hyp2f1(a, b, c, x);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-12;
    CAPTURE(a, b, c, x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

TEST_CASE("cephes::hyp2f1 with large c", "[cephes::hyp2f1][xsf_tests]") {
    // Regression test: the recurrence on c recursed forever when c + (2 - round(c - a - b)) rounded to c.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    REQUIRE(std::isnan(xsf::cephes::hyp2f1(1e17, 0.5, 1e17, nan)));
    REQUIRE(xsf::cephes::hyp2f1(1e17 - 1e7, 1e7 + 0.5, 1e17, 0.5) == inf);
}

TEST_CASE("hyp2f1 complex with c == a or c == b and a - b near 0", "[hyp2f1][xsf_tests]") {
    // Regression test: the 1/z transform returned nan or 0 for c == a or c == b with a - b rounding to 0.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    b1 = 0.01 - 2**-50
    cases = [(2, 2, 2, 3 + 1j), (0.7, 0.7, 0.7, 0.44 + 1.44j), (0.01, b1, 0.01, 1e6 + 1e6j), (0.01, b1, b1, 1e6 + 1e6j)]
    for a, b, c, z in cases:
        print(f"hyp2f1({a!r}, {b!r}, {c!r}, {z!r}) = {complex(mpmath.hyp2f1(a, b, c, z))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, std::complex<double>, std::complex<double>>;
    auto [a, b, c, z, desired] = GENERATE(
        test_case{2.0, 2.0, 2.0, {3.0, 1.0}, {0.12, -0.16}},
        test_case{0.7, 0.7, 0.7, {0.44, 1.44}, {0.49226414680450203, 0.5491123616224677}},
        test_case{0.01, 0.01 - 0x1p-50, 0.01, {1e6, 1e6}, {0.8677093725177856, 0.020448700361984675}},
        test_case{0.01, 0.01 - 0x1p-50, 0.01 - 0x1p-50, {1e6, 1e6}, {0.8677093725177746, 0.020448700361986233}}
    );

    const std::complex<double> out = xsf::hyp2f1(a, b, c, z);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 5e-15;
    CAPTURE(a, b, c, z, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
