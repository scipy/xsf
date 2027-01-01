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

TEST_CASE("hyp2f1 complex with c - a near a negative integer", "[hyp2f1][xsf_tests]") {
    // Regression test: the 1/z transform was wrong when c - a was within rounding of a negative integer.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    cases = [(5.9, -4.1, 2.9, -0.81 - 1.86j), (22.1, 2.1, 9.1, 2 + 1j), (-5.7, -7.7, -8.7, 2 + 1j)]
    cases += [(1.0000000000000002, -1e-16, 1e-25, -1e300 + 0j)]
    for a, b, c, z in cases:
        print(f"hyp2f1({a}, {b}, {c}, {z}) = {complex(mpmath.hyp2f1(a, b, c, z))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, std::complex<double>, std::complex<double>>;
    auto [a, b, c, z, desired] = GENERATE(
        test_case{5.9, -4.1, 2.9, {-0.81, -1.86}, {-266.355813689049, -173.81144639377175}},
        test_case{22.1, 2.1, 9.1, {2.0, 1.0}, {0.020485834823733656, -0.021199046788637745}},
        test_case{-5.7, -7.7, -8.7, {2.0, 1.0}, {1.876734302222276, 1.4394035169265142}},
        // c - b is tiny, and large powers of z would overflow
        test_case{1.0000000000000002, -1e-16, 1e-25, {-1e300, 0.0}, {1000000001.000069, 0.0}}
    );

    const std::complex<double> out = xsf::hyp2f1(a, b, c, z);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-11;
    CAPTURE(a, b, c, z, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
