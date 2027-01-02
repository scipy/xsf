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

TEST_CASE("hyp2f1 complex z with c < 0 and |z| >= 1.1", "[hyp2f1][xsf_tests]") {
    // Regression test: the two terms of the 1/z transformation cancelled for a, b > 0.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 200

    for a, b, c, z in [
        (18.2, 20.5, -10.3, -2 + 1j), (20.5, 18.2, -30.3, 1 + 2j), (30.5, 28.2, -20.3, 3e4 - 4e4j)
    ]:
        print(f"hyp2f1({a}, {b}, {c}, {z}) = {complex(mpmath.hyp2f1(a, b, c, z))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, std::complex<double>, std::complex<double>>;
    auto [a, b, c, z, desired] = GENERATE(
        test_case{18.2, 20.5, -10.3, {-2.0, 1.0}, {0.6461425978879279, -0.6707487373824832}},
        test_case{20.5, 18.2, -30.3, {1.0, 2.0}, {-1.1365423142024954e+23, -2.4374060180830436e+22}},
        // (1 - z)^(c - a - b) underflows
        test_case{30.5, 28.2, -20.3, {30000.0, -40000.0}, {1.2176460650270686e-121, 4.7520729984831043e-122}}
    );

    const std::complex<double> out = xsf::hyp2f1(a, b, c, z);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 2e-11;
    CAPTURE(a, b, c, z, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

TEST_CASE("cephes::hyp2f1 with large c", "[cephes::hyp2f1][xsf_tests]") {
    // Regression test: the recurrence on c recursed forever when c + (2 - round(c - a - b)) rounded to c.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    REQUIRE(std::isnan(xsf::cephes::hyp2f1(1e17, 0.5, 1e17, nan)));
    REQUIRE(xsf::cephes::hyp2f1(1e17 - 1e7, 1e7 + 0.5, 1e17, 0.5) == inf);
}
