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

TEST_CASE("hyp2f1 complex with c near 2b", "[hyp2f1][xsf_tests]") {
    // Regression test: the Lopez-Temme series stopped at its first (nearly) vanishing odd term.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import math, mpmath

    mpmath.mp.dps = 50

    for a, b, c in [(15.75, 16.3125, 32.625), (15.75, math.nextafter(16.3125, 0), 32.625), (17, 16, 32)]:
        print(f"hyp2f1({a}, {b!r}, {c}, 0.5+0.8660254037844386j) = "
              f"{complex(mpmath.hyp2f1(a, b, c, 0.5 + 0.8660254037844386j))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, std::complex<double>>;
    auto [a, b, c, desired] = GENERATE(
        test_case{15.75, 16.3125, 32.625, {-1.1451894360746242, 2.7647318680577566}},
        test_case{15.75, std::nextafter(16.3125, 0.0), 32.625, {-1.1451894360746193, 2.7647318680577584}},
        test_case{17.0, 16.0, 32.0, {-2.528983094321623, 1.460109070282603}}
    );

    const std::complex<double> z = {0.5, 0.8660254037844386};
    const std::complex<double> out = xsf::hyp2f1(a, b, c, z);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-13;
    CAPTURE(a, b, c, z, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
