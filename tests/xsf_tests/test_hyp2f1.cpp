#include "../testing_utils.h"

#include <xsf/cephes/hyp2f1.h>

TEST_CASE("cephes::hyp2f1 with negative integers a, b and c == min(a, b)", "[cephes::hyp2f1][xsf_tests]") {
    // Regression test: the polynomial (1 - x)^(-max(a, b)) was inf or nan. The last two
    // guard the accuracy where 1 - x rounds and where it is exact.
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, double, double>;
    auto [a, b, c, x, desired] = GENERATE(
        test_case{-2.0, -2.0, -2.0, -2.0, 9.0}, test_case{-2.0, -3.0, -3.0, 1.0, 0.0},
        test_case{-20.0, -21.0, -21.0, 0.875, 0x1p-60}, test_case{-400.0, -400.0, -400.0, 1e-12, 0.9999999996},
        test_case{-103.0, -100.0, -103.0, 0.421875, 1.5928504711277122e-24}
    );

    const double out = xsf::cephes::hyp2f1(a, b, c, x);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-15;
    CAPTURE(a, b, c, x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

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
