#include "../testing_utils.h"

#include <xsf/cephes/hyp2f1.h>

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

TEST_CASE("cephes::hyp2f1 with c - a - b near an integer", "[cephes::hyp2f1][xsf_tests]") {
    // Regression test for gh-461 (https://github.com/scipy/xsf/issues/461)

    /*
    import mpmath

    mpmath.mp.dps = 50

    for a, b, c, x in [
        (7.5, 2.5 - 1e-14, 10, 0.999), (-0.36, 13.36, 7, 0.905), (-47.25, 18.75, 131.50000000000006, 0.95),
        (4, 5.97e-13, 3.0000000000005977, 0.99998)
    ]:
        print(float(mpmath.hyp2f1(a, b, c, x)))
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, double, double>;
    auto [a, b, c, x, desired] = GENERATE(
        test_case{7.5, 2.5 - 1e-14, 10.0, 0.999, 465.3295114941829},
        test_case{-0.36, 13.36, 7.0, 0.905, -67.757407211541},
        test_case{-47.25, 18.75, 131.50000000000006, 0.95, 0.002786603084135516},
        test_case{4.0, 5.97e-13, 3.0000000000005977, 0.99998, 1.0000000099562605}
    );

    const double out = xsf::cephes::hyp2f1(a, b, c, x);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-13;
    CAPTURE(a, b, c, x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
