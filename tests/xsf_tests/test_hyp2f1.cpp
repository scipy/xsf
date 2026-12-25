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

TEST_CASE("cephes::hyp2f1 with |a|, |b| > INT_MAX", "[cephes::hyp2f1][xsf_tests]") {
    // Regression test: round(a) and round(b) were converted to int, which is UB when the rounded value is not
    // representable as int, e.g. -3e9 or nan (reported by -fsanitize=float-cast-overflow).

    /*
    If you want to check the expected value below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    print(repr(float(mpmath.hyp2f1(-3e9, -4e9, -1e10, -1e-10))))
    */
    SET_FP_FORMAT()
    const double out = xsf::cephes::hyp2f1(-3e9, -4e9, -1e10, -1e-10);
    const double desired = 1.127496851575452;
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-14;
    CAPTURE(out, desired, error, rtol);
    REQUIRE(error <= rtol);

    REQUIRE(std::isnan(xsf::cephes::hyp2f1(std::numeric_limits<double>::quiet_NaN(), 0.5, 1.5, 0.5)));
}
