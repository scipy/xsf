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

TEST_CASE("hyp2f1 with a negative integer c - b", "[hyp2f1][xsf_tests]") {
    // Regression test: the exponent c - a - b of the Euler transformation lost digits, as c - a was rounded.

    /*
    import mpmath

    mpmath.mp.dps = 50

    for z in [0.5, -2 + 1j]:
        print(f"hyp2f1(0.3, 10000003, 1e7, {z}) = {complex(mpmath.hyp2f1(0.3, 10000003, 1e7, z))!r}")
    print(f"hyp2f1(1e15 + 2, 2.05, 1e15, 0.5) = {float(mpmath.hyp2f1(1e15 + 2, 2.05, 1e15, 0.5))!r}")
    */
    SET_FP_FORMAT()
    const double rtol = 1e-14;

    const double out = xsf::hyp2f1(0.3, 10000003.0, 1e7, 0.5);
    const double error = xsf::extended_relative_error(out, 1.231144524147928);
    CAPTURE(out, error, rtol);
    CHECK(error <= rtol);

    // c - b rounds to an integer, but c - a is exact
    const double out_r = xsf::hyp2f1(1e15 + 2, 2.05, 1e15, 0.5);
    const double error_r = xsf::extended_relative_error(out_r, 4.141059695365526);
    CAPTURE(out_r, error_r);
    CHECK(error_r <= rtol);

    const std::complex<double> out_z = xsf::hyp2f1(0.3, 10000003.0, 1e7, std::complex<double>(-2.0, 1.0));
    const std::complex<double> desired_z(0.704650295665448, 0.06822852260078084);
    const double error_z = xsf::extended_relative_error(out_z, desired_z);
    CAPTURE(out_z, desired_z, error_z);
    CHECK(error_z <= rtol);
}

TEST_CASE("cephes::hyp2f1 with large c", "[cephes::hyp2f1][xsf_tests]") {
    // Regression test: the recurrence on c recursed forever when c + (2 - round(c - a - b)) rounded to c.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    REQUIRE(std::isnan(xsf::cephes::hyp2f1(1e17, 0.5, 1e17, nan)));
    REQUIRE(xsf::cephes::hyp2f1(1e17 - 1e7, 1e7 + 0.5, 1e17, 0.5) == inf);
}
