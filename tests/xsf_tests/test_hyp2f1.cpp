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

TEST_CASE("hyp2f1 complex z with large negative c", "[hyp2f1][xsf_tests]") {
    // Regression test: the Euler and Pfaff transformations cancelled or overflowed

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for a, b, c, z in [
        (2.528, -1.272, -4160.5, 0.0175 + 0.0769j),
        (3.5, 4.2, -3000.5, 0.3 + 0.2j),
        (3.5, 0.2, -3000.5, -0.3 + 0.2j),
        (2.5, -1.25, -150.5, 0.02 + 0.08j),
    ]:
        print(f"hyp2f1({a}, {b}, {c}, {z}) = {complex(mpmath.hyp2f1(a, b, c, z, maxprec=100000))}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, std::complex<double>, std::complex<double>>;
    auto [a, b, c, z, desired] = GENERATE(
        test_case{2.528, -1.272, -4160.5, {0.0175, 0.0769}, {1.0000135251051794, 5.943561321775497e-05}},
        test_case{3.5, 4.2, -3000.5, {0.3, 0.2}, {0.9985312011078191, -0.0009775468227558874}},
        test_case{3.5, 0.2, -3000.5, {-0.3, 0.2}, {1.0000699988327297, -4.668410318538141e-05}},
        test_case{2.5, -1.25, -150.5, {0.02, 0.08}, {1.000414917977922, 0.0016613242059231096}}
    );

    const std::complex<double> out = xsf::hyp2f1(a, b, c, z);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-14;
    CAPTURE(a, b, c, z, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
