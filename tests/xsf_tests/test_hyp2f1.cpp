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

TEST_CASE("hyp2f1 complex with a - b or c - a - b near an integer", "[hyp2f1][xsf_tests]") {
    // Regression test: two large terms cancelled if the difference was only an integer up to rounding errors.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    cases = [(16.1, 9.1, -2.5, 1.4 + 0.3j), (1, 15.1, 16.1, 0.99 + 0.01j), (12.3, -4.6, 9.7, 0.95 - 0.4j)]
    cases += [(-31.1, -64.1, 63, 950 + 100j)]
    cases += [(1e-17, 3.3, 0.30000000000001, 0.7 + 0.6j), (3.100000000000004, 9.1, 9.10000000000001, -1.5 - 1j)]
    for a, b, c, z in cases:
        print(f"hyp2f1({a}, {b}, {c}, {z}) = {complex(mpmath.hyp2f1(a, b, c, z))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, std::complex<double>, std::complex<double>>;
    auto [a, b, c, z, desired] = GENERATE(
        test_case{16.1, 9.1, -2.5, {1.4, 0.3}, {5.9682312432202334e+19, -1.7712983707042755e+20}},
        test_case{1.0, 15.1, 16.1, {0.99, 0.01}, {21.546551315138625, 8.296909297002028}},
        test_case{12.3, -4.6, 9.7, {0.95, -0.4}, {-0.02480209106842497, 0.05615231531909468}},
        // overflows if the power of z is not multiplied last
        test_case{-31.1, -64.1, 63.0, {950.0, 100.0}, {1.9802943086843394e+133, 3.0514996555630414e+132}},
        // a or c - a is also near an integer, where the limit for an integer difference is inaccurate
        test_case{1e-17, 3.3, 0.30000000000001, {0.7, 0.6}, {1.0, 3.308725991835246e-17}},
        test_case{3.100000000000004, 9.1, 9.10000000000001, {-1.5, -1.0}, {0.01769166129487727, -0.04288997347388245}}
    );

    const std::complex<double> out = xsf::hyp2f1(a, b, c, z);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-12;
    CAPTURE(a, b, c, z, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
