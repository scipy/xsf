#include "../testing_utils.h"
#include <cmath>
#include <xsf/trig.h>

void check_zeros(double (*f)(double)) {
    std::vector<double> zeros{-0.0, 0.0};
    for (double x : zeros) {
        double result = f(x);
        CAPTURE(x, result);
        REQUIRE(std::signbit(result) == std::signbit(x));
        REQUIRE(result == 0.0);
    }
}

TEST_CASE("sindg IEEE pm zero scipy/20731", "[sindg][xsf_tests]") { check_zeros(&xsf::sindg); }

TEST_CASE("sinpi IEEE pm zero scipy/20731", "[sinpi][xsf_tests]") { check_zeros(&xsf::sinpi); }

TEST_CASE("tandg IEEE pm zero scipy/20731", "[tandg][xsf_tests]") { check_zeros(&xsf::tandg); }

TEST_CASE("tandg IEEE zero sign at multiples of 180 scipy/20731", "[tandg][xsf_tests]") {
    double x, result;
    for (int n : {1, 2}) {
        x = (2 * n + 1) * 180.0;
        result = xsf::tandg(x);
        CAPTURE(n, x, result);
        REQUIRE(std::signbit(result));
        REQUIRE(result == 0);
        x = (2 * n + 2) * 180.0;
        result = xsf::tandg(x);
        CAPTURE(n, x, result);
        REQUIRE(!std::signbit(result));
        REQUIRE(result == 0);
    }
    for (int n : {-1, -2}) {
        x = (2 * n - 1) * 180.0;
        result = xsf::tandg(x);
        CAPTURE(n, x, result);
        REQUIRE(!std::signbit(result));
        REQUIRE(result == 0);
        x = (2 * n - 2) * 180.0;
        result = xsf::tandg(x);
        CAPTURE(n, x, result);
        REQUIRE(std::signbit(result));
        REQUIRE(result == 0);
    }
}

TEST_CASE("cotdg IEEE zero sign at multiples of 90 scipy/20731", "[cotdg][xsf_tests]") {
    double x, result;
    for (int n : {1, 2}) {
        x = (4 * n - 3) * 90.0;
        result = xsf::cotdg(x);
        CAPTURE(n, x, result);
        REQUIRE(!std::signbit(result));
        REQUIRE(result == 0);
        x = (4 * n - 1) * 90.0;
        result = xsf::cotdg(x);
        CAPTURE(n, x, result);
        REQUIRE(std::signbit(result));
        REQUIRE(result == 0);
    }
    for (int n : {-1, -2}) {
        x = (4 * n + 3) * 90.0;
        result = xsf::cotdg(x);
        CAPTURE(n, x, result);
        REQUIRE(std::signbit(result));
        REQUIRE(result == 0);
        x = (4 * n + 1) * 90.0;
        result = xsf::cotdg(x);
        CAPTURE(n, x, result);
        REQUIRE(!std::signbit(result));
        REQUIRE(result == 0);
    }
}

TEST_CASE("tandg IEEE infinity sign scipy/20731", "[tandg][xsf_tests]") {
    double x, result;
    for (int n : {-2, -1, 0, 1, 2}) {
        x = (2 * n + 1) * 90.0;
        result = xsf::tandg(x);
        CAPTURE(n, x, result);
        REQUIRE(std::isinf(result));
        REQUIRE(std::signbit(result) == (n % 2 != 0));
    }
}

TEST_CASE("cotdg IEEE infinity sign scipy/20731", "[cotdg][xsf_tests]") {
    double x, result;
    for (double n : {-2.0, -1.0, -0.0, 0.0, 1.0, 2.0}) {
        x = n * 180.0;
        result = xsf::cotdg(x);
        CAPTURE(n, x, result);
        REQUIRE(std::isinf(result));
        if (std::signbit(n)) {
            REQUIRE(std::signbit(result) == (static_cast<int>(n) % 2 == 0));
        } else {
            REQUIRE(std::signbit(result) == (static_cast<int>(n) % 2 != 0));
        }
    }
}

/* These returned 0.0 for |x| > 1e14 because `x - 45 * floor(x / 45)` loses
 * accuracy there. An exact fmod by 360 first removes the limit. scipy/scipy#20723
 */
TEST_CASE("degree trig large arguments scipy/20723", "[sindg][cosdg][tandg][cotdg][xsf_tests]") {
    /* {x, x mod 360}. The reduction is exact, so the two must agree exactly. */
    std::vector<std::pair<double, double>> cases{
        {1e14 + 1.0, 281.0}, /* just past the old 1e14 cutoff */
        {2e14, 200.0},       /* the example in the issue */
        {1e15, 280.0},
        {9007199254740991.0, 31.0}, /* 2**53 - 1, the last odd integer */
        {1e16, 280.0},              /* beyond 2**53 */
        {1e17, 280.0},
        {1e18, 280.0},
        {1e300, 0.0},
        {360000000000030.0, 30.0},
        {360000000000090.0, 90.0}, /* pole of tandg */
        {360000000000123.0, 123.0},
        {360000000000180.0, 180.0}, /* pole of cotdg */
    };
    for (auto [x, reduced] : cases) {
        for (double sign : {1.0, -1.0}) {
            double y = sign * x;
            double y_reduced = sign * reduced;
            CAPTURE(x, reduced, sign);
            REQUIRE(xsf::sindg(y) == xsf::sindg(y_reduced));
            REQUIRE(xsf::cosdg(y) == xsf::cosdg(y_reduced));
            REQUIRE(xsf::tandg(y) == xsf::tandg(y_reduced));
            REQUIRE(xsf::cotdg(y) == xsf::cotdg(y_reduced));
        }
    }
    /* sindg(2e14) used to be 0.0; sindg(2e14 mod 360) = sindg(200) */
    REQUIRE(std::abs(xsf::sindg(2e14) + 0.3420201433256687) < 1e-15);
}

TEST_CASE("sinpi and cospi complex large imaginary part", "[sinpi][cospi][xsf_tests]") {
    // Reference values from mpmath with 1000 digits of precision:
    //
    // import mpmath as mp
    // mp.mp.dps = 1000
    // print(mp.nstr(mp.sinpi(0.25-225.0j),18))
    // print(mp.nstr(mp.cospi(0.25+225.0j),18))
    const double a = 3.41298689670248524e+306;
    const double rtol = 1e-12;
    std::complex<double> w;

    w = xsf::sinpi(std::complex<double>(0.25, -225.0));
    CAPTURE(w);
    REQUIRE(xsf::extended_relative_error(w, std::complex<double>(a, -a)) <= rtol);

    w = xsf::cospi(std::complex<double>(0.25, 225.0));
    CAPTURE(w);
    REQUIRE(xsf::extended_relative_error(w, std::complex<double>(a, -a)) <= rtol);
}

TEST_CASE("cospi complex imaginary part overflow sign", "[cospi][xsf_tests]") {
    const double inf = std::numeric_limits<double>::infinity();
    std::complex<double> w;

    w = xsf::cospi(std::complex<double>(0.25, 1000.0));
    CAPTURE(w);
    REQUIRE(w.real() == inf);
    REQUIRE(w.imag() == -inf);

    w = xsf::cospi(std::complex<double>(0.5, 1000.0));
    CAPTURE(w);
    REQUIRE(w.real() == 0.0);
    REQUIRE(w.imag() == -inf);

    w = xsf::cospi(std::complex<double>(0.0, 1000.0));
    CAPTURE(w);
    REQUIRE(w.real() == inf);
    REQUIRE(w.imag() == 0.0);
}

TEST_CASE("sinpi and cospi complex non-finite real part and huge imaginary part", "[sinpi][cospi][xsf_tests]") {
    // Regression test for gh-469: this returned +-inf instead of NaN.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const std::complex<double> z = GENERATE_COPY(std::complex<double>(nan, 1000.0), std::complex<double>(inf, -1000.0));

    const std::complex<double> s = xsf::sinpi(z);
    const std::complex<double> c = xsf::cospi(z);
    CAPTURE(z, s, c);
    REQUIRE(std::isnan(s.real()));
    REQUIRE(std::isnan(s.imag()));
    REQUIRE(std::isnan(c.real()));
    REQUIRE(std::isnan(c.imag()));
}

TEST_CASE("sinpi and cospi complex subnormal real part and large imaginary part", "[sinpi][cospi][xsf_tests]") {
    // Regression test for gh-469: 0.5 * sinpi(x) lost precision for subnormal sinpi(x).
    // x = 113 * 2**-1074, so that sinpi(x) ~ 355 * 2**-1074 is accurate to 1e-7.
    /*
    import mpmath

    mpmath.mp.dps = 50

    x = 113 * 2.0**-1074
    print(repr(float(mpmath.sinpi(mpmath.mpc(x, 225)).real)))
    print(repr(float(mpmath.cospi(mpmath.mpc(x, 225)).imag)))
    */
    SET_FP_FORMAT()
    const std::complex<double> z(5.6e-322, 225.0);
    const double desired = 8.465694494121489e-15;
    const double rtol = 1e-6;

    const double s = xsf::sinpi(z).real();
    const double c = xsf::cospi(z).imag();
    const double error_s = xsf::extended_relative_error(s, desired);
    const double error_c = xsf::extended_relative_error(c, -desired);
    CAPTURE(z, s, c, desired, error_s, error_c, rtol);
    REQUIRE(error_s <= rtol);
    REQUIRE(error_c <= rtol);
}
