#include "../testing_utils.h"

#include <xsf/erf.h>

TEST_CASE("erfi near overflow", "[erfi][erf][erfc][xsf_tests]") {
    // Regression test: erfi(y), erf(iy) and erfc(iy) were inf for 26.6417 < |y| < 26.7140,
    // where exp(y^2) overflows but erfi(y) does not.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for y in [26.65, 26.675331171194614, -26.714033109640933, 26.714033109640937]:
        print(f"erfi({y!r}) = {float(mpmath.erfi(y))!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double>;
    auto [y, desired] = GENERATE(
        test_case{26.65, 5.912168581618709e+306}, test_case{26.675331171194614, 2.2802139940971886e+307},
        test_case{-26.714033109640933, -1.797693134861981e+308},
        test_case{26.714033109640937, std::numeric_limits<double>::infinity()}
    );

    const double out = xsf::erfi(y);
    const double out_erf = xsf::erf(std::complex<double>(0, y)).imag();
    const double out_erfc = -xsf::erfc(std::complex<double>(0, y)).imag();
    const double rtol = 1e-14;
    CAPTURE(y, out, out_erf, out_erfc, desired, rtol);
    REQUIRE(xsf::extended_relative_error(out, desired) <= rtol);
    REQUIRE(xsf::extended_relative_error(out_erf, desired) <= rtol);
    REQUIRE(xsf::extended_relative_error(out_erfc, desired) <= rtol);
}
