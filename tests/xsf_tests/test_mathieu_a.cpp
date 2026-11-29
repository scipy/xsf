#include "../testing_utils.h"

#include <xsf/cpu/mathieu_legacy.h>

TEST_CASE("mathieu_a m = 0 tiny q", "[mathieu_a][xsf_tests]") {
    // Regression test: mathieu_a(0, q) was nan when -q**2/2 underflows to 0
    // or to a tiny subnormal.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for q in [1e-161, 5e-162, 2.5e-162, 1e-162, -1e-200]:
        # DLMF 28.6.1: a_0(q) = -q**2/2 + 7*q**4/128 - ...
        a = -mpmath.mpf(q) ** 2 / 2 + 7 * mpmath.mpf(q) ** 4 / 128
        # round to a multiple of the smallest subnormal (float() may round twice)
        print(f"mathieu_a(0, {q!r}) = {-(int(mpmath.nint(-a / 5e-324)) * 5e-324)!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double>;
    auto [q, desired] = GENERATE(
        test_case{1e-161, -5e-323}, test_case{5e-162, -1.5e-323}, test_case{2.5e-162, -5e-324}, test_case{1e-162, -0.0},
        test_case{-1e-200, -0.0}
    );

    const double out = xsf::cem_cva(0.0, q);
    CAPTURE(q, out, desired);
    REQUIRE(out == desired);
    REQUIRE(std::signbit(out));
}
