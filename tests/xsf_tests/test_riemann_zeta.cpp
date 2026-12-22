#include "../testing_utils.h"

#include <xsf/zeta.h>

TEST_CASE("riemann_zeta complex z near 0", "[riemann_zeta][xsf_tests]") {
    // Regression test: the reflection formula evaluated zeta(1 - z) next to its pole,
    // losing accuracy for non-real abs(z) < 1/2.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    from mpmath import mp, mpc, zeta

    mp.dps = 50
    for z in [1e-6 - 2e-6j, 1e-5 + 1e-5j, -1e-3 + 3e-3j]:
        w = zeta(mpc(z))
        print(f"{z!r}: ({float(w.real)!r}, {float(w.imag)!r})")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<std::complex<double>, std::complex<double>>;
    auto [z, desired] = GENERATE(
        test_case{{1e-6, -2e-6}, {-0.5000009189355237, 1.8378810791202557e-06}},
        test_case{{1e-5, 1e-5}, {-0.50000918938533, -9.189585969693889e-06}},
        test_case{{-1e-3, 3e-3}, {-0.4990730620890677, -0.002750778612088271}}
    );

    const auto out = xsf::riemann_zeta(z);
    // The imaginary part is checked separately: it is much smaller than the real part.
    const double re_error = xsf::extended_relative_error(out.real(), desired.real());
    const double im_error = xsf::extended_relative_error(out.imag(), desired.imag());
    const double rtol = 5e-15;
    CAPTURE(z, out, desired, re_error, im_error, rtol);
    REQUIRE(re_error <= rtol);
    REQUIRE(im_error <= rtol);
}

TEST_CASE("riemann_zeta and zetac just below x = -0.01", "[riemann_zeta][zetac][xsf_tests]") {
    // Regression test: the reflection formula evaluated zeta(1 - x) next to its pole at
    // the rounded 1 - x, losing accuracy for x just below -0.01.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    from mpmath import mp, zeta

    mp.dps = 50
    for x in [-0.011, -0.0105]:
        z = zeta(x)
        print(f"{x!r}: {float(z)!r}, {float(z - 1)!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double>;
    auto [x, desired, desired_c] = GENERATE(
        test_case{-0.011, -0.49001174313517104, -1.490011743135171},
        test_case{-0.0105, -0.4904605992943153, -1.4904605992943152}
    );

    const double out = xsf::riemann_zeta(x);
    const double out_c = xsf::zetac(x);
    const double error = xsf::extended_relative_error(out, desired);
    const double error_c = xsf::extended_relative_error(out_c, desired_c);
    const double rtol = 1e-15;
    CAPTURE(x, out, desired, error, out_c, desired_c, error_c, rtol);
    REQUIRE(error <= rtol);
    REQUIRE(error_c <= rtol);
}
