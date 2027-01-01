#include "../testing_utils.h"

#include <cfenv>
#include <xsf/cpu/sphd_wave.h>

TEST_CASE("prolate_radial1 m = 0, abs(x) <= 1", "[prolate_radial1][xsf_tests]") {
    // Regression test for scipy/scipy#5227: R1 was nan for x <= 1, but for m = 0 it is
    // regular there (without FE_DIVBYZERO at x = 0). Reference values from mpmath:
    //
    // from mpmath import mp, mpf, matrix, eig, sqrt, pi, besselj, diff
    // mp.dps = 50
    // def r1(n, c, x, N=40):  # m = 0: sum' i**(r-n) d_r j_r(c x) / sum' d_r
    //     c, rs = mpf(c), range(n % 2, n % 2 + 2 * N, 2)
    //     A = matrix(N, N)  # three-term recurrence for d_r
    //     for i, r in enumerate(rs):
    //         A[i, i] = r * (r + 1) + (2 * r * (r + 1) - 1) * c**2 / ((2 * r - 1) * (2 * r + 3))
    //         if i + 1 < N:
    //             A[i, i + 1] = (r + 2) * (r + 1) * c**2 / ((2 * r + 3) * (2 * r + 5))
    //         if i > 0:
    //             A[i, i - 1] = r * (r - 1) * c**2 / ((2 * r - 3) * (2 * r - 1))
    //     E, V = eig(A)
    //     k = sorted(range(N), key=lambda i: E[i].real)[n // 2]
    //     d = [V[i, k].real for i in range(N)]
    //     j = lambda r, z: sqrt(pi / 2) * besselj(r + 0.5, z) / sqrt(z) if z else mpf(r == 0)
    //     f = lambda t: sum(1j ** (r - n) * dr * j(r, c * t) for r, dr in zip(rs, d)).real / sum(d)
    //     return f(mpf(x)), diff(f, mpf(x))
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, double, double, double>;
    auto [m, n, c, x, r1f_ref, r1d_ref] = GENERATE(
        test_case{0, 0, 1, 0.9, 0.9793448405747035, -0.29623891985037654},
        test_case{0, 1, 1, -0.9, -0.2881528133977577, 0.26769996128246104},
        test_case{0, 0, 1, 1.0, 0.9483719511961997, -0.3229206232324229},
        test_case{0, 20, 1, 0.0, 1.0217986637516147e-31, 0.0}
    );

    double r1f, r1d, r1f_cv, r1d_cv;
    const double cv = xsf::prolate_segv(m, n, c);
    std::feclearexcept(FE_ALL_EXCEPT);
    xsf::prolate_radial1_nocv(m, n, c, x, r1f, r1d);
    xsf::prolate_radial1(m, n, c, cv, x, r1f_cv, r1d_cv);
    const bool divbyzero = std::fetestexcept(FE_DIVBYZERO);
    const double rtol = 1e-13;
    CAPTURE(m, n, c, x, r1f, r1d, r1f_cv, r1d_cv, rtol);
    REQUIRE_FALSE(divbyzero);
    REQUIRE(xsf::extended_relative_error(r1f, r1f_ref) <= rtol);
    REQUIRE(xsf::extended_relative_error(r1d, r1d_ref) <= rtol);
    REQUIRE(xsf::extended_relative_error(r1f_cv, r1f_ref) <= rtol);
    REQUIRE(xsf::extended_relative_error(r1d_cv, r1d_ref) <= rtol);
}
