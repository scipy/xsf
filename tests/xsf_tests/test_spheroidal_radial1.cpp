#include "../testing_utils.h"

#include <xsf/cpu/sphd_wave.h>

// The backward recurrence in sphj overflowed for c * x above about 4.5e3, making the
// radial functions of the first kind NaN. Reference values from the Bessel series
// DLMF 30.11.3 in mpmath (kd = 1 prolate, kd = -1 oblate):
//
// import mpmath as mp
// mp.mp.dps = 50
// def rad1(m, n, c, x, kd, N=40):
//     c, x = mp.mpf(c), mp.mpf(x)
//     g, rs = kd * c**2, [(n - m) % 2 + 2 * i for i in range(N)]
//     A = mp.zeros(N, N)
//     for i, r in enumerate(rs):
//         q = 2 * m + 2 * r
//         A[i, i] = (m + r) * (m + r + 1) + (2 * (m + r) * (m + r + 1) - 2 * m**2 - 1) * g / ((q - 1) * (q + 3))
//         if i + 1 < N:
//             A[i, i + 1] = (2 * m + r + 2) * (2 * m + r + 1) * g / ((q + 3) * (q + 5))
//         if i > 0:
//             A[i, i - 1] = r * (r - 1) * g / ((q - 3) * (q - 1))
//     E, V = mp.eig(A)
//     j = sorted(range(N), key=lambda i: mp.re(E[i]))[(n - m) // 2]
//     w = [mp.factorial(r + 2 * m) / mp.factorial(r) * mp.re(V[i, j]) for i, r in enumerate(rs)]
//     w = [(-1) ** ((r + m - n) // 2) * t / sum(w) for t, r in zip(w, rs)]
//     z = c * x
//     sj = [mp.sin(z) / z, mp.sin(z) / z**2 - mp.cos(z) / z]  # upward is stable for k < z
//     for k in range(1, m + rs[-1] + 1):
//         sj.append((2 * k + 1) / z * sj[k] - sj[k - 1])
//     s = sum(t * sj[m + r] for t, r in zip(w, rs))
//     ds = sum(t * (sj[m + r - 1] - (m + r + 1) / z * sj[m + r] if m + r else -sj[1]) for t, r in zip(w, rs))
//     a = (1 - kd / x**2) ** (mp.mpf(m) / 2)
//     return a * s, kd * m / x**3 / (1 - kd / x**2) * a * s + a * c * ds

TEST_CASE("prolate_radial1 large c * x", "[prolate_radial1][xsf_tests]") {
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, double, double, double>;
    auto [m, n, c, x, desired0, desired1] = GENERATE(
        test_case{0, 0, 12.19, 398.9, -1.1756390360496324e-4, 2.0571797683752982e-3},
        test_case{2, 15, 15.21, 373.9, 1.2894731387483126e-4, -1.8186993518720349e-3}
    );

    double out0, out1;
    xsf::prolate_radial1_nocv(m, n, c, x, out0, out1);
    const double error0 = xsf::extended_relative_error(out0, desired0);
    const double error1 = xsf::extended_relative_error(out1, desired1);
    const double rtol = 5e-12;
    CAPTURE(m, n, c, x, out0, desired0, error0, out1, desired1, error1, rtol);
    REQUIRE(error0 <= rtol);
    REQUIRE(error1 <= rtol);
}

TEST_CASE("oblate_radial1 large c * x", "[oblate_radial1][xsf_tests]") {
    SET_FP_FORMAT()
    double out0, out1;
    xsf::oblate_radial1_nocv(1.0, 4.0, 5.0, 2000.0, out0, out1);
    const double desired0 = -3.0721808360252603e-5, desired1 = -4.7580410655169896e-4;
    const double error0 = xsf::extended_relative_error(out0, desired0);
    const double error1 = xsf::extended_relative_error(out1, desired1);
    const double rtol = 5e-12;
    CAPTURE(out0, desired0, error0, out1, desired1, error1, rtol);
    REQUIRE(error0 <= rtol);
    REQUIRE(error1 <= rtol);
}
