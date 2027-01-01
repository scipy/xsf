#include "../testing_utils.h"

#include <xsf/cpu/sphd_wave.h>

TEST_CASE("sdmn rescale in the forward recurrence", "[sdmn][xsf_tests]") {
    // Regression test: the forward-recurrence rescale in sdmn also scaled the
    // backward coefficient df[kb], so radial1(2, 130, 5, 30) had the wrong sign.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    from mpmath import mp, mpf, sqrt, pi, besselj, factorial, diff

    mp.dps = 90


    def radial1(m, n, c, x, kd):
        # Flammer: d_r from the three-term recurrence, R1 from its j_{m+r}(c x) series
        cs, rs = kd * mpf(c) ** 2, range((n - m) % 2, 400, 2)
        a = [(2*m + r + 2) * (2*m + r + 1) * cs / ((2*m + 2*r + 3) * (2*m + 2*r + 5)) for r in rs]
        b = [(m + r) * (m + r + 1) + (2 * (m + r) * (m + r + 1) - 2*m*m - 1) * cs
             / ((2*m + 2*r - 1) * (2*m + 2*r + 3)) for r in rs]
        g = [r * (r - 1) * cs / ((2*m + 2*r - 3) * (2*m + 2*r - 1)) for r in rs]
        N, lam = len(b), mpf(n * (n + 1))
        v = [mpf(int(i == (n - m) // 2)) for i in range(N)]
        for _ in range(30):  # inverse iteration with the shift updated from the solution
            cp, dp = [mpf(0)] * N, [mpf(0)] * N  # Thomas algorithm for (A - lam) w = v
            for i in range(N):
                den = b[i] - lam - (g[i] * cp[i - 1] if i else 0)
                cp[i] = a[i] / den
                dp[i] = (v[i] - (g[i] * dp[i - 1] if i else 0)) / den
            w = dp[:]
            for i in range(N - 2, -1, -1):
                w[i] -= cp[i] * w[i + 1]
            k = max(range(N), key=lambda i: abs(w[i]))
            lam += v[k] / w[k]
            v = [wi / w[k] for wi in w]
        f = [factorial(2*m + r) / factorial(r) for r in rs]
        s = sum(fi * di for fi, di in zip(f, v))

        def r1(x):
            z = c * x
            t = sum((-1) ** ((r + m - n) // 2) * fi * di * sqrt(pi / (2 * z)) * besselj(m + r + mpf(1) / 2, z)
                    for r, fi, di in zip(rs, f, v))
            return ((x * x - kd) / (x * x)) ** (mpf(m) / 2) * t / s

        return r1(mpf(x)), diff(r1, mpf(x))


    for kd in (1, -1):
        print([repr(float(t)) for t in radial1(2, 130, 5, 30, kd)])
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<int, double, double>;
    auto [kd, desired_f, desired_d] = GENERATE(
        test_case{1, 0.00864353135991508, 0.008964805883160513},
        test_case{-1, 0.00878308241400698, 0.008065456488559155}
    );

    double r1f, r1d;
    if (kd == 1) {
        xsf::prolate_radial1_nocv(2.0, 130.0, 5.0, 30.0, r1f, r1d);
    } else {
        xsf::oblate_radial1_nocv(2.0, 130.0, 5.0, 30.0, r1f, r1d);
    }
    const double error_f = xsf::extended_relative_error(r1f, desired_f);
    const double error_d = xsf::extended_relative_error(r1d, desired_d);
    const double rtol = 1e-13;
    CAPTURE(kd, r1f, r1d, desired_f, desired_d, error_f, error_d, rtol);
    REQUIRE(error_f <= rtol);
    REQUIRE(error_d <= rtol);
}
