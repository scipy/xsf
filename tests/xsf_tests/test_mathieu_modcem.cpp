#include "../testing_utils.h"

#include <xsf/cpu/mathieu_legacy.h>

TEST_CASE("mathieu_modcem1/2 near a zero of a Bessel product term", "[mathieu_modcem][xsf_tests]") {
    // Regression test: the Bessel product series stopped at the first small
    // term from the fifth on, which can come before the largest terms when a
    // product vanishes at a Bessel zero.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50


    def mathieu_modc(m, q, x, kind, terms=160):
        # Fourier coefficients A_{2k} of ce_m (m even): eigenvector of the
        # recurrence matrix (DLMF 28.4.5), normalized by DLMF 28.4.9.
        q = mpmath.mpf(q)
        M = mpmath.matrix(terms, terms)
        for k in range(terms):
            M[k, k] = (2 * k) ** 2
            if k + 1 < terms:
                M[k, k + 1] = M[k + 1, k] = q
        M[1, 0] = 2 * q
        E, V = mpmath.eig(M)
        i = sorted(range(terms), key=lambda j: mpmath.re(E[j]))[m // 2]
        A = [mpmath.re(V[k, i]) for k in range(terms)]
        norm = mpmath.sqrt(2 * A[0] ** 2 + sum(a**2 for a in A[1:]))
        A = [a / norm if A[m // 2] > 0 else -a / norm for a in A]
        # Bessel product series (DLMF 28.24.2), shifted by s = m/2
        s, h = m // 2, mpmath.sqrt(q)
        C = mpmath.besselj if kind == 1 else mpmath.bessely

        def f(z):
            u1, u2 = h * mpmath.exp(-z), h * mpmath.exp(z)
            tot = sum(
                (-1) ** (s + k)
                * A[k]
                * (mpmath.besselj(k - s, u1) * C(k + s, u2) + mpmath.besselj(k + s, u1) * C(k - s, u2))
                for k in range(terms)
            )
            return tot / ((2 if s == 0 else 1) * A[s])

        x = mpmath.mpf(x)
        return f(x), mpmath.diff(f, x)


    for m, q, x, kind in [
        (0, 66.56102285421228, 0.07244640241647568, 1),
        (12, 2.0, 1.949636167397524, 1),
        (36, 1000.0, 1.25, 2),
    ]:
        print(m, q, x, kind, *(mpmath.nstr(v, 17) for v in mathieu_modc(m, q, x, kind)))
    */
    SET_FP_FORMAT()
    // kind, m, q, x, value, derivative
    using test_case = std::tuple<int, double, double, double, double, double>;
    auto [kind, m, q, x, value_desired, deriv_desired] = GENERATE(
        test_case{1, 0.0, 66.56102285421228, 0.07244640241647568, 0.082659000847776013, -2.8965809932388836},
        test_case{1, 12.0, 2.0, 1.949636167397524, 0.060461940719541664, 0.45326616583324855},
        test_case{2, 36.0, 1000.0, 1.25, -0.077171806756564568, -1.6082266501903849}
    );

    double value, deriv;
    if (kind == 1) {
        xsf::mcm1(m, q, x, value, deriv);
    } else {
        xsf::mcm2(m, q, x, value, deriv);
    }
    const double rtol = 1e-13;
    const double value_error = xsf::extended_relative_error(value, value_desired);
    const double deriv_error = xsf::extended_relative_error(deriv, deriv_desired);
    CAPTURE(kind, m, q, x, value, value_desired, value_error, deriv, deriv_desired, deriv_error);
    REQUIRE(value_error <= rtol);
    REQUIRE(deriv_error <= rtol);
}
