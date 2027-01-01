#include "../testing_utils.h"
#include <complex>
#include <tuple>
#include <xsf/cpu/airy.h>
#include <xsf/cpu/bessel.h>

TEST_CASE("iv tiny inputs", "[bessel][xsf_tests]") {
    using test_case = std::tuple<long, double, double, double>;

    // Reference values computed with mpmath.
    auto [n, z, ref, rtol] = GENERATE(
        test_case{1, 1e-50, 5e-51, 1e-14}, test_case{100, 0.1, 8.45293498689205e-289, 1e-10},
        test_case{10, 5.2250558491838786e-27, 4.0817497902418315e-273, 1e-14},
        test_case{3, 1e-50, 2.0833333333333333e-152, 1e-14}, test_case{10, 1e-29, 2.6911444554673707e-300, 1e-8},
        test_case{20, 1e-14, 3.919904349624791e-305, 1e-8}, test_case{200, 5, 5.065429051896385e-296, 1e-10}
    );

    double result = xsf::cyl_bessel_i(n, z); // calls cephes::iv
    double rel_err = xsf::extended_relative_error(result, ref);

    CAPTURE(n, z, result, ref, rel_err, rtol);
    REQUIRE(rel_err <= rtol);
}

TEST_CASE("jv power series overflow keeps the sign", "[bessel][xsf_tests]") {
    // Regression test for gh-341: the first case returned +inf.
    // mpmath.besselj(v, x) is -4.2372e+431 and 1.6148e+428, respectively.
    const double inf = std::numeric_limits<double>::infinity();
    REQUIRE(xsf::cyl_bessel_j(-123.57388919180612, 0.028605192190944706) == -inf);
    REQUIRE(xsf::cyl_bessel_j(-124.68311766689978, 0.032989216721374115) == inf);
}

TEST_CASE("iv large v where u_1(t) vanishes", "[bessel][xsf_tests]") {
    // Regression test for gh-468: x = |v| * sqrt(2/3), where u_1(t) = 0.
    // from mpmath import mp, mpf, besseli
    // mp.dps = 50
    // float(besseli(v, mpf(x)))
    using test_case = std::tuple<double, double, double>;
    auto [v, x, ref] = GENERATE(
        test_case{100, 81.6496580927726, 6392289838.26386}, test_case{-100.5, 82.05790638323647, 7258961449.952213}
    );

    double result = xsf::cyl_bessel_i(v, x);
    double rel_err = xsf::extended_relative_error(result, ref);

    SET_FP_FORMAT()
    CAPTURE(v, x, result, ref, rel_err);
    REQUIRE(rel_err <= 1e-13);
}

TEST_CASE("iv for v just above an integer at x = 2", "[bessel][xsf_tests]") {
    // from mpmath import mp, mpf, besseli
    // mp.dps = 50
    // float(besseli(v, mpf(2)))
    using test_case = std::tuple<double, double>;
    auto [v, ref] = GENERATE(test_case{0x1p-52, 2.2795853023360673}, test_case{1 + 0x1p-52, 1.5906368546373288});

    double result = xsf::cyl_bessel_i(v, 2.0);
    double rel_err = xsf::extended_relative_error(result, ref);

    SET_FP_FORMAT()
    CAPTURE(v, result, ref, rel_err);
    REQUIRE(rel_err <= 1e-14);
}

TEST_CASE("iv large v near the overflow threshold", "[bessel][xsf_tests]") {
    // These returned inf, although the results are below DBL_MAX.
    // from mpmath import mp, mpf, besseli
    // mp.dps = 50
    // float(besseli(mpf(v), mpf(x)))
    using test_case = std::tuple<double, double, double>;
    auto [v, x, ref] = GENERATE(
        test_case{54.0994671244485, 712, 3.159462389002481e+306}, test_case{100, 717, 3.4403526299831825e+306},
        test_case{-60.5, 714, 1.4031369658517224e+307}, test_case{4000, 3066.106224, 1.7976922430682064e+308}
    );

    double result = xsf::cyl_bessel_i(v, x);
    double rel_err = xsf::extended_relative_error(result, ref);

    SET_FP_FORMAT()
    CAPTURE(v, x, result, ref, rel_err);
    // The rounding error of eta makes the error grow like v * eps (9e-13 for v = 4000).
    REQUIRE(rel_err <= 5e-12);
}

TEST_CASE("jv and yv for negative v on overflow", "[bessel][xsf_tests]") {
    // Regression test for gh-383: the first four returned inf, NaN, -inf, and NaN,
    // and the last one must keep using the finite cephes::jv fallback.
    // from mpmath import mp, mpf, besselj, bessely
    // mp.dps = 50
    // bessely(10.25, mpf(1e-100))  # -2.4778e+1033
    // besselj(-10.25, mpf(1e-100))  # 1.7521e+1033
    // bessely(-200.5, 1)  # 3.9331e-437
    // besselj(-1611.5, 200)  # -3.8575e+1246
    // float(besselj(mpf(-10.001), mpf(1e-30)))
    const double inf = std::numeric_limits<double>::infinity();
    CHECK(xsf::cyl_bessel_ye(10.25, 1e-100) == -inf);
    CHECK(xsf::cyl_bessel_je(-10.25, 1e-100) == inf);
    CHECK(xsf::cyl_bessel_y(-200.5, 1.0) == 0);
    CHECK(xsf::cyl_bessel_j(-1611.5, 200.0) == -inf);

    double rel_err = xsf::extended_relative_error(xsf::cyl_bessel_j(-10.001, 1e-30), 3.993385638016181e+305);
    CHECK(rel_err <= 1e-13);
}

TEST_CASE("ive for negative non-integer v and large Im(z)", "[bessel][xsf_tests]") {
    // Regression test for gh-517: the relative error was up to eps * Im(z).
    // from mpmath import mp, mpc, besseli
    // mp.dps = 50
    // besseli(-7.25, mpc(0, 10**9))   # 1.7732342063040383e-06+4.2809660701231e-06j
    // besseli(-0.5, mpc(0, 10**9))    # 1.494894726886609e-05-1.494894726886609e-05j
    // besseli(-7.25, mpc(0, 10**8))   # 3.052711541179276e-05+7.369897604727882e-05j
    using test_case = std::tuple<double, double, std::complex<double>>;
    auto [v, y, ref] = GENERATE(
        test_case{-7.25, 1e9, {1.7732342063040383e-06, 4.2809660701231e-06}},
        test_case{-0.5, 1e9, {1.494894726886609e-05, -1.494894726886609e-05}},
        test_case{-7.25, 1e8, {3.052711541179276e-05, 7.369897604727882e-05}}
    );
    SET_FP_FORMAT();

    std::complex<double> result = xsf::cyl_bessel_ie(v, std::complex<double>(0.0, y));
    double rel_err = xsf::extended_relative_error(result, ref);

    CAPTURE(v, y, result, ref, rel_err);
    REQUIRE(rel_err <= 1e-12);
}

TEST_CASE("amos for large |z|", "[bessel][airy][xsf_tests]") {
    // Regression test for gh-502: hankel1 returned 0, the others NaN.
    // from mpmath import mp, mpf, hankel1, besseli, besselk, airyai, airybi, exp, sqrt
    // mp.dps = 50
    // x = mpf(2e6)
    // zeta = 2 * x * sqrt(x) / 3
    // complex(hankel1(86, mpf(1e9)))
    // float(besseli(0, mpf(2e9)) * exp(-mpf(2e9)))
    // float(besselk(10, mpf(2e9)) * exp(mpf(2e9)))
    // float(airyai(x) * exp(zeta))
    // float(airybi(x) * exp(-zeta))
    using C = std::complex<double>;
    const C h1 = xsf::cyl_hankel_1(86.0, C(1e9));
    const double ive = xsf::cyl_bessel_ie(0.0, 2e9);
    const double kve = xsf::cyl_bessel_ke(10.0, 2e9);
    double ai, aip, bi, bip;
    xsf::airye(2e6, ai, aip, bi, bip);

    SET_FP_FORMAT()
    CAPTURE(h1, ive, kve, ai, bi);
    // the phase of hankel1 is only accurate to about eps * |z|
    CHECK(xsf::extended_relative_error(h1, C(-2.468749115424341e-05, 5.210331359590961e-06)) <= 1e-6);
    CHECK(xsf::extended_relative_error(ive, 8.920620581321394e-06) <= 5e-15);
    CHECK(xsf::extended_relative_error(kve, 2.8024956780861995e-05) <= 5e-15);
    CHECK(xsf::extended_relative_error(ai, 0.007501317867926573) <= 5e-15);
    CHECK(xsf::extended_relative_error(bi, 0.015002635736958194) <= 5e-15);
}

TEST_CASE("amos uniform expansions for |z| just below 0.5 / tol", "[bessel][xsf_tests]") {
    // Regression test for gh-502: these returned 0.
    // from mpmath import mp, mpf, bessely
    // mp.dps = 50
    // float(bessely(86, mpf(2e15)))
    using C = std::complex<double>;
    const double yv = xsf::cyl_bessel_y(86.0, 2e15);
    const C h1 = xsf::cyl_hankel_1(86.0, C(2e15));
    const C kve = xsf::cyl_bessel_ke(86.0, C(0, 2e15));
    const C jv = xsf::cyl_bessel_j(1e8, C(2e15));
    // only the airy argument of the analytic continuation in unk2 is past the cutoff (up to rounding)
    const C kve_cont = xsf::cyl_bessel_ke(86.0, C(-400, 1501199875790300.75));

    SET_FP_FORMAT()
    CAPTURE(yv, h1, kve, jv, kve_cont);
    CHECK(xsf::extended_relative_error(yv, 5.142851446965517e-09) <= 5e-15);
    CHECK(std::isnan(h1.real()));
    CHECK(std::isnan(kve.real()));
    CHECK(std::isnan(jv.real()));
    CHECK(kve_cont != C(0));
}

TEST_CASE("orders above 2**30", "[bessel][xsf_tests]") {
    // Regression test for gh-503: the first three returned NaN, the last two had the wrong phase.
    // For odd v, J_v(-x) = -J_v(x) and H1_v(-x) = H2_v(x) = J_v(x) - i Y_v(x) (DLMF 10.11.1, 10.11.5).
    // from mpmath import mp, mpf, airyai, airybi, cbrt
    // mp.dps = 50
    // v = mpf(10)**15 + 1
    // # J_v(v) and Y_v(v) from DLMF 10.19.8 with a = 0, up to a relative O(v**(-4/3))
    // float(cbrt(2) * airyai(0) / cbrt(v)), float(-cbrt(2) * airybi(0) / cbrt(v))
    using C = std::complex<double>;
    const double v = 1e15 + 1, j = 4.473073183964722e-06, y = -7.747590020600784e-06;
    CHECK(xsf::cyl_bessel_ie(0x1p30, 1.0) == 0);
    CHECK(xsf::cyl_bessel_k(0x1p30, 0x1p30 - 1) == 0);
    CHECK(xsf::cyl_bessel_j(0x1p31, -1.0) == 0);
    CHECK(xsf::extended_relative_error(xsf::cyl_bessel_j(v, C(-v)), C(-j)) <= 1e-13);
    CHECK(xsf::extended_relative_error(xsf::cyl_hankel_1(v, C(-v)), C(j, -y)) <= 1e-13);
}

TEST_CASE(
    "cyl_hankel_1e, cyl_hankel_2e and cyl_bessel_ke near the axes",
    "[cyl_hankel_1e][cyl_hankel_2e][cyl_bessel_ke][xsf_tests]"
) {
    // Regression test for gh-516: the phase exp(-2i*Im(z)) was applied with an error of ~eps*abs(z).
    /*
    import mpmath as mp

    mp.mp.dps = 40
    h1e = mp.hankel1(0, mp.mpc(1e15, -1)) * mp.exp(-1j * mp.mpc(1e15, -1))
    h2e = mp.hankel2(0.25, mp.mpc(-1e15, 0)) * mp.exp(1j * mp.mpc(-1e15, 0))
    kve = mp.besselk(0, mp.mpc(-1, 1e9)) * mp.exp(mp.mpc(-1, 1e9))
    */
    using std::complex;
    const double rtol = 1e-13;
    {
        const complex<double> z{1e15, -1.0}, ref{1.784124116152772e-08, -1.7841241161527706e-08};
        const complex<double> w = xsf::cyl_hankel_1e(0.0, z);
        const double err = xsf::extended_relative_error(w, ref);
        CAPTURE(z, w, ref, err);
        CHECK(err <= rtol);
    }
    {
        const complex<double> z{-1e15, 0.0}, ref{-1.2192465936490278e-08, -1.3228340439591988e-08};
        const complex<double> w = xsf::cyl_hankel_2e(0.25, z);
        const double err = xsf::extended_relative_error(w, ref);
        CAPTURE(z, w, ref, err);
        CHECK(err <= rtol);
    }
    {
        const complex<double> z{-1.0, 1e9}, ref{2.8024956071480284e-05, -2.8024956092499003e-05};
        const complex<double> w = xsf::cyl_bessel_ke(0.0, z);
        const double err = xsf::extended_relative_error(w, ref);
        CAPTURE(z, w, ref, err);
        CHECK(err <= rtol);
    }
}

TEST_CASE("complex iv and jv near the overflow threshold", "[bessel][xsf_tests]") {
    // These returned inf or NaN, although the results are below DBL_MAX.
    // from mpmath import mp, mpf, mpc, besseli, besselj
    // mp.dps = 50
    // complex(besseli(0, mpc(714.2, 0.7853981633974483)))
    // complex(besseli(100, mpc(715, 1500)))
    // complex(besseli(mpf(1490.49137019918), mpf(-1431.44)))
    // complex(besselj(mpf(54.0994671244485), mpc(0, 711.8546736182462)))
    using C = std::complex<double>;
    const C i0 = xsf::cyl_bessel_i(0.0, C(714.2, 0.7853981633974483));
    const C i100 = xsf::cyl_bessel_i(100.0, C(715, 1500));
    const C iv = xsf::cyl_bessel_i(1490.49137019918, C(-1431.44));
    const C jv = xsf::cyl_bessel_j(54.0994671244485, C(0, 711.8546736182462));

    SET_FP_FORMAT()
    CAPTURE(i0, i100, iv, jv);
    // The error of AMOS grows like max(v, abs(z)) * eps (3e-13 for v = 1490).
    CHECK(xsf::extended_relative_error(i0, C(1.5736886034585442e+308, 1.5719583803849796e+308)) <= 1e-12);
    CHECK(xsf::extended_relative_error(i100, C(7.912705314297923e+307, 4.046815106138804e+307)) <= 1e-12);
    CHECK(xsf::extended_relative_error(iv, C(4.469209850313707e+304, 1.648062504244694e+306)) <= 1e-12);
    CHECK(xsf::extended_relative_error(jv, C(-2.697976815742536e+306, -4.250028914134902e+305)) <= 1e-12);
}
