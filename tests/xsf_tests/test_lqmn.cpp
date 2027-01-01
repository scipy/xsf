#include "../testing_utils.h"

#include <algorithm>
#include <complex>
#include <vector>

#include <xsf/cpu/legendre.h>
#include <xsf/mdspan.h>

TEST_CASE("lqmn large |x|", "[lqmn][xsf_tests]") {
    // Regression test: the backward recurrences overflowed, giving NaN.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for x, m, n in [(1e7, 0, 0), (1e8, 0, 0), (907.57, 26, 30)]:
        print(x, m, n, repr(float(mpmath.legenq(n, m, mpmath.mpf(x), type=3).real)))
    z = mpmath.mpc(1e8, 3e7)
    q = mpmath.legenq(3, 2, z, type=3)
    print(repr(float(q.real)), repr(float(q.imag)))
    */
    SET_FP_FORMAT()
    const double rtol = 1e-13;

    SECTION("real") {
        using test_case = std::tuple<double, int, int, double>;
        auto [x, m, n, desired] = GENERATE(
            test_case{1e7, 0, 0, 1.0000000000000034e-07}, test_case{1e8, 0, 0, 1e-08},
            test_case{907.57, 26, 30, 8.065789716549577e-60}
        );

        std::vector<double> q((std::max(m, 1) + 1) * (n + 1)), d((std::max(m, 1) + 1) * (n + 1));
        xsf::lqmn(
            x, xsf::cxx::mdspan(q.data(), std::max(m, 1) + 1, n + 1),
            xsf::cxx::mdspan(d.data(), std::max(m, 1) + 1, n + 1)
        );

        const double error = xsf::extended_relative_error(q[m * (n + 1) + n], desired);
        CAPTURE(x, m, n, q[m * (n + 1) + n], desired, error, rtol);
        REQUIRE(error <= rtol);
    }

    SECTION("complex") {
        // looser, since Q_0 loses digits to cancellation in the logarithm for large |z|
        const double rtol = 1e-7;
        const int m = 2, n = 3;
        const std::complex<double> z(1e8, 3e7), desired(3.78987247199564e-33, -8.841146634093655e-33);

        std::vector<std::complex<double>> q((m + 1) * (n + 1)), d((m + 1) * (n + 1));
        xsf::lqmn(z, xsf::cxx::mdspan(q.data(), m + 1, n + 1), xsf::cxx::mdspan(d.data(), m + 1, n + 1));

        const double error = xsf::extended_relative_error(q[m * (n + 1) + n], desired);
        CAPTURE(q[m * (n + 1) + n], desired, error, rtol);
        REQUIRE(error <= rtol);
    }
}

TEST_CASE("lqmn complex 1 < |z| < 1.0001", "[lqmn][xsf_tests]") {
    // Regression test: the forward recurrence seed Q_1^1 had the wrong sign for 1 < |z| < 1.0001.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    def q(m, n, z):
        z = mpmath.mpc(z)
        return mpmath.sqrt(z * z - 1) ** m * mpmath.diff(lambda t: mpmath.legenq(n, 0, t, type=3), z, m)

    for z, m, n in [(0.6 + 0.800000001j, 1, 3), (1.00005 + 0j, 1, 3), (0.6 + 0.800000001j, 2, 3)]:
        r = q(m, n, z)
        print(z, m, n, repr(float(r.real)), repr(float(r.imag)))
    */
    SET_FP_FORMAT()
    // loose, since 1 - z * z loses digits to cancellation near z = 1
    const double rtol = 1e-11;
    const int n = 3;

    using test_case = std::tuple<std::complex<double>, int, std::complex<double>>;
    auto [z, m, desired] = GENERATE(
        test_case{{0.6, 0.800000001}, 1, {0.025564854500179927, -0.13225248259282288}},
        test_case{{1.00005, 0.0}, 1, {-99.76081114370326, 0.0}},
        test_case{{0.6, 0.800000001}, 2, {-0.06293117748039097, 0.6165991562970624}}
    );

    std::vector<std::complex<double>> q((m + 1) * (n + 1)), d((m + 1) * (n + 1));
    xsf::lqmn(z, xsf::cxx::mdspan(q.data(), m + 1, n + 1), xsf::cxx::mdspan(d.data(), m + 1, n + 1));

    const double error = xsf::extended_relative_error(q[m * (n + 1) + n], desired);
    CAPTURE(z, m, q[m * (n + 1) + n], desired, error, rtol);
    REQUIRE(error <= rtol);
}

TEST_CASE("lqmn complex abs(z) == 1", "[lqmn][xsf_tests]") {
    // Regression test: lqmn returned NaN or inf for complex z with abs(z) == 1.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for z in [1j, 0.28 + 0.96j]:
        z = mpmath.mpc(z)
        q = mpmath.chop(mpmath.legenq(3, 1, z, type=2))
        d = mpmath.diff(lambda t: mpmath.legenq(0, 0, t, type=2), z)
        print(repr(complex(q)), repr(complex(d)))
    */
    SET_FP_FORMAT()
    const double rtol = 1e-15;
    const int m = 1, n = 3;

    using test_case = std::tuple<std::complex<double>, std::complex<double>, std::complex<double>>;
    auto [z, desired_q, desired_d] = GENERATE(
        test_case{{0.0, 1.0}, {0.0, 19.89598154746799}, {0.5, 0.0}},
        test_case{{0.28, 0.96}, {11.167540892337268, 15.542883693804391}, {0.5, 0.14583333333333334}}
    );

    std::vector<std::complex<double>> q((m + 1) * (n + 1)), d((m + 1) * (n + 1));
    xsf::lqmn(z, xsf::cxx::mdspan(q.data(), m + 1, n + 1), xsf::cxx::mdspan(d.data(), m + 1, n + 1));

    const double error_q = xsf::extended_relative_error(q[m * (n + 1) + n], desired_q);
    const double error_d = xsf::extended_relative_error(d[0], desired_d);
    CAPTURE(z, q[m * (n + 1) + n], desired_q, error_q, d[0], desired_d, error_d, rtol);
    REQUIRE(error_q <= rtol);
    REQUIRE(error_d <= rtol);
}

TEST_CASE("lqmn tiny Q_n^0 for large |x|", "[lqmn][xsf_tests]") {
    // Regression test: Q_n^0 and Q_n^1, the start values of the recurrence in m, underflowed.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for x, m, n in [(1e8, 40, 40), (1e8, 6, 37), (2, 175, 565)]:
        print(x, m, n, repr(float(mpmath.legenq(n, m, mpmath.mpf(x), type=3).real)))
    q = mpmath.legenq(40, 40, mpmath.mpc(1e8, 1e7), type=3)
    print(repr(float(q.real)), repr(float(q.imag)))
    */
    SET_FP_FORMAT()
    const double rtol = 1e-13;

    SECTION("real") {
        using test_case = std::tuple<double, int, int, double>;
        auto [x, m, n, desired] = GENERATE(
            test_case{1e8, 40, 40, 1.107541161989153e-270}, test_case{1e8, 6, 37, 4.606612264703314e-307},
            test_case{2.0, 175, 565, -2.2702708407624725e+169}
        );

        std::vector<double> q((m + 1) * (n + 1)), d((m + 1) * (n + 1));
        xsf::lqmn(x, xsf::cxx::mdspan(q.data(), m + 1, n + 1), xsf::cxx::mdspan(d.data(), m + 1, n + 1));

        const double error = xsf::extended_relative_error(q[m * (n + 1) + n], desired);
        CAPTURE(x, m, n, q[m * (n + 1) + n], desired, error, rtol);
        REQUIRE(error <= rtol);
    }

    SECTION("complex") {
        const int m = 40, n = 40;
        const std::complex<double> z(1e8, 1e7), desired(-5.291583069659328e-271, 7.319261139487894e-271);

        std::vector<std::complex<double>> q((m + 1) * (n + 1)), d((m + 1) * (n + 1));
        xsf::lqmn(z, xsf::cxx::mdspan(q.data(), m + 1, n + 1), xsf::cxx::mdspan(d.data(), m + 1, n + 1));

        const double error = xsf::extended_relative_error(q[m * (n + 1) + n], desired);
        CAPTURE(q[m * (n + 1) + n], desired, error, rtol);
        REQUIRE(error <= rtol);
    }
}
