#include "../testing_utils.h"

#include <xsf/cpu/sphd_wave.h>

// The specfun spheroidal routines use fixed double tolerances, so in float the
// characteristic value bisection never stopped. The float overloads now compute in
// double: they should return and agree with the double results to float accuracy.

namespace {

constexpr double rtol = 1e-4;

void check_close(float output, double expected) {
    auto error = std::abs(static_cast<double>(output) - expected);
    auto tol = rtol * std::abs(expected) + 1e-6;
    CAPTURE(output, expected, error, tol);
    REQUIRE(error <= tol);
}

} // namespace

TEST_CASE("spheroidal characteristic values for float", "[sphd_wave][float][xsf_tests]") {
    const std::vector<std::tuple<double, double, double>> params = {{0.0, 0.0, 1.0}, {2.0, 2.0, 2.0}, {1.0, 3.0, 4.5}};

    for (const auto &[m, n, c] : params) {
        const auto mf = static_cast<float>(m);
        const auto nf = static_cast<float>(n);
        const auto cf = static_cast<float>(c);
        check_close(xsf::prolate_segv(mf, nf, cf), xsf::prolate_segv(m, n, c));
        check_close(xsf::oblate_segv(mf, nf, cf), xsf::oblate_segv(m, n, c));
    }
}

TEST_CASE("spheroidal wave functions for float", "[sphd_wave][float][xsf_tests]") {
    const double m = 1.0, n = 2.0, c = 1.5;
    const float mf = 1.0f, nf = 2.0f, cf = 1.5f;
    float ff, fd;
    double df, dd;

    xsf::prolate_aswfa_nocv(mf, nf, cf, 0.5f, ff, fd);
    xsf::prolate_aswfa_nocv(m, n, c, 0.5, df, dd);
    check_close(ff, df);
    check_close(fd, dd);

    xsf::oblate_aswfa_nocv(mf, nf, cf, 0.5f, ff, fd);
    xsf::oblate_aswfa_nocv(m, n, c, 0.5, df, dd);
    check_close(ff, df);
    check_close(fd, dd);

    xsf::prolate_radial1_nocv(mf, nf, cf, 1.5f, ff, fd);
    xsf::prolate_radial1_nocv(m, n, c, 1.5, df, dd);
    check_close(ff, df);
    check_close(fd, dd);

    xsf::prolate_radial2_nocv(mf, nf, cf, 1.5f, ff, fd);
    xsf::prolate_radial2_nocv(m, n, c, 1.5, df, dd);
    check_close(ff, df);
    check_close(fd, dd);

    xsf::oblate_radial1_nocv(mf, nf, cf, 1.5f, ff, fd);
    xsf::oblate_radial1_nocv(m, n, c, 1.5, df, dd);
    check_close(ff, df);
    check_close(fd, dd);

    xsf::oblate_radial2_nocv(mf, nf, cf, 1.5f, ff, fd);
    xsf::oblate_radial2_nocv(m, n, c, 1.5, df, dd);
    check_close(ff, df);
    check_close(fd, dd);
}
