#include "../testing_utils.h"

#include <xsf/cpu/sphd_wave.h>

// The specfun spheroidal routines use fixed double tolerances, so in float the
// characteristic value bisection never stopped. The float overloads now compute in
// double: they should return and agree with the double results to float accuracy.

namespace {

constexpr double rtol = 1e-6;

void check_close(float output, double expected) {
    auto error = std::abs(static_cast<double>(output) - expected);
    auto tol = rtol * std::abs(expected);
    CAPTURE(output, expected, error, tol);
    REQUIRE(error <= tol);
}

// Checks a float overload with two outputs against the double version, called with the same arguments.
template <typename FF, typename FD, typename... Args>
void check_two_outputs(FF f_float, FD f_double, Args... args) {
    float out1, out2;
    double out1_d, out2_d;
    f_float(static_cast<float>(args)..., out1, out2);
    f_double(static_cast<double>(static_cast<float>(args))..., out1_d, out2_d);
    check_close(out1, out1_d);
    check_close(out2, out2_d);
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
    using F = void (*)(float, float, float, float, float &, float &);
    using D = void (*)(double, double, double, double, double &, double &);
    using FCV = void (*)(float, float, float, float, float, float &, float &);
    using DCV = void (*)(double, double, double, double, double, double &, double &);

    const double m = 1.0, n = 2.0, c = 1.5;
    const double prolate_cv = xsf::prolate_segv(m, n, c);
    const double oblate_cv = xsf::oblate_segv(m, n, c);

    check_two_outputs<F, D>(xsf::prolate_aswfa_nocv, xsf::prolate_aswfa_nocv, m, n, c, 0.5);
    check_two_outputs<F, D>(xsf::oblate_aswfa_nocv, xsf::oblate_aswfa_nocv, m, n, c, 0.5);
    check_two_outputs<FCV, DCV>(xsf::prolate_aswfa, xsf::prolate_aswfa, m, n, c, prolate_cv, 0.5);
    check_two_outputs<FCV, DCV>(xsf::oblate_aswfa, xsf::oblate_aswfa, m, n, c, oblate_cv, 0.5);

    check_two_outputs<F, D>(xsf::prolate_radial1_nocv, xsf::prolate_radial1_nocv, m, n, c, 1.5);
    check_two_outputs<F, D>(xsf::prolate_radial2_nocv, xsf::prolate_radial2_nocv, m, n, c, 1.5);
    check_two_outputs<FCV, DCV>(xsf::prolate_radial1, xsf::prolate_radial1, m, n, c, prolate_cv, 1.5);
    check_two_outputs<FCV, DCV>(xsf::prolate_radial2, xsf::prolate_radial2, m, n, c, prolate_cv, 1.5);

    check_two_outputs<F, D>(xsf::oblate_radial1_nocv, xsf::oblate_radial1_nocv, m, n, c, 1.5);
    check_two_outputs<F, D>(xsf::oblate_radial2_nocv, xsf::oblate_radial2_nocv, m, n, c, 1.5);
    check_two_outputs<FCV, DCV>(xsf::oblate_radial1, xsf::oblate_radial1, m, n, c, oblate_cv, 1.5);
    check_two_outputs<FCV, DCV>(xsf::oblate_radial2, xsf::oblate_radial2, m, n, c, oblate_cv, 1.5);
}
