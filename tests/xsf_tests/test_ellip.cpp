#include "../testing_utils.h"

#include <xsf/ellip.h>

TEST_CASE("ellipkinc and ellipeinc huge phi", "[ellipkinc][ellipeinc][xsf_tests]") {
    // Regression test for gh-359: both returned NaN.
    // Reference values: float(mpmath.ellipf(phi, m)), float(mpmath.ellipe(phi, m)) with mpmath.mp.dps = 50.
    SET_FP_FORMAT()
    const double phi = -1.7885758944711641e19, m = -1.2443495040003017e35;
    const double rtol = 2e-16;

    const double outk = xsf::ellipkinc(phi, m);
    const double errk = xsf::extended_relative_error(outk, -1348.954827564235);
    CAPTURE(outk, errk, rtol);
    REQUIRE(errk <= rtol);

    const double oute = xsf::ellipeinc(phi, m);
    const double erre = xsf::extended_relative_error(oute, -4.0166009415816355e+36);
    CAPTURE(oute, erre, rtol);
    REQUIRE(erre <= rtol);

    // Here the phi reduction loses the residual, which ends up as 4
    const double phi2 = 3.560108682609496e16, m2 = -1.24e35;
    CHECK(xsf::extended_relative_error(xsf::ellipkinc(phi2, m2), 2.689647972067577) <= rtol);
    CHECK(xsf::extended_relative_error(xsf::ellipeinc(phi2, m2), 7.980943234086402e33) <= rtol);

    // n * E(m) overflows here, so this must stay -inf, not NaN
    REQUIRE(xsf::ellipeinc(-7.49757919668992e261, -2.6578197111983853e169) == -std::numeric_limits<double>::infinity());
}

TEST_CASE("ellipkinc and ellipeinc AGM phase near odd multiple of pi/2", "[ellipkinc][ellipeinc][xsf_tests]") {
    // Regression test for scipy/scipy#19498: the AGM loop chose the wrong multiple of pi.
    // Reference values: float(mpmath.ellipf(phi, m)), float(mpmath.ellipe(phi, m)) with mpmath.mp.dps = 50.
    SET_FP_FORMAT()
    const double phi = 0.5549990348297819, m = 0.12706025328636256;
    const double rtol = 1e-15;

    const double outk = xsf::ellipkinc(phi, m);
    const double errk = xsf::extended_relative_error(outk, 0.5584589121791251);
    CAPTURE(outk, errk, rtol);
    REQUIRE(errk <= rtol);

    const double oute = xsf::ellipeinc(phi, m);
    const double erre = xsf::extended_relative_error(oute, 0.551576816785566);
    CAPTURE(oute, erre, rtol);
    REQUIRE(erre <= rtol);
}

TEST_CASE("ellipkinc m = 1 sign", "[ellipkinc][xsf_tests]") {
    // F(phi, m) is odd in phi, so for m = 1 it diverges to -inf for phi <= -pi/2 (DLMF 19.2.4).
    SET_FP_FORMAT()
    REQUIRE(xsf::ellipkinc(-2.0, 1.0) == -std::numeric_limits<double>::infinity());
}
