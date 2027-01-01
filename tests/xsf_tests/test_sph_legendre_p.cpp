#include "../testing_utils.h"

#include <xsf/cpu/sph_harm.h>

TEST_CASE("sph_legendre_p high degree", "[sph_legendre_p][sph_harm_y][xsf_tests]") {
    // Regression test: nan or wrong values for n >= 646 (int overflow in the degree recurrence).

    /*
    import mpmath

    mpmath.mp.dps = 50

    print(float(mpmath.spherharm(2400, 10, 0.4, 0).real))
    print(complex(mpmath.spherharm(2400, 10, 0.4, 0.5)))
    */
    SET_FP_FORMAT()
    const double rtol = 1e-11;

    const double out = xsf::sph_legendre_p(2400, 10, 0.4);
    const double desired = 0.1472374332566641;
    const double error = xsf::extended_relative_error(out, desired);
    CAPTURE(out, desired, error, rtol);
    CHECK(error <= rtol);

    const std::complex<double> out_y = xsf::sph_harm_y(2400, 10, 0.4, 0.5);
    const std::complex<double> desired_y(0.04176569209958125, -0.1411895488889089);
    const double error_y = xsf::extended_relative_error(out_y, desired_y);
    CAPTURE(out_y, desired_y, error_y, rtol);
    REQUIRE(error_y <= rtol);
}
