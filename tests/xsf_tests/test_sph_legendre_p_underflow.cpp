#include "../testing_utils.h"

#include <xsf/cpu/sph_harm.h>

// Regression tests: 0 when the diagonal seed sin(theta)^|m| underflows, although the result does not.

/*
import mpmath
import numpy as np

mpmath.mp.dps = 50

print(float(mpmath.spherharm(645, 400, 0.1, 0).real))
theta, phi = float(np.float32(0.4)), float(np.float32(0.5))
print(float(mpmath.spherharm(645, 250, theta, 0).real))
print(complex(mpmath.spherharm(645, 250, theta, phi)))
theta, phi = float(np.float32(0.3539)), float(np.float32(0.008))
print(np.complex64(mpmath.spherharm(98, 98, theta, phi)))
*/

TEST_CASE("sph_legendre_p seed underflow", "[sph_legendre_p][xsf_tests]") {
    SET_FP_FORMAT()
    const double out = xsf::sph_legendre_p(645, 400, 0.1);
    const double desired = 1.1388175692711596e-278;
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-11;
    CAPTURE(out, desired, error, rtol);
    REQUIRE(error <= rtol);
}

TEST_CASE("sph_legendre_p, sph_harm_y float seed underflow", "[sph_legendre_p][sph_harm_y][xsf_tests]") {
    SET_FP_FORMAT()
    const double rtol = 3e-4;

    const double out = xsf::sph_legendre_p(645, 250, 0.4f);
    const double desired = 0.8789860053798791;
    const double error = xsf::extended_relative_error(out, desired);
    CAPTURE(out, desired, error, rtol);
    REQUIRE(error <= rtol);

    const std::complex<double> out_y = xsf::sph_harm_y(645, 250, 0.4f, 0.5f);
    const std::complex<double> desired_y(0.692390032409421, -0.5414909423746236);
    const double error_y = xsf::extended_relative_error(out_y, desired_y);
    CAPTURE(out_y, desired_y, error_y, rtol);
    REQUIRE(error_y <= rtol);

    const std::complex<float> out_0 = xsf::sph_harm_y(98, 98, 0.3539f, 0.008f);
    CAPTURE(out_0);
    REQUIRE(out_0 == std::complex<float>(0, 0));
}
