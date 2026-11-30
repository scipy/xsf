#include "../testing_utils.h"

#include <xsf/cpu/sph_harm.h>

// Regression tests: 0 when the diagonal seed sin(theta)^|m| underflows, although the result does not.

/*
import mpmath
import numpy as np

mpmath.mp.dps = 50

print(float(mpmath.spherharm(645, 400, 0.1, 0).real))
n, m, z = 645, 400, 0.995
norm = mpmath.sqrt((2 * n + 1) / mpmath.mpf(2) * mpmath.factorial(n - m) / mpmath.factorial(n + m))
print(float(norm * mpmath.legenp(n, m, z, type=2, maxprec=100000)))
theta, phi = float(np.float32(0.4)), float(np.float32(0.5))
print(float(mpmath.spherharm(645, 250, theta, 0).real))
print(complex(mpmath.spherharm(645, 250, theta, phi)))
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

TEST_CASE("assoc_legendre_p norm seed underflow", "[assoc_legendre_p][xsf_tests]") {
    SET_FP_FORMAT()
    const double out = xsf::assoc_legendre_p(xsf::assoc_legendre_norm, 645, 400, 0.995, 2);
    const double desired = 3.366417056326947e-278;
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
}
