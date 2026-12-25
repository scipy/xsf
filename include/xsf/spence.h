/* Translated from Cython to C++ by SciPy developers in 2026.
 * Original authorship information below.
 *
 * Implement Spence's function, a.k.a. the dilogarithm, for complex
 * arguments. Note that our definition differs from Li2 in DLMF
 * by the mapping z -> 1 - z.
 *
 * The complex dilogarithm is summed with its Bernoulli series in
 * u = -log(1 - w), after mapping w with the reflection formula (complex
 * form of DLMF 25.12.6) and the inversion formula (DLMF 25.12.4).
 *
 * Author: Josh Wilson
 */

#pragma once

#include "cephes/spence.h"
#include "config.h"

namespace xsf {
namespace detail {
    constexpr double PISQ_6 = 1.6449340668482264365;

    // B_(2k)/(2k + 1)! for k = 10, ..., 1
    constexpr double cspence_B[10] = {
        -174611.0 / (330.0 * 51090942171709440000.0),
        43867.0 / (798.0 * 121645100408832000.0),
        -3617.0 / (510.0 * 355687428096000.0),
        7.0 / (6.0 * 1307674368000.0),
        -691.0 / (2730.0 * 6227020800.0),
        5.0 / (66.0 * 39916800.0),
        -1.0 / (30.0 * 362880.0),
        1.0 / (42.0 * 5040.0),
        -1.0 / (30.0 * 120.0),
        1.0 / (6.0 * 6.0),
    };

    XSF_HOST_DEVICE inline cxx::complex<double> cspence_series(cxx::complex<double> u) {
        /*
         * Li2(w) = sum B_n u^(n+1)/(n+1)! with u = -log(1 - w).
         * For |w| <= 1 and Re(w) <= 1/2, |u/(2 pi)|^2 < 0.04, so ten even
         * Bernoulli terms leave a tail below 2^-53 |u|.
         */
        cxx::complex<double> u2 = u * u;
        cxx::complex<double> p = cspence_B[0];
        for (int k = 1; k < 10; k++) {
            p = p * u2 + cspence_B[k];
        }
        return u + u2 * (u * p - 0.25);
    }

} // namespace detail

XSF_HOST_DEVICE inline cxx::complex<double> spence(cxx::complex<double> z) {
    /*
     * Compute Spence's function spence(z) = Li2(1 - z) for complex arguments.
     * Map w = 1 - z into |w| <= 1, Re(w) <= 1/2 with the reflection formula
     * (complex form of DLMF 25.12.6) and the inversion formula (DLMF
     * 25.12.4), then sum the Bernoulli series in u = -log(1 - w).
     */
    if (!cxx::isfinite(z.real()) || !cxx::isfinite(z.imag())) {
        return cxx::complex<double>{cxx::numeric_limits<double>::quiet_NaN(), cxx::numeric_limits<double>::quiet_NaN()};
    }
    if (z == 0.) {
        return detail::PISQ_6;
    }

    double x = z.real();
    double y = z.imag();
    double y2 = y * y;
    double r2 = x * x + y2;
    if (x < 0.5 && r2 <= 1.) {
        // Reflection leaves Li2(z); expand |1 - z|^2 - 1 before rounding 1 - x
        cxx::complex<double> u{-0.5 * cxx::log1p(r2 - 2. * x), cxx::atan2(y, 1. - x)};
        return detail::PISQ_6 + (cxx::log(z) * u - detail::cspence_series(u));
    }

    cxx::complex<double> v = z - 1.;
    r2 = v.real() * v.real() + y2;
    if (r2 <= 1.) {
        if (v == 0.) {
            return 0.;
        }
        // Here Re(z) >= 1/2; keep |z|^2 - 1 accurate near z = 1
        cxx::complex<double> u{-0.5 * cxx::log1p(v.real() * (x + 1.) + y2), -cxx::atan2(y, x)};
        return detail::cspence_series(u);
    }

    cxx::complex<double> log_v = cxx::log(v);
    cxx::complex<double> half_log_sq = 0.5 * (log_v * log_v);
    if (!cxx::isfinite(r2)) {
        // If |v|^2 overflows, the inverted series is smaller than 2^-511
        return -detail::PISQ_6 - half_log_sq;
    }

    // Inversion leaves Li2(-1/v) with real part <= 1/2 since |z| >= 1;
    // |1 + 1/v|^2 - 1 = (2 Re(z) - 1)/|v|^2
    double inv_r2 = 1. / r2;
    cxx::complex<double> u{-0.5 * cxx::log1p((2. * x - 1.) * inv_r2), cxx::atan2(y * inv_r2, 1. + v.real() * inv_r2)};
    return -detail::PISQ_6 - detail::cspence_series(u) - half_log_sq;
}

XSF_HOST_DEVICE inline cxx::complex<float> spence(cxx::complex<float> z) {
    return static_cast<cxx::complex<float>>(spence(static_cast<cxx::complex<double>>(z)));
}

XSF_HOST_DEVICE inline double spence(double z) {
    if (cxx::isnan(z)) {
        return cxx::numeric_limits<double>::quiet_NaN();
    }
    return xsf::cephes::spence(z);
}

XSF_HOST_DEVICE inline float spence(float z) { return static_cast<float>(spence(static_cast<double>(z))); }

} // namespace xsf
