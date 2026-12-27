#pragma once

#include "cephes/dd_real.h"
#include "trig.h"

namespace xsf {

XSF_HOST_DEVICE inline double log1p(double x) { return cephes::log1p(x); }

XSF_HOST_DEVICE inline float log1p(float x) { return log1p(static_cast<double>(x)); }

XSF_HOST_DEVICE inline cxx::complex<double> clog1p_ddouble(double zr, double zi) {
    double x, y;

    cephes::detail::double_double r(zr);
    cephes::detail::double_double i(zi);
    cephes::detail::double_double two(2.0);

    cephes::detail::double_double rsqr = r * r;
    cephes::detail::double_double isqr = i * i;
    cephes::detail::double_double rtwo = two * r;
    cephes::detail::double_double absm1 = rsqr + isqr;
    absm1 = absm1 + rtwo;

    x = 0.5 * log1p(static_cast<double>(absm1));
    y = cxx::atan2(zi, zr + 1.0);
    return cxx::complex<double>{x, y};
}

// log(z + 1) = log(x + 1 + 1j*y)
//             = log(sqrt((x+1)**2 + y**2)) + 1j*atan2(y, x+1)
//
// Using atan2(y, x+1) for the imaginary part is always okay.  The real part
// needs to be calculated more carefully.  For |z| large, the naive formula
// log(z + 1) can be used.  When |z| is small, rewrite as
//
// log(sqrt((x+1)**2 + y**2)) = 0.5*log(x**2 + 2*x +1 + y**2)
//       = 0.5 * log1p(x**2 + y**2 + 2*x)
//       = 0.5 * log1p(hypot(x,y) * (hypot(x, y) + 2*x/hypot(x,y)))
//
// This expression suffers from cancellation when x < 0 and
// y = +/-sqrt(2*fabs(x)). To get around this cancellation problem, we use
// double-double precision when necessary.
XSF_HOST_DEVICE inline cxx::complex<double> log1p(cxx::complex<double> z) {
    double x, y, az, azi;

    if (!cxx::isfinite(z.real()) || !cxx::isfinite(z.imag())) {
        // libstdc++'s std::log(complex) uses std::abs which loses Inf
        // through a normalization step (e.g. std::abs(complex(-inf, 1))
        // returns NaN instead of Inf). Compute |z+1| with std::hypot,
        // which handles Inf correctly per C99.
        double zr = z.real() + 1.0;
        double zi = z.imag();
        if (cxx::isnan(zr) && cxx::isnan(zi)) {
            constexpr double nan = cxx::numeric_limits<double>::quiet_NaN();
            return cxx::complex<double>{nan, nan};
        }
        return cxx::complex<double>{cxx::log(cxx::hypot(zr, zi)), cxx::atan2(zi, zr)};
    }

    double zr = z.real();
    double zi = z.imag();

    if (zi == 0.0 && zr >= -1.0) {
        return log1p(zr);
    }

    az = cxx::abs(z);
    if (az < 0.707) {
        azi = cxx::fabs(zi);
        if (zr < 0 && cxx::abs(-zr - azi * azi / 2) / (-zr) < 0.5) {
            return clog1p_ddouble(zr, zi);
        } else {
            x = 0.5 * log1p(az * (az + 2 * zr / az));
            y = cxx::atan2(zi, zr + 1.0);
            return cxx::complex<double>(x, y);
        }
    }

    z = z + 1.0;
    return cxx::log(z);
}

XSF_HOST_DEVICE inline cxx::complex<float> log1p(cxx::complex<float> z) {
    return static_cast<cxx::complex<float>>(log1p(static_cast<cxx::complex<double>>(z)));
}

XSF_HOST_DEVICE inline double log1pmx(double x) { return cephes::log1pmx(x); }

XSF_HOST_DEVICE inline float log1pmx(float x) { return log1pmx(static_cast<double>(x)); }

template <typename T>
XSF_HOST_DEVICE T xlogy(T x, T y) {
    if (x == 0 && !cxx::isnan(y)) {
        return 0;
    }

    return x * cxx::log(y);
}

template <typename T>
XSF_HOST_DEVICE cxx::complex<T> xlogy(cxx::complex<T> x, cxx::complex<T> y) {
    if (x == T(0) && !cxx::isnan(y.real()) && !cxx::isnan(y.imag())) {
        return 0;
    }

    return x * cxx::log(y);
}

template <typename T>
XSF_HOST_DEVICE T xlog1py(T x, T y) {
    if (x == 0 && !cxx::isnan(y)) {
        return 0;
    }

    return x * log1p(y);
}

template <typename T>
XSF_HOST_DEVICE cxx::complex<T> xlog1py(cxx::complex<T> x, cxx::complex<T> y) {
    if (x == T(0) && !cxx::isnan(y.real()) && !cxx::isnan(y.imag())) {
        return 0;
    }

    return x * log1p(y);
}

} // namespace xsf
