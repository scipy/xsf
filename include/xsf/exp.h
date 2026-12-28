#pragma once

#include "config.h"
#include "trig.h"

#include "cephes/exp10.h"
#include "cephes/exp2.h"
#include "cephes/unity.h"

namespace xsf {

XSF_HOST_DEVICE inline double expm1(double x) { return cephes::expm1(x); }

XSF_HOST_DEVICE inline float expm1(float x) { return expm1(static_cast<double>(x)); }

// cexpm1(z) = cexp(z) - 1
//
// The imaginary part of this is easily computed via exp(z.real)*sin(z.imag)
// The real part is difficult to compute when there is cancellation e.g. when
// z.real = -log(cos(z.imag)).  There isn't a way around this problem  that
// doesn't involve computing exp(z.real) and/or cos(z.imag) to higher
// precision.
XSF_HOST_DEVICE inline cxx::complex<double> expm1(cxx::complex<double> z) {
    if (!cxx::isfinite(z.real()) || !cxx::isfinite(z.imag())) {
        // libstdc++'s std::exp(complex) is implemented via std::polar and
        // does not follow C99 cexp semantics for non-finite inputs (e.g.
        // it returns (inf, nan) for exp(inf+0i) instead of (inf, 0), and
        // it aborts under _GLIBCXX_ASSERTIONS when a NaN reaches polar).
        // Compute the non-finite branches directly.
        double zr = z.real();
        double zi = z.imag();
        constexpr double inf = cxx::numeric_limits<double>::infinity();
        constexpr double nan = cxx::numeric_limits<double>::quiet_NaN();
        if (cxx::isnan(zr)) {
            return cxx::complex<double>{nan, nan};
        }
        if (cxx::isinf(zr)) {
            if (zr < 0) {
                // exp(-inf + i*y) = 0 for any y (C99 conventions), so
                // expm1 = -1 + 0i regardless of zi.
                return cxx::complex<double>{-1.0, 0.0};
            }
            // zr == +inf
            if (zi == 0.0) {
                return cxx::complex<double>{inf, zi};
            }
            if (cxx::isfinite(zi)) {
                return cxx::complex<double>{inf * cxx::cos(zi), inf * cxx::sin(zi)};
            }
            // zi is +/-inf or NaN: magnitude is inf, phase undefined.
            return cxx::complex<double>{inf, nan};
        }
        // zr finite, zi non-finite (inf or NaN).
        return cxx::complex<double>{nan, nan};
    }

    double x;
    double ezr = 0;
    if (z.real() <= -40) {
        x = -1.0;
    } else if (z.real() > cephes::detail::MAXLOG) {
        // e^zr overflows: scale in four parts, the -1 terms are negligible
        double zr = z.real();
        double zi = z.imag();
        if (zi == 0.0) {
            return cxx::complex<double>{expm1(zr), zi};
        }
        double h = cxx::exp(zr / 4);
        return cxx::complex<double>{h * cxx::cos(zi), h * cxx::sin(zi)} * h * h * h;
    } else {
        ezr = expm1(z.real());
        x = ezr * cxx::cos(z.imag()) + cosm1(z.imag());
    }

    // don't compute exp(zr) too, unless necessary
    double y;
    if (z.real() > -1.0) {
        y = (ezr + 1.0) * cxx::sin(z.imag());
    } else {
        y = cxx::exp(z.real()) * cxx::sin(z.imag());
    }

    return cxx::complex<double>{x, y};
}

XSF_HOST_DEVICE inline cxx::complex<float> expm1(cxx::complex<float> z) {
    return static_cast<cxx::complex<float>>(expm1(static_cast<cxx::complex<double>>(z)));
}

XSF_HOST_DEVICE inline double exp2(double x) { return cephes::exp2(x); }

XSF_HOST_DEVICE inline float exp2(float x) { return exp2(static_cast<double>(x)); }

XSF_HOST_DEVICE inline double exp10(double x) { return cephes::exp10(x); }

XSF_HOST_DEVICE inline float exp10(float x) { return exp10(static_cast<double>(x)); }

} // namespace xsf
