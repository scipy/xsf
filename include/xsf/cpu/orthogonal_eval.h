#pragma once

#include "../orthogonal_eval.h"
#include "specfun.h"

namespace xsf {

namespace detail {

    template <typename T>
    inline T eval_genlaguerre(double n, double alpha, T x) {
        if (alpha <= -1) {
            set_error("eval_genlaguerre", SF_ERROR_DOMAIN, "polynomial defined only for alpha > -1");
            return std::numeric_limits<double>::quiet_NaN();
        }

        // Whole-number n: use the recurrence, except where the hyp1f1 series is better. For n = 1, the
        // recurrence's -x + alpha + 1 loses accuracy near alpha = -1. For n > 0 and 0 <= n x <= 2 (alpha + 1),
        // the series is short: its terms (https://dlmf.nist.gov/18.5.E12) are at most
        // (n x / (alpha + 1))^k / k! times the first one, while the recurrence takes n steps.
        if constexpr (std::is_same_v<T, double>) {
            const bool whole_n = n >= 0 && n == std::floor(n) && n <= std::numeric_limits<int>::max();
            const bool use_series = n == 1 || (n > 0 && x >= 0 && n * x <= 2 * (alpha + 1));
            if (whole_n && !use_series) {
                return eval_genlaguerre_l(static_cast<int>(n), alpha, x);
            }
        }

        const double d = binom_alpha(n, alpha);
        return d * hyp1f1(-n, alpha + 1.0, x);
    }

} // namespace detail

// Generalized Laguerre

inline double eval_genlaguerre(double n, double alpha, double x) { return detail::eval_genlaguerre(n, alpha, x); }

inline float eval_genlaguerre(float n, float alpha, float x) {
    return detail::eval_genlaguerre(static_cast<double>(n), static_cast<double>(alpha), static_cast<double>(x));
}

inline std::complex<double> eval_genlaguerre(double n, double alpha, std::complex<double> x) {
    return detail::eval_genlaguerre(n, alpha, x);
}

inline std::complex<float> eval_genlaguerre(float n, float alpha, std::complex<float> x) {
    return static_cast<std::complex<float>>(detail::eval_genlaguerre(
        static_cast<double>(n), static_cast<double>(alpha), static_cast<std::complex<double>>(x)
    ));
}

// Laguerre

inline double eval_laguerre(double n, double x) { return detail::eval_genlaguerre(n, 0.0, x); }

inline float eval_laguerre(float n, float x) {
    return detail::eval_genlaguerre(static_cast<double>(n), 0.0, static_cast<double>(x));
}

inline std::complex<double> eval_laguerre(double n, std::complex<double> x) {
    return detail::eval_genlaguerre(n, 0.0, x);
}

inline std::complex<float> eval_laguerre(float n, std::complex<float> x) {
    return static_cast<std::complex<float>>(
        detail::eval_genlaguerre(static_cast<double>(n), 0.0, static_cast<std::complex<double>>(x))
    );
}

} // namespace xsf
