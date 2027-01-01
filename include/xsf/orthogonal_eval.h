#pragma once

#include "beta.h"
#include "binom.h"
#include "cephes/dd_real.h"
#include "config.h"
#include "error.h"
#include "hyp2f1.h"

namespace xsf {

namespace detail {

    // binom(n + alpha, n) = 1 / (n B(alpha + 1, n)) (DLMF 5.12.1), keeping the digits of alpha + 1 for alpha near -1
    XSF_HOST_DEVICE inline double binom_alpha(double n, double alpha) {
        if (alpha < -0.5 && n >= 1) {
            return 1.0 / n / beta(alpha + 1.0, n);
        }
        return binom(n + alpha, n);
    }

    template <typename T>
    XSF_HOST_DEVICE inline T eval_jacobi(double n, double alpha, double beta, T x) {
        double a, b, c, d;
        T g;

        if (alpha == -1 && cxx::abs(beta) == 1) {
            if (n == 0) {
                return 1.0;
            } else if (n == 1) {
                return 0.5 * (1.0 + beta) * (x - 1.0);
            } else if (n > 1) {
                return ((n + beta) / (2.0 * n)) * (x - 1.0) * eval_jacobi(n - 1.0, 1.0, beta, x);
            }
        }

        d = binom(n + alpha, n);
        a = -n;
        b = n + alpha + beta + 1.0;
        c = alpha + 1.0;
        g = 0.5 * (1.0 - x);
        return d * hyp2f1(a, b, c, g);
    }

    // Exact power-of-two scaling helpers for overflow-free O(1)-memory double-double evaluation.
    XSF_HOST_DEVICE inline double dd_unscale_256(double v, int exp256) {
        constexpr double P2_256 = 1.1579208923731619542357098500868790785327e+77;  // 2^256 (exact in IEEE-754)
        constexpr double P2_M256 = 8.6361685550944446253863518628003995711160e-78; // 2^-256 (exact in IEEE-754)
        if (v == 0.0 || !cxx::isfinite(v)) {
            return v;
        }
        while (exp256 > 0) {
            v *= P2_256;
            --exp256;
            if (!cxx::isfinite(v)) {
                return v;
            }
        }
        while (exp256 < 0) {
            v *= P2_M256;
            ++exp256;
            if (v == 0.0) {
                return 0.0;
            }
        }
        return v;
    }

    XSF_HOST_DEVICE inline bool dd_isfinite(const cephes::detail::double_double &v) {
        return cxx::isfinite(v.hi) && cxx::isfinite(v.lo);
    }

    // O(1)-memory double-double DLMF 18.5.7 around nearer pole (x = 1 or x = -1).
    // Never divides by (alpha + k) or (alpha + beta + k), so exact at all negative integer poles.
    template <typename Int>
    XSF_HOST_DEVICE inline bool eval_jacobi_1857_dd(
        Int m, double alpha, double beta, double x, cephes::detail::double_double &val_out, int &exp_out,
        double &cancel_out
    ) {
        using dd = cephes::detail::double_double;
        constexpr double P2_256 = 1.1579208923731619542357098500868790785327e+77;
        constexpr double P2_M256 = 8.6361685550944446253863518628003995711160e-78;

        bool flip = (x < 0.0);
        double a = flip ? beta : alpha;
        double b = flip ? alpha : beta;
        double xr = flip ? -x : x;

        dd z = cephes::detail::mul_pwr2(dd(xr) - 1.0, 0.5);
        dd ad(a);
        dd ab = dd(cxx::fmin(a, b)) + dd(cxx::fmax(a, b));
        dd y(1.0);
        dd d(1.0);
        double abs_sum = 1.0;
        int exp256 = 0;

        for (Int k = 1; k <= m; ++k) {
            double kd = static_cast<double>(k);
            dd f1(static_cast<double>(m - k + 1));
            dd f2 = dd(static_cast<double>(m + k)) + ab;
            d = (((d * f1) / kd) * (f2 / kd)) * z;
            y = (y * (ad + kd)) / kd + d;
            abs_sum = abs_sum * (cxx::abs(a + kd) / kd) + cxx::abs(d.hi);

            double mx = cxx::fmax(cxx::abs(y.hi), cxx::fmax(cxx::abs(d.hi), abs_sum));
            while (mx > 1e40) {
                y = cephes::detail::mul_pwr2(y, P2_M256);
                d = cephes::detail::mul_pwr2(d, P2_M256);
                abs_sum *= P2_M256;
                mx *= P2_M256;
                ++exp256;
            }
            while (mx > 0.0 && mx < 1e-40) {
                y = cephes::detail::mul_pwr2(y, P2_256);
                d = cephes::detail::mul_pwr2(d, P2_256);
                abs_sum *= P2_256;
                mx *= P2_256;
                --exp256;
            }
            if (!dd_isfinite(y) || !cxx::isfinite(abs_sum)) {
                return false;
            }
        }
        if (flip && (m % 2 != 0)) {
            y = -y;
        }
        val_out = y;
        exp_out = exp256;
        cancel_out = (y.hi == 0.0) ? (abs_sum == 0.0 ? 1.0 : 1e300) : (abs_sum / cxx::abs(y.hi));
        return true;
    }

    // Helper for eval_jacobi_1858_dd: compute T_{j_idx} = binom(m+a, m-j_idx) * binom(m+b, j_idx)
    // * u^{j_idx} * v^{m-j_idx} directly without dividing by (a + j + 1).
    template <typename Int>
    XSF_HOST_DEVICE inline bool eval_jacobi_1858_term_dd(
        Int m, Int j_idx, const cephes::detail::double_double &mad, const cephes::detail::double_double &mbd,
        const cephes::detail::double_double &u, const cephes::detail::double_double &v,
        cephes::detail::double_double &term_out, int &exp_t_out
    ) {
        using dd = cephes::detail::double_double;
        constexpr double P2_256 = 1.1579208923731619542357098500868790785327e+77;
        constexpr double P2_M256 = 8.6361685550944446253863518628003995711160e-78;

        dd t(1.0);
        int te = 0;
        Int ra = m - j_idx;
        for (Int k = 1; k <= ra; ++k) {
            t = (t * (mad - static_cast<double>(k - 1))) / static_cast<double>(k);
            t = t * v;
            double at = cxx::abs(t.hi);
            while (at > 1e40) {
                t = cephes::detail::mul_pwr2(t, P2_M256);
                at *= P2_M256;
                ++te;
            }
            while (at > 0.0 && at < 1e-40) {
                t = cephes::detail::mul_pwr2(t, P2_256);
                at *= P2_256;
                --te;
            }
        }
        for (Int k = 1; k <= j_idx; ++k) {
            t = (t * (mbd - static_cast<double>(k - 1))) / static_cast<double>(k);
            t = t * u;
            double at = cxx::abs(t.hi);
            while (at > 1e40) {
                t = cephes::detail::mul_pwr2(t, P2_M256);
                at *= P2_M256;
                ++te;
            }
            while (at > 0.0 && at < 1e-40) {
                t = cephes::detail::mul_pwr2(t, P2_256);
                at *= P2_256;
                --te;
            }
        }
        if (!dd_isfinite(t)) {
            return false;
        }
        term_out = t;
        exp_t_out = te;
        return true;
    }

    // O(1)-memory double-double DLMF 18.5.8 for |x| < 1:
    //   P_m^(a,b)(x) = sum_{j=0}^m binom(m+a, m-j) * binom(m+b, j) * ((x-1)/2)^j * ((x+1)/2)^(m-j)
    // Exact at negative integers (skips strictly zero terms) and division-safe near negative integers
    // (recomputes directly at the single step where |a + j + 1| < 0.25).
    template <typename Int>
    XSF_HOST_DEVICE inline bool eval_jacobi_1858_dd(
        Int m, double alpha, double beta, double x, cephes::detail::double_double &val_out, int &exp_out,
        double &cancel_out
    ) {
        using dd = cephes::detail::double_double;
        constexpr double P2_256 = 1.1579208923731619542357098500868790785327e+77;
        constexpr double P2_M256 = 8.6361685550944446253863518628003995711160e-78;

        if (m == 0) {
            val_out = dd(1.0);
            exp_out = 0;
            cancel_out = 1.0;
            return true;
        }

        double a = alpha;
        double b = beta;
        double xr = x;

        // Handle exact negative integers where leading/trailing binomials vanish strictly.
        Int j_start = 0;
        Int j_end = m;
        double ma = static_cast<double>(m) + a;
        if (ma >= 0.0 && ma < static_cast<double>(m) && ma == cxx::floor(ma)) {
            j_start = m - static_cast<Int>(ma);
        }
        double mb = static_cast<double>(m) + b;
        if (mb >= 0.0 && mb < static_cast<double>(m) && mb == cxx::floor(mb)) {
            j_end = static_cast<Int>(mb);
        }
        if (j_start > j_end) {
            val_out = dd(0.0);
            exp_out = 0;
            cancel_out = 1.0;
            return true;
        }

        dd u = cephes::detail::mul_pwr2(dd(xr) - 1.0, 0.5);
        dd v = cephes::detail::mul_pwr2(dd(xr) + 1.0, 0.5);
        if (u.hi == 0.0 || v.hi == 0.0) {
            return false;
        }

        dd mad = dd(static_cast<double>(m)) + dd(a);
        dd mbd = dd(static_cast<double>(m)) + dd(b);

        dd term(0.0);
        int t_exp = 0;
        if (!eval_jacobi_1858_term_dd(m, j_start, mad, mbd, u, v, term, t_exp)) {
            return false;
        }

        dd acc = term;
        int acc_exp = t_exp;
        double abs_sum = cxx::abs(term.hi);
        dd u_over_v = u / v;
        dd ad(a);

        for (Int j = j_start; j < j_end; ++j) {
            double den_a = a + static_cast<double>(j + 1);
            if (cxx::abs(den_a) < 0.25 || term.hi == 0.0) {
                // Recompute T_{j+1} directly to avoid tiny denominator near negative integer a.
                // Happens at most once across the entire loop.
                if (!eval_jacobi_1858_term_dd(m, j + 1, mad, mbd, u, v, term, t_exp)) {
                    return false;
                }
            } else {
                // T_{j+1} = T_j * (m - j) * (m + b - j) / ((j + 1) * (a + j + 1)) * (u / v)
                dd f1 = dd(static_cast<double>(m - j)) / static_cast<double>(j + 1);
                dd f2 = (mbd - static_cast<double>(j)) / (ad + static_cast<double>(j + 1));
                term = (term * f1) * (f2 * u_over_v);
                double at = cxx::abs(term.hi);
                while (at > 1e40) {
                    term = cephes::detail::mul_pwr2(term, P2_M256);
                    at *= P2_M256;
                    ++t_exp;
                }
                while (at > 0.0 && at < 1e-40) {
                    term = cephes::detail::mul_pwr2(term, P2_256);
                    at *= P2_256;
                    --t_exp;
                }
                if (!dd_isfinite(term)) {
                    return false;
                }
            }

            // Align exponents before adding term to acc.
            // Both values are normalized in [1e-40, 1e40], so |diff| >= 2 implies a ratio >= 1e74 >> 1e32.
            if (t_exp > acc_exp) {
                int diff = t_exp - acc_exp;
                if (diff >= 2) {
                    acc = dd(0.0);
                    abs_sum = 0.0;
                } else {
                    acc = cephes::detail::mul_pwr2(acc, P2_M256);
                    abs_sum *= P2_M256;
                }
                acc_exp = t_exp;
                acc = acc + term;
                abs_sum += cxx::abs(term.hi);
            } else if (t_exp == acc_exp) {
                acc = acc + term;
                abs_sum += cxx::abs(term.hi);
            } else {
                int diff = acc_exp - t_exp;
                if (diff == 1) {
                    dd ts = cephes::detail::mul_pwr2(term, P2_M256);
                    acc = acc + ts;
                    abs_sum += cxx::abs(ts.hi);
                }
            }

            double ma_acc = cxx::fmax(cxx::abs(acc.hi), abs_sum);
            while (ma_acc > 1e40) {
                acc = cephes::detail::mul_pwr2(acc, P2_M256);
                abs_sum *= P2_M256;
                ma_acc *= P2_M256;
                ++acc_exp;
            }
            while (ma_acc > 0.0 && ma_acc < 1e-40) {
                acc = cephes::detail::mul_pwr2(acc, P2_256);
                abs_sum *= P2_256;
                ma_acc *= P2_256;
                --acc_exp;
            }
        }

        val_out = acc;
        exp_out = acc_exp;
        cancel_out = (acc.hi == 0.0) ? (abs_sum == 0.0 ? 1.0 : 1e300) : (abs_sum / cxx::abs(acc.hi));
        return dd_isfinite(acc);
    }

    // Helper: pick the better (lower cancellation) of 18.5.8 and 18.5.7 for degree m.
    template <typename Int>
    XSF_HOST_DEVICE inline bool eval_jacobi_direct_best_dd(
        Int m, double alpha, double beta, double x, cephes::detail::double_double &val_out, int &exp_out,
        double &cancel_out
    ) {
        using dd = cephes::detail::double_double;
        dd v1(0.0), v2(0.0);
        int e1 = 0, e2 = 0;
        double c1 = 1e300, c2 = 1e300;
        bool ok1 = false, ok2 = false;

        if (cxx::abs(x) < 1.0) {
            ok1 = eval_jacobi_1858_dd(m, alpha, beta, x, v1, e1, c1);
            if (ok1 && c1 < 1e14) {
                val_out = v1;
                exp_out = e1;
                cancel_out = c1;
                return true;
            }
            ok2 = eval_jacobi_1857_dd(m, alpha, beta, x, v2, e2, c2);
        } else {
            ok2 = eval_jacobi_1857_dd(m, alpha, beta, x, v2, e2, c2);
            if (ok2 && c2 < 1e14) {
                val_out = v2;
                exp_out = e2;
                cancel_out = c2;
                return true;
            }
            ok1 = eval_jacobi_1858_dd(m, alpha, beta, x, v1, e1, c1);
        }

        if (ok1 && (!ok2 || c1 <= c2)) {
            val_out = v1;
            exp_out = e1;
            cancel_out = c1;
            return true;
        }
        if (ok2) {
            val_out = v2;
            exp_out = e2;
            cancel_out = c2;
            return true;
        }
        return false;
    }

    // Cold-path solver for non-orthogonal negative parameters (alpha <= -1 || beta <= -1) and integer n >= 2.
    // Exact Turning-Point-Skipping Recurrence in O(1) memory with double-double arithmetic:
    //   1. Try direct O(1) double-double sum (DLMF 18.5.8 / 18.5.7). In the evanescent/near-endpoint region
    //      or for |x| > 1, cancellation < 1e15 leaves >= 16.5 digits of exact double-double precision.
    //   2. When direct sums cancel heavily (oscillatory region), advance from the pole boundary
    //      k0 = ceil(max(-a, -b, -(a+b))) + 1 to the exact 3-term recurrence turning point k_turn where
    //      the characteristic discriminant switches from real/evanescent (B^2 > 4 A C) to oscillatory
    //      (B^2 <= 4 A C). Initialize (P_{k_turn - 1}, P_{k_turn}) directly (minimal cancellation since
    //      k <= k_turn is still evanescent) and march the strictly oscillatory recurrence k_turn + 1 .. n.
    template <typename Int>
    XSF_HOST_DEVICE inline double eval_jacobi_neg_param_dd(Int n, double alpha, double beta, double x) {
        using dd = cephes::detail::double_double;
        constexpr double P2_256 = 1.1579208923731619542357098500868790785327e+77;
        constexpr double P2_M256 = 8.6361685550944446253863518628003995711160e-78;

        if (x == 1.0 && n > 10000) {
            return binom(static_cast<double>(n) + alpha, static_cast<double>(n));
        }
        if (x == -1.0 && n > 10000) {
            double v = binom(static_cast<double>(n) + beta, static_cast<double>(n));
            return (n % 2 != 0) ? -v : v;
        }

        // Step 1: Try direct double-double evaluation first (handles |x| >= 1, evanescent region,
        // exact negative integer poles, and k_turn >= n in a single O(n) pass).
        dd v_dir(0.0);
        int e_dir = 0;
        double c_dir = 1e300;
        bool ok_dir = eval_jacobi_direct_best_dd(n, alpha, beta, x, v_dir, e_dir, c_dir);
        if (ok_dir && c_dir < 1e15) {
            return dd_unscale_256(v_dir.hi, e_dir);
        }

        // Step 2: Advance from k0 past the evanescent zone to the exact turning point k_turn
        // where B_k^2 <= 4 A_k C_k (complex-conjugate equal-modulus roots -> zero exponential decay).
        double neg_bound = cxx::fmax(-alpha, cxx::fmax(-beta, -(alpha + beta)));
        if (neg_bound >= 0.0 && neg_bound + 2.0 < static_cast<double>(n)) {
            Int k_start = static_cast<Int>(cxx::ceil(neg_bound)) + 1;
            if (k_start < 1) {
                k_start = 1;
            }

            if (cxx::abs(x) < 1.0) {
                double ab_d = alpha + beta;
                double a2b2_d = (alpha - beta) * ab_d;
                while (k_start < n) {
                    double kf = static_cast<double>(k_start + 1);
                    double cd = 2.0 * kf + ab_d;
                    if (cd <= 2.0) {
                        ++k_start;
                        continue;
                    }
                    double inv_c = 1.0 / cd;
                    double cm2_c = (cd - 2.0) * inv_c;
                    double cm1_c = (cd - 1.0) * inv_c;
                    double a0 = 2.0 * (kf * inv_c) * ((kf + ab_d) * inv_c) * cm2_c;
                    double b0 = cm1_c * (cm2_c * x + a2b2_d * inv_c * inv_c);
                    double c0 = 2.0 * ((kf - 1.0 + alpha) * inv_c) * ((kf - 1.0 + beta) * inv_c);
                    if (b0 * b0 > 4.0 * a0 * c0) {
                        ++k_start;
                    } else {
                        break;
                    }
                }
            }

            if (k_start >= 1 && k_start < n) {
                dd p0(0.0), p1(0.0);
                int e0 = 0, e1 = 0;
                double c0 = 1e300, c1 = 1e300;
                bool ok0 = eval_jacobi_direct_best_dd(k_start - 1, alpha, beta, x, p0, e0, c0);
                bool ok1 = eval_jacobi_direct_best_dd(k_start, alpha, beta, x, p1, e1, c1);
                if (ok0 && ok1 && cxx::fmax(c0, c1) < c_dir) {
                    // Align p0 and p1 to a common exponent e_cur
                    int e_cur = e1;
                    if (e0 > e1) {
                        int diff = e0 - e1;
                        p1 = (diff >= 2) ? dd(0.0) : cephes::detail::mul_pwr2(p1, P2_M256);
                        e_cur = e0;
                    } else if (e1 > e0) {
                        int diff = e1 - e0;
                        p0 = (diff >= 2) ? dd(0.0) : cephes::detail::mul_pwr2(p0, P2_M256);
                    }

                    double peak_val = cxx::fmax(cxx::abs(p0.hi), cxx::abs(p1.hi));
                    int peak_exp = e_cur;

                    dd ad(alpha), bd(beta), xd(x);
                    dd ab = dd(cxx::fmin(alpha, beta)) + dd(cxx::fmax(alpha, beta));
                    dd a2b2 = (ad - bd) * ab;

                    for (Int k = k_start + 1; k <= n; ++k) {
                        dd kd(static_cast<double>(k));
                        dd c = cephes::detail::mul_pwr2(kd, 2.0) + ab;
                        dd cm2 = c - 2.0;
                        dd cm1 = c - 1.0;
                        dd denom = cephes::detail::mul_pwr2(kd, 2.0) * (kd + ab) * cm2;
                        dd t1 = cm1 * (c * cm2 * xd + a2b2) * p1;
                        dd t2 =
                            cephes::detail::mul_pwr2(
                                (dd(static_cast<double>(k - 1)) + ad) * (dd(static_cast<double>(k - 1)) + bd) * c, 2.0
                            ) *
                            p0;
                        dd p2 = (t1 - t2) / denom;
                        p0 = p1;
                        p1 = p2;

                        double mx = cxx::fmax(cxx::abs(p0.hi), cxx::abs(p1.hi));
                        while (mx > 1e40) {
                            p0 = cephes::detail::mul_pwr2(p0, P2_M256);
                            p1 = cephes::detail::mul_pwr2(p1, P2_M256);
                            ++e_cur;
                            mx *= P2_M256;
                        }
                        while (mx > 0.0 && mx < 1e-40) {
                            p0 = cephes::detail::mul_pwr2(p0, P2_256);
                            p1 = cephes::detail::mul_pwr2(p1, P2_256);
                            --e_cur;
                            mx *= P2_256;
                        }
                        if (!dd_isfinite(p1)) {
                            break;
                        }
                        if (e_cur > peak_exp || (e_cur == peak_exp && mx > peak_val)) {
                            peak_exp = e_cur;
                            peak_val = mx;
                        }
                    }

                    if (dd_isfinite(p1)) {
                        double ap1 = cxx::abs(p1.hi);
                        double decay = 1e300;
                        if (ap1 > 0.0) {
                            int de = peak_exp - e_cur;
                            if (de <= 0) {
                                decay = cxx::fmax(1.0, peak_val / ap1);
                            } else if (de == 1) {
                                decay = (peak_val / ap1) * P2_256;
                            }
                        } else if (peak_val == 0.0) {
                            decay = 1.0;
                        }
                        double amp_rec = cxx::fmax(c0, c1) * decay;
                        if (!ok_dir || amp_rec < c_dir) {
                            return dd_unscale_256(p1.hi, e_cur);
                        }
                    }
                }
            }
        }

        if (ok_dir) {
            return dd_unscale_256(v_dir.hi, e_dir);
        }
        return cxx::numeric_limits<double>::quiet_NaN();
    }

    template <typename Int>
    XSF_HOST_DEVICE inline double eval_jacobi_l(Int n, double alpha, double beta, double x) {
        Int kk;
        double p, d;
        double k, t;

        if (n < 0) {
            return eval_jacobi(n, alpha, beta, x);
        } else if (cxx::isnan(alpha) || cxx::isnan(beta) || cxx::isnan(x)) {
            return cxx::numeric_limits<double>::quiet_NaN();
        } else if (n == 0) {
            return 1.0;
        } else if (n == 1) {
            return 0.5 * (2.0 * (alpha + 1.0) + (alpha + beta + 2.0) * (x - 1.0));
        } else if ((alpha < -0.999 || beta < -0.999) && cxx::isfinite(alpha) && cxx::isfinite(beta) &&
                   cxx::isfinite(x)) {
            return eval_jacobi_neg_param_dd(n, alpha, beta, x);
        } else if (alpha == -1 && cxx::abs(beta) == 1) {
            return ((n + beta) / (2.0 * n)) * (x - 1.0) * eval_jacobi(n - 1.0, 1.0, beta, x);
        } else {
            d = (alpha + beta + 2.0) * (x - 1.0) / (2.0 * (alpha + 1.0));
            p = d + 1.0;
            for (kk = 0; kk < n - 1; kk++) {
                k = kk + 1.0;
                t = 2.0 * k + alpha + beta;
                d = ((t * (t + 1.0) * (t + 2.0)) * (x - 1.0) * p + 2.0 * k * (k + beta) * (t + 2.0) * d) /
                    (2.0 * (k + alpha + 1.0) * (k + alpha + beta + 1.0) * t);
                p = d + p;
            }
            return binom(n + alpha, n) * p;
        }
    }

    template <typename Int>
    XSF_HOST_DEVICE inline double eval_hermitenorm(Int n, double x) {
        if (cxx::isnan(x)) {
            return x;
        }

        if (n < 0) {
            set_error("eval_hermitenorm", SF_ERROR_DOMAIN, "polynomial only defined for nonnegative n");
            return cxx::numeric_limits<double>::quiet_NaN();
        } else if (n == 0) {
            return 1.0;
        } else if (n == 1) {
            return x;
        }

        double y3 = 0.0;
        double y2 = 1.0;
        for (Int k = n; k > 1; --k) {
            const double y1 = x * y2 - k * y3;
            y3 = y2;
            y2 = y1;
        }
        return x * y2 - y3;
    }

    template <typename Int>
    XSF_HOST_DEVICE inline double eval_hermite(Int n, double x) {
        if (n < 0) {
            set_error("eval_hermite", SF_ERROR_DOMAIN, "polynomial only defined for nonnegative n");
            return cxx::numeric_limits<double>::quiet_NaN();
        }
        return eval_hermitenorm(n, cxx::sqrt(2.0) * x) * cxx::pow(2.0, n / 2.0);
    }

    // Integer-degree L_n^(alpha)(x) by forward recurrence on the normalized values
    // p_k = L_k^(alpha)(x) / binom(k + alpha, k) and their differences d_k = p_k - p_{k-1}:
    //   d_{k+1} = (k d_k - x p_k) / (k + alpha + 1),  p_{k+1} = p_k + d_{k+1},
    // starting from p_0 = 1, d_0 = 0.
    template <typename Int>
    XSF_HOST_DEVICE inline double eval_genlaguerre_l(Int n, double alpha, double x) {
        if (alpha <= -1) {
            set_error("eval_genlaguerre", SF_ERROR_DOMAIN, "polynomial defined only for alpha > -1");
            return cxx::numeric_limits<double>::quiet_NaN();
        }

        if (cxx::isnan(alpha) || cxx::isnan(x)) {
            return cxx::numeric_limits<double>::quiet_NaN();
        }

        if (n < 0) {
            return 0.0;
        } else if (n == 0) {
            return 1.0;
        } else if (n == 1) {
            return -x + alpha + 1.0;
        }

        double d = -x / (alpha + 1.0);
        double p = d + 1.0;
        for (Int kk = 0; kk < n - 1; ++kk) {
            const double k = kk + 1.0;
            d = -x / (k + alpha + 1.0) * p + (k / (k + alpha + 1.0)) * d;
            p = d + p;
        }
        return binom_alpha(n, alpha) * p;
    }

    // Integer-degree C_n^(alpha)(x). For |x| >= 1e-5, forward recurrence on the normalized values
    // p_k = C_k^(alpha)(x) / binom(k + 2 alpha - 1, k) and their differences d_k = p_k - p_{k-1}:
    //   d_{k+1} = 2 (k + alpha) / (k + 2 alpha) (x - 1) p_k + k / (k + 2 alpha) d_k,  p_{k+1} = p_k + d_{k+1},
    // starting from p_1 = x, d_1 = x - 1. For |x| < 1e-5, the explicit power series in x is used instead.
    template <typename Int>
    XSF_HOST_DEVICE inline double eval_gegenbauer_l(Int n, double alpha, double x) {
        if (cxx::isnan(alpha) || cxx::isnan(x)) {
            return cxx::numeric_limits<double>::quiet_NaN();
        }

        if (alpha == 0.0) {
            return 0.0;
        }
        if (n < 0) {
            return 0.0;
        } else if (n == 0) {
            return 1.0;
        } else if (n == 1) {
            return 2.0 * alpha * x;
        }

        // Symmetry property: C_n^alpha(-x) = (-1)^n C_n^alpha(x) for integer n
        const int sign = (x < 0 && n % 2) ? -1 : 1;
        x = cxx::abs(x);

        if (x < 1e-5) {
            // Power series rather than recurrence due to loss of precision
            // http://functions.wolfram.com/Polynomials/GegenbauerC3/02/
            const Int a = n / 2;

            double d = (a % 2 == 0) ? 1.0 : -1.0;
            d /= cephes::beta(alpha, 1.0 + a);
            if (n == 2 * a) {
                d /= (a + alpha);
            } else {
                d *= 2.0 * x;
            }

            double p = 0.0;
            for (Int kk = 0; kk <= a; ++kk) {
                p += d;
                d *= -4.0 * x * x * (a - kk) * (alpha - a + kk + n) /
                     ((n + 1.0 - 2.0 * a + 2.0 * kk) * (n + 2.0 - 2.0 * a + 2.0 * kk));
                if (cxx::abs(d) < 1e-20 * cxx::abs(p)) {
                    // converged
                    break;
                }
            }
            return sign * p;
        }

        double d = x - 1.0;
        double p = x;
        for (Int kk = 0; kk < n - 1; ++kk) {
            const double k = kk + 1.0;
            d = (2.0 * (k + alpha) / (k + 2.0 * alpha)) * (x - 1.0) * p + (k / (k + 2.0 * alpha)) * d;
            p = d + p;
        }

        if (cxx::abs(alpha / n) < 1e-8) {
            // avoid loss of precision
            return sign * 2.0 * alpha / n * p;
        }
        return sign * binom(n + 2.0 * alpha - 1.0, n) * p;
    }

    template <typename T>
    XSF_HOST_DEVICE inline T eval_gegenbauer(double n, double alpha, T x) {
        // If n is an integer, use more stable `eval_gegenbauer_l`
        if constexpr (cxx::is_same_v<T, double>) {
            if (n >= 0 && n < 1e10 && n == static_cast<long long>(n)) {
                return eval_gegenbauer_l(static_cast<long long>(n), alpha, x);
            }
        }

        // Gamma(n + 2 alpha) / Gamma(n + 1) / Gamma(2 alpha) = 1 / (n B(2 alpha, n)) (DLMF 5.12.1), avoiding overflow
        // of the Gamma factors; at the poles of Gamma(2 alpha) (2 alpha = 0, -1, ...) the Gamma form is kept.
        const double alpha2 = 2.0 * alpha;
        const double d = (n >= 1 && (alpha2 > 0 || alpha2 != cxx::floor(alpha2)))
                             ? 1.0 / n / beta(alpha2, n)
                             : cephes::Gamma(n + alpha2) / cephes::Gamma(1.0 + n) / cephes::Gamma(alpha2);
        const double a = -n;
        const double b = n + 2.0 * alpha;
        const double c = alpha + 0.5;
        const T g = (1.0 - x) / 2.0;
        return d * hyp2f1(a, b, c, g);
    }

    template <typename T>
    XSF_HOST_DEVICE inline T eval_legendre(double n, T x) {
        if constexpr (cxx::is_same_v<T, double>) {
            if (cxx::isnan(x)) {
                return x;
            }
        }
        return hyp2f1(-n, n + 1.0, 1.0, 0.5 * (1.0 - x));
    }

    // Integer-degree P_n(x) by forward recurrence on the values p_k = P_k(x) and their
    // differences d_k = p_k - p_{k-1}:
    //   d_{k+1} = ((2k + 1) (x - 1) p_k + k d_k) / (k + 1),  p_{k+1} = p_k + d_{k+1},
    // starting from p_1 = x, d_1 = x - 1. Near x = 0 an explicit power series is used instead.
    template <typename Int>
    XSF_HOST_DEVICE inline double eval_legendre_l(Int n, double x) {
        if (cxx::isnan(x)) {
            return x;
        }

        if (n < 0) {
            // P_{-n-1}(x) = P_n(x); add before negating to avoid signed overflow.
            n = -(n + 1);
        }

        if (n == 0) {
            return 1.0;
        } else if (n == 1) {
            return x;
        } else if (cxx::abs(x) < 1e-5) {
            // Power series rather than recurrence due to loss of precision
            // http://functions.wolfram.com/Polynomials/LegendreP/02/
            const Int a = n / 2;
            double d = a % 2 == 0 ? 1.0 : -1.0;
            if (n % 2 == 0) {
                d *= -2.0 / beta(a + 1.0, -0.5);
            } else {
                d *= 2.0 * x / beta(a + 1.0, 0.5);
            }

            double p = 0.0;
            for (Int kk = 0; kk <= a; ++kk) {
                p += d;
                d *= -2.0 * x * x * (a - kk) * (2.0 * n + 1.0 - 2.0 * a + 2.0 * kk) /
                     ((n + 1.0 - 2.0 * a + 2.0 * kk) * (n + 2.0 - 2.0 * a + 2.0 * kk));
                if (cxx::abs(d) < 1e-20 * cxx::abs(p)) {
                    // converged
                    break;
                }
            }
            return p;
        }

        double d = x - 1.0;
        double p = x;
        for (Int kk = 0; kk < n - 1; ++kk) {
            const double k = kk + 1.0;
            d = ((2.0 * k + 1.0) / (k + 1.0)) * (x - 1.0) * p + (k / (k + 1.0)) * d;
            p = d + p;
        }
        return p;
    }

    // Chebyshev 1st kind (T)

    template <typename T>
    XSF_HOST_DEVICE inline T eval_chebyt(double n, T x) {
        return hyp2f1(-n, n, 0.5, 0.5 * (1.0 - x));
    }

    // Use the Chebyshev T recurrence directly, see Mason & Handscomb, Chebyshev Polynomials, CRC Press (2003).
    template <typename Int>
    XSF_HOST_DEVICE inline double eval_chebyt_l(Int k, double x) {
        if (cxx::isnan(x)) {
            return x;
        }

        if (k < 0) {
            // symmetry: T_{-k}(x) = T_k(x)
            k = -k;
        }

        double b2 = 0.0;
        double b1 = -1.0;
        double b0 = 0.0;
        x = 2.0 * x;
        for (Int m = 0; m < k + 1; ++m) {
            b2 = b1;
            b1 = b0;
            b0 = x * b1 - b2;
        }
        return (b0 - b2) / 2.0;
    }

    // Chebyshev 2nd kind (U)

    template <typename T>
    XSF_HOST_DEVICE inline T eval_chebyu(double n, T x) {
        return (n + 1.0) * hyp2f1(-n, n + 2.0, 1.5, 0.5 * (1.0 - x));
    }

    template <typename Int>
    XSF_HOST_DEVICE inline double eval_chebyu_l(Int k, double x) {
        if (cxx::isnan(x)) {
            return x;
        }

        int sign = 1;
        if (k < 0) {
            if (k == -1) {
                return 0.0;
            }
            // symmetry: U_{-k-2}(x) = -U_k(x)
            k = -k - 2;
            sign = -1;
        }

        double b2 = 0.0;
        double b1 = -1.0;
        double b0 = 0.0;
        x = 2.0 * x;
        for (Int m = 0; m < k + 1; ++m) {
            b2 = b1;
            b1 = b0;
            b0 = x * b1 - b2;
        }
        return b0 * sign;
    }

    // Chebyshev S

    template <typename T>
    XSF_HOST_DEVICE inline T eval_chebys(double n, T x) {
        return eval_chebyu(n, 0.5 * x);
    }

    template <typename Int>
    XSF_HOST_DEVICE inline double eval_chebys_l(Int n, double x) {
        return eval_chebyu_l(n, 0.5 * x);
    }

    // Chebyshev C

    template <typename T>
    XSF_HOST_DEVICE inline T eval_chebyc(double n, T x) {
        return 2.0 * eval_chebyt(n, 0.5 * x);
    }

    template <typename Int>
    XSF_HOST_DEVICE inline double eval_chebyc_l(Int n, double x) {
        return 2.0 * eval_chebyt_l(n, 0.5 * x);
    }

    // Chebyshev 1st kind shifted

    template <typename T>
    XSF_HOST_DEVICE inline T eval_sh_chebyt(double n, T x) {
        return eval_chebyt(n, 2.0 * x - 1.0);
    }

    template <typename Int>
    XSF_HOST_DEVICE inline double eval_sh_chebyt_l(Int n, double x) {
        return eval_chebyt_l(n, 2.0 * x - 1.0);
    }

    // Chebyshev 2nd kind shifted

    template <typename T>
    XSF_HOST_DEVICE inline T eval_sh_chebyu(double n, T x) {
        return eval_chebyu(n, 2.0 * x - 1.0);
    }

    template <typename Int>
    XSF_HOST_DEVICE inline double eval_sh_chebyu_l(Int n, double x) {
        return eval_chebyu_l(n, 2.0 * x - 1.0);
    }

} // namespace detail

// Jacobi

XSF_HOST_DEVICE inline double eval_jacobi(double n, double alpha, double beta, double x) {
    return detail::eval_jacobi(n, alpha, beta, x);
}

XSF_HOST_DEVICE inline float eval_jacobi(float n, float alpha, float beta, float x) {
    return detail::eval_jacobi(
        static_cast<double>(n), static_cast<double>(alpha), static_cast<double>(beta), static_cast<double>(x)
    );
}

XSF_HOST_DEVICE inline cxx::complex<double> eval_jacobi(double n, double alpha, double beta, cxx::complex<double> x) {
    return detail::eval_jacobi(n, alpha, beta, x);
}

XSF_HOST_DEVICE inline cxx::complex<float> eval_jacobi(float n, float alpha, float beta, cxx::complex<float> x) {
    return static_cast<cxx::complex<float>>(detail::eval_jacobi(
        static_cast<double>(n), static_cast<double>(alpha), static_cast<double>(beta),
        static_cast<cxx::complex<double>>(x)
    ));
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_jacobi(Int n, double alpha, double beta, double x) {
    return detail::eval_jacobi_l(n, alpha, beta, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_jacobi(Int n, float alpha, float beta, float x) {
    return detail::eval_jacobi_l(n, static_cast<double>(alpha), static_cast<double>(beta), static_cast<double>(x));
}

// Shifted Jacobi

XSF_HOST_DEVICE inline double eval_sh_jacobi(double n, double p, double q, double x) {
    return detail::eval_jacobi(n, p - q, q - 1.0, 2.0 * x - 1.0) / binom(2.0 * n + p - 1.0, n);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_sh_jacobi(Int n, double p, double q, double x) {
    return detail::eval_jacobi_l(n, p - q, q - 1.0, 2.0 * x - 1.0) / binom(2.0 * n + p - 1.0, n);
}

XSF_HOST_DEVICE inline float eval_sh_jacobi(float n, float p, float q, float x) {
    return detail::eval_jacobi(
               static_cast<double>(n), static_cast<double>(p) - static_cast<double>(q), static_cast<double>(q) - 1.0,
               2.0 * static_cast<double>(x) - 1.0
           ) /
           binom(2.0 * static_cast<double>(n) + static_cast<double>(p) - 1.0, static_cast<double>(n));
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_sh_jacobi(Int n, float p, float q, float x) {
    return detail::eval_jacobi_l(
               n, static_cast<double>(p) - static_cast<double>(q), static_cast<double>(q) - 1.0,
               2.0 * static_cast<double>(x) - 1.0
           ) /
           binom(2.0 * n + static_cast<double>(p) - 1.0, n);
}

XSF_HOST_DEVICE inline cxx::complex<double> eval_sh_jacobi(double n, double p, double q, cxx::complex<double> x) {
    return detail::eval_jacobi(n, p - q, q - 1.0, 2.0 * x - 1.0) / binom(2.0 * n + p - 1.0, n);
}

XSF_HOST_DEVICE inline cxx::complex<float> eval_sh_jacobi(float n, float p, float q, cxx::complex<float> x) {
    return static_cast<cxx::complex<float>>(
        detail::eval_jacobi(
            static_cast<double>(n), static_cast<double>(p) - static_cast<double>(q), static_cast<double>(q) - 1.0,
            2.0 * static_cast<cxx::complex<double>>(x) - 1.0
        ) /
        binom(2.0 * static_cast<double>(n) + static_cast<double>(p) - 1.0, static_cast<double>(n))
    );
}

// Hermite (probabilist's)

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_hermitenorm(Int n, double x) {
    return detail::eval_hermitenorm(n, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_hermitenorm(Int n, float x) {
    return detail::eval_hermitenorm(n, static_cast<double>(x));
}

// Hermite (physicist's)

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_hermite(Int n, double x) {
    return detail::eval_hermite(n, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_hermite(Int n, float x) {
    return detail::eval_hermite(n, static_cast<double>(x));
}

// Generalized Laguerre. Floating-degree and complex overloads are in cpu/orthogonal_eval.h.

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_genlaguerre(Int n, double alpha, double x) {
    return detail::eval_genlaguerre_l(n, alpha, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_genlaguerre(Int n, float alpha, float x) {
    return detail::eval_genlaguerre_l(n, static_cast<double>(alpha), static_cast<double>(x));
}

// Laguerre

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_laguerre(Int n, double x) {
    return detail::eval_genlaguerre_l(n, 0.0, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_laguerre(Int n, float x) {
    return detail::eval_genlaguerre_l(n, 0.0, static_cast<double>(x));
}

// Gegenbauer (ultraspherical)

XSF_HOST_DEVICE inline double eval_gegenbauer(double n, double alpha, double x) {
    return detail::eval_gegenbauer(n, alpha, x);
}

XSF_HOST_DEVICE inline float eval_gegenbauer(float n, float alpha, float x) {
    return detail::eval_gegenbauer(static_cast<double>(n), static_cast<double>(alpha), static_cast<double>(x));
}

XSF_HOST_DEVICE inline cxx::complex<double> eval_gegenbauer(double n, double alpha, cxx::complex<double> x) {
    return detail::eval_gegenbauer(n, alpha, x);
}

XSF_HOST_DEVICE inline cxx::complex<float> eval_gegenbauer(float n, float alpha, cxx::complex<float> x) {
    return static_cast<cxx::complex<float>>(detail::eval_gegenbauer(
        static_cast<double>(n), static_cast<double>(alpha), static_cast<cxx::complex<double>>(x)
    ));
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_gegenbauer(Int n, double alpha, double x) {
    return detail::eval_gegenbauer_l(n, alpha, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_gegenbauer(Int n, float alpha, float x) {
    return detail::eval_gegenbauer_l(n, static_cast<double>(alpha), static_cast<double>(x));
}

// Legendre

XSF_HOST_DEVICE inline double eval_legendre(double n, double x) { return detail::eval_legendre(n, x); }

XSF_HOST_DEVICE inline float eval_legendre(float n, float x) {
    return detail::eval_legendre(static_cast<double>(n), static_cast<double>(x));
}

XSF_HOST_DEVICE inline cxx::complex<double> eval_legendre(double n, cxx::complex<double> x) {
    return detail::eval_legendre(n, x);
}

XSF_HOST_DEVICE inline cxx::complex<float> eval_legendre(float n, cxx::complex<float> x) {
    return static_cast<cxx::complex<float>>(
        detail::eval_legendre(static_cast<double>(n), static_cast<cxx::complex<double>>(x))
    );
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_legendre(Int n, double x) {
    return detail::eval_legendre_l(n, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_legendre(Int n, float x) {
    return detail::eval_legendre_l(n, static_cast<double>(x));
}

// Shifted Legendre

XSF_HOST_DEVICE inline double eval_sh_legendre(double n, double x) { return detail::eval_legendre(n, 2.0 * x - 1.0); }

XSF_HOST_DEVICE inline float eval_sh_legendre(float n, float x) {
    return detail::eval_legendre(static_cast<double>(n), 2.0 * static_cast<double>(x) - 1.0);
}

XSF_HOST_DEVICE inline cxx::complex<double> eval_sh_legendre(double n, cxx::complex<double> x) {
    return detail::eval_legendre(n, 2.0 * x - 1.0);
}

XSF_HOST_DEVICE inline cxx::complex<float> eval_sh_legendre(float n, cxx::complex<float> x) {
    return static_cast<cxx::complex<float>>(
        detail::eval_legendre(static_cast<double>(n), 2.0 * static_cast<cxx::complex<double>>(x) - 1.0)
    );
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_sh_legendre(Int n, double x) {
    return detail::eval_legendre_l(n, 2.0 * x - 1.0);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_sh_legendre(Int n, float x) {
    return detail::eval_legendre_l(n, 2.0 * static_cast<double>(x) - 1.0);
}

// Chebyshev 1st kind (T)

XSF_HOST_DEVICE inline double eval_chebyt(double n, double x) { return detail::eval_chebyt(n, x); }

XSF_HOST_DEVICE inline float eval_chebyt(float n, float x) {
    return detail::eval_chebyt(static_cast<double>(n), static_cast<double>(x));
}

XSF_HOST_DEVICE inline cxx::complex<double> eval_chebyt(double n, cxx::complex<double> x) {
    return detail::eval_chebyt(n, x);
}

XSF_HOST_DEVICE inline cxx::complex<float> eval_chebyt(float n, cxx::complex<float> x) {
    return static_cast<cxx::complex<float>>(
        detail::eval_chebyt(static_cast<double>(n), static_cast<cxx::complex<double>>(x))
    );
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_chebyt(Int n, double x) {
    return detail::eval_chebyt_l(n, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_chebyt(Int n, float x) {
    return detail::eval_chebyt_l(n, static_cast<double>(x));
}

// Chebyshev 2nd kind (U)

XSF_HOST_DEVICE inline double eval_chebyu(double n, double x) { return detail::eval_chebyu(n, x); }

XSF_HOST_DEVICE inline float eval_chebyu(float n, float x) {
    return detail::eval_chebyu(static_cast<double>(n), static_cast<double>(x));
}

XSF_HOST_DEVICE inline cxx::complex<double> eval_chebyu(double n, cxx::complex<double> x) {
    return detail::eval_chebyu(n, x);
}

XSF_HOST_DEVICE inline cxx::complex<float> eval_chebyu(float n, cxx::complex<float> x) {
    return static_cast<cxx::complex<float>>(
        detail::eval_chebyu(static_cast<double>(n), static_cast<cxx::complex<double>>(x))
    );
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_chebyu(Int n, double x) {
    return detail::eval_chebyu_l(n, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_chebyu(Int n, float x) {
    return detail::eval_chebyu_l(n, static_cast<double>(x));
}

// Chebyshev S

XSF_HOST_DEVICE inline double eval_chebys(double n, double x) { return detail::eval_chebys(n, x); }

XSF_HOST_DEVICE inline float eval_chebys(float n, float x) {
    return detail::eval_chebys(static_cast<double>(n), static_cast<double>(x));
}

XSF_HOST_DEVICE inline cxx::complex<double> eval_chebys(double n, cxx::complex<double> x) {
    return detail::eval_chebys(n, x);
}

XSF_HOST_DEVICE inline cxx::complex<float> eval_chebys(float n, cxx::complex<float> x) {
    return static_cast<cxx::complex<float>>(
        detail::eval_chebys(static_cast<double>(n), static_cast<cxx::complex<double>>(x))
    );
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_chebys(Int n, double x) {
    return detail::eval_chebys_l(n, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_chebys(Int n, float x) {
    return detail::eval_chebys_l(n, static_cast<double>(x));
}

// Chebyshev C

XSF_HOST_DEVICE inline double eval_chebyc(double n, double x) { return detail::eval_chebyc(n, x); }

XSF_HOST_DEVICE inline float eval_chebyc(float n, float x) {
    return detail::eval_chebyc(static_cast<double>(n), static_cast<double>(x));
}

XSF_HOST_DEVICE inline cxx::complex<double> eval_chebyc(double n, cxx::complex<double> x) {
    return detail::eval_chebyc(n, x);
}

XSF_HOST_DEVICE inline cxx::complex<float> eval_chebyc(float n, cxx::complex<float> x) {
    return static_cast<cxx::complex<float>>(
        detail::eval_chebyc(static_cast<double>(n), static_cast<cxx::complex<double>>(x))
    );
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_chebyc(Int n, double x) {
    return detail::eval_chebyc_l(n, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_chebyc(Int n, float x) {
    return detail::eval_chebyc_l(n, static_cast<double>(x));
}

// Chebyshev 1st kind shifted

XSF_HOST_DEVICE inline double eval_sh_chebyt(double n, double x) { return detail::eval_sh_chebyt(n, x); }

XSF_HOST_DEVICE inline float eval_sh_chebyt(float n, float x) {
    return detail::eval_sh_chebyt(static_cast<double>(n), static_cast<double>(x));
}

XSF_HOST_DEVICE inline cxx::complex<double> eval_sh_chebyt(double n, cxx::complex<double> x) {
    return detail::eval_sh_chebyt(n, x);
}

XSF_HOST_DEVICE inline cxx::complex<float> eval_sh_chebyt(float n, cxx::complex<float> x) {
    return static_cast<cxx::complex<float>>(
        detail::eval_sh_chebyt(static_cast<double>(n), static_cast<cxx::complex<double>>(x))
    );
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_sh_chebyt(Int n, double x) {
    return detail::eval_sh_chebyt_l(n, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_sh_chebyt(Int n, float x) {
    return detail::eval_sh_chebyt_l(n, static_cast<double>(x));
}

// Chebyshev 2nd kind shifted

XSF_HOST_DEVICE inline double eval_sh_chebyu(double n, double x) { return detail::eval_sh_chebyu(n, x); }

XSF_HOST_DEVICE inline float eval_sh_chebyu(float n, float x) {
    return detail::eval_sh_chebyu(static_cast<double>(n), static_cast<double>(x));
}

XSF_HOST_DEVICE inline cxx::complex<double> eval_sh_chebyu(double n, cxx::complex<double> x) {
    return detail::eval_sh_chebyu(n, x);
}

XSF_HOST_DEVICE inline cxx::complex<float> eval_sh_chebyu(float n, cxx::complex<float> x) {
    return static_cast<cxx::complex<float>>(
        detail::eval_sh_chebyu(static_cast<double>(n), static_cast<cxx::complex<double>>(x))
    );
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline double eval_sh_chebyu(Int n, double x) {
    return detail::eval_sh_chebyu_l(n, x);
}

template <typename Int, cxx::enable_if_t<cxx::is_integral_v<Int>, int> = 0>
XSF_HOST_DEVICE inline float eval_sh_chebyu(Int n, float x) {
    return detail::eval_sh_chebyu_l(n, static_cast<double>(x));
}

} // namespace xsf
