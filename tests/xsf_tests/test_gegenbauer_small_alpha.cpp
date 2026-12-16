#include "../testing_utils.h"

#include <xsf/orthogonal_eval.h>

TEST_CASE("eval_gegenbauer integer n, small alpha and alpha near -1/2", "[eval_gegenbauer][xsf_tests]") {
    // Regression test: the shortcut 2 alpha / n for abs(alpha / n) < 1e-8 lacked a factor
    // 1 + 2 alpha H_{n-1} (first case), and binom(n + 2 alpha - 1, n) lost the digits of a
    // small 2 alpha (second case) or 2 alpha + 1 (third case) in rounding n + 2 alpha - 1.
    // Reference values from mpmath:
    //
    //     from mpmath import mp
    //     mp.dps = 50
    //     for n, a, x in [(500, 4e-6, 0.5), (618, 1.048e-4, -0.1119), (100, -0.4999999, 0.7)]:
    //         print(repr(float(mp.gegenbauer(n, a, x))))
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double, double, double>;
    auto [n, alpha, x, desired] = GENERATE(
        test_case{500.0, 4e-6, 0.5, -8.000170645365467e-09},
        test_case{618.0, 1.048e-4, -0.1119, -3.336347747927062e-07},
        test_case{100.0, -0.4999999, 0.7, 0.00012118792187499076}
    );

    const double out = xsf::eval_gegenbauer(n, alpha, x);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 5e-14;
    CAPTURE(n, alpha, x, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
