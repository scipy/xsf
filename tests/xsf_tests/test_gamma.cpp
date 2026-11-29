#include "../testing_utils.h"

#include <xsf/gamma.h>

TEST_CASE("gamma complex on the real axis", "[gamma][xsf_tests]") {
    // Regression test: exp(loggamma(z)) lost accuracy and gave a nonzero imaginary part.
    /*
    import mpmath

    mpmath.mp.dps = 50

    for x in [-150.7, -2.5, 150.7]:
        print(repr(x), repr(float(mpmath.gamma(x))))
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<double, double>;
    auto [x, desired] = GENERATE(
        test_case{-150.7, -2.029162431825101e-264}, test_case{-2.5, -0.9453087204829419},
        test_case{150.7, 1.269878477586582e+262}
    );
    const double y = GENERATE(0.0, -0.0);

    const std::complex<double> out = xsf::gamma(std::complex<double>(x, y));
    const double error = xsf::extended_relative_error(out.real(), desired);
    const double rtol = 1e-14;
    CAPTURE(x, y, out, desired, error, rtol);
    REQUIRE(error <= rtol);
    REQUIRE(out.imag() == 0.0);
    REQUIRE(std::signbit(out.imag()) == std::signbit(y));
}
