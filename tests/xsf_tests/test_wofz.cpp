#include "../testing_utils.h"

#include <xsf/erf.h>

TEST_CASE("wofz near the overflow threshold", "[wofz][xsf_tests]") {
    // Regression test: wofz returned 0 when the denominator of i / (sqrt(pi) z) overflowed.

    /*
    If you want to check the expected values below with mpmath, this is the script:

    import mpmath

    mpmath.mp.dps = 50

    for z in [1e308 + 9e307j, 9e307 + 1e308j]:
        # w(z) = i / (sqrt(pi) z) * (1 + O(1 / z^2)) for large |z|
        w = 1j / (mpmath.sqrt(mpmath.pi) * mpmath.mpc(z))
        print(f"wofz({z!r}) = {complex(w)!r}")
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<std::complex<double>, std::complex<double>>;
    auto [z, desired] = GENERATE(
        test_case{{1e308, 9e307}, {2.805362570126965e-309, 3.117069522363293e-309}},
        test_case{{9e307, 1e308}, {3.117069522363293e-309, 2.805362570126965e-309}}
    );

    const std::complex<double> out = xsf::wofz(z);
    const double error = xsf::extended_relative_error(out, desired);
    const double rtol = 1e-14; // the results are subnormal, with ~49 bits of precision
    CAPTURE(z, out, desired, error, rtol);
    REQUIRE(error <= rtol);
}
