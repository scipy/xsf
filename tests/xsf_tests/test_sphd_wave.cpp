#include "../testing_utils.h"

#include <xsf/cpu/sphd_wave.h>

TEST_CASE("prolate_aswfa_nocv, oblate_aswfa_nocv small c", "[prolate_aswfa_nocv][oblate_aswfa_nocv][xsf_tests]") {
    // Regression test: for small c, segv returned a cv that was too inaccurate for sdmn, e.g.
    // prolate_aswfa_nocv(16, 20, 1e-8, 0.3) was 1.3028528234545576e+19, with the wrong sign.

    /*
    Reference values with mpmath: as c -> 0 the angular function tends to the Ferrers
    function P_n^m(x) for even m; at c = 1e-8 the O(c^2) term is below double precision.

    import mpmath as mp
    mp.mp.dps = 50
    for m, n in [(2, 5), (16, 20)]:
        print(repr(float(mp.legenp(n, m, 0.3))))
    */
    SET_FP_FORMAT()
    using test_case = std::tuple<bool, double, double, double>;
    auto [prolate, m, n, desired] = GENERATE(
        test_case{true, 2, 5, -10.462725}, test_case{true, 16, 20, -2.298102095291492e+19},
        test_case{false, 2, 5, -10.462725}
    );

    const double c = 1e-8, x = 0.3;
    double s1f, s1d;
    if (prolate) {
        xsf::prolate_aswfa_nocv(m, n, c, x, s1f, s1d);
    } else {
        xsf::oblate_aswfa_nocv(m, n, c, x, s1f, s1d);
    }
    const double error = xsf::extended_relative_error(s1f, desired);
    const double rtol = 1e-13;
    CAPTURE(prolate, m, n, c, x, s1f, desired, error, rtol);
    REQUIRE(error <= rtol);
}
