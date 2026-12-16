#include "../testing_utils.h"

#include <xsf/cpu/struve.h>

TEST_CASE("struve_h and struve_l at x = 0 for negative half-integer orders", "[struve_h][struve_l][xsf_tests]") {
    // H and L of order -n - 1/2 are (-1)^n J and I of order n + 1/2 (DLMF 11.4.3-4), so they vanish at 0.
    SET_FP_FORMAT()
    const double v = GENERATE(-1.5, -2.5);

    const double h = xsf::struve_h(v, 0.0);
    const double l = xsf::struve_l(v, 0.0);
    CAPTURE(v, h, l);
    REQUIRE(h == 0.0);
    REQUIRE(l == 0.0);
}
