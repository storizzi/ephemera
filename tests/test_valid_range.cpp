/* eph_valid_range: each body's span follows the data loaded.
 * Usage: test_valid_range <series data file> <eph-asteroids.bin> <eph-minor.bin> */
#include <cmath>
#include <cstdio>
#include <initializer_list>

#include "ephemeris/ephemeris.h"

static int g_fails = 0;
static void check(bool ok, const char* what) {
    if (!ok) {
        std::printf("FAIL: %s\n", what);
        g_fails++;
    }
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::printf("usage: test_valid_range SERIES ASTEROIDS MINOR\n");
        return 1;
    }
    double a = 0.0, b = 0.0;
    eph_unload_data();
    check(eph_valid_range(EPH_SUN, &a, &b) == -1, "Sun without data");
    check(eph_valid_range(EPH_MEAN_NODE, &a, &b) == 0 && a == -HUGE_VAL && b == HUGE_VAL,
          "mean node: no limit, no data needed");
    check(eph_load_file(argv[1]) == 0, "load series");
    const double y1550 = 2287184.5, y2650 = 2688976.5;
    for (int body : {EPH_SUN, EPH_MOON, EPH_MERCURY, EPH_VENUS, EPH_EARTH, EPH_MARS, EPH_JUPITER,
                     EPH_SATURN, EPH_URANUS, EPH_NEPTUNE, EPH_TRUE_NODE, EPH_OSCU_LILITH, EPH_INTP_LILITH,
                     EPH_CUPIDO, EPH_POSEIDON}) {
        a = b = 0.0;
        if (eph_valid_range(body, &a, &b) != 0 || std::fabs(a - y1550) > 30.0 ||
            std::fabs(b - y2650) > 30.0) {
            std::printf("FAIL: body %d span %.1f .. %.1f\n", body, a, b);
            g_fails++;
        }
    }
    a = b = 0;
    const int rp = eph_valid_range(EPH_PLUTO, &a, &b);
    std::printf("Pluto %.1f .. %.1f\n", a, b);
    check(rp == 0 && std::fabs(a - y1550) < 30 && std::fabs(b - y2650) < 30, "Pluto table");
    check(eph_valid_range(EPH_PLUTO, nullptr, nullptr) == 0, "NULL outputs");
    check(eph_valid_range(EPH_CERES, &a, &b) == -1, "Ceres before its file");
    check(eph_valid_range(-1, &a, &b) == -1 && eph_valid_range(EPH_BODY_COUNT, &a, &b) == -1 &&
              eph_valid_range(EPH_MINOR_BASE, &a, &b) == -1,
          "unknown bodies");
    check(eph_load_file(argv[2]) == 0 && eph_load_file(argv[3]) == 0, "load asteroids, minor");
    for (int body = EPH_CERES; body <= EPH_CHIRON; ++body) {
        eph_position p;
        if (eph_valid_range(body, &a, &b) != 0 || !(b > a) ||
            eph_position_tt(body, a + 1.0, &p) != 0 || eph_position_tt(body, b - 1.0, &p) != 0) {
            std::printf("FAIL: asteroid %d span %.1f .. %.1f\n", body, a, b);
            g_fails++;
        }
    }
    const int eros = EPH_MINOR_BASE + eph_minor_find("Eros");
    eph_position p;
    check(eph_valid_range(eros, &a, &b) == 0 && std::fabs(a - 2415020.5) < 1 &&
              std::fabs(b - 2488070.5) < 1 && eph_position_tt(eros, a, &p) == 0 &&
              eph_position_tt(eros, a - 1, &p) != 0,
          "minor planet span is its file's");
    if (g_fails == 0) std::printf("All valid-range checks passed.\n");
    return g_fails ? 1 : 0;
}
