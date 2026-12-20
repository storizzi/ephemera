/* tools/subset_minor.py: a subset file holds just the chosen bodies, in the
 * order given, with positions bit-identical to the source file's.
 * Usage: test_minor_subset <series data file> <eph-minor.bin> <subset file>
 *        (the subset of 433, 10 and 1221, made by `make test`) */
#include <cstdio>
#include <cstring>

#include "ephemeris/ephemeris.h"

int main(int argc, char** argv) {
    if (argc != 4) {
        std::printf("usage: test_minor_subset SERIES MINOR SUBSET\n");
        return 1;
    }
    const int numbers[3] = {433, 10, 1221};
    const double jds[4] = {2415021.0, 2451545.0, 2461324.25, 2488069.0};
    eph_position full[3][4];
    int fails = 0;
    if (eph_load_file(argv[1]) != 0 || eph_load_file(argv[2]) != 0) {
        std::printf("FAIL: cannot load the source files\n");
        return 1;
    }
    for (int i = 0; i < 3; ++i) {
        char name[16];
        std::snprintf(name, sizeof name, "%d", numbers[i]);
        const int k = eph_minor_find(name);
        for (int j = 0; j < 4; ++j)
            if (k < 0 || eph_position_apparent_tt(EPH_MINOR_BASE + k, jds[j], &full[i][j]) != 0) {
                std::printf("FAIL: %d not in the source\n", numbers[i]);
                return 1;
            }
    }
    eph_unload_data();
    if (eph_load_file(argv[1]) != 0 || eph_load_file(argv[3]) != 0) {
        std::printf("FAIL: cannot load the subset %s\n", argv[3]);
        return 1;
    }
    if (eph_minor_count() != 3) {
        std::printf("FAIL: the subset holds %d bodies, not 3\n", eph_minor_count());
        fails++;
    }
    for (int i = 0; i < 3 && i < eph_minor_count(); ++i) {
        if (eph_minor_number(i) != numbers[i]) {
            std::printf("FAIL: body %d is %d, not %d\n", i, eph_minor_number(i), numbers[i]);
            fails++;
            continue;
        }
        for (int j = 0; j < 4; ++j) {
            eph_position p;
            if (eph_position_apparent_tt(EPH_MINOR_BASE + i, jds[j], &p) != 0 ||
                std::memcmp(&p, &full[i][j], sizeof p) != 0) {
                std::printf("FAIL: %d at %.2f differs from the source\n", numbers[i], jds[j]);
                fails++;
            }
        }
    }
    if (eph_minor_find("Eros") != 0 || eph_minor_find("Vesta") != -1) {
        std::printf("FAIL: names in the subset\n");
        fails++;
    }
    if (fails == 0) std::printf("All minor-planet subset checks passed.\n");
    return fails ? 1 : 0;
}
