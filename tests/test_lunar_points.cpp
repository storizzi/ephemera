/* Lunar nodes and apogee (Lilith) against tests/lunar_points_ref.h.
 * Usage: test_lunar_points <series data file> */
#include <cmath>
#include <cstdio>
#include <string>

#include "ephemeris/ephemeris.h"
#include "load_data.h"
#include "lunar_points_ref.h"

static const double R2D = 180.0 / 3.14159265358979323846;

static double wrap180(double d) {
    d = std::fmod(d + 180.0, 360.0);
    return (d < 0.0 ? d + 360.0 : d) - 180.0;
}

/* The Moon's distance rate (AU/day), geometric, TT. */
static double moon_rate(double t) {
    eph_position m;
    eph_position_tt(EPH_MOON, t, &m);
    return m.distance_speed;
}

/* The interpolated apogee (EPH_INTP_LILITH) is defined by the Moon's actual
 * apogees: found here independently (the distance's maximum, by a scan of
 * the distance itself and bisection of its rate), it must pass through the
 * Moon there; it must be continuous, its speeds must match its motion, it
 * must keep near the mean apogee, and its apparent position must add
 * nutation. */
static int check_interpolated_lilith() {
    int fails = 0;
    eph_position p, q, m;
    double worst_pass = 0.0, worst_lat = 0.0, worst_mean = 0.0, worst_speed = 0.0;
    double worst_jump = 0.0;
    int passages = 0;
    const double step_days = 0.25;
    for (double start = 2287184.5; start < 2688976.5 - 40.0; start += 27.55 * 37) {
        /* The first distance maximum after start. */
        double best = 0.0, prev = -1.0, prev2 = -1.0;
        for (double t = start; t < start + 30.0; t += step_days) {
            eph_position_tt(EPH_MOON, t, &m);
            if (prev2 >= 0.0 && prev > prev2 && prev >= m.distance) {
                best = t - step_days;
                break;
            }
            prev2 = prev;
            prev = m.distance;
        }
        double a = best - step_days, b = best + step_days;
        for (int i = 0; i < 60; ++i) {
            const double c = 0.5 * (a + b);
            (moon_rate(c) > 0.0 ? a : b) = c;
        }
        const double t = 0.5 * (a + b);
        eph_position_tt(EPH_MOON, t, &m);
        eph_position_tt(EPH_INTP_LILITH, t, &p);
        worst_pass = std::fmax(worst_pass,
                               std::fabs(wrap180((p.longitude - m.longitude) * R2D)) * 3600.0);
        worst_lat = std::fmax(worst_lat, std::fabs(p.latitude - m.latitude) * R2D * 3600.0);
        /* Continuous across the passage, where the polynomial changes. */
        eph_position_tt(EPH_INTP_LILITH, t - 1e-6, &p);
        eph_position_tt(EPH_INTP_LILITH, t + 1e-6, &q);
        worst_jump = std::fmax(worst_jump,
                               std::fabs(wrap180((q.longitude - p.longitude) * R2D)) * 3600.0);
        ++passages;
    }
    for (double t = 2287184.5 + 3.3; t < 2688976.5; t += 61.7) {
        eph_position mean, a, b;
        eph_position_tt(EPH_INTP_LILITH, t, &p);
        eph_position_tt(EPH_MEAN_LILITH, t, &mean);
        worst_mean = std::fmax(worst_mean, std::fabs(wrap180((p.longitude - mean.longitude) * R2D)));
        eph_position_tt(EPH_INTP_LILITH, t - 0.05, &a);
        eph_position_tt(EPH_INTP_LILITH, t + 0.05, &b);
        const double fd = wrap180((b.longitude - a.longitude) * R2D) / 0.1;
        worst_speed = std::fmax(worst_speed, std::fabs(p.longitude_speed * R2D - fd) * 3600.0);
        eph_position_apparent_tt(EPH_INTP_LILITH, t, &q);
        double dpsi, deps;
        eph_nutation(t, &dpsi, &deps);
        if (std::fabs(wrap180((q.longitude - p.longitude - dpsi) * R2D)) * 3600.0 > 1e-6) {
            std::printf("FAIL: interpolated Lilith apparent - geometric != nutation\n");
            fails++;
            break;
        }
    }
    std::printf("Interpolated Lilith (1550-2650): at %d independently found apogees "
                "%.4f\" from the Moon (latitude %.4f\"), jump %.4f\", speed %.2f\"/day, "
                "within %.2f deg of the mean\n",
                passages, worst_pass, worst_lat, worst_jump, worst_speed, worst_mean);
    if (worst_pass > 0.01 || worst_lat > 0.01) {
        std::printf("FAIL: interpolated Lilith misses the Moon's apogees\n");
        fails++;
    }
    if (worst_jump > 0.01) {
        std::printf("FAIL: interpolated Lilith jumps at a passage\n");
        fails++;
    }
    if (worst_speed > 10.0) {
        std::printf("FAIL: interpolated Lilith speed off its motion\n");
        fails++;
    }
    if (worst_mean > 6.5) {
        std::printf("FAIL: interpolated Lilith strays from the mean apogee\n");
        fails++;
    }
    if (std::string(eph_body_name(EPH_INTP_LILITH)) != "Intp. Lilith") {
        std::printf("FAIL: interpolated Lilith name\n");
        fails++;
    }
    double when = 0.0;
    eph_position_apparent_tt(EPH_INTP_LILITH, 2461000.5, &p);
    const double target = std::fmod(p.longitude + 0.05, 2 * 3.14159265358979323846);
    if (eph_longitude_crossing(EPH_INTP_LILITH, target, 2461000.5, 1, 60.0, &when) != 0 ||
        when <= 2461000.5 ||
        (eph_position_apparent_tt(EPH_INTP_LILITH, when, &q),
         std::fabs(wrap180((q.longitude - target) * R2D)) * 3600.0 > 0.01)) {
        std::printf("FAIL: interpolated Lilith longitude crossing\n");
        fails++;
    }
    const eph_observer obs = {0.1, 0.9, 100.0};
    eph_position_apparent_tt(EPH_INTP_LILITH, 2451545.0, &p);
    if (eph_position_topocentric_tt(EPH_INTP_LILITH, 2451545.0, 2451545.0, &obs, &q) != 0 ||
        q.longitude != p.longitude || q.distance != 0.0) {
        std::printf("FAIL: interpolated Lilith topocentric is not geocentric\n");
        fails++;
    }
    return fails;
}

int main(int argc, char** argv) {
    int fails = 0;
    eph_position p;

    /* The mean points need no data file (a build with embedded data has
     * loaded it already). */
    eph_unload_data();
    if (eph_position_apparent_tt(EPH_MEAN_NODE, 2451545.0, &p) != 0 ||
        eph_position_apparent_tt(EPH_MEAN_LILITH, 2451545.0, &p) != 0) {
        std::printf("FAIL: mean points without data\n");
        fails++;
    }
    if (eph_position_apparent_tt(EPH_TRUE_NODE, 2451545.0, &p) == 0) {
        std::printf("FAIL: true node without the Moon's data\n");
        fails++;
    }
    if (eph_position_apparent_tt(EPH_INTP_LILITH, 2451545.0, &p) == 0) {
        std::printf("FAIL: interpolated Lilith without the Moon's data\n");
        fails++;
    }
    if (!load_data_args(argc, argv)) return 1;

    /* Limits (arcsec): the mean points against the ELP2000-82B mean
     * arguments with IAU 2006 precession (ours are Meeus' polynomials,
     * 0.12" / 0.54" apart over 1850-2140); the osculating ones against
     * DE440, where the node magnifies the Moon's latitude error ~11x and
     * the apogee its velocity error ~20x. */
    struct {
        eph_body body;
        const char* name;
        double limit;
    } points[] = {{EPH_MEAN_NODE, "mean node", 0.25},
                  {EPH_TRUE_NODE, "true node", 1.5},
                  {EPH_MEAN_LILITH, "mean Lilith", 1.0},
                  {EPH_OSCU_LILITH, "osc. Lilith", 5.0}};
    for (const auto& pt : points) {
        double worst = 0.0;
        for (const LunarRef& r : kLunarRef) {
            if (eph_position_apparent_tt(pt.body, r.jd_tt, &p) != 0) {
                std::printf("FAIL: %s at %.1f\n", pt.name, r.jd_tt);
                return 1;
            }
            double lon = r.mean_node, lat = 0.0;
            if (pt.body == EPH_TRUE_NODE) lon = r.true_node;
            if (pt.body == EPH_MEAN_LILITH) lon = r.mean_apogee_lon, lat = r.mean_apogee_lat;
            if (pt.body == EPH_OSCU_LILITH) lon = r.oscu_apogee_lon, lat = r.oscu_apogee_lat;
            const double e = std::fmax(
                std::fabs(wrap180(p.longitude * R2D - lon)) *
                    std::cos(lat / R2D),
                std::fabs(p.latitude * R2D - lat)) * 3600.0;
            worst = std::fmax(worst, e);
        }
        std::printf("%-12s max %.3f\"\n", pt.name, worst);
        if (worst > pt.limit) {
            std::printf("FAIL: %s exceeds %.1f\"\n", pt.name, pt.limit);
            fails++;
        }
    }

    /* Speeds against central differences of the positions (+-0.01 day:
     * the osculating apogee swings fast, and a double Julian date resolves
     * ~5e-10 day, which jitters it by ~0.005"). */
    for (const auto& pt : points) {
        double worst = 0.0;
        for (const LunarRef& r : kLunarRef) {
            eph_position a, b;
            eph_position_apparent_tt(pt.body, r.jd_tt, &p);
            eph_position_apparent_tt(pt.body, r.jd_tt - 0.01, &a);
            eph_position_apparent_tt(pt.body, r.jd_tt + 0.01, &b);
            const double fd = wrap180((b.longitude - a.longitude) * R2D) / 0.02;
            const double err = std::fabs(p.longitude_speed * R2D - fd) * 3600.0;
            worst = std::fmax(worst, err / (1.0 + 0.002 * std::fabs(fd) * 3600.0));
        }
        if (worst > 1.0) {
            std::printf("FAIL: %s speed off by %.3f (1\"/day + 0.2%%)\n", pt.name,
                        worst);
            fails++;
        }
    }

    fails += check_interpolated_lilith();

    if (fails == 0) std::printf("\nAll lunar point checks passed.\n");
    return fails == 0 ? 0 : 1;
}
