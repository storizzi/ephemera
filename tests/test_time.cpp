/* Time helpers and utilities.  Usage: test_time <series data file> */
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <string>

#include "ephemeris/ephemeris.h"
#include "load_data.h"

static const double D2R = 3.14159265358979323846 / 180.0;
static int g_fails = 0;

static void check(bool ok, const char* what) {
    if (!ok) {
        std::printf("FAIL: %s\n", what);
        g_fails++;
    }
}

int main(int argc, char** argv) {
    if (!load_data_args(argc, argv)) return 1;

    /* Cold-start cache check at jd = -1.0 (must not collide with a sentinel)
     * and far-epoch finiteness beyond the fast range-reduction guard. */
    {
        double dpsi1 = 0.0, deps1 = 0.0, dpsi2 = 0.0, deps2 = 0.0;
        eph_nutation(-1.0, &dpsi1, &deps1);
        eph_nutation(2451545.0, &dpsi2, &deps2);
        eph_nutation(-1.0, &dpsi2, &deps2);
        check((dpsi1 != 0.0 || deps1 != 0.0) && dpsi1 == dpsi2 && deps1 == deps2,
              "nutation cache cold-start at jd = -1");

        eph_position p1, p2, p3;
        check(eph_position_apparent_tt(EPH_MOON, -1.0, &p1) == 0 &&
                  eph_position_apparent_tt(EPH_MOON, 2451545.0, &p2) == 0 &&
                  eph_position_apparent_tt(EPH_MOON, -1.0, &p3) == 0 &&
                  std::isfinite(p1.longitude) && std::isfinite(p1.longitude_speed) &&
                  p1.longitude == p3.longitude && p1.latitude == p3.latitude &&
                  p1.longitude_speed == p3.longitude_speed,
              "frame cache cold-start at jd = -1");

        const double jd_far = 2451545.0 + 30.0 * 365250.0;
        check(eph_position_apparent_tt(EPH_MERCURY, jd_far, &p1) == 0 &&
                  std::isfinite(p1.longitude) && std::isfinite(p1.longitude_speed) &&
                  eph_position_apparent_tt(EPH_MOON, jd_far, &p2) == 0 &&
                  std::isfinite(p2.longitude) && std::isfinite(p2.longitude_speed),
              "far-epoch VSOP87D and ELP evaluation");
    }

    double tt, ut, tt2;

    /* UTC: TT = UTC + 37 s + 32.184 s since 2017; a leap second at the
     * end of 2016 makes 23:59:60 and 00:00:00 one second apart. */
    check(eph_utc_to_jd(2020, 6, 1, 12, 0, 0.0, &tt, &ut) == 0 &&
              std::fabs((tt - eph_julian_date(2020, 6, 1.5)) * 86400.0 - 69.184) < 1e-4,
          "TT - UTC in 2020");
    eph_utc_to_jd(2016, 12, 31, 23, 59, 60.0, &tt, nullptr);
    eph_utc_to_jd(2017, 1, 1, 0, 0, 0.0, &tt2, nullptr);
    check(std::fabs((tt2 - tt) * 86400.0 - 1.0) < 1e-4, "leap second 2016-12-31");
    check(eph_utc_to_jd(2021, 4, 31, 0, 0, 0.0, &tt, &ut) == -1, "31 April rejected");
    check(eph_utc_to_jd(2021, 13, 1, 0, 0, 0.0, &tt, &ut) == -1, "month 13 rejected");

    /* Equation of time (days) vs JPL DE440 with Skyfield: GAST - apparent
     * RA of the Sun + 12 h - UT of day (tools/make_search_reference.py). */
    const struct {
        double jd, e;
    } eot[] = {
        {2448908.50, 0.009518437102},
        {2451545.00, -0.002281424812},
        {2460400.25, -0.002929056532},
    };
    for (const auto& r : eot) {
        double e;
        check(eph_equation_of_time(r.jd, &e) == 0 && std::fabs(e - r.e) * 86400.0 < 0.002,
              "equation of time");
    }

    /* Sidereal time at J2000 UT (ERFA gst06a: 280.457072 deg). */
    check(std::fabs(eph_sidereal_time(2451545.0) / D2R - 280.457072) < 1e-6,
          "sidereal time at J2000");

    /* Utilities. */
    int sign, deg, min;
    double sec;
    eph_split_longitude((359.0 + 59.0 / 60 + 59.99999 / 3600) * D2R, &sign, &deg,
                        &min, &sec);
    check(sign == 11 && deg == 29 && min == 59 && std::fabs(sec - 59.99999) < 1e-5,
          "split longitude");
    eph_split_longitude((359.0 + 59.0 / 60 + 59.9999999 / 3600) * D2R, &sign, &deg,
                        &min, &sec);
    check(sign == 0 && deg == 0 && min == 0 && sec == 0.0,
          "split rounds 59.9999999\" up to 0 Aries");
    eph_split_longitude(45.5 * D2R, &sign, &deg, &min, &sec);
    check(sign == 1 && deg == 15 && min == 30 && std::fabs(sec) < 1e-6,
          "split 45.5 deg");
    check(std::fabs(eph_midpoint(350 * D2R, 20 * D2R) / D2R - 5.0) < 1e-9 &&
              std::fabs(eph_midpoint(20 * D2R, 350 * D2R) / D2R - 5.0) < 1e-9,
          "midpoint across 0 Aries");

    /* Non-finite input: NaN out, never a crash.  A NaN year used to index
     * the Delta-T table far out of range (segfault in 0.6.1 and earlier). */
    const double nan = std::nan("");
    check(std::isnan(eph_delta_t(nan)), "Delta-T of NaN is NaN");
    check(std::isnan(eph_ut_to_tt(nan)) && std::isnan(eph_tt_to_ut(nan)),
          "UT/TT conversion of NaN is NaN");
    /* Delta-T is taken at the date itself (1.0: no year argument). */
    check(std::fabs((eph_ut_to_tt(2451545.0) - 2451545.0) * 86400.0 - eph_delta_t(2000.0)) < 1e-3 &&
              std::fabs(eph_tt_to_ut(eph_ut_to_tt(2460000.5)) - 2460000.5) * 86400.0 < 1e-3,
          "UT/TT conversion uses Delta-T at the date");
    check(std::isfinite(eph_delta_t(INFINITY)) || std::isinf(eph_delta_t(INFINITY)),
          "Delta-T of infinity does not crash");
    {
        eph_position p;
        eph_position_apparent_ut(EPH_SUN, nan, &p);
        eph_position_topocentric_ut(EPH_MOON, nan, nullptr, &p);
        int y = -1, m = -1;
        double d = 0.0;
        eph_calendar_date(nan, &y, &m, &d);
        check(y == 0 && m == 0 && std::isnan(d), "calendar date of NaN");
        eph_calendar_date(1e300, &y, &m, &d);
        check(y == 0 && m == 0 && std::isnan(d), "calendar date of a huge jd");
        eph_calendar_date(2451545.0, nullptr, &m, nullptr);
        eph_calendar_date(nan, nullptr, nullptr, nullptr);
        check(m == 1, "calendar date with NULL outputs");
        eph_split_longitude(nan, &sign, &deg, &min, &sec);
        check(sign == 0 && deg == 0 && min == 0 && std::isnan(sec), "split longitude of NaN");
    }

    /* Version (1.0): the linked library matches this header. */
    check(std::string(eph_version()) == EPH_VERSION_STRING &&
              eph_version_number() == EPH_VERSION_NUMBER && EPH_VERSION_NUMBER >= 10000,
          "version");

    /* Calendars: the proleptic Gregorian and Julian calendars at every
     * date, and the standard one (eph_julian_date) they meet. */
    {
        const int G = EPH_CALENDAR_GREGORIAN, J = EPH_CALENDAR_JULIAN, S = EPH_CALENDAR_STANDARD;
        check(eph_julian_date_calendar(-4712, 1, 1.5, J) == 0.0, "JD 0 is Julian -4712-01-01.5");
        check(eph_julian_date_calendar(333, 1, 27.5, J) == 1842713.0, "Meeus 7.b (Julian 333)");
        check(eph_julian_date_calendar(2000, 1, 1.5, G) == 2451545.0, "J2000 Gregorian");
        check(eph_julian_date_calendar(1582, 10, 4, J) + 1 == eph_julian_date_calendar(1582, 10, 15, G),
              "the Gregorian reform");
        /* Britain 1752, Russia 1918: the same day in both calendars. */
        check(eph_julian_date_calendar(1752, 9, 2, J) + 1 == eph_julian_date_calendar(1752, 9, 14, G),
              "Britain 1752");
        check(eph_julian_date_calendar(1917, 10, 25, J) == eph_julian_date_calendar(1917, 11, 7, G),
              "October Revolution");
        check(eph_julian_date_calendar(2026, 13, 1, G) == eph_julian_date_calendar(2027, 1, 1, G) &&
              eph_julian_date_calendar(2026, 0, 1, J) == eph_julian_date_calendar(2025, 12, 1, J) &&
              eph_julian_date_calendar(2026, -23, 1, G) == eph_julian_date_calendar(2024, 1, 1, G),
              "months carry into the year");
        check(std::isnan(eph_julian_date_calendar(2026, 1, 1, 3)) &&
              std::isnan(eph_julian_date_calendar(2026, 1, std::nan(""), G)), "bad calendar or day");
        int y, m;
        double d;
        eph_calendar_date_calendar(2451545.0, 7, &y, &m, &d);
        check(y == 0 && m == 0 && std::isnan(d), "unknown calendar date");
        eph_calendar_date_calendar(1e12, G, &y, &m, &d);
        check(y == 0 && m == 0 && std::isnan(d), "out-of-range calendar date");
        eph_calendar_date_calendar(2451545.0, G, nullptr, nullptr, nullptr);
        /* Leap days: 1900 is leap only in the Julian calendar, 2000 in both. */
        eph_calendar_date_calendar(eph_julian_date_calendar(1900, 2, 29, J), J, &y, &m, &d);
        check(y == 1900 && m == 2 && d == 29.0, "Julian 1900-02-29");
        eph_calendar_date_calendar(eph_julian_date_calendar(1900, 2, 29, G), G, &y, &m, &d);
        check(y == 1900 && m == 3 && d == 1.0, "no Gregorian 1900-02-29");
        /* Round trips, and agreement with the standard calendar on its own
         * side of the reform, over JD -10,000,000 .. 20,000,000. */
        int bad = 0, agree_bad = 0;
        for (double jd = -1e7 + 0.25; jd < 2e7; jd += 997.13) {
            for (int c : {G, J}) {
                eph_calendar_date_calendar(jd, c, &y, &m, &d);
                if (std::fabs(eph_julian_date_calendar(y, m, d, c) - jd) > 1e-6 || m < 1 || m > 12 ||
                    d < 1.0 || d >= 32.0)
                    ++bad;
            }
            if (jd > 0.0) {
                const int c = jd >= 2299160.5 ? G : J;
                int y2, m2;
                double d2;
                eph_calendar_date_calendar(jd, c, &y, &m, &d);
                eph_calendar_date_calendar(jd, S, &y2, &m2, &d2);
                if (y != y2 || m != m2 || std::fabs(d - d2) > 1e-6 ||
                    std::fabs(eph_julian_date_calendar(y, m, d, S) - jd) > 1e-6)
                    ++agree_bad;
            }
        }
        check(bad == 0, "calendar round trips");
        check(agree_bad == 0, "the standard calendar on either side of the reform");
    }

    if (g_fails == 0) std::printf("All time checks passed.\n");
    return g_fails == 0 ? 0 : 1;
}
