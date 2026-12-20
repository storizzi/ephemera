/* Sanity checks for ayanamsa, Ascendant/Midheaven and houses. */
#include <cmath>
#include <cstdio>
#include <initializer_list>

#include "ephemeris/ephemeris.h"
#include "houses_ref.h"
#include "lahiri_ref.h"

static const double R2D = 180.0 / 3.14159265358979323846;
static const double D2R = 3.14159265358979323846 / 180.0;
static const double PI = 3.14159265358979323846;

/* Angle difference in degrees, wrapped to [-180, 180). */
static double wrap180(double d) {
    d = std::fmod(d + 180.0, 360.0);
    return (d < 0.0 ? d + 360.0 : d) - 180.0;
}

int main() {
    int fails = 0;
    const double jd = 2451545.0; /* 2000-01-01 12h UT */

    /* Table ayanamsas: each moves with the IAU 2006 general precession in
     * longitude (ERFA p06e) from its J2000 value, 1700-2400. */
    double worst_ayan = 0.0;
    const int ntable = EPH_AYANAMSA_TRUE_CITRA; /* star-based: test_stars */
    for (int m = 0; m < ntable; ++m) {
        const double a0 = eph_ayanamsa((eph_ayanamsa_system)m, 2451545.0) * R2D;
        for (int k = 0; k < 5; ++k) {
            const double d = std::fabs(
                eph_ayanamsa((eph_ayanamsa_system)m, kAyanamsaDates[k]) * R2D - a0 -
                kPrecession[k]) * 3600.0;
            worst_ayan = std::fmax(worst_ayan, d);
            if (d > 1e-4) {
                std::printf("FAIL: ayanamsa %s precession off by %.6f\"\n",
                            eph_ayanamsa_name((eph_ayanamsa_system)m), d);
                fails++;
            }
        }
    }
    std::printf("Ayanamsas      max %.6f\" vs IAU 2006 precession (%d systems)\n",
                worst_ayan, ntable);

    /* Definitions: J2000, J1900 (JD 2415020.0) and B1950 (JD 2433282.4235)
     * are zero at their epochs.  Lahiri: the Indian Astronomical Ephemeris
     * defines the mean ayanamsa as 23 deg 51' 25.53" at J2000.0 plus the
     * general precession (checked tightly below); the Calendar Reform
     * Committee's original 23 deg 15' 00.658" on 1956-03-21 0h (including
     * nutation) is 0.14" from it with IAU 2006 precession.
     * Fagan/Bradley's SVP at B1950.0 is 335 deg 57' 28.64" (ayanamsa
     * 24 deg 02' 31.36"); our value, the one in common use, is 0.41" from
     * that literal definition carried by IAU 2006 precession. */
    struct {
        eph_ayanamsa_system system;
        double jd, value, nutation, limit; /* degrees; limit in arcseconds */
    } anchors[] = {
        {EPH_AYANAMSA_J2000, 2451545.0, 0.0, 0.0, 1e-6},
        {EPH_AYANAMSA_LAHIRI, 2451545.0, 23.0 + 51.0 / 60 + 25.53 / 3600, 0.0, 0.005},
        {EPH_AYANAMSA_J1900, 2415020.0, 0.0, 0.0, 1e-3},
        {EPH_AYANAMSA_B1950, 2433282.4235, 0.0, 0.0, 1e-3},
        {EPH_AYANAMSA_LAHIRI, 2435553.5, 23.0 + 15.0 / 60 + 0.658 / 3600, kNutation1956,
         0.5},
        {EPH_AYANAMSA_FAGAN_BRADLEY, 2433282.4235, 24.0 + 2.0 / 60 + 31.36 / 3600, 0.0,
         0.5},
    };
    for (const auto& a : anchors) {
        const double d =
            (eph_ayanamsa(a.system, a.jd) * R2D + a.nutation - a.value) * 3600.0;
        std::printf("  %-14s %+.4f\" at its defining epoch\n", eph_ayanamsa_name(a.system),
                    d);
        if (std::fabs(d) > a.limit) {
            std::printf("FAIL: %s definition\n", eph_ayanamsa_name(a.system));
            fails++;
        }
    }
    /* Lahiri against the official tables of the Indian Astronomical
     * Ephemeris (true ayanamsa every three days, 0.1" rounding;
     * tests/lahiri_ref.h).  The 2026 edition uses IAU 2006 precession like
     * us; the 2019 edition still used the IAU 1976 rate, 0.30"/century
     * faster, which puts it 0.06" above ours in 2019. */
    {
        double worst[2] = {0.0, 0.0};
        for (const LahiriRef& r : kLahiriRef) {
            const int edition = r.jd_ut > 2460000.0; /* 0: 2019, 1: 2026 */
            const double tt = eph_ut_to_tt(r.jd_ut);
            double dpsi, deps;
            eph_nutation(tt, &dpsi, &deps);
            const double d = std::fabs(
                (eph_ayanamsa(EPH_AYANAMSA_LAHIRI, tt) + dpsi) * R2D * 3600.0 - r.arcsec);
            worst[edition] = std::fmax(worst[edition], d);
        }
        std::printf("  Lahiri         max %.3f\" vs IAE 2026, %.3f\" vs IAE 2019\n",
                    worst[1], worst[0]);
        if (worst[1] > 0.06 || worst[0] > 0.13) {
            std::printf("FAIL: Lahiri vs the Indian Astronomical Ephemeris\n");
            fails++;
        }
    }
    if (std::fabs(eph_ayanamsa_lahiri(jd) - eph_ayanamsa(EPH_AYANAMSA_LAHIRI, jd)) > 0 ||
        !std::isnan(eph_ayanamsa((eph_ayanamsa_system)99, jd)) ||
        eph_ayanamsa_name((eph_ayanamsa_system)99) != nullptr ||
        std::fabs(eph_ayanamsa_custom(2451545.0, 0.4, 2451545.0) - 0.4) > 1e-15 ||
        std::fabs(eph_ayanamsa_custom(2415020.0, 0.0, 2451545.0) -
                  eph_ayanamsa(EPH_AYANAMSA_J1900, 2451545.0)) > 1e-8) {
        std::printf("FAIL: ayanamsa API\n");
        fails++;
    }

    /* eph_asc_mc against the reference angles. */
    for (const AngleRef& r : kAngleRef) {
        eph_observer ob = {r.lon * D2R, r.lat * D2R, 0.0};
        double asc, mc;
        eph_asc_mc(r.jd_ut, &ob, &asc, &mc);
        const double da = std::fabs(wrap180(asc * R2D - r.value[0])) * 3600.0;
        const double dm = std::fabs(wrap180(mc * R2D - r.value[1])) * 3600.0;
        if (da > 0.02 || dm > 0.02) {
            std::printf("FAIL: asc/mc off by %.4f\"/%.4f\" (jd %.2f)\n", da, dm, r.jd_ut);
            fails++;
        }
    }

    /* All systems vs the reference (tools/make_houses_reference.py, an
     * independent implementation): 1900-2030, |latitude| <= 65 degrees and
     * polar cases for the systems defined there. */
    double worst[14] = {0};
    for (const HouseRef& r : kHouseRef) {
        eph_observer ob = {r.lon * D2R, r.lat * D2R, 0.0};
        double c[12];
        if (eph_houses(r.jd_ut, &ob, (eph_house_system)r.system, c) != 0) {
            std::printf("FAIL: system %d undefined at latitude %.2f\n",
                        r.system, r.lat);
            fails++;
            continue;
        }
        for (int i = 0; i < 12; ++i)
            worst[r.system] = std::fmax(
                worst[r.system],
                std::fabs(wrap180(c[i] * R2D - r.cusp[i])) * 3600.0);
    }
    static const char* kNames[14] = {
        "Whole Sign", "Equal",    "Porphyry",    "Placidus",   "Koch",
        "Regiomontanus", "Campanus", "Alcabitius", "Topocentric", "Vehlow",
        "Equal (MC)", "Equal (Aries)", "Meridian", "Morinus"};
    for (int s = 1; s < 14; ++s) {
        std::printf("%-14s max %.4f\"\n", kNames[s], worst[s]);
        if (worst[s] > 0.02) {
            std::printf("FAIL: %s\n", kNames[s]);
            fails++;
        }
    }

    /* Angles and sensitive points vs the reference. */
    double worst_angle = 0.0;
    for (const AngleRef& r : kAngleRef) {
        eph_observer ob = {r.lon * D2R, r.lat * D2R, 0.0};
        eph_angles a;
        eph_house_angles(r.jd_ut, &ob, &a);
        const double v[8] = {a.ascendant, a.mc, a.armc, a.vertex,
                             a.equatorial_ascendant, a.co_ascendant_koch,
                             a.co_ascendant_munkasey, a.polar_ascendant};
        for (int i = 0; i < 8; ++i)
            worst_angle = std::fmax(
                worst_angle, std::fabs(wrap180(v[i] * R2D - r.value[i])) * 3600.0);
    }
    std::printf("Angles         max %.4f\"\n", worst_angle);
    if (worst_angle > 0.02) {
        std::printf("FAIL: angles\n");
        fails++;
    }

    /* Placidus and Koch are undefined inside the polar circles: Porphyry
     * cusps and return code 1. */
    {
        eph_observer ob = {0.0, 70.0 * D2R, 0.0};
        double c[12], p[12];
        eph_houses(jd, &ob, EPH_HOUSES_PORPHYRY, p);
        for (eph_house_system s : {EPH_HOUSES_PLACIDUS, EPH_HOUSES_KOCH}) {
            const int rc = eph_houses(jd, &ob, s, c);
            if (rc != 1 || std::fabs(wrap180((c[1] - p[1]) * R2D)) > 1e-9) {
                std::printf("FAIL: polar fallback for system %d (rc %d)\n", s, rc);
                fails++;
            }
        }
    }

    /* House positions: the start of each house, and halfway in Equal. */
    {
        eph_observer ob = {0.3, 0.8, 0.0};
        double c[12];
        eph_houses(jd, &ob, EPH_HOUSES_PLACIDUS, c);
        for (int i = 0; i < 12; ++i) {
            const double h = eph_house_position(c, c[i] + 1e-9);
            if (std::fabs(h - (i + 1)) > 1e-6) {
                std::printf("FAIL: house position %.6f at cusp %d\n", h, i + 1);
                fails++;
            }
        }
        eph_houses(jd, &ob, EPH_HOUSES_EQUAL, c);
        const double h = eph_house_position(c, c[4] + 15.0 * D2R);
        if (std::fabs(h - 5.5) > 1e-9) {
            std::printf("FAIL: house position %.6f, expected 5.5\n", h);
            fails++;
        }
    }

    /* From the frame: eph_houses_armc and eph_house_angles_armc give what
     * eph_houses and eph_house_angles give for the same RAMC, latitude and
     * obliquity, in every system, at every latitude (the polar fallback
     * included), and refuse what no frame can be. */
    {
        int checked = 0;
        for (double y = -2000.0; y <= 3000.0; y += 371.0) {
            const double t = 2451545.0 + (y - 2000.0) * 365.25 + 0.37;
            for (double lat = -89.0; lat <= 89.0; lat += 7.0) {
                for (double lon = -170.0; lon < 180.0; lon += 53.0) {
                    eph_observer ob = {lon * D2R, lat * D2R, 0.0};
                    const double armc = eph_sidereal_time(t) + ob.longitude;
                    const double eps = eph_true_obliquity(t);
                    for (int s = EPH_HOUSES_WHOLE_SIGN; s <= EPH_HOUSES_HORIZON; ++s) {
                        double a[12], b[12];
                        const int ra = eph_houses(t, &ob, s, a);
                        const int rb = eph_houses_armc(armc, ob.latitude, eps, s, b);
                        bool same = (ra == rb);
                        for (int i = 0; same && i < 12; ++i)
                            same = std::fabs(wrap180((a[i] - b[i]) * R2D)) < 1e-9;
                        if (!same) {
                            std::printf("FAIL: houses_armc system %d at %.1f %.1f %.0f\n",
                                        s, lat, lon, y);
                            fails++;
                        }
                        ++checked;
                    }
                    eph_angles g, h;
                    eph_house_angles(t, &ob, &g);
                    eph_house_angles_armc(armc + 4 * PI, ob.latitude, eps, &h);
                    const double* pg = &g.ascendant;
                    const double* ph = &h.ascendant;
                    for (int i = 0; i < 8; ++i)
                        if (std::fabs(wrap180((pg[i] - ph[i]) * R2D)) > 1e-9) {
                            std::printf("FAIL: house_angles_armc field %d\n", i);
                            fails++;
                            break;
                        }
                }
            }
        }
        double c[12];
        eph_angles g;
        const double nan = std::nan("");
        if (eph_houses_armc(nan, 0.5, 0.4, EPH_HOUSES_PLACIDUS, c) != -1 ||
            eph_houses_armc(1.0, 2.0, 0.4, EPH_HOUSES_PLACIDUS, c) != -1 ||
            eph_houses_armc(1.0, 0.5, PI / 2, EPH_HOUSES_PLACIDUS, c) != -1 ||
            eph_houses_armc(1.0, 0.5, 0.4, 99, c) != -1 ||
            eph_houses_armc(1.0, 0.5, 0.4, EPH_HOUSES_PLACIDUS, nullptr) != -1 ||
            eph_house_angles_armc(1.0, nan, 0.4, &g) != -1 || g.ascendant != 0.0 ||
            eph_house_angles_armc(1.0, 0.5, 0.4, nullptr) != -1) {
            std::printf("FAIL: houses_armc accepted an impossible frame\n");
            fails++;
        }
        std::printf("houses_armc: %d casts equal eph_houses\n", checked);
    }

    /* The systems of 1.1, by their definitions: Sripati's cusps halve the
     * Porphyry houses; Pullen's keep the angles and split each quadrant by
     * their rules; Carter's are 30 degrees of right ascension apart from the
     * Ascendant; Krusinski's and APC's have the angles as cusps 1, 4, 7 and
     * 10; the Horizon system's opposite cusps are opposite, and cusp 10 is
     * on the MC's side.  At every latitude short of the poles. */
    {
        const double eps0 = 23.44 * D2R;
        double worst[7] = {0};
        int cases = 0;
        for (double y = 1600.0; y <= 2600.0; y += 97.0) {
            const double t = 2451545.0 + (y - 2000.0) * 365.25 + 0.21;
            for (double lat = -85.0; lat <= 85.0; lat += 5.0) {
                for (double lon = -170.0; lon < 180.0; lon += 41.0) {
                    eph_observer ob = {lon * D2R, lat * D2R, 0.0};
                    double asc, mc, p[12], c[12];
                    eph_asc_mc(t, &ob, &asc, &mc);
                    eph_houses(t, &ob, EPH_HOUSES_PORPHYRY, p);
                    auto err = [&](int k, double a, double b) {
                        worst[k] = std::fmax(worst[k], std::fabs(wrap180((a - b) * R2D)) * 3600.0);
                    };
                    for (int s = EPH_HOUSES_SRIPATI; s <= EPH_HOUSES_HORIZON; ++s) {
                        if (eph_houses(t, &ob, s, c) != 0) {
                            std::printf("FAIL: system %d refused at %.0f %.0f\n", s, lat, lon);
                            fails++;
                            continue;
                        }
                        const int k = s - EPH_HOUSES_SRIPATI;
                        for (int i = 0; i < 12; ++i)
                            if (!std::isfinite(c[i])) err(k, 1.0, 0.0);
                        if (s == EPH_HOUSES_SRIPATI) {
                            for (int i = 0; i < 12; ++i) {
                                const double prev = p[(i + 11) % 12];
                                const double w = std::fmod(p[i] - prev + 4 * PI, 2 * PI);
                                err(k, c[i], prev + w / 2);
                            }
                        } else if (s == EPH_HOUSES_PULLEN_SD || s == EPH_HOUSES_PULLEN_SR) {
                            for (int q = 0; q < 4; ++q) {
                                err(k, c[3 * q], p[3 * q]);
                                const double w = std::fmod(p[(3 * q + 3) % 12] - p[3 * q] + 4 * PI, 2 * PI);
                                const double s1 = std::fmod(c[3 * q + 1] - c[3 * q] + 4 * PI, 2 * PI);
                                const double s2 = std::fmod(c[3 * q + 2] - c[3 * q + 1] + 4 * PI, 2 * PI);
                                if (s == EPH_HOUSES_PULLEN_SD) {
                                    /* middle = side + (Q - 90)/4 unless clipped at 0 */
                                    if (s2 > 1e-12) err(k, s2 - s1, (w - PI / 2) / 4);
                                } else if (w > 0.0) {
                                    /* r = side/middle: r^3 (2 + r) / (2r + 1) = (180 - Q)/Q */
                                    const double r = s1 / s2;
                                    err(k, r * r * r * (2 + r) / (2 * r + 1) * w, PI - w);
                                }
                                err(k, 2 * s1 + s2, w); /* the three fill the quadrant */
                            }
                        } else if (s == EPH_HOUSES_CARTER) {
                            const double eps = eph_true_obliquity(t);
                            err(k, c[0], asc);
                            for (int i = 0; i < 12; ++i) {
                                const double ra0 = std::atan2(std::sin(c[i]) * std::cos(eps), std::cos(c[i]));
                                const double ra1 = std::atan2(std::sin(c[(i + 1) % 12]) * std::cos(eps),
                                                              std::cos(c[(i + 1) % 12]));
                                err(k, ra1 - ra0, PI / 6);
                            }
                        } else if (s == EPH_HOUSES_KRUSINSKI || s == EPH_HOUSES_APC) {
                            err(k, c[0], asc);
                            err(k, c[6], asc + PI);
                            const double m = std::fabs(wrap180((c[9] - mc) * R2D)) < 90 ? mc : mc + PI;
                            err(k, c[9], m);
                            err(k, c[3], m + PI);
                        } else {
                            for (int i = 0; i < 6; ++i) err(k, c[i + 6], c[i] + PI);
                            if (std::fabs(wrap180((c[9] - mc) * R2D)) > 90.0) err(k, 1.0, 0.0);
                        }
                        ++cases;
                    }
                }
            }
        }
        (void)eps0;
        static const char* kMore[7] = {"Sripati", "Pullen SD", "Pullen SR", "Carter",
                                       "Krusinski", "APC", "Horizon"};
        for (int k = 0; k < 7; ++k) {
            std::printf("%-14s max %.6f\" off its definition\n", kMore[k], worst[k]);
            if (worst[k] > 0.001) {
                std::printf("FAIL: %s\n", kMore[k]);
                fails++;
            }
        }
        std::printf("1.1 house systems: %d casts\n", cases);
    }

    if (fails == 0) std::printf("All house checks passed.\n");
    return fails == 0 ? 0 : 1;
}
