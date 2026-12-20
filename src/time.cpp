#include "internal.h"

#include "../include/ephemeris/ephemeris.h"
#include "../data/delta_t_data.h"

namespace {

/* Espenak & Meeus polynomial expressions for Delta-T = TT - UT (seconds),
 * used outside the tabulated range. */
double delta_t_polynomial(double y) {
    double u, t;
    if (y < -500.0) {
        u = (y - 1820.0) / 100.0;
        return -20.0 + 32.0 * u * u;
    }
    if (y < 500.0) {
        u = y / 100.0;
        return 10583.6 + u * (-1014.41 +
               u * (33.78311 +
               u * (-5.952053 +
               u * (-0.1798452 +
               u * (0.022174192 + u * 0.0090316521)))));
    }
    if (y < 1600.0) {
        u = (y - 1000.0) / 100.0;
        return 1574.2 + u * (-556.01 +
               u * (71.23472 +
               u * (0.319781 +
               u * (-0.8503463 +
               u * (-0.005050998 + u * 0.0083572073)))));
    }
    if (y < 1700.0) {
        t = y - 1600.0;
        return 120.0 + t * (-0.9808 + t * (-0.01532 + t / 7129.0));
    }
    if (y < 1800.0) {
        t = y - 1700.0;
        return 8.83 + t * (0.1603 +
               t * (-0.0059285 +
               t * (0.00013336 - t / 1174000.0)));
    }
    if (y < 1860.0) {
        t = y - 1800.0;
        return 13.72 + t * (-0.332447 +
               t * (0.0068612 +
               t * (0.0041116 +
               t * (-0.00037436 +
               t * (0.0000121272 +
               t * (-0.0000001699 + t * 0.000000000875))))));
    }
    if (y < 1900.0) {
        t = y - 1860.0;
        return 7.62 + t * (0.5737 +
               t * (-0.251754 +
               t * (0.01680668 +
               t * (-0.0004473624 + t / 233174.0))));
    }
    if (y < 1920.0) {
        t = y - 1900.0;
        return -2.79 + t * (1.494119 +
               t * (-0.0598939 +
               t * (0.0061966 - t * 0.000197)));
    }
    if (y < 1941.0) {
        t = y - 1920.0;
        return 21.20 + t * (0.84493 + t * (-0.076100 + t * 0.0020936));
    }
    if (y < 1961.0) {
        t = y - 1950.0;
        return 29.07 + t * (0.407 + t * (-1.0 / 233.0 + t / 2547.0));
    }
    if (y < 1986.0) {
        t = y - 1975.0;
        return 45.45 + t * (1.067 + t * (-1.0 / 260.0 - t / 718.0));
    }
    if (y < 2005.0) {
        t = y - 2000.0;
        return 63.86 + t * (0.3345 +
               t * (-0.060374 +
               t * (0.0017275 +
               t * (0.000651814 + t * 0.00002373599))));
    }
    if (y < 2050.0) {
        t = y - 2000.0;
        return 62.92 + t * (0.32217 + t * 0.005589);
    }
    if (y < 2150.0) {
        u = (y - 1820.0) / 100.0;
        return -20.0 + 32.0 * u * u - 0.5628 * (2150.0 - y);
    }
    u = (y - 1820.0) / 100.0;
    return -20.0 + 32.0 * u * u;
}

/* Delta-T: yearly table (IERS observations, Stephenson et al. 2016) with
 * linear interpolation; outside it the polynomials, offset to join the
 * table continuously. */
double delta_t_seconds(double y) {
    using namespace eph::delta_t;
    if (std::isnan(y)) return y; /* would index the table out of range */
    if (y < kFirstYear)
        return delta_t_polynomial(y) + kTable[0] * 0.01 -
               delta_t_polynomial(kFirstYear);
    if (y >= kLastYear)
        return delta_t_polynomial(y) + kTable[kLastYear - kFirstYear] * 0.01 -
               delta_t_polynomial(kLastYear);
    const int i = static_cast<int>(std::floor(y)) - kFirstYear;
    const double f = y - std::floor(y);
    return (kTable[i] + f * (kTable[i + 1] - kTable[i])) * 0.01;
}

}  // namespace

extern "C" {

double eph_julian_date(int year, int month, double day) {
    if (month <= 2) {
        year -= 1;
        month += 12;
    }
    const bool gregorian =
        (year > 1582) || (year == 1582 && (month > 10 || (month == 10 && day >= 15.0)));
    const long A = year / 100;
    const long B = gregorian ? 2 - A + A / 4 : 0;
    return std::floor(365.25 * (year + 4716)) +
           std::floor(30.6001 * (month + 1)) + day + B - 1524.5;
}

void eph_calendar_date(double jd, int* year, int* month, double* day) {
    if (!(std::fabs(jd) < 1e11)) { /* NaN, infinite, or a year beyond int */
        if (year) *year = 0;
        if (month) *month = 0;
        if (day) *day = std::nan("");
        return;
    }
    const double z0 = jd + 0.5;
    double Z = std::floor(z0);
    const double F = z0 - Z;
    double A;
    if (Z < 2299161.0) {
        A = Z;
    } else {
        const double alpha = std::floor((Z - 1867216.25) / 36524.25);
        A = Z + 1.0 + alpha - std::floor(alpha / 4.0);
    }
    const double B = A + 1524.0;
    const double C = std::floor((B - 122.1) / 365.25);
    const double D = std::floor(365.25 * C);
    const double E = std::floor((B - D) / 30.6001);
    const int m = static_cast<int>(E < 14.0 ? E - 1.0 : E - 13.0);
    if (day) *day = B - D - std::floor(30.6001 * E) + F;
    if (month) *month = m;
    if (year) *year = static_cast<int>(m > 2 ? C - 4716.0 : C - 4715.0);
}

/* Proleptic Gregorian and Julian dates by whole-cycle arithmetic, after
 * H. Hinnant, "chrono-Compatible Low-Level Date Algorithms" (2013): years
 * counted from March, so the leap day ends the year, in 400-year (146,097
 * days) or 4-year (1,461 days) cycles, with floor division so negative
 * years need no special case.  JD 2440587.5 is Gregorian 1970-01-01; JD
 * 1721117.5 is the start of the Julian-calendar March year 0. */
namespace {

constexpr double kJdGregorian1970 = 2440587.5;
constexpr double kJdJulianMarch0 = 1721117.5;

long long floor_div(long long a, long long b) {
    long long q = a / b;
    if ((a % b != 0) && ((a < 0) != (b < 0))) --q;
    return q;
}

/* Days from 1 March to the first of month m (3..14, March-based). */
long long march_days(int m) { return (153LL * (m > 2 ? m - 3 : m + 9) + 2) / 5; }

double civil_to_jd(long long y, int m, double day, bool gregorian) {
    y -= (m <= 2);
    const long long doy = march_days(m);
    if (gregorian) {
        const long long era = floor_div(y, 400);
        const long long yoe = y - era * 400;
        const long long doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
        return static_cast<double>(era * 146097 + doe - 719468) + kJdGregorian1970 +
               (day - 1.0);
    }
    const long long era = floor_div(y, 4);
    const long long yoe = y - era * 4;
    return static_cast<double>(era * 1461 + yoe * 365 + doy) + kJdJulianMarch0 +
           (day - 1.0);
}

void jd_to_civil(double jd, bool gregorian, int& year, int& month, double& day) {
    const double z0 = jd + 0.5;
    const double whole = std::floor(z0);
    const double frac = z0 - whole;
    long long y, doe, doy;
    if (gregorian) {
        const long long z = static_cast<long long>(whole) - 2440588LL + 719468LL;
        const long long era = floor_div(z, 146097);
        doe = z - era * 146097;
        const long long yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
        y = yoe + era * 400;
        doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    } else {
        const long long z = static_cast<long long>(whole) - 1721118LL;
        const long long era = floor_div(z, 1461);
        doe = z - era * 1461;
        const long long yoe = (doe - doe / 1460) / 365;
        y = yoe + era * 4;
        doy = doe - 365 * yoe;
    }
    const long long mp = (5 * doy + 2) / 153;
    const int m = static_cast<int>(mp < 10 ? mp + 3 : mp - 9);
    year = static_cast<int>(y + (m <= 2));
    month = m;
    day = static_cast<double>(doy - (153 * mp + 2) / 5 + 1) + frac;
}

}  // namespace

double eph_julian_date_calendar(int year, int month, double day, int calendar) {
    if (!std::isfinite(day)) return std::nan("");
    /* Carry months outside 1..12 into the year. */
    const long long m0 = static_cast<long long>(month) - 1;
    const long long y = static_cast<long long>(year) + floor_div(m0, 12);
    const int m = static_cast<int>(m0 - floor_div(m0, 12) * 12) + 1;
    switch (calendar) {
        case EPH_CALENDAR_STANDARD:
            if (y < -2000000000LL || y > 2000000000LL) return std::nan("");
            return eph_julian_date(static_cast<int>(y), m, day);
        case EPH_CALENDAR_GREGORIAN: return civil_to_jd(y, m, day, true);
        case EPH_CALENDAR_JULIAN: return civil_to_jd(y, m, day, false);
        default: return std::nan("");
    }
}

void eph_calendar_date_calendar(double jd, int calendar, int* year, int* month,
                                double* day) {
    int y = 0, m = 0;
    double d = std::nan("");
    const bool known = calendar == EPH_CALENDAR_STANDARD ||
                       calendar == EPH_CALENDAR_GREGORIAN ||
                       calendar == EPH_CALENDAR_JULIAN;
    if (known && std::fabs(jd) < 1e11) {
        if (calendar == EPH_CALENDAR_STANDARD)
            eph_calendar_date(jd, &y, &m, &d);
        else
            jd_to_civil(jd, calendar == EPH_CALENDAR_GREGORIAN, y, m, d);
    }
    if (year) *year = y;
    if (month) *month = m;
    if (day) *day = d;
}

double eph_delta_t(double year) { return delta_t_seconds(year); }

double eph_tdb_minus_tt(double jd_tt) {
    /* Fairhead & Bretagnon (1990), as in USNO Circular 179; T in Julian
     * centuries from J2000.  Dominant terms, good to about 1 microsecond. */
    const double T = (jd_tt - 2451545.0) / 36525.0;
    return 0.001657 * std::sin(628.3076 * T + 6.2401) +
           0.000022 * std::sin(575.3385 * T + 4.2970) +
           0.000014 * std::sin(1256.6152 * T + 6.1969) +
           0.000005 * std::sin(606.9777 * T + 4.0212) +
           0.000005 * std::sin(52.9691 * T + 0.4444) +
           0.000002 * std::sin(21.3299 * T + 5.5431) +
           0.000010 * T * std::sin(628.3076 * T + 4.2490);
}

double eph_ut_to_tt(double jd_ut) {
    return jd_ut + delta_t_seconds(eph::year_of(jd_ut)) / 86400.0;
}

double eph_tt_to_ut(double jd_tt) {
    return jd_tt - delta_t_seconds(eph::year_of(jd_tt)) / 86400.0;
}

double eph_mean_obliquity(double jd_tt) { return eph::mean_obliquity(jd_tt); }

double eph_true_obliquity(double jd_tt) { return eph::true_obliquity(jd_tt); }

void eph_nutation(double jd_tt, double* dpsi, double* deps) {
    eph::nutation(jd_tt, *dpsi, *deps);
}

void eph_ecliptic_to_equatorial(double lon, double lat, double jd_tt,
                                double* ra, double* dec) {
    eph::ecliptic_to_equatorial(lon, lat, jd_tt, ra, dec);
}

void eph_ecliptic_to_equatorial_speed(double lon, double lat,
                                      double lon_speed, double lat_speed,
                                      double jd_tt, double* ra, double* dec,
                                      double* ra_speed, double* dec_speed) {
    eph::ecliptic_to_equatorial_speed(lon, lat, lon_speed, lat_speed, jd_tt,
                                      ra, dec, ra_speed, dec_speed);
}

const char* eph_body_name(int body) {
    if (body >= EPH_MINOR_BASE) {
        const char* name = eph_minor_name(body - EPH_MINOR_BASE);
        return name ? name : "?";
    }
    switch (body) {
        case EPH_MERCURY: return "Mercury";
        case EPH_VENUS:   return "Venus";
        case EPH_EARTH:   return "Earth";
        case EPH_MARS:    return "Mars";
        case EPH_JUPITER: return "Jupiter";
        case EPH_SATURN:  return "Saturn";
        case EPH_URANUS:  return "Uranus";
        case EPH_NEPTUNE: return "Neptune";
        case EPH_PLUTO:   return "Pluto";
        case EPH_SUN:     return "Sun";
        case EPH_MOON:    return "Moon";
        case EPH_CERES:   return "Ceres";
        case EPH_PALLAS:  return "Pallas";
        case EPH_JUNO:    return "Juno";
        case EPH_VESTA:   return "Vesta";
        case EPH_CHIRON:  return "Chiron";
        case EPH_MEAN_NODE:   return "Mean Node";
        case EPH_TRUE_NODE:   return "True Node";
        case EPH_MEAN_LILITH: return "Mean Lilith";
        case EPH_OSCU_LILITH: return "Osc. Lilith";
        case EPH_INTP_LILITH: return "Intp. Lilith";
        case EPH_CUPIDO:      return "Cupido";
        case EPH_HADES:       return "Hades";
        case EPH_ZEUS:        return "Zeus";
        case EPH_KRONOS:      return "Kronos";
        case EPH_APOLLON:     return "Apollon";
        case EPH_ADMETOS:     return "Admetos";
        case EPH_VULKANUS:    return "Vulkanus";
        case EPH_POSEIDON:    return "Poseidon";
        default:          return "?";
    }
}

}  // extern "C"
