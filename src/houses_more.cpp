#include "internal.h"

#include "../include/ephemeris/ephemeris.h"

/*
 * Seven more house systems, from their published geometric definitions.
 * Each takes the local sidereal frame (RAMC, latitude, true obliquity), the
 * Ascendant and MC, and the Porphyry cusps of the same frame.
 *
 *   Sripati      each cusp is the midpoint of two consecutive Porphyry
 *                cusps (Sripati, Sripati Paddhati, 11th century).
 *   Pullen SD    W. Pullen, "sinusoidal delta" (Astrolog 5.x, 1994): in a
 *                quadrant of Q degrees the middle house is 30 + (Q - 90)/2
 *                and the outer two 30 + (Q - 90)/4 (a middle house that
 *                would be negative is 0, the outer two then Q/2 each).
 *   Pullen SR    W. Pullen, "sinusoidal ratio" (2016): outer houses r x
 *                and the middle one x with x (2r + 1) = Q and
 *                r^3 x (2 + r) = 180 - Q.
 *   Carter       C. E. O. Carter, Essays on the Foundations of Astrology
 *                (1947), "poli-equatorial": the equator in twelve 30 degree
 *                arcs from the Ascendant's right ascension, each cusp the
 *                ecliptic point with that right ascension.
 *   Krusinski    B. Krusinski (1995), also Pisa-Goelzer: the great circle
 *                through the Ascendant and the zenith in twelve 30 degree
 *                arcs (1 at the Ascendant, 10 at the zenith), each point
 *                carried to the ecliptic along its hour circle.
 *   APC          L. Knegt's "Ascendant Parallel Circle" (Werkgemeenschap
 *                van Astrologen): the Ascendant's parallel of declination
 *                in six equal hour-angle parts above and six below the
 *                horizon; each cusp is where the great circle through the
 *                north and south points of the horizon and a division
 *                point meets the ecliptic.
 *   Horizon      the horizon in twelve 30 degree azimuths (1 due east, 10
 *                due south, 7 due west, 4 due north; mirrored on and south
 *                of the equator); each cusp is where the vertical circle of
 *                that azimuth meets the ecliptic, on that azimuth's side.
 *                In the tropics, where the MC can culminate on the other
 *                side of the zenith, the circle of cusps turns by six houses
 *                so that cusp 10 stays the MC.
 *
 * Spherical geometry as unit vectors in the equatorial frame of date (x to
 * the equinox, z to the north celestial pole).
 */

namespace eph {

namespace {

struct Frame {
    double eps;
    Vec3 zenith, east, north, ecl_pole;
};

Frame make_frame(double ramc, double phi, double eps) {
    const double ct = std::cos(ramc), st = std::sin(ramc);
    const double cf = std::cos(phi), sf = std::sin(phi);
    return {eps,
            {cf * ct, cf * st, sf},
            {-st, ct, 0.0},
            {-sf * ct, -sf * st, cf},
            {0.0, -std::sin(eps), std::cos(eps)}};
}

double dotv(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
Vec3 crossv(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
Vec3 lin(const Vec3& a, double ka, const Vec3& b, double kb) {
    return {a.x * ka + b.x * kb, a.y * ka + b.y * kb, a.z * ka + b.z * kb};
}

/* Ecliptic longitude of an equatorial direction. */
double longitude_of(const Vec3& v, double eps) {
    return normalize(std::atan2(v.y * std::cos(eps) + v.z * std::sin(eps), v.x));
}

/* The ecliptic point with right ascension ra. */
double ecliptic_at_ra(double ra, double eps) {
    return normalize(std::atan2(std::sin(ra), std::cos(ra) * std::cos(eps)));
}

/* Where the great circle through a and b meets the ecliptic, in the half
 * of that circle (from a to -a) on side's side. */
double circle_meets_ecliptic(const Vec3& a, const Vec3& b, const Vec3& side,
                             const Frame& f) {
    Vec3 x = crossv(crossv(a, b), f.ecl_pole);
    const Vec3 perp = lin(side, 1.0, a, -dotv(side, a));
    if (dotv(x, perp) < 0.0) x = lin(x, -1.0, x, 0.0);
    return longitude_of(x, f.eps);
}

double forward(double a, double b) { return normalize(b - a); }

/* Quadrants from the Ascendant, IC, Descendant and MC, each split into
 * (side, middle, side). */
template <typename Split>
void by_quadrant(double asc, double mc, Split split, double cusps[12]) {
    const double starts[4] = {asc, normalize(mc + PI), normalize(asc + PI), mc};
    for (int q = 0; q < 4; ++q) {
        const double width = forward(starts[q], starts[(q + 1) % 4]);
        double side, mid;
        split(width, side, mid);
        cusps[3 * q] = starts[q];
        cusps[3 * q + 1] = normalize(starts[q] + side);
        cusps[3 * q + 2] = normalize(starts[q] + side + mid);
    }
}

}  // namespace

int more_houses(int sys, double ramc, double phi, double eps, double asc,
                double mc, const double porphyry[12], double cusps[12]) {
    const Frame fr = make_frame(ramc, phi, eps);
    const double third = PI / 6;
    switch (sys) {
        case EPH_HOUSES_SRIPATI:
            for (int i = 0; i < 12; ++i) {
                const double prev = porphyry[(i + 11) % 12];
                cusps[i] = normalize(prev + forward(prev, porphyry[i]) / 2);
            }
            return 0;
        case EPH_HOUSES_PULLEN_SD:
            by_quadrant(asc, mc, [&](double q, double& side, double& mid) {
                mid = third + (q - PI / 2) / 2;
                side = third + (q - PI / 2) / 4;
                if (mid < 0.0) {
                    mid = 0.0;
                    side = q / 2;
                }
            }, cusps);
            return 0;
        case EPH_HOUSES_PULLEN_SR:
            by_quadrant(asc, mc, [&](double q, double& side, double& mid) {
                if (q <= 0.0) {
                    side = mid = 0.0;
                    return;
                }
                /* r^3 (2 + r) / (2r + 1) = (180 - Q) / Q, increasing in r. */
                const double target = (PI - q) / q;
                auto g = [](double r) { return r * r * r * (2 + r) / (2 * r + 1); };
                double lo = 0.0, hi = 1.0;
                while (g(hi) < target) hi *= 2;
                for (int i = 0; i < 200; ++i) {
                    const double m = 0.5 * (lo + hi);
                    (g(m) < target ? lo : hi) = m;
                }
                const double r = 0.5 * (lo + hi), x = q / (2 * r + 1);
                side = r * x;
                mid = x;
            }, cusps);
            return 0;
        case EPH_HOUSES_CARTER: {
            const double ra1 = std::atan2(std::sin(asc) * std::cos(eps), std::cos(asc));
            for (int i = 0; i < 12; ++i) cusps[i] = ecliptic_at_ra(ra1 + i * third, eps);
            return 0;
        }
        case EPH_HOUSES_KRUSINSKI: {
            const Vec3 a = {std::cos(asc), std::sin(asc) * std::cos(eps),
                            std::sin(asc) * std::sin(eps)};
            for (int i = 0; i < 12; ++i) {
                const double t = -i * third; /* 1 at 0, 10 at +90 (= -270) */
                const Vec3 p = lin(a, std::cos(t), fr.zenith, std::sin(t));
                cusps[i] = ecliptic_at_ra(std::atan2(p.y, p.x), eps);
            }
            return 0;
        }
        case EPH_HOUSES_APC: {
            const double decl = std::asin(std::sin(eps) * std::sin(asc));
            const double x = -std::tan(phi) * std::tan(decl);
            const double h0 = std::acos(std::fmax(-1.0, std::fmin(1.0, x)));
            /* Hour angle of each cusp's division point (house 1 and 7 are
             * the Ascendant and Descendant themselves). */
            const double below = PI - h0;
            const double ha[12] = {0.0,
                                   -h0 - below / 3,        /* 2  */
                                   -h0 - 2 * below / 3,    /* 3  */
                                   PI,                     /* 4  */
                                   h0 + 2 * below / 3,     /* 5  */
                                   h0 + below / 3,         /* 6  */
                                   0.0,
                                   2 * h0 / 3,             /* 8  */
                                   h0 / 3,                 /* 9  */
                                   0.0,                    /* 10 */
                                   -h0 / 3,                /* 11 */
                                   -2 * h0 / 3};           /* 12 */
            for (int i = 0; i < 12; ++i) {
                if (i == 0 || i == 6) continue;
                const double ra = ramc - ha[i];
                const Vec3 d = {std::cos(decl) * std::cos(ra),
                                std::cos(decl) * std::sin(ra), std::sin(decl)};
                cusps[i] = circle_meets_ecliptic(fr.north, d, d, fr);
            }
            cusps[0] = normalize(asc);
            cusps[6] = normalize(asc + PI);
            return 0;
        }
        case EPH_HOUSES_HORIZON: {
            const double turn = phi > 0.0 ? 1.0 : -1.0;
            double c[12];
            for (int i = 0; i < 12; ++i) {
                const double az = PI / 2 - turn * i * third; /* from north, east */
                const Vec3 h = lin(fr.north, std::cos(az), fr.east, std::sin(az));
                c[i] = circle_meets_ecliptic(fr.zenith, h, h, fr);
            }
            const double off = std::fabs(normalize(c[9] - mc + PI) - PI);
            const int shift = off > PI / 2 ? 6 : 0;
            for (int i = 0; i < 12; ++i) cusps[i] = c[(i + shift) % 12];
            return 0;
        }
        default:
            return -1;
    }
}

}  // namespace eph
