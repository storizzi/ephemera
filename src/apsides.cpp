#include "internal.h"

#include "data.h"

/*
 * The interpolated ("natural") lunar apogee, EPH_INTP_LILITH.
 *
 * The osculating apogee (EPH_OSCU_LILITH) is the apogee of the ellipse the
 * Moon would follow if the Sun stopped perturbing it at that instant: it
 * swings up to ~30 degrees either side of the mean apogee within days.  The
 * Moon's actual apogees, the instants of greatest distance, lie on a much
 * smoother curve, and the interpolated apogee is that curve: a function of
 * time that passes through the Moon's position at each actual apogee.
 *
 * Interpolating the passages alone does not work: they come once an
 * anomalistic month (27.55 days), while the apse line oscillates with
 * periods close to that, which passages so far apart alias.  So this
 * computes
 *
 *     apogee(t) = mean apogee(t) + S(t) + R(t)
 *
 * where S is a fixed trigonometric series in slowly varying mean arguments
 * (the mean Sun's elongation from the mean apse line, the Sun's mean
 * anomaly and the mean node's elongation from the apse line),
 * least-squares fitted by tools/fit_apsides.cpp to the Moon's deviation
 * from the mean apogee at every actual apogee of 1550-2650, and R is the
 * deviation left at the six passages nearest t, interpolated by a Lagrange
 * polynomial.  At every passage the result is the Moon's longitude there,
 * whatever the series; between passages the series carries what sampling
 * cannot.  The latitude is the mean apogee's plus the Moon's own deviation
 * from it at the same passages, interpolated the same way.
 *
 * Sources: the mean elements of the Moon and the Sun, J. Meeus,
 * Astronomical Algorithms (2nd ed., 1998), (25.2), (25.3), (47.4) and
 * ch. 47's mean perigee (EPH_MEAN_LILITH is its opposite); Lagrange
 * interpolation, ibid. ch. 3.  The fit is ordinary least squares.  The
 * method is described in docs/methods.md and its accuracy in
 * docs/accuracy.md.
 */

namespace eph {

namespace {

/* Anomalistic month from the Moon's mean anomaly, Meeus (47.4). */
constexpr double kAnomalisticMonth = 360.0 * DAYS_PER_CENTURY / 477198.8675055;
constexpr double kMeanAnomalyJ2000 = 134.9633964; /* degrees, Meeus (47.4) */

#include "apsides_fit.h"

/* The Moon's geometric longitude, latitude and distance rate (TT). */
bool moon(double jd, double& lon, double& lat, double& rd) {
    eph_position p;
    if (eph_position_tt(EPH_MOON, jd, &p) != 0) return false;
    lon = p.longitude;
    lat = p.latitude;
    rd = p.distance_speed;
    return std::isfinite(lon) && std::isfinite(rd);
}

double signed_angle(double a) {
    a = std::fmod(a, TWO_PI);
    if (a > PI) a -= TWO_PI;
    if (a < -PI) a += TWO_PI;
    return a;
}

eph_position mean_apogee(double jd) {
    eph_position p;
    eph_position_tt(EPH_MEAN_LILITH, jd, &p);
    return p;
}

struct Passage {
    int k = 0;
    int generation = -1;
    bool ok = false;
    double t = 0.0;  /* instant (TT) */
    double dl = 0.0; /* Moon - mean apogee, longitude (radians) */
    double db = 0.0; /* and latitude */
};

constexpr int kCacheSize = 16;
thread_local Passage g_cache[kCacheSize];

}  // namespace

double apogee_seed(int k) {
    return J2000 + ((180.0 - kMeanAnomalyJ2000) / 360.0 + k) * kAnomalisticMonth;
}

bool apogee_passage(int k, double& t, double& dl, double& db) {
    const int gen = data_generation();
    Passage& c = g_cache[static_cast<unsigned>(k) % kCacheSize];
    if (c.k == k && c.generation == gen) {
        t = c.t;
        dl = c.dl;
        db = c.db;
        return c.ok;
    }
    /* At an apogee the distance stops rising: its rate goes from + to -.
     * Within eight days of the mean passage there is one such change; take the
     * one nearest, then refine it by false position (Illinois). */
    const double seed = apogee_seed(k);
    double lon, lat, rd;
    double best = NAN, a = 0.0, b = 0.0, fa = 0.0, fb = 0.0;
    /* Steps of 2 days: the rate changes sign only twice a month. */
    double prev_t = seed - 8.0;
    bool ok = moon(prev_t, lon, lat, rd);
    double prev_f = rd;
    for (int i = -3; ok && i <= 4; ++i) {
        const double ti = seed + 2.0 * i;
        if (!moon(ti, lon, lat, rd)) {
            ok = false;
            break;
        }
        if (prev_f > 0.0 && rd <= 0.0) {
            const double mid = 0.5 * (prev_t + ti);
            if (std::isnan(best) || std::fabs(mid - seed) < std::fabs(best - seed)) {
                best = mid;
                a = prev_t;
                b = ti;
                fa = prev_f;
                fb = rd;
            }
        }
        prev_t = ti;
        prev_f = rd;
    }
    ok = ok && !std::isnan(best);
    int side = 0;
    for (int i = 0; ok && i < 100 && b - a > 1e-8; ++i) {
        const double tm = (a * fb - b * fa) / (fb - fa);
        if (!moon(tm, lon, lat, rd)) {
            ok = false;
            break;
        }
        if (rd > 0.0) {
            a = tm;
            fa = rd;
            if (side == -1) fb *= 0.5;
            side = -1;
        } else {
            b = tm;
            fb = rd;
            if (side == +1) fa *= 0.5;
            side = +1;
        }
    }
    const double tp = 0.5 * (a + b);
    double dlp = 0.0, dbp = 0.0;
    if (ok) ok = moon(tp, lon, lat, rd);
    if (ok) {
        const eph_position m = mean_apogee(tp);
        dlp = signed_angle(lon - m.longitude);
        dbp = lat - m.latitude;
    }
    c.k = k;
    c.generation = gen;
    c.ok = ok;
    c.t = tp;
    c.dl = dlp;
    c.db = dbp;
    t = tp;
    dl = dlp;
    db = dbp;
    return ok;
}

int apogee_harmonics() { return kApsisHarmonics; }

/* The terms of the series S at jd. */
int apogee_features(double jd, double* f) {
    const double T = (jd - J2000) / DAYS_PER_CENTURY;
    eph_position node;
    eph_position_tt(EPH_MEAN_NODE, jd, &node);
    const double apse = mean_apogee(jd).longitude;
    const double sun = (280.46646 + T * (36000.76983 + T * 0.0003032)) * DEG;
    const double m = (357.52911 + T * (35999.05029 - T * 0.0001537)) * DEG;
    const double phi = sun - apse;           /* Sun from the apse line  */
    const double om = node.longitude - apse; /* node from the apse line */
    int n = 0;
    f[n++] = 1.0;
    for (int k = 1; k <= kApsisHarmonics; ++k) {
        f[n++] = std::sin(k * phi);
        f[n++] = std::cos(k * phi);
    }
    for (int k = 1; k <= kApsisHarmonics; ++k) {
        f[n++] = std::sin(k * phi + m);
        f[n++] = std::cos(k * phi + m);
        f[n++] = std::sin(k * phi - m);
        f[n++] = std::cos(k * phi - m);
    }
    f[n++] = std::sin(m);
    f[n++] = std::cos(m);
    for (int j = -2; j <= 2; j += 2) {
        f[n++] = std::sin(2 * om + j * phi);
        f[n++] = std::cos(2 * om + j * phi);
    }
    return n;
}

namespace {

double series(double jd) {
    double f[kApsisTerms];
    apogee_features(jd, f);
    double s = 0.0;
    for (int i = 0; i < kApsisTerms; ++i) s += kApogeeSeries[i] * f[i];
    return s;
}

constexpr int kNodes = 6;

struct Nodes {
    double t[kNodes], rl[kNodes], rb[kNodes];
};

/* Longitude and latitude at jd through the given passages. */
void through(double jd, const Nodes& n, double& lon, double& lat) {
    double rl = 0.0, rb = 0.0;
    for (int i = 0; i < kNodes; ++i) {
        double w = 1.0;
        for (int j = 0; j < kNodes; ++j)
            if (j != i) w *= (jd - n.t[j]) / (n.t[i] - n.t[j]);
        rl += w * n.rl[i];
        rb += w * n.rb[i];
    }
    const eph_position m = mean_apogee(jd);
    lon = m.longitude + series(jd) + rl;
    lat = m.latitude + rb;
}

}  // namespace

bool interpolated_apsis(int body, double jd, bool apparent, bool need_speeds,
                        eph_position* out) {
    if (body != EPH_INTP_LILITH || !std::isfinite(jd)) return false;
    /* The passage k0 at or before jd. */
    int k0 = static_cast<int>(std::floor((jd - apogee_seed(0)) / kAnomalisticMonth));
    double t, dl, db;
    for (int guard = 0; guard < 4; ++guard) {
        if (!apogee_passage(k0, t, dl, db)) return false;
        if (t > jd) {
            --k0;
            continue;
        }
        double t1;
        if (!apogee_passage(k0 + 1, t1, dl, db)) return false;
        if (t1 <= jd) {
            ++k0;
            continue;
        }
        break;
    }
    Nodes n;
    for (int i = 0; i < kNodes; ++i) {
        if (!apogee_passage(k0 - kNodes / 2 + 1 + i, n.t[i], dl, db)) return false;
        n.rl[i] = dl - series(n.t[i]);
        n.rb[i] = db;
    }
    double lon, lat;
    through(jd, n, lon, lat);
    out->longitude = normalize(lon);
    out->latitude = lat;
    out->distance = out->distance_speed = 0.0;
    out->longitude_speed = out->latitude_speed = 0.0;
    if (need_speeds) {
        /* The same polynomial on either side, so the rates are smooth. */
        const double h = 0.01;
        double l1, b1, l2, b2;
        through(jd - h, n, l1, b1);
        through(jd + h, n, l2, b2);
        out->longitude_speed = signed_angle(l2 - l1) / (2.0 * h);
        out->latitude_speed = (b2 - b1) / (2.0 * h);
    }
    if (apparent) {
        double dpsi, deps, dpsi_dot;
        nutation_with_rate(jd, dpsi, deps, dpsi_dot);
        out->longitude = normalize(out->longitude + dpsi);
        if (need_speeds) out->longitude_speed += dpsi_dot;
    }
    return true;
}

}  // namespace eph
