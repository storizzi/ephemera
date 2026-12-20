#include "internal.h"

#include "../include/ephemeris/ephemeris.h"
#include "data.h"

/* eph_valid_range: where each body's loaded data carries its documented
 * accuracy. */

namespace eph {

namespace {

bool correction_span(int index, double& t0, double& t1) {
    const Data& d = data();
    if (!d.corr_ok[index]) return false;
    t0 = J2000 + d.corr[index].tmin * DAYS_PER_CENTURY;
    t1 = J2000 + d.corr[index].tmax * DAYS_PER_CENTURY;
    return true;
}

bool packed_span(const PackedCheb& p, double& t0, double& t1) {
    t0 = p.t0 + p.t_off[0] * p.t_unit;
    t1 = p.t0 + p.t_off[p.nseg] * p.t_unit;
    return true;
}

bool table_span(const double* t, int nseg, double& t0, double& t1) {
    if (!t || nseg < 1) return false;
    t0 = t[0];
    t1 = t[nseg];
    return true;
}

bool span(int body, double& t0, double& t1) {
    const Data& d = data();
    if (is_minor(body)) return minor_span(body, t0, t1);
    switch (body) {
        case EPH_SUN:
        case EPH_EARTH: return correction_span(EPH_EARTH, t0, t1);
        case EPH_MOON:
        case EPH_TRUE_NODE:
        case EPH_OSCU_LILITH:
        case EPH_INTP_LILITH: return correction_span(10, t0, t1);
        case EPH_MEAN_NODE:
        case EPH_MEAN_LILITH:
            t0 = -HUGE_VAL;
            t1 = HUGE_VAL;
            return true;
        case EPH_PLUTO:
            if (d.pluto_packed_ok) return packed_span(d.pluto_packed, t0, t1);
            return d.pluto_ok && table_span(d.pluto.t, d.pluto.nseg, t0, t1);
        default: break;
    }
    if (body >= EPH_MERCURY && body <= EPH_NEPTUNE) return correction_span(body, t0, t1);
    if (body >= EPH_CERES && body <= EPH_CHIRON) {
        const int i = body - EPH_CERES;
        if (d.asteroid_packed_ok[i]) return packed_span(d.asteroid_packed[i], t0, t1);
        return d.asteroid_ok[i] && table_span(d.asteroid[i].t, d.asteroid[i].nseg, t0, t1);
    }
    if (is_uranian(body)) return correction_span(EPH_EARTH, t0, t1);
    return false;
}

}  // namespace

}  // namespace eph

extern "C" int eph_valid_range(int body, double* jd_tt_from, double* jd_tt_to) {
    double t0 = 0.0, t1 = 0.0;
    if (!eph::span(body, t0, t1)) return -1;
    if (jd_tt_from) *jd_tt_from = t0;
    if (jd_tt_to) *jd_tt_to = t1;
    return 0;
}
