"""Smoke tests of the Python package (make python-test).  Reference values
come from the C library's tests and the npm package's."""

import datetime as dt
import math

import pytest

import ephemera as eph

JD = eph.julian_date(2026, 1, 1.5)  # 1 Jan 2026, 12:00 UT
LONDON = (-0.1278, 51.5074)


@pytest.fixture(autouse=True)
def built_in_data():
    """Each test starts with only the built-in data loaded."""
    eph.unload_data()
    assert eph.load_embedded()
    yield


def test_calendars():
    jul = eph.julian_date(1917, 10, 25, eph.Calendar.JULIAN)
    assert jul == eph.julian_date(1917, 11, 7) == eph.julian_date(1917, 11, 7, eph.Calendar.GREGORIAN)
    assert tuple(eph.calendar_date(jul, eph.Calendar.JULIAN)) == (1917, 10, 25.0)
    assert eph.calendar_date(eph.julian_date(1500, 3, 1, eph.Calendar.GREGORIAN)).day == 20.0
    assert math.isnan(eph.julian_date(2000, 1, 1, 9))


def test_time():
    assert JD == 2461042.0
    assert eph.calendar_date(JD) == (2026, 1, 1.5)
    tt, ut = eph.utc_to_jd(2026, 1, 1, 12)
    assert abs((tt - ut) * 86400 - eph.delta_t(2026.0)) < 1.0
    aware = dt.datetime(2026, 1, 1, 13, tzinfo=dt.timezone(dt.timedelta(hours=1)))
    assert eph.utc_to_jd(aware) == eph.utc_to_jd(2026, 1, 1, 12)
    assert eph.utc_to_jd(2026, 2, 30) is None


def test_built_in_positions():
    moon = eph.position(eph.Body.MOON, JD)
    assert abs(moon.longitude - 74.2252) < 1e-3  # the C library, eph-1as.bin
    assert 11 < moon.longitude_speed < 16
    for body in (eph.Body.SUN, eph.Body.MERCURY, eph.Body.PLUTO, eph.Body.CHIRON,
                 eph.Body.TRUE_NODE, eph.Body.MEAN_LILITH, eph.Body.CUPIDO):
        assert eph.position(body, JD) is not None, body
    assert eph.position(eph.Body.CERES, JD) is None  # needs eph-asteroids.bin
    intp = eph.position(eph.Body.INTP_LILITH, JD)
    mean = eph.position(eph.Body.MEAN_LILITH, JD)
    assert abs((intp.longitude - mean.longitude + 180) % 360 - 180) < 6
    assert eph.body_name(eph.Body.INTP_LILITH) == "Intp. Lilith"
    assert eph.heliocentric(eph.Body.EARTH, eph.ut_to_tt(JD)).distance == pytest.approx(0.983, abs=0.001)
    assert eph.body_name(eph.Body.MOON) == "Moon"
    start, end = eph.valid_range(eph.Body.URANUS)
    assert abs(start - 2287184.5) < 30 and abs(end - 2688976.5) < 30
    assert eph.valid_range(eph.Body.MEAN_NODE) == (-math.inf, math.inf)
    assert eph.valid_range(-5) is None


def test_houses_and_ayanamsa():
    cusps = eph.houses(JD, *LONDON, eph.HouseSystem.PLACIDUS)
    assert len(cusps) == 12
    assert cusps[0] == pytest.approx(25.536293992570464, abs=1e-9)  # the npm package
    assert cusps[9] == pytest.approx(280.137101405305, abs=1e-9)
    assert eph.asc_mc(JD, *LONDON).asc == pytest.approx(cusps[0], abs=1e-9)
    assert eph.houses_info(JD, 18.96, 69.65, eph.HouseSystem.PLACIDUS) is not None
    assert eph.house_position(cusps, cusps[0] + 1e-9) == pytest.approx(1.0, abs=1e-6)
    angles = eph.house_angles(JD, *LONDON)
    assert angles.ascendant == pytest.approx(cusps[0], abs=1e-9)
    assert angles.mc == pytest.approx(cusps[9], abs=1e-9)
    assert eph.ayanamsa(eph.Ayanamsa.LAHIRI, 2451545.0) == pytest.approx(23.857092325, abs=1e-6)
    assert eph.ayanamsa_name(eph.Ayanamsa.FAGAN_BRADLEY) == "Fagan/Bradley"
    for system in (eph.HouseSystem.SRIPATI, eph.HouseSystem.PULLEN_SD, eph.HouseSystem.PULLEN_SR,
                   eph.HouseSystem.CARTER, eph.HouseSystem.KRUSINSKI, eph.HouseSystem.APC,
                   eph.HouseSystem.HORIZON):
        more = eph.houses(JD, *LONDON, system)
        assert len(more) == 12, system
    assert eph.houses(JD, *LONDON, eph.HouseSystem.APC)[0] == pytest.approx(cusps[0], abs=1e-9)


def test_houses_from_armc():
    armc = eph.sidereal_time(JD) + LONDON[0]
    eps = eph.true_obliquity(JD)
    cusps = eph.houses_armc(armc, LONDON[1], eps, eph.HouseSystem.PLACIDUS)
    assert cusps == pytest.approx(eph.houses(JD, *LONDON, eph.HouseSystem.PLACIDUS), abs=1e-9)
    assert eph.houses_info_armc(armc, 69.65, eps, eph.HouseSystem.PLACIDUS).fallback
    angles = eph.house_angles_armc(armc, LONDON[1], eps)
    assert angles.mc == pytest.approx(cusps[9], abs=1e-9)
    assert angles.ascendant == pytest.approx(cusps[0], abs=1e-9)
    assert eph.houses_armc(float("nan"), LONDON[1], eps) is None
    assert eph.house_angles_armc(armc, 95.0, eps) is None


def test_searches_and_eclipses():
    sun = eph.position(eph.Body.SUN, JD).longitude
    ret = eph.longitude_crossing(eph.Body.SUN, sun, JD + 10)
    assert 365 < ret - JD < 366
    sidereal = eph.longitude_crossing(eph.Body.SUN, 0.0, JD, ayanamsa=eph.Ayanamsa.LAHIRI)
    assert sidereal is not None
    assert eph.station(eph.Body.MERCURY, eph.ut_to_tt(JD)).turns in ("retrograde", "direct")
    eclipse = eph.solar_eclipse(2460400.0)
    assert eclipse.saros == 139 and eclipse.saros_member == 30 and eclipse.type & eph.EclipseType.TOTAL
    assert 180 < eclipse.core_diameter_km < 195
    where = eph.solar_eclipse_where(eclipse.maximum)
    assert where is not None and abs(where.core_diameter_km - eclipse.core_diameter_km) < 1e-6
    loc = eph.solar_eclipse_local_ut(eph.julian_date(2026, 8, 1.0), -3.7038, 40.4168)
    assert loc is not None and loc.saros == 126 and loc.saros_member == 48
    assert loc.partial_visible and loc.max_visible and loc.sunset > 0 and 260 < loc.azimuth < 310
    le = eph.lunar_eclipse_ut(eph.julian_date(2026, 3, 1.0))
    assert le is not None and le.saros == 133 and le.saros_member == 27
    orbit = eph.orbit(eph.Body.MARS, eph.ut_to_tt(JD))
    assert orbit.semi_major_axis == pytest.approx(1.5237, abs=1e-3)


def test_horizon_and_rise_set():
    assert eph.true_obliquity(2451545.0) == pytest.approx(
        eph.mean_obliquity(2451545.0) + eph.nutation(2451545.0).obliquity, abs=1e-12)
    m = eph.position_tt(eph.Body.MOON, 2461041.5)
    eq = eph.ecliptic_to_equatorial_speed(m.longitude, m.latitude, m.longitude_speed, m.latitude_speed, 2461041.5)
    assert abs(eq.right_ascension_speed) > 5
    assert 0.45 < eph.refraction(0.0) < 0.52
    jd_sol = eph.julian_date(2026, 6, 21.0)
    hz = eph.horizontal(eph.Body.SUN, jd_sol + 0.5, 0.0, 51.4769)
    assert hz is not None and hz.altitude > 60 and hz.apparent_altitude > hz.altitude and 175 < hz.azimuth < 185
    rise = eph.rise_set(eph.Body.SUN, eph.RiseEvent.RISE, jd_sol, 0.0, 51.4769)
    assert rise is not None and 3.5 < (rise - jd_sol) * 24 < 4.0
    assert eph.rise_set(eph.Body.SUN, eph.RiseEvent.RISE, jd_sol, 18.9553, 69.6492) is None


def test_package_data():
    assert eph.star_count() == 0 and eph.star_find("Regulus") is None
    eph.load_package_data("stars", "asteroids")
    assert eph.position(eph.Body.CERES, JD) is not None
    n = eph.star_count()
    assert n == 411
    assert all(eph.star_find(eph.star_name(i)) == i for i in range(n))
    reg = eph.star_find("Regulus")
    assert eph.star_designation(reg) == "alf Leo"
    assert abs(eph.star_magnitude(reg) - 1.4) < 0.1
    assert eph.star_position(reg, JD).longitude == pytest.approx(150.1, abs=0.2)
    with pytest.raises(ValueError):
        eph.data_path("nope")


def test_utilities():
    assert eph.midpoint(350, 10) == pytest.approx(0.0, abs=1e-9) or eph.midpoint(350, 10) == pytest.approx(360.0)
    s = eph.split_longitude(123.5)
    assert (s.sign, s.degrees, s.minutes) == (4, 3, 30)
    assert math.isfinite(eph.sidereal_time(JD))


def test_nan_input_does_not_crash():
    """A NaN date used to segfault the interpreter (0.6.1 and earlier)."""
    nan = float("nan")
    assert math.isnan(eph.delta_t(nan))
    assert math.isnan(eph.ut_to_tt(nan))
    eph.position(eph.Body.SUN, nan)  # NaN in, NaN out: must not crash
    y, m, d = eph.calendar_date(nan)
    assert (y, m) == (0, 0) and math.isnan(d)
    assert eph.rise_set(eph.Body.SUN, eph.RiseEvent.RISE, JD, 0.0, nan) is None
    assert eph.rise_set(eph.Body.SUN, eph.RiseEvent.RISE, nan, 0.0, 51.5) is None


def test_version():
    assert eph.native_version() == eph.__version__
    assert eph.__version__.startswith("1.")
