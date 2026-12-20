# Methods

[README](../README.md) · [Guide](guide.md) · [Accuracy](accuracy.md) · [Data files](data.md) · [Methods](methods.md)

## Theories and models

Internally it evaluates:

* **VSOP87D** (Bretagnon & Francou, 1988) for Mercury…Neptune — the
  IMCCE coefficient tables (23,189 terms in full) for heliocentric spherical
  coordinates in the *mean ecliptic and equinox of date*.
* **ELP2000-82B** (Chapront-Touze & Chapront) full lunar theory for the
  Moon; ~0.1" near J2000, growing to a few arcseconds at the range edges
  because its constants are fitted to DE200/LE200.
* Compact Chebyshev series for Ceres/Pallas/Juno/Vesta/Chiron fitted to JPL
  Horizons (public data), heliocentric fit error <0.03" over 1600-2500
  (Horizons' span for them).  Apparent positions match Horizons to ~0.02".
* Chebyshev intervals for Pluto fitted to JPL DE440 (0.03" over 1550-2650),
  and DE440 corrections for VSOP87D and ELP2000-82B over 1550-2650.
* **IAU 2000B** nutation (77 terms), a rotation from the series' native
  IAU-1976 frame to the **IAU-2006** ecliptic of date (the frame Swiss
  Ephemeris and JPL Horizons use), and a yearly ΔT table for UT↔TT
  (IERS observations; Stephenson, Morrison & Hohenkerk 2016 before 1973
  and as the forecast to 2150; Espenak–Meeus polynomials outside
  1620–2150).

Angles are radians, distances are AU, and time is Julian Date (TT or UT).

The house cusps are computed from the local sidereal frame: the RAMC
(Greenwich apparent sidereal time plus the east longitude), the latitude
and the true obliquity.  `eph_houses` derives that frame from the time and
place; `eph_houses_armc` takes it as given, through the same code.

## House systems

The house systems of 1.1 (`src/houses_more.cpp`) are computed from their
published geometric definitions, as unit vectors in the equatorial frame of
date, from the RAMC, the latitude and the true obliquity:

* **Sripati** (Sripati, *Sripati Paddhati*, 11th century): each cusp is the
  midpoint of two consecutive Porphyry cusps.
* **Pullen sinusoidal delta** (W. Pullen, Astrolog 5.x, 1994; also
  "Neo-Porphyry"): in a quadrant of Q°, the middle house is
  30° + (Q − 90°)/2 and the outer two 30° + (Q − 90°)/4; where the middle
  house would be negative it is 0° and the outer two Q/2 each.
* **Pullen sinusoidal ratio** (W. Pullen, 2016): outer houses r·x and the
  middle one x, with x(2r + 1) = Q and r³x(2 + r) = 180° − Q, solved for r
  by bisection.
* **Carter poli-equatorial** (C. E. O. Carter, *Essays on the Foundations
  of Astrology*, 1947): the equator in twelve 30° arcs from the
  Ascendant's right ascension; each cusp is the ecliptic point with that
  right ascension.
* **Krusinski–Pisa–Goelzer** (B. Krusinski, 1995): the great circle
  through the Ascendant and the zenith in twelve 30° arcs (1 at the
  Ascendant, 10 at the zenith); each point is carried to the ecliptic along
  its hour circle.
* **APC, Ascendant parallel circle** (L. Knegt, Werkgemeenschap van
  Astrologen): the Ascendant's parallel of declination in six equal
  hour-angle parts above and six below the horizon; each cusp is where the
  great circle through the north and south points of the horizon and a
  division point meets the ecliptic.
* **Horizon** (azimuthal): the horizon in twelve 30° azimuths, 1 due east,
  10 due south, 7 due west, 4 due north (mirrored on and south of the
  equator); each cusp is where the vertical circle of that azimuth meets
  the ecliptic, on that azimuth's side.  Where the MC culminates on the
  other side of the zenith (in the tropics) the circle of cusps turns by
  six houses so that cusp 10 stays on the MC's side.

`tests/test_houses.cpp` checks each against its definition (to 0.00001″)
over 1600–2600 at latitudes up to ±85°.

## The interpolated lunar apogee

`EPH_INTP_LILITH` (`src/apsides.cpp`) is a curve through the Moon's
actual apogees.  Each apogee is found from the Moon's own theory: the
instant, within eight days of the mean passage (the Moon's mean anomaly at
180°, Meeus (47.4)), where the geocentric distance rate changes from
positive to negative, bracketed in 2-day steps and refined by false
position (Illinois) to 1e-8 day.  There the Moon's longitude and latitude,
less the mean apogee's (Meeus ch. 47), are the curve's values.

The passages alone are too sparse to interpolate: they come once an
anomalistic month, and the apse line's largest perturbations have periods
close to that.  So the longitude is

    mean apogee(t) + S(t) + R(t)

* S is a fixed series in three slowly varying arguments — φ, the mean
  Sun's longitude (Meeus 25.2) less the mean apogee; M, the Sun's mean
  anomaly (Meeus 25.3); and ω, the mean node less the mean apogee — with
  the terms 1, sin/cos kφ and sin/cos(kφ ± M) for k = 1…8, sin/cos M and
  sin/cos(2ω + jφ) for j = −2, 0, 2 (57 coefficients).
  `tools/fit_apsides.cpp` fits it by least squares to the deviation at all
  14,583 apogees of 1550–2650 (rms 1.75′); `make apsides` regenerates
  `src/apsides_fit.h` from the library's own Moon, so the fit depends on
  nothing outside it.
* R is the deviation the series leaves at the six apogees nearest t,
  interpolated by a Lagrange polynomial (Meeus ch. 3), so the curve passes
  exactly through every apogee whatever the series.

The latitude is the mean apogee's plus the Moon's deviation from it at the
same six apogees, interpolated the same way.  The speeds are the central
difference of the same polynomial over ±0.01 day; the apparent position
adds nutation.  The perigee is not offered: its perturbations are several
times larger and this series does not carry them between perigees.

## Calendars

`eph_julian_date` and `eph_calendar_date` follow Meeus (*Astronomical
Algorithms*, ch. 7), switching from the Julian to the Gregorian calendar
at 1582-10-15.  The proleptic calendars of `eph_julian_date_calendar` and
`eph_calendar_date_calendar` count whole cycles from a March-based year
(the leap day ends it): 146,097 days per 400 Gregorian years, 1,461 days
per 4 Julian years, with floor division so that negative (astronomical)
years need no special case — the method of H. Hinnant,
"chrono-Compatible Low-Level Date Algorithms" (2013).  The epochs are
JD 2440587.5 (Gregorian 1970-01-01) and JD 1721117.5 (Julian March of
year 0).  `tests/test_time.cpp` checks Meeus' examples, the reform and its
later adoptions, leap days, and round trips over JD −10⁷ … 2·10⁷.

## References

* P. Bretagnon, G. Francou, *Astron. Astrophys.* **202**, 309 (1988).
* J. Meeus, *Astronomical Algorithms*, 2nd ed. (Willmann-Bell, 1998).
* F. Espenak, J. Meeus, *Five Millennium Canon of Solar Eclipses*, NASA/TP-2006-214141;
  *Five Millennium Canon of Lunar Eclipses*, NASA/TP-2009-214172 (the
  catalogues are the eclipse test reference, `tools/make_nasa_eclipse_reference.py`).
* P. K. Seidelmann (ed.), *Explanatory Supplement to the Astronomical
  Almanac* (University Science Books, 1992), ch. 8.

## Data sources

The data the library and its data files are built from:

* JPL DE440 / DE440s and Horizons, NASA's eclipse catalogues: US
  government works, public domain.
* VSOP87 and ELP2000-82B (IMCCE, Bureau des longitudes): published
  theories, free to use with citation.
* Hipparcos new reduction (ESA; van Leeuwen 2007), SIMBAD radial
  velocities (CDS, Strasbourg), IAU Working Group on Star Names: free to
  use with acknowledgement.
* The *Indian Astronomical Ephemeris* (Positional Astronomy Centre, IMD):
  used only as test reference for the Lahiri ayanamsa.

The tests compare against JPL DE440 (via Skyfield and ERFA), NASA's
eclipse catalogues, the Indian Astronomical Ephemeris and independent
implementations in `tools/`; no third-party code is included.
