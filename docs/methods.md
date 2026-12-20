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
