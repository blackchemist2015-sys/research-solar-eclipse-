"""Local circumstances of the total solar eclipse of 2 August 2027.

Positions: JPL DE421 (pip package `de421`). Lunar radius: k = 0.2725076 for the
partial phases and k = 0.272281 for totality (the NASA/Espenak convention).
Smooth lunar limb, 100 m elevation. Usage: python local_circumstances.py > sites.csv
"""
import csv
import sys

import astropy.units as u
import de421
import numpy as np
from astropy.coordinates import AltAz, EarthLocation, get_sun
from astropy.time import Time, TimeDelta
from astropy.utils import iers
from jplephem.ephem import Ephemeris

iers.conf.auto_download = False
iers.conf.iers_degraded_accuracy = "ignore"

EPH = Ephemeris(de421)
C_KM_S = 299792.458
R_EARTH = 6378.137
R_SUN = 959.63 / 206264.806 * 149597870.7
K_PARTIAL, K_TOTAL = 0.2725076, 0.272281
T0 = Time("2027-08-02 07:00:00", scale="utc")

# Confirmed: Bahariya, Luxor. Tentative: Sfax, Jeddah (city coordinates, not surveyed).
SITES = {
    "Sfax (tentative)": (34.740, 10.760),
    "Bahariya": (28.350, 28.870),
    "Luxor": (25.687, 32.640),
    "Jeddah (tentative)": (21.540, 39.170),
}


def earth(tdb):
    return EPH.position("earthmoon", tdb) - EPH.position("moon", tdb) / (1 + EPH.EMRAT)


def apparent(body, observer, tdb):
    """Light-time corrected vector from observer to body (km)."""
    tau = 0.0
    for _ in range(3):
        vec = body(tdb - tau / 86400) - observer
        tau = np.linalg.norm(vec, axis=0) / C_KM_S
    return vec


def geometry(loc, seconds):
    t = T0 + TimeDelta(seconds, format="sec")
    tdb = np.atleast_1d(t.tdb.jd)
    observer = earth(tdb) + loc.get_gcrs_posvel(t)[0].xyz.to_value(u.km)
    sun = apparent(lambda x: EPH.position("sun", x), observer, tdb)
    moon = apparent(lambda x: earth(x) + EPH.position("moon", x), observer, tdb)
    sep = np.arctan2(np.linalg.norm(np.cross(sun.T, moon.T), axis=1), (sun * moon).sum(0))
    d_sun, d_moon = np.linalg.norm(sun, axis=0), np.linalg.norm(moon, axis=0)
    return sep, np.arcsin(R_SUN / d_sun), d_moon


def crossings(x, y):
    i = np.where(np.sign(y[:-1]) != np.sign(y[1:]))[0]
    return x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i])


def circumstances(lat, lon, height=100.0):
    loc = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, height * u.m)
    s = np.arange(0, 5 * 3600, 5.0)
    sep, r_sun, d_moon = geometry(loc, s)
    partial = crossings(s, sep - r_sun - np.arcsin(K_PARTIAL * R_EARTH / d_moon))
    fine = np.arange(s[sep.argmin()] - 300, s[sep.argmin()] + 300, 1.0)
    sep, r_sun, d_moon = geometry(loc, fine)
    total = crossings(fine, sep - (np.arcsin(K_TOTAL * R_EARTH / d_moon) - r_sun))
    mid = T0 + TimeDelta(fine[sep.argmin()], format="sec")
    sun = get_sun(mid).transform_to(AltAz(obstime=mid, location=loc))
    return partial, total, mid, sun


def hms(seconds):
    return (T0 + TimeDelta(seconds, format="sec")).iso[11:19]


if __name__ == "__main__":
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("site lat lon C1_UTC C2_UTC mid_UTC C3_UTC C4_UTC totality_s sun_alt_deg sun_az_deg".split())
    for name, (lat, lon) in SITES.items():
        p, t, mid, sun = circumstances(lat, lon)
        out.writerow([name, lat, lon, hms(p[0]), hms(t[0]), mid.iso[11:19], hms(t[1]), hms(p[1]),
                      round(t[1] - t[0]), f"{sun.alt.deg:.1f}", f"{sun.az.deg:.1f}"])
