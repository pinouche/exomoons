"""Physical relations used to set search windows, priors and injections."""
import numpy as np

G = 6.674e-11
DAY = 86400.0
AU = 1.495978707e11
M_SUN, R_SUN = 1.98847e30, 6.957e8
M_EARTH, R_EARTH = 5.9722e24, 6.3781e6
M_JUP, R_JUP = 1.89813e27, 7.1492e7

# Prograde moons are stable out to ~0.49 Hill radii (Domingos, Winter & Yokoyama 2006).
HILL_STABLE_FRACTION = 0.4895


def mass_from_radius(rp_re):
    """Mean planet mass [M_earth] from radius [R_earth].

    Inverts the Chen & Kipping (2017) piecewise power law. Above ~10 R_earth the
    relation is degenerate (giant planets all have ~1 R_J), so 1 M_J is assumed.
    """
    r = np.asarray(rp_re, dtype=float)
    m = np.where(r <= 1.2298, (r / 1.008) ** (1 / 0.279), 2.04 * (r / 1.2298) ** (1 / 0.589))
    m = np.where(r >= 10.0, M_JUP / M_EARTH, m)
    return np.where(np.isfinite(r) & (r > 0), m, np.nan)


def semi_major_axis(period_d, mstar_sun):
    """Orbital semi-major axis [m] from Kepler's third law (planet mass neglected)."""
    p = np.asarray(period_d) * DAY
    return (G * np.asarray(mstar_sun) * M_SUN * p**2 / (4 * np.pi**2)) ** (1 / 3)


def hill_time(period_d, mp_me, mstar_sun):
    """Time [days] for the planet to travel one Hill radius along its (circular) orbit.

    t_H = R_H / v_orb = P / (2 pi) * (M_p / 3 M_*)^(1/3). A moon's transit can precede or
    trail the planet's by up to a_moon / v_orb <= 0.49 t_H.
    """
    q = np.asarray(mp_me) * M_EARTH / (3 * np.asarray(mstar_sun) * M_SUN)
    return np.asarray(period_d) / (2 * np.pi) * np.cbrt(q)


def ld_quadratic(teff):
    """Approximate TESS-band quadratic limb darkening (u1, u2) for a dwarf of given Teff.

    Coarse interpolation of Claret (2017)-like values; refined by the global fit when the
    transit has enough signal.
    """
    grid_t = [3000, 3500, 4000, 4500, 5000, 5500, 6000, 6500, 7000, 8000]
    grid_u1 = [0.16, 0.20, 0.38, 0.46, 0.44, 0.40, 0.34, 0.29, 0.25, 0.20]
    grid_u2 = [0.40, 0.37, 0.24, 0.19, 0.20, 0.22, 0.25, 0.27, 0.29, 0.30]
    t = 5500.0 if not np.isfinite(teff) else float(np.clip(teff, 3000, 8000))
    return float(np.interp(t, grid_t, grid_u1)), float(np.interp(t, grid_t, grid_u2))


def u_to_q(u1, u2):
    """Quadratic LD (u1, u2) -> Kipping (2013) q1, q2 in [0, 1]."""
    q1 = (u1 + u2) ** 2
    q2 = u1 / (2 * (u1 + u2)) if (u1 + u2) > 0 else 0.5
    return float(np.clip(q1, 1e-4, 1)), float(np.clip(q2, 1e-4, 1))


def q_to_u(q1, q2):
    s = np.sqrt(q1)
    return 2 * s * q2, s * (1 - 2 * q2)
