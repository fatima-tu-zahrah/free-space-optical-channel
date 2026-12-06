"""Atmospheric turbulence along a slant path between the ground and a satellite.

All formulas follow L. C. Andrews and R. L. Phillips, "Laser Beam Propagation
through Random Media", 2nd ed. (SPIE Press, 2005), chapter 12.
"""
import numpy as np

H_TOP = 30e3          # m, turbulence is negligible above ~30 km
_h = np.linspace(0.0, H_TOP, 6001)


def hufnagel_valley(h, wind=21.0, a_ground=1.7e-14):
    """Refractive-index structure parameter Cn^2(h) in m^(-2/3).

    Default (wind = 21 m/s, A = 1.7e-14) is the standard HV-5/7 profile.
    """
    return (0.00594 * (wind / 27) ** 2 * (1e-5 * h) ** 10 * np.exp(-h / 1000)
            + 2.7e-16 * np.exp(-h / 1500)
            + a_ground * np.exp(-h / 100))


def _cn2(profile):
    return hufnagel_valley(_h, **(profile or {}))


def fried_parameter(wavelength, zenith_deg, profile=None):
    """Atmospheric coherence diameter r0 (m) for a plane wave through the whole atmosphere."""
    k = 2 * np.pi / wavelength
    sec = 1 / np.cos(np.radians(zenith_deg))
    integral = np.trapezoid(_cn2(profile), _h)
    return (0.423 * k**2 * sec * integral) ** (-3 / 5)


def rytov_downlink(wavelength, zenith_deg, profile=None):
    """Rytov variance for a downlink (plane wave arriving at the ground)."""
    k = 2 * np.pi / wavelength
    sec = 1 / np.cos(np.radians(zenith_deg))
    integral = np.trapezoid(_cn2(profile) * _h ** (5 / 6), _h)
    return 2.25 * k ** (7 / 6) * sec ** (11 / 6) * integral


def scintillation_point(sigma_r2, uplink=False):
    """Scintillation index of a point receiver, valid from weak to strong turbulence.

    sigma_r2 is the slant-path Rytov variance (rytov_downlink). For an uplink the
    first coefficient changes from 1.11 to 0.56.
    """
    s125 = sigma_r2 ** (6 / 5)
    c = 0.56 if uplink else 1.11
    return np.exp(0.49 * sigma_r2 / (1 + c * s125) ** (7 / 6)
                  + 0.51 * sigma_r2 / (1 + 0.69 * s125) ** (5 / 6)) - 1


def scintillation_downlink_aperture(wavelength, zenith_deg, aperture_d, sat_altitude, profile=None):
    """Aperture-averaged scintillation index for a downlink (weak fluctuations).

    sigma_I^2(D) = 8.70 k^(7/6) H^(5/6) sec^(11/6)(z)
                   * Re Int Cn^2(h) { [kD^2/16L + i h/H]^(5/6) - [kD^2/16L]^(5/6) } dh
    which reduces to the Rytov variance when D -> 0.
    """
    k = 2 * np.pi / wavelength
    sec = 1 / np.cos(np.radians(zenith_deg))
    path = sat_altitude * sec
    alpha = k * aperture_d**2 / (16 * path)
    kernel = np.real((alpha + 1j * _h / sat_altitude) ** (5 / 6) - alpha ** (5 / 6))
    integral = np.trapezoid(_cn2(profile) * kernel, _h)
    return 8.70 * k ** (7 / 6) * sat_altitude ** (5 / 6) * sec ** (11 / 6) * integral
