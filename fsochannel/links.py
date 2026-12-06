"""Uplink and downlink optical channels, including turbulence-induced fading.

Downlink (satellite -> ground): the beam travels through vacuum first and only
meets turbulence in the last ~20 km. The beam is already wide, so turbulence
barely spreads it. Fading comes from scintillation (twinkling), which a large
ground telescope averages out.

Uplink (ground -> satellite): turbulence acts right at the transmitter, the
"shower-curtain effect". It tilts and breaks up the beam at the start, and
those angle errors grow over hundreds of km: extra beam spreading plus
random beam wander across the satellite's small receiver.
"""
from dataclasses import dataclass
import numpy as np

from .turbulence import (fried_parameter, rytov_downlink, scintillation_point,
                         scintillation_downlink_aperture)

R_EARTH = 6371e3


def slant_range(altitude, elevation_deg):
    el = np.radians(elevation_deg)
    r = R_EARTH + altitude
    return np.sqrt(r**2 - (R_EARTH * np.cos(el)) ** 2) - R_EARTH * np.sin(el)


@dataclass
class LinkConfig:
    wavelength: float = 785e-9
    sat_altitude: float = 500e3
    ground_aperture: float = 1.0        # m, ground telescope diameter
    sat_aperture: float = 0.30          # m, satellite telescope diameter
    sat_tx_waist: float = 0.05          # m, beam waist sent by the satellite
    ground_tx_waist: float = 0.10       # m, beam waist sent by the ground station
    pointing_jitter: float = 1.0e-6     # rad RMS, tracking error of the transmitter
    zenith_transmission: float = 0.80   # clear-sky absorption/scattering at zenith
    eta_receiver: float = 0.20          # optics + detector efficiency of the receiver
    profile: dict = None                # Hufnagel-Valley settings, None = HV-5/7


def _gaussian_capture(radius, w):
    return 1 - np.exp(-2 * radius**2 / w**2)


def _diffraction_width(w0, wavelength, distance):
    z_r = np.pi * w0**2 / wavelength
    return w0 * np.sqrt(1 + (distance / z_r) ** 2)


def downlink(cfg: LinkConfig, elevation_deg):
    """Mean transmittance and fading statistics of a satellite-to-ground link."""
    zen = 90 - elevation_deg
    L = slant_range(cfg.sat_altitude, elevation_deg)
    w_st = _diffraction_width(cfg.sat_tx_waist, cfg.wavelength, L)   # turbulence spreads it negligibly
    wander2 = 2 * (L * cfg.pointing_jitter) ** 2                     # radial mean-square, from pointing jitter
    w_lt = np.sqrt(w_st**2 + 2 * wander2)
    eta_geo = _gaussian_capture(cfg.ground_aperture / 2, w_lt)
    eta_atm = cfg.zenith_transmission ** (1 / np.sin(np.radians(elevation_deg)))
    sigma_i2 = scintillation_downlink_aperture(cfg.wavelength, zen, cfg.ground_aperture,
                                               cfg.sat_altitude, cfg.profile)
    return dict(range=L, beam_radius=w_lt, short_term_radius=w_st, beam_wander=np.sqrt(wander2),
                eta_mean=eta_geo * eta_atm * cfg.eta_receiver, scintillation=sigma_i2)


def uplink(cfg: LinkConfig, elevation_deg):
    """Mean transmittance and fading statistics of a ground-to-satellite link."""
    zen = 90 - elevation_deg
    L = slant_range(cfg.sat_altitude, elevation_deg)
    r0 = fried_parameter(cfg.wavelength, zen, cfg.profile)
    w0, lam = cfg.ground_tx_waist, cfg.wavelength

    w_diff = _diffraction_width(w0, lam, L)
    x = (2 * w0 / r0) ** (5 / 3)
    # short-term spot (Yura): diffraction broadened by small-scale turbulence
    w_st = w_diff * np.sqrt(1 + x * (1 - 0.62 * (r0 / (2 * w0)) ** (1 / 3)) ** (6 / 5))
    # beam wander, radial mean-square <r_c^2> (Andrews & Phillips, uplink)
    rc2 = 0.54 * L**2 * (lam / (2 * w0)) ** 2 * x
    wander2 = rc2 + 2 * (L * cfg.pointing_jitter) ** 2
    w_lt = np.sqrt(w_st**2 + 2 * wander2)            # long-term (time-averaged) spot
    eta_geo = _gaussian_capture(cfg.sat_aperture / 2, w_lt)
    eta_atm = cfg.zenith_transmission ** (1 / np.sin(np.radians(elevation_deg)))
    sigma_r2 = rytov_downlink(lam, zen, cfg.profile)
    return dict(range=L, beam_radius=w_lt, short_term_radius=w_st, beam_wander=np.sqrt(wander2),
                eta_mean=eta_geo * eta_atm * cfg.eta_receiver,
                scintillation=scintillation_point(sigma_r2, uplink=True), r0=r0)


def sample_transmittance(link, n, rng=None, include_wander=True, cfg=None):
    """Random transmittance samples (probability distribution of transmittance).

    Scintillation: log-normal intensity with unit mean and variance sigma_I^2.
    Beam wander (uplink): the beam centre lands a Rayleigh-distributed distance r
    from the receiver; collected fraction ~ exp(-2 r^2 / W_ST^2).
    """
    rng = rng or np.random.default_rng()
    s2 = np.log1p(link["scintillation"])
    intensity = rng.lognormal(-s2 / 2, np.sqrt(s2), n)
    if include_wander and link["beam_wander"] > 0:
        sigma = link["beam_wander"] / np.sqrt(2)
        r = np.hypot(rng.normal(0, sigma, n), rng.normal(0, sigma, n))
        wander = np.exp(-2 * r**2 / link["short_term_radius"] ** 2)
        wander /= wander.mean()
        intensity = intensity * wander
    return link["eta_mean"] * intensity
