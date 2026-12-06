"""Decoy-state BB84 over a fading channel, with and without a prefixed threshold.

The key is computed from statistics pooled over many transmittance samples,
as in a real experiment: gains and errors are averaged, then the key formula
is applied once (Lo, Ma & Chen 2005, asymptotic).

Prefixed-threshold technique (Vallone et al., PRA 91, 042320, 2015): a bright
classical beacon measures the channel in real time. Moments when the
transmittance is below a threshold are discarded, because they contribute
mostly background noise. This can raise the key rate, or create a key where
there was none.
"""
from dataclasses import dataclass
import numpy as np


@dataclass
class DecoyParams:
    mu: float = 0.5
    rep_rate: float = 100e6
    y0: float = 1e-6            # background + dark count probability per pulse
    e_misalign: float = 0.01
    f_ec: float = 1.16
    q_sift: float = 0.5


def h2(x):
    x = np.clip(x, 1e-12, 1 - 1e-12)
    return -x * np.log2(x) - (1 - x) * np.log2(1 - x)


def pooled_key_rate(eta_samples, p: DecoyParams = DecoyParams(), threshold=None):
    """Key bits per second, using only samples with eta >= threshold (all if None)."""
    eta = np.asarray(eta_samples, float)
    keep = np.ones(eta.size, bool) if threshold is None else eta >= threshold
    if not keep.any():
        return 0.0
    duty = keep.mean()
    e = eta[keep]

    q_mu = p.y0 + 1 - np.exp(-e * p.mu)
    eq_mu = 0.5 * p.y0 + p.e_misalign * (1 - np.exp(-e * p.mu))
    y1 = p.y0 + e
    q1 = y1 * p.mu * np.exp(-p.mu)
    e1q1 = (0.5 * p.y0 + p.e_misalign * e) * p.mu * np.exp(-p.mu)

    Q, EQ, Q1, E1Q1 = q_mu.mean(), eq_mu.mean(), q1.mean(), e1q1.mean()
    E, e1 = EQ / Q, E1Q1 / Q1
    r = p.q_sift * (Q1 * (1 - h2(e1)) - p.f_ec * Q * h2(E))
    return max(r, 0.0) * duty * p.rep_rate
