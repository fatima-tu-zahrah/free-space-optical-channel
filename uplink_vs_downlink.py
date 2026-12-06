"""Why satellite downlinks beat uplinks: mean loss and fading statistics.

Run:  python uplink_vs_downlink.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fsochannel import LinkConfig, downlink, uplink, sample_transmittance

ELEV_PDT = 40


def db(x):
    return -10 * np.log10(x)


def main():
    os.makedirs("results", exist_ok=True)
    cfg = LinkConfig()
    el = np.linspace(15, 90, 76)
    dn = [downlink(cfg, e) for e in el]
    up = [uplink(cfg, e) for e in el]

    print(f"{'Elevation':>9} | {'Downlink loss':>13} | {'Uplink loss':>11} | {'Uplink beam wander':>18}")
    for e in (90, 60, 40, 30, 20):
        d, u = downlink(cfg, e), uplink(cfg, e)
        print(f"{e:>7} deg | {db(d['eta_mean']):>10.1f} dB | {db(u['eta_mean']):>8.1f} dB | {u['beam_wander']:>15.1f} m")

    rng = np.random.default_rng(0)
    d40, u40 = downlink(cfg, ELEV_PDT), uplink(cfg, ELEV_PDT)
    sd = sample_transmittance(d40, 300_000, rng)
    su = sample_transmittance(u40, 300_000, rng)

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
    ax[0].plot(el, [db(d["eta_mean"]) for d in dn], color="#1d4ed8", label="Downlink (satellite to ground)")
    ax[0].plot(el, [db(u["eta_mean"]) for u in up], color="#c2410c", label="Uplink (ground to satellite)")
    ax[0].invert_yaxis()
    ax[0].set(title="Mean channel loss, 500 km orbit", xlabel="Elevation (deg)", ylabel="Loss (dB)")
    ax[0].legend()

    ax[1].plot(el, [u["short_term_radius"] for u in up], color="#c2410c", ls="--", label="Uplink: instantaneous spot radius")
    ax[1].plot(el, [u["beam_wander"] for u in up], color="#7c3aed", label="Uplink: beam wander (RMS)")
    ax[1].plot(el, [d["short_term_radius"] for d in dn], color="#1d4ed8", ls="--", label="Downlink: spot radius")
    ax[1].axhline(cfg.sat_aperture / 2, color="#6b7280", ls=":", label="Satellite telescope radius")
    ax[1].set(title="Beam size at the receiver", xlabel="Elevation (deg)", ylabel="Metres", yscale="log")
    ax[1].legend(fontsize=8)

    lo = min(np.percentile(db(sd), 0.1), np.percentile(db(su), 0.1))
    hi = np.percentile(db(su), 95)
    bins = np.linspace(lo, hi, 120)
    ax[2].hist(db(sd), bins=bins, density=True, color="#1d4ed8", alpha=0.7, label="Downlink")
    ax[2].hist(db(su), bins=bins, density=True, color="#c2410c", alpha=0.7, label="Uplink")
    ax[2].set(title=f"Fading: distribution of loss at {ELEV_PDT}° elevation",
              xlabel="Instantaneous loss (dB)", ylabel="Probability density")
    ax[2].legend()
    for a in ax:
        a.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig("results/uplink_vs_downlink.png", dpi=130)


if __name__ == "__main__":
    main()
