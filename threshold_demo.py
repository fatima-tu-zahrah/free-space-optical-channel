"""Prefixed-threshold technique: keep only the moments when the channel is good.

A bright classical beacon measures the transmittance in real time. Quantum
signals received while the channel is below a threshold are discarded.

Run:  python threshold_demo.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fsochannel import LinkConfig, uplink, sample_transmittance, DecoyParams, pooled_key_rate

ELEV = 40
NOISE = {"Low background (y0 = 1e-6)": 1e-6,
         "Moderate background (y0 = 1e-5)": 1e-5,
         "High background (y0 = 3e-5)": 3e-5}
COLORS = ["#0d9488", "#7c3aed", "#c2410c"]


def main():
    os.makedirs("results", exist_ok=True)
    link = uplink(LinkConfig(), ELEV)
    eta = sample_transmittance(link, 400_000, np.random.default_rng(1))
    keep_frac = np.linspace(1.0, 0.03, 60)
    thresholds = np.quantile(eta, 1 - keep_frac)

    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    print(f"Uplink at {ELEV} deg elevation, mean loss {-10*np.log10(link['eta_mean']):.1f} dB")
    for (name, y0), c in zip(NOISE.items(), COLORS):
        p = DecoyParams(y0=y0)
        rates = np.array([pooled_key_rate(eta, p, t) for t in thresholds])
        base = pooled_key_rate(eta, p)
        best = rates.argmax()
        print(f"  {name:32s}: no threshold {base:7.0f} bit/s -> with threshold {rates[best]:7.0f} bit/s "
              f"(keeping {100*keep_frac[best]:.0f} % of the time)")
        ax.plot(100 * keep_frac, rates, color=c, label=name)
        ax.plot(100 * keep_frac[best], rates[best], "o", color=c)
    ax.set(title=f"Prefixed threshold on a turbulent uplink ({ELEV}° elevation)",
           xlabel="Fraction of time kept (%)  ← stricter threshold", ylabel="Secure key rate (bit/s)")
    ax.invert_xaxis()
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig("results/threshold.png", dpi=130)


if __name__ == "__main__":
    main()
