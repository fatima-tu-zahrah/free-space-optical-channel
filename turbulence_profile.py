"""How strong is turbulence, and how does it depend on elevation?

Run:  python turbulence_profile.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fsochannel import (hufnagel_valley, fried_parameter, rytov_downlink,
                        scintillation_point, scintillation_downlink_aperture)

LAM = 785e-9
PROFILES = {"Typical night (HV-5/7)": None,
            "Strong turbulence": dict(wind=30.0, a_ground=1.7e-13)}
COLORS = ["#1d4ed8", "#c2410c"]


def main():
    os.makedirs("results", exist_ok=True)
    h = np.linspace(0, 25e3, 2000)
    el = np.linspace(15, 90, 76)
    zen = 90 - el

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
    for (name, prof), c in zip(PROFILES.items(), COLORS):
        ax[0].semilogx(hufnagel_valley(h, **(prof or {})), h / 1e3, color=c, label=name)
        r0 = [100 * fried_parameter(LAM, z, prof) for z in zen]
        ax[1].plot(el, r0, color=c, label=name)
        s_dn = [scintillation_point(rytov_downlink(LAM, z, prof)) for z in zen]
        s_dn_ap = [scintillation_downlink_aperture(LAM, z, 1.0, 500e3, prof) for z in zen]
        s_up = [scintillation_point(rytov_downlink(LAM, z, prof), uplink=True) for z in zen]
        ax[2].semilogy(el, s_up, color=c, ls="-", label=f"Uplink, {name.split(' (')[0].lower()}")
        ax[2].semilogy(el, s_dn, color=c, ls="--", label="Downlink, point detector")
        ax[2].semilogy(el, s_dn_ap, color=c, ls=":", label="Downlink, 1 m telescope")

    ax[0].set(title="Turbulence strength vs altitude", xlabel="$C_n^2$ (m$^{-2/3}$)", ylabel="Altitude (km)")
    ax[1].set(title="Fried parameter $r_0$ at 785 nm", xlabel="Elevation (deg)", ylabel="$r_0$ (cm)")
    ax[2].set(title="Scintillation index (twinkling)", xlabel="Elevation (deg)", ylabel="$\\sigma_I^2$")
    ax[0].legend(); ax[1].legend(); ax[2].legend(fontsize=7, ncol=2)
    for a in ax:
        a.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig("results/turbulence.png", dpi=130)

    print("Fried parameter at zenith (typical night): %.1f cm" % (100 * fried_parameter(LAM, 0)))
    print("Downlink scintillation at 30 deg elevation: point %.3f, 1 m telescope %.4f"
          % (scintillation_point(rytov_downlink(LAM, 60)),
             scintillation_downlink_aperture(LAM, 60, 1.0, 500e3)))


if __name__ == "__main__":
    main()
