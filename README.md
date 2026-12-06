# Free-Space Optical Channel Model for Satellite Quantum Links

A Python model of what the **atmosphere does to single photons** travelling between a ground station and a satellite: turbulence profiles, twinkling (scintillation), beam spreading, beam wander and the resulting **fading** of the channel. It also shows how a quantum link can fight that fading with a **prefixed transmittance threshold**.

## Key results

**1. Downlinks beat uplinks by about 15–20 dB.**

![Uplink vs downlink](results/uplink_vs_downlink.png)

| Elevation | Downlink loss | Uplink loss | Uplink beam wander (RMS) |
|---|---|---|---|
| 90° | 19.7 dB | 35.0 dB | 3.0 m |
| 60° | 21.0 dB | 36.9 dB | 3.7 m |
| 40° | 23.6 dB | 40.8 dB | 5.5 m |
| 20° | 29.0 dB | 48.9 dB | 12.1 m |

Turbulence lives in the lowest ~20 km of the atmosphere.

- **Downlink:** the beam crosses ~500 km of vacuum first and only meets turbulence at the very end. It's already metres wide, so turbulence barely changes it, and a 1 m telescope averages out the twinkling. The fading is narrow (blue histogram).
- **Uplink:** turbulence hits the beam right as it leaves the telescope. The small tilts it gets there grow over hundreds of kilometres, so the beam spreads and **wanders** by several metres, much more than the 30 cm satellite telescope. The fading is broad, with deep fades (orange histogram).

**2. Turbulence and twinkling.**

![Turbulence](results/turbulence.png)

- Turbulence strength from the Hufnagel-Valley model, for a typical night and for strong turbulence
- Fried parameter r₀ (the "coherence size" of the atmosphere): about 8.5 cm at zenith at 785 nm on a typical night, falling at low elevation
- Scintillation index: a point detector on the ground sees noticeable twinkling (σ<sub>I</sub>² ~ 0.1–1), while a 1 m telescope reduces it by about 100× through **aperture averaging**

**3. Prefixed threshold: throw away the bad moments.**

![Threshold](results/threshold.png)

A bright classical beacon measures the channel in real time. When the transmittance drops below a threshold, the quantum signals from that moment are discarded, because they are mostly background noise. On a noisy uplink at 40° elevation:

| Background noise | No threshold | With best threshold |
|---|---|---|
| Low (y₀ = 10⁻⁶) | 762 bit/s | 839 bit/s |
| Moderate (y₀ = 10⁻⁵) | **0 bit/s** | **334 bit/s** |
| High (y₀ = 3×10⁻⁵) | 0 bit/s | 56 bit/s |

Discarding the weakest moments can turn a link that gives no key at all into one that works.

## The physics

**Turbulence profile (Hufnagel-Valley):**
C<sub>n</sub>²(h) = 0.00594 (v/27)² (10⁻⁵h)¹⁰ e<sup>−h/1000</sup> + 2.7×10⁻¹⁶ e<sup>−h/1500</sup> + A e<sup>−h/100</sup>

**Fried parameter:** r₀ = [0.423 k² sec ζ ∫ C<sub>n</sub>²(h) dh]<sup>−3/5</sup>

**Rytov variance (slant path):** σ<sub>R</sub>² = 2.25 k<sup>7/6</sup> sec<sup>11/6</sup>ζ ∫ C<sub>n</sub>²(h) h<sup>5/6</sup> dh

**Scintillation index** (weak to strong turbulence; the coefficient c is 1.11 for downlink and 0.56 for uplink):
σ<sub>I</sub>² = exp[0.49σ<sub>R</sub>² / (1 + c σ<sub>R</sub><sup>12/5</sup>)<sup>7/6</sup> + 0.51σ<sub>R</sub>² / (1 + 0.69σ<sub>R</sub><sup>12/5</sup>)<sup>5/6</sup>] − 1

**Aperture averaging (downlink):**
σ<sub>I</sub>²(D) = 8.70 k<sup>7/6</sup> H<sup>5/6</sup> sec<sup>11/6</sup>ζ · Re ∫ C<sub>n</sub>²(h) {[kD²/16L + i h/H]<sup>5/6</sup> − (kD²/16L)<sup>5/6</sup>} dh

**Uplink beam wander:** ⟨r<sub>c</sub>²⟩ = 0.54 L² (λ/2W₀)² (2W₀/r₀)<sup>5/3</sup>

**Fading model:** log-normal intensity for scintillation × Gaussian-beam capture with a Rayleigh-distributed beam offset for wander and pointing jitter.

**Key rate:** asymptotic decoy-state BB84 (Lo, Ma & Chen, 2005), with gains and errors pooled over all kept moments.

## Run it

```bash
pip install -r requirements.txt
python turbulence_profile.py
python uplink_vs_downlink.py
python threshold_demo.py
```

Plots are saved in `results/`. Link parameters (wavelength, telescopes, beam waists, pointing jitter, turbulence profile) are in `fsochannel/links.py`.

## Project structure

```
fsochannel/
  turbulence.py   Cn2 profile, Fried parameter, Rytov variance, scintillation, aperture averaging
  links.py        downlink and uplink models, fading samples
  qkd.py          decoy-state BB84 key rate over a fading channel, prefixed threshold
turbulence_profile.py   turbulence and twinkling vs elevation
uplink_vs_downlink.py   mean loss, beam size and fading distributions
threshold_demo.py       key rate vs threshold
```

## Limitations

- Standard analytic approximations, not wave-optics phase-screen simulation
- The uplink spot size uses Yura's short-term beam formula; no adaptive optics or beam-wander pre-correction
- Clear night sky; no clouds, aerosol models or daylight background
- Asymptotic key rates (no finite-key effects)

## References

- L. C. Andrews and R. L. Phillips, *Laser Beam Propagation through Random Media*, 2nd ed., SPIE Press (2005)
- H.-K. Lo, X. Ma and K. Chen, *Decoy State Quantum Key Distribution*, Phys. Rev. Lett. 94, 230504 (2005)
- G. Vallone et al., *Adaptive real time selection for quantum key distribution in lossy and turbulent free-space channels*, Phys. Rev. A 91, 042320 (2015)
- J.-G. Ren et al., *Ground-to-satellite quantum teleportation*, Nature 549, 70–73 (2017)

## Author

Fatima Tu Zahra, Electrical Engineering undergrad
