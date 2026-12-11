# Adaptive Gravity (ARP-Driven) – Galaxy Rotation Simulation

This project implements an **adaptive gravity model** inspired by the Adaptive Resistance Principle (ARP), applied to galactic rotation curves.

## 📐 Model Summary

- Gravity evolves dynamically as:
  \[ \dot{G}(r,t) = \alpha \rho(r)^2 - \mu G(r,t) \]
- Enforces a pivot at radius \( R_0 = 8 \text{ kpc} \) where all rotation curves cross (set by equilibrium \( G = G_N \)).
- Memory decay \( \mu = 1/T_0 \), where \( T_0 = 2\pi R_0 / V_0 \).
- Uses realistic Milky Way-style mass model:
  - **Hernquist bulge**
  - **Exponential disk** (with vertical scale height for 3D density)

## 📊 Outputs

- `bulge_disk_adaptive_rotation.csv` — Full output table
- `rotation_curve_bulge_disk.png` — Rotation curve at \( t = 2T_0 \)
- `acceleration_profile_adaptive.png` — Acceleration curve with MOND \( a_0 \) overlay

## 🧠 How to Use

1. Run `adaptive_gravity_sim.py` to reproduce all outputs.
2. Edit `μ`, `D`, or mass model parameters to explore different behaviors.
3. Compare with observed galaxies (e.g., SPARC) for fitting tests.

## 📎 Files

- `adaptive_gravity_sim.py` — Python simulation code
- `rotation_curve_bulge_disk.png` — Output figure (velocity)
- `acceleration_profile_adaptive.png` — Output figure (acceleration)
- `bulge_disk_adaptive_rotation.csv` — Results table
- `README.md` — This file

---

Built by @RDM3DC • Aug 2025


## AMG mathematical research boundary (2026-12-11)

Distinguish the historical adaptive gravitational parameter from Newton's G_N, Einstein tensor and ARP conductance. K=8pi G_N and Ghat=16pi G_N are conventional normalizations. The unconstrained Lorentzian tensor action proposed in Round 7 is rejected for ghosts; the formal trace-free Ricci observation cannot detect Ricci-flat Weyl curvature and does not establish permanent shear. No modification to the galaxy simulation or new empirical gravity claim.

[Canonical AMG symbol extension](https://github.com/RDM3DC/canonical-core/blob/a48d648a5f6387ae9512f027520c84869c34535f/docs/amg-symbol-registry-v1.md) · [AMG01–06 research record and corrected negative results](https://github.com/RDM3DC/Groks-Matrix-PI_a/blob/29c20648f56035a9bb7132895998fc9c1534b029/README.md). AMG05: 10/10 restricted smooth-near-repeat checks; AMG06 corrected: 6/9, zero successful recoveries in 192 probes, all three efficiency/generalization targets failed. These are synthetic scalar solver results, not new geometry or physics.
