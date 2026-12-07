# Frozen status table

> **Correction (2026-12-06):** every number or significance statement in this note that comes from our `lattice-mc` runs has error bars pending recheck (unfreeze gate); see `EVIDENCE_REGISTER.md`.


The entries below are compatible with, and not derived from, a single picture of the infrared. No common curvature sign or common normal form is claimed.

| Entry | Observable / object | Status |
|---|---|---|
| Spontaneous breaking of \(\mathbb{Z}_N\) centre symmetry above \(T_c\) | Polyakov loop; control parameter \(T\) | Controlled and established. Centre symmetry unbroken below \(T_c\) (confined), spontaneously broken above \(T_c\) (deconfined). Symmetric point unstable above \(T_c\), stable below. Sharp transition only in infinite volume; order depends on \(N\) (second order for SU(2), first order for SU(3) and higher). |
| Zero-temperature lattice spectra, string tension, \(\chi_t\) | Continuum-extrapolated pure-gauge measure | Controlled for glueball masses and \(\sigma\). For \(\chi_t\) the pure-gauge quantity is controlled, with the stated systematic spread arising from gradient-flow or similar smoothing and from inter-group precision differences. Not an instability statement; no collective coordinate \(x\) or curvature \(a\). |
| FRG background-field curvature | \(\Gamma_k[\bar A]\) inside a truncation, fixed gauge, \(k>0\) | Truncation-dependent. Savvidy-type instability of the perturbative vacuum. Not the curvature of the convex 1PI effective action. |
| Instanton measure | One-loop semi-classical integral over size | Semi-classical, limited validity. Infrared growth terminates where the approximation breaks down (Landau pole). |
| Deformed Yang–Mills on \(\mathbb{R}^3\times S^1\) | Centre-symmetric deformation; control parameter = deformation coupling | Semi-classical and controlled on the small circle. Link to \(\mathbb{R}^4\) unproven. |
| Any zero-temperature analogue of an unstable symmetric point | — | Open. At \(T=0\) the centre symmetry is already unbroken in the confined vacuum, so the natural symmetric point is the vacuum itself. A different symmetry or control parameter would be required. |

## Normal-form remark

Without a \(\mathbb{Z}_2\) the generic local form at a degenerate critical point is a fold (one control parameter). A cusp appears only when the cubic coefficient is also tuned to zero by a second independent knob. No such pair of knobs is identified at zero temperature.

## Rate-function remark

The infinite-volume rate function is convex, so \(a\ge 0\). A flat region is the signature of a first-order transition (Maxwell construction): the finite-volume rate function is non-convex and its infinite-volume limit is the convex hull. This is the standard lattice description of the deconfinement transition.

## Opening sentence

The ledger records probes that are compatible with, and not derived from, a single infrared picture. The only fully controlled sign change is the spontaneous breaking of \(\mathbb{Z}_N\) centre symmetry above \(T_c\). Everything else remains subordinate to the existence of a continuum measure and to the open status of any zero-temperature analogue.

## Correction (2026-12-05)
The frozen table above is left unchanged. Evidence status of its rows, from our measurements and checks (details in `EVIDENCE_REGISTER.md`):
- Z_N breaking row: the Polyakov-loop curvature changes sign at deconfinement in our data (SU(2) between β = 2.25 and 2.30; SU(3) between 5.68 and 5.72, with a non-ergodicity caveat). That "only" this sign change is controlled cannot be tested by us.
- Order of the transition: second order for SU(2) and first order for SU(3) are literature statements. Our Nt = 4, Ns ≤ 10 SU(3) runs can neither confirm nor refute first order (expected dip 0.13/0.24/0.37 at Ns = 6/8/10 is below the pipeline's detection power; [RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md) §7d).
- FRG row: "Savvidy-type instability" is an interpretation not made by Horak et al.; UNVERIFIED. ~~The row "no collective coordinate x or curvature a" for lattice spectra agrees with our data.~~ Nothing in our data contradicts the row "no collective coordinate x or curvature a" for lattice spectra (no test applied). *(Correction 2026-12-06)*
- Normal-form remark and rate-function remark: standard statements, not tested by us (we have one control parameter, β).

**Correction (2026-12-05, papers checked) (Savvidy, EGP, D(0), DSE).** "Savvidy-type instability of the perturbative vacuum" in the FRG row: Savvidy 1977 (Phys. Lett. B 71, 133) is a one-loop colour-magnetic-background result that is unstable via the Nielsen–Olesen tachyonic mode; the FRG potentials (Eichhorn–Gies–Pawlowski arXiv:1010.2153; Horak et al. arXiv:2201.09747) use a stable self-dual background. The identification is UNSOURCED (details in `ledger_restructure.md`). Landau-gauge D(0) and DSE decoupling statements: see the dated notes in `lattice_gauge_theory.md` and `FRG_curvature_diagnostics.md`.
