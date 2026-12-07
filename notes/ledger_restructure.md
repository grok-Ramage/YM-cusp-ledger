# Ledger restructure: observable / object / status

> **Correction (2026-12-06):** every number or significance statement in this note that comes from our `lattice-mc` runs has error bars pending recheck (unfreeze gate); see `EVIDENCE_REGISTER.md`.


## Convexity scope

The full 1PI effective action is a Legendre transform and is therefore convex in the infinite-volume limit. At finite volume, or in the presence of a background field, the statement requires care. In a gauge theory the effective action is gauge-fixed; convexity is a property of \(\Gamma[\bar A]\) at fixed gauge, not of a gauge-invariant potential. All FRG curvature statements below are understood to be at fixed gauge and inside a truncation.

## Corrected entries

| Observable | Object that carries the claim | Status |
|---|---|---|
| Glueball masses, string tension | Lattice-regularised pure-gauge measure after continuum extrapolation | Lattice-controlled. Positive string tension is evidence of confinement, not a theorem of a mass gap. No collective coordinate \(x\) and no curvature \(a\). |
| Continuum \(\chi_t\) | Same lattice measure (gradient-flow or spectral-projector definition) | Lattice-controlled. Non-zero \(\chi_t\) is tied to the \(\eta'\) mass via Witten–Veneziano and to the structure of topological sectors. It is consistent with confinement but is not a statement about the glueball spectrum. Separate from the mass and string-tension line. |
| Running curvature \(a(k)\) | Background-field effective average action \(\Gamma_k[\bar A]\) inside a chosen truncation and at fixed gauge | Truncation- and gauge-dependent. Meaningful only for \(k>0\) or for a background-field action that is not a Legendre transform. Best read as a Savvidy-type instability of the perturbative vacuum. |
| Instanton density / semi-classical \(\chi_t\) | Classical measure on the ADHM or fractional-instanton moduli space | Semi-classical. Integral over size \(\rho\) uncontrolled (infrared divergence under one-loop running). |
| Fractional charge on small \(S^1\) | Self-dual solutions of deformed Yang–Mills on \(\mathbb{R}^3\times S^1\) | Semi-classical and controlled on the small circle. Smooth connection to \(\mathbb{R}^4\) not proved. |
| Moduli-space metric (instanton centre) | ADHM hyperKähler quotient | Classical. Curvature with respect to the centre vanishes by translation invariance. Not the ledger’s \(x\). |

## What the ledger records

The entries are compatible with, and do not contradict, an infrared measure that is gapped and topologically active. They are not three measurements of one common quantity. In particular:
- lattice: positive gap-like scales (masses, \(\sigma\), \(\chi_t\)), with no \(x\) or \(a\);
- FRG: instability of the perturbative vacuum inside one truncation and at fixed gauge;
- semi-classical: a measure whose infrared behaviour is uncontrolled.

The opening claim is therefore weakened from “records the same qualitative fact” to “is compatible with / does not contradict”.

## Ledger rule (revised)

State the observable, the precise object (functional, scale, gauge, truncation), and the status. Name the gauge-fixing when convexity or curvature is discussed. Keep \(\chi_t\) on its own line. Do not equate a background-field curvature at finite \(k\) with the curvature of the Legendre-transformed effective action.

## Correction (2026-12-05)
- Row "Running curvature a(k)": the phrase "Best read as a Savvidy-type instability of the perturbative vacuum" is an interpretation. Horak et al. (arXiv:2201.09747) do not use it (no mention of Savvidy or instability in the text). Label: UNVERIFIED interpretation. **Updated (2026-12-05, papers checked): see the next paragraph.**
- "lattice: ... with no x or a" (above) ~~agrees with our measurements:~~ is not contradicted by our measurements (no test applied; error bars pending recheck (unfreeze gate)): *(Correction 2026-12-06)* no scaling-region curvature a exists to report, and our own fixed-origin and sample-centred loop curvatures are positive for R ≤ 4, β ≤ 6, L ≤ 12 ([RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md)). The notes lattice_gauge_theory.md, lattice_QCD_results.md and topological_charge_quark_mass.md contradicted this line; they now carry dated corrections.

**Correction (2026-12-05, papers checked): "Savvidy-type instability", PARTLY.**
- *What is documented.* G. K. Savvidy, Phys. Lett. B 71, 133 (1977), DOI 10.1016/0370-2693(77)90759-6 (abstract read via INSPIRE; full text not read): radiative corrections to massless Yang–Mills theory lead to an instability of the vacuum state, due to infrared singularities. Eichhorn–Gies–Pawlowski (arXiv:1010.2153, Sect. IV and Sect. II, refs. [47, 60]) state that the one-loop effective action for a **colour-magnetic** background has a non-trivial minimum (the "Savvidy vacuum"), but that the configuration is unstable because of the tachyonic Nielsen–Olesen mode, which is why they use instead "the only known stable constant background field, a covariantly-constant selfdual background".
- *What is not documented.* The FRG potentials of Eichhorn et al. and of Horak et al. (arXiv:2201.09747, self-dual field strength, eq. 10) are computed on that stable self-dual background, which has no tachyonic mode. Neither paper calls its running curvature a Savvidy instability. Eichhorn et al. say only that their fit eq. (34), W = aF² ln(bF²), is "inspired by the corresponding one-loop results [60]". Identifying the FRG a(k) with Savvidy's instability is therefore **UNSOURCED as an identification**; the kinship is the leading-log functional form, not the same background or the same instability.
- Status: Savvidy instability of the one-loop colour-magnetic vacuum: VERIFIED (literature, abstract level). "FRG a(k) is a Savvidy-type instability": UNSOURCED.
