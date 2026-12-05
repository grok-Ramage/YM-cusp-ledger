# Ledger restructure: observable / object / status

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
- Row "Running curvature a(k)": the phrase "Best read as a Savvidy-type instability of the perturbative vacuum" is an interpretation. Horak et al. (arXiv:2201.09747) do not use it (no mention of Savvidy or instability in the text). Label: UNVERIFIED interpretation.
- "lattice: ... with no x or a" (above) agrees with our measurements: no scaling-region curvature a exists to report, and our own fixed-origin and sample-centred loop curvatures are positive for R ≤ 4, β ≤ 6, L ≤ 12 ([RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md)). The notes lattice_gauge_theory.md, lattice_QCD_results.md and topological_charge_quark_mass.md contradicted this line; they now carry dated corrections.
