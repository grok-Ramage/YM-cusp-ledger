# Ledger restructure: observable / object / status

The earlier consistency reading mixed distinct objects and over-stated the status of several entries. The corrected ledger separates three columns for every line.

## Corrected entries

| Observable | Object that carries the claim | Status |
|---|---|---|
| Glueball masses, string tension, \(\langle F^2\rangle\), continuum \(\chi_t\) | Lattice-regularised pure-gauge measure after continuum extrapolation | Lattice-controlled. Positive string tension is evidence of confinement, not a theorem of a mass gap. |
| Running curvature \(a(k)\) | Background-field effective average action \(\Gamma_k[\bar A]\) inside a chosen truncation (vertex or local-potential) | Truncation- and gauge-dependent. Meaningful only for \(k>0\) (where \(\Gamma_k\) need not be convex) or for a background-field action that is not a Legendre transform. Cannot be identified with the curvature of the full convex effective action \(\Gamma_{k\to0}\). Best read as a Savvidy-type instability of the perturbative vacuum, not as direct evidence of a gapped branch. |
| Instanton density / semi-classical \(\chi_t\) | Classical measure on the ADHM or fractional-instanton moduli space | Semi-classical. The integral over instanton size \(\rho\) is not under control: one-loop running produces an infrared divergence \(\rho^{b-5}\,d\rho\) with \(b=11N/3\). The phrase “stable classical measure” is too strong. |
| Fractional charge on twisted tori or small \(S^1\) | Self-dual solutions of deformed Yang–Mills on \(\mathbb{R}^3\times S^1\) (centre-symmetric) | Semi-classical and controlled on the small circle (gap and confinement computed). The small-circle regime has not been proved to connect smoothly to \(\mathbb{R}^4\). |
| Moduli-space metric of integer-charge instantons | ADHM hyperKähler quotient (instanton centre as coordinate) | Classical. Translation invariance forces the curvature with respect to the centre to vanish. This coordinate is not the ledger’s collective coordinate \(x\) (Wilson-loop moment or field-strength modulus). The constraint on the ledger’s \(x\) is only indirect. |

## What remains open

The only fully controlled entries are the lattice ones. None of them is a projection of the continuum measure onto the collective coordinate \(x\). The sign of \(a\) is comparable across entries only after the object that carries it has been stated. The full effective action \(\Gamma_{k\to0}\) is convex; a negative curvature at the origin cannot belong to it.

## Ledger rule (revised)

State the observable, the precise object (which functional, which scale, which gauge or truncation), and the status (lattice-controlled / truncation-dependent / semi-classical). Do not equate a background-field curvature at finite \(k\) with the curvature of the Legendre-transformed effective action, and do not treat the instanton-size integral as controlled.
