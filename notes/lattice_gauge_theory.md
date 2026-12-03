# Lattice gauge theory and the cusp ledger

Lattice gauge theory supplies the non-perturbative, gauge-invariant reference against which continuum functional methods (FRG, DSE) are calibrated. For the consistency ledger the relevant observables are the distribution of Wilson-loop moments and the infrared behaviour of the Landau-gauge gluon propagator.

## 1. Wilson loops as the preferred collective coordinate

On a finite lattice the measure is a well-defined probability measure on the compact group of link variables. For a closed curve \(C\) of fixed physical size the centred Wilson-loop moment
\[
x = \tfrac12\operatorname{Re}\operatorname{Tr}W(C) - \langle\tfrac12\operatorname{Re}\operatorname{Tr}W(C)\rangle
\]
is a concrete realisation of the collective coordinate defined in the ledger. The push-forward of the lattice measure onto \(x\) yields a numerical histogram whose effective potential
\[
V_{\rm eff}(x) = -\log\nu(dx)
\]
can be differentiated at the origin. In the confining regime the area law
\[
\langle W(C)\rangle \sim \exp(-\sigma\,\mathrm{Area}(C))
\]
implies that the distribution of large Wilson loops is concentrated away from the value that would correspond to a free, gapless theory. The resulting curvature \(a = \partial_x^2 V_{\rm eff}(0)\) is negative once the physical size of \(C\) exceeds the inverse string tension.

Recent rigorous results establish the area law in controlled regimes:
- strong-coupling / ’t Hooft regime (Cao–Nissim–Sheffield, 2025);
- three-dimensional \(U(1)\) Wilson action at every coupling (Tomar, 2026).

These theorems guarantee that the lattice measure realises a gapped, confining phase in which the origin of the Wilson-loop coordinate is unstable, furnishing a concrete lattice entry \(a_L < 0\) for the ledger.

## 2. Landau-gauge gluon propagator: decoupling

Large-volume lattice simulations in Landau gauge show that the gluon propagator remains finite and non-zero at zero momentum (decoupling solution). Representative results include:
- infinite-volume extrapolations on lattices up to \((6.5\,\mathrm{fm})^4\) that flatten in the deep infrared;
- continuum and volume studies confirming that finite-volume effects suppress \(D(0)\) but do not drive it to zero.

This is the lattice counterpart of the dynamical mass generation seen in DSE decoupling solutions and of the non-trivial minimum of the FRG background-field potential. The infrared-finite propagator implies that the gauge-fixed measure is concentrated on configurations with a non-vanishing field-strength modulus, again producing a negative curvature for the corresponding centred coordinate.

## 3. Ledger reading

| Method | Observable | Sign of \(a\) | Scope |
|--------|------------|---------------|-------|
| Lattice Wilson loops | centred \(\operatorname{Re}\operatorname{Tr}W(C)\) | \(a_L < 0\) (confining regime) | finite volume, fixed spacing; continuum limit open |
| Lattice Landau-gauge propagator | field-strength modulus inferred from \(D(0)>0\) | negative | gauge-fixed; Gribov copies controlled |
| FRG background field | constant \(F\) | \(a<0\) | truncation |
| DSE decoupling | propagator mass | consistent with \(a<0\) | truncation |

All four windows agree on the local instability of the symmetric point under the stated conventions. The lattice results remain the most direct gauge-invariant evidence; they still require a controlled continuum extrapolation before the projection can be regarded as truncation-free.

## References
- Cao, Nissim, Sheffield, arXiv:2509.04688 (area law in ’t Hooft regime).
- Tomar, arXiv:2611.38488 (3d U(1) area law at every coupling).
- Standard large-volume Landau-gauge studies (e.g. UKQCD, Adelaide, etc.).
