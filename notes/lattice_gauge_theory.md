# Lattice gauge theory and the cusp ledger

> **Correction (2026-12-06):** every number or significance statement in this note that comes from our `lattice-mc` runs has error bars pending recheck (unfreeze gate); see `EVIDENCE_REGISTER.md`.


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
implies that the distribution of large Wilson loops is concentrated away from the value that would correspond to a free, gapless theory. ~~The resulting curvature \(a = \partial_x^2 V_{\rm eff}(0)\) is negative once the physical size of \(C\) exceeds the inverse string tension.~~

> **Correction (2026-12-05):** ~~**CONTRADICTED for the loops we measured.**~~ (Relabelled 2026-12-06: **ILL-POSED AS STATED**; measured loops still have no informative \(a<0\).) The area law constrains ⟨W⟩, not the shape of the distribution of W. For large loops ⟨W⟩→0 and the distribution tends to the Haar distribution, whose curvature is positive. Measured by us (Wilson action, cold starts, local R×R loops; [RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md) on branch `lattice-mc` at commit 694db19, §1, §2, §2d, §7e). Reach: loops R ≤ 4 sites, β ≤ 6 (≈0.37 fm at SU(3) β = 6.0, a ≈ 0.093 fm), L ≤ 12 (12⁴ ≈ 1.1 fm). In 164 fixed-origin local-loop histograms (SU(2) 86, SU(3) 78 = 70 + 8 post-hoc 12⁴) every histogram has exactly one maximum and **no informative fixed-origin curvature is negative**; the only two negative fits (SU(2): −0.032±0.090 at 4⁴ β=2.3; −0.0067±0.13 at 8⁴ β=4) have origins >2σ from the mean and are consistent with 0. The sample-centred a·σ² (the ledger's own definition) is positive in all 164 (0.241–0.833). SU(3), β = 6.0, 12⁴, R = 4: fixed-origin (x=0) a·σ² = 0.406 ± 0.005 (sample-centred 0.390 ± 0.005), ~~close to the Haar value 0.38–0.40 (RESULTS §2d)~~; R = 3: 0.452 ± 0.005 (x=0 lies 0.04σ and 0.19σ from the sample mean, so for large loops the fixed origin and the mean nearly coincide). No published lattice measurement of this curvature in the scaling region was found (literature search 2026-12-05, not exhaustive). The strict scaling-region version (loops ≈ 1/√σ ≈ 0.45 fm in a ≳ 1.5 fm box) is OUTSIDE OUR REACH.


> **Correction (2026-12-06):** The fixed-origin Wilson-loop curvature claim is **ILL-POSED AS STATED**. The sign of \(a\) at \(x=0\) is not intrinsic. Reasons (see [`notes/wilson_curvature_open.md`](wilson_curvature_open.md)): (i) \(x=0\) is not a stationary point (\(V'(0)\neq 0\)); (ii) the sign of \(a\) depends on the measure or variable (SU(2): the angle variable shifts \(a\) by exactly \(+1\)); (iii) there is no centre symmetry fixing the origin for contractible loops (standard, not re-derived from a source); (iv) bare loops need smearing or flow, so the result is flow-scale dependent. Haar and heat-kernel limits are **KNOWN** (\(a>0\)): Haar SU(2) \(a=+1\), \(a\cdot\sigma^2=0.25\); Haar SU(3) local second derivative \(a\cdot\sigma^2=0.378\), pipeline 0.5\(\sigma\) windowed fit \(0.3925\). ~~\(0.406\pm 0.005\) is close to the Haar value \(0.38\)–\(0.40\).~~ That wording is corrected: \(0.406\pm 0.005\) is about 3% (2.7\(\sigma\) nominal) above the windowed Haar value \(0.3925\). These error bars are subject to the parked error-bar recheck. The narrow genuine gap is **OPEN**, with no published measurement: continuum flowed or smeared SU(3) \(p(x)\) at about 0.3–0.8 fm. arXiv:1106.0974 and 1307.6339 do not measure a contractible Wilson-loop trace distribution (volume-averaged plaquette at finite \(T\); Polyakov / thermal Wilson-loop eigenvalues).


Recent rigorous results establish the area law in controlled regimes:
- strong-coupling / ’t Hooft regime (Cao–Nissim–Sheffield, 2025);
- three-dimensional \(U(1)\) Wilson action at every coupling (Tomar, 2026).

~~These theorems guarantee that the lattice measure realises a gapped, confining phase in which the origin of the Wilson-loop coordinate is unstable, furnishing a concrete lattice entry \(a_L < 0\) for the ledger.~~

> **Correction (2026-12-05):** **Not supported.** The cited theorems are about decay of ⟨W⟩ only: arXiv:2509.04688 (Cao–Nissim–Sheffield) proves the area law in the ’t Hooft regime for U(N), SU(N), SO(2N); arXiv:2611.38488 (Tomar) proves it for **three-dimensional U(1)** with the Wilson action at every coupling (abstracts checked 2026-12-05). Neither addresses the distribution of W or its curvature, and the second is not four-dimensional Yang–Mills. No lattice entry a_L<0 follows. UNVERIFIED: the full proofs were not read.


## 2. Landau-gauge gluon propagator: decoupling

Large-volume lattice simulations in Landau gauge show that the gluon propagator remains finite and non-zero at zero momentum (decoupling solution). Representative results include:
- infinite-volume extrapolations on lattices up to \((6.5\,\mathrm{fm})^4\) that flatten in the deep infrared;
- continuum and volume studies confirming that finite-volume effects suppress \(D(0)\) but do not drive it to zero.

> **Correction (2026-12-05, papers checked).** The two bullets above cite no source. Checked against the papers:
> - *"up to (6.5 fm)⁴ that flatten"*: the figure matches Oliveira & Silva, Phys. Rev. D 79, 031501 (arXiv:0809.0258), whose SU(3) lattices run from (1.63 fm)⁴ to (6.53 fm)⁴. Their result is **not** a flattening: assuming a pure power law in 1/V, the data give a **vanishing** zero-momentum gluon propagator in the infinite-volume limit (abstract), robust against volume changes and corrections to the power law; more general ansätze, "although not conclusive, open the possibility of having D(0) ≠ 0"; "a solution to this puzzle requires further investigations". Status of the bullet as worded: **CONTRADICTED by its apparent source**.
> - *"finite-volume effects suppress D(0)"*: the direction is wrong. 0809.0258 (Sect. I): "the lattice data shows a decreasing D(0) as the lattice volume increases"; Oliveira & Silva, Phys. Rev. D 86, 114513 (2012), arXiv:1207.3029 (Sect. I): "the infrared propagator decreases as the physical volume is increased". Finite volume therefore **raises** D(0).
> - *Finite D(0) on the largest lattices*: **VERIFIED as a lattice finding.** Bogolubsky, Ilgenfritz, Müller-Preussker & Sternbeck, Phys. Lett. B 676, 69 (2009), arXiv:0901.0736: SU(3), L = 64–96 at β = 5.70, momenta down to 75 MeV, "consistent with the so-called decoupling solutions". Cucchieri & Mendes, PoS LATTICE2007, 297 (arXiv:0710.0412): up to 128⁴ at β = 2.2 (≈ (27 fm)⁴, SU(2)); the gluon propagator "seems to display a (finite) nonzero value at zero momentum" (abstract; the (27 fm)⁴ and (13.2 fm)⁴ results are summarised as "goes to a constant" in 0809.0258, Sect. I). Oliveira & Silva 1207.3029 (Sect. III and conclusions): infinite-volume extrapolations D(0) = 8.84(45) GeV⁻² (β = 5.7) and 9.42(14) GeV⁻² (β = 6.2), above the earlier 7.95(13) GeV⁻²; lattice-spacing effects are larger than volume effects (abstract: β = 5.7 gives a lower bound).
> - *D(0) ≠ 0 in the infinite-volume limit*: **PARTLY.** The data on the largest lattices are finite, but the Gribov–Zwanziger horizon condition predicts D(0) → 0 and the extrapolation is ansatz-dependent (0809.0258). It is open, not settled.

This is the lattice counterpart of the dynamical mass generation seen in DSE decoupling solutions and of the non-trivial minimum of the FRG background-field potential. ~~The infrared-finite propagator implies that the gauge-fixed measure is concentrated on configurations with a non-vanishing field-strength modulus, again producing a negative curvature for the corresponding centred coordinate.~~

> **Correction (2026-12-05, papers checked) (DSE, mass generation).** DSE: Aguilar, Binosi & Papavassiliou, Phys. Rev. D 78, 025010 (arXiv:0802.1870): a gauge-invariant truncation of the Schwinger–Dyson equations gives, in Landau gauge, an infrared-finite gluon propagator and a divergent ghost propagator "in qualitative agreement with recent lattice data" (abstract); the fitted form p²D(p²) = κ₁ − κ₂ ln(p² + κ₃) has κ₃ acting as a gluon "mass". **VERIFIED** that a decoupling DSE solution exists; "dynamical mass generation" is **PARTLY** (a fitted mass parameter, not a derived quantity, in the paper text we read). Fischer, Maas & Pawlowski, Ann. Phys. 324, 2408 (arXiv:0810.1987): within DSE and FRG "it is only a matter of infrared boundary conditions whether infrared scaling or decoupling occurs", and they argue the decoupling solution is at odds with global BRST symmetry in the confining phase. So both solution families exist in the functional methods and the decoupling one is not uncontested: **PARTLY**. Neither paper relates its solution to a curvature a of a collective coordinate (UNSOURCED, as above).

> **Correction (2026-12-05):** **UNSOURCED.** No lattice curvature of a field-strength-modulus coordinate was measured by us or found in the literature search, and D(0)>0 does not by itself fix a curvature sign. With a mean-centred coordinate, a>0 is near-automatic for a unimodal distribution (explicit_calculations.md §4). The decoupling statement itself (finite D(0)) is UNVERIFIED here (large-volume propagator papers were not read).


## 3. Ledger reading

| Method | Observable | Sign of \(a\) | Scope |
|--------|------------|---------------|-------|
| Lattice Wilson loops | centred \(\operatorname{Re}\operatorname{Tr}W(C)\) | ~~\(a_L < 0\) (confining regime)~~ ~~**CONTRADICTED for R ≤ 4, β ≤ 6, L ≤ 12; scaling region outside reach**~~ **ILL-POSED AS STATED** (Correction 2026-12-06); Haar/heat-kernel limits **KNOWN** (\(a>0\)); narrow gap **OPEN** (flowed SU(3) \(p(x)\) at 0.3–0.8 fm) | finite volume, fixed spacing; continuum limit open |
| Lattice Landau-gauge propagator | field-strength modulus inferred from \(D(0)>0\) | ~~negative~~ **UNSOURCED (inferred, no curvature measured)** | gauge-fixed; Gribov copies controlled |
| FRG background field | constant \(F\) | ~~\(a<0\)~~ **qualitative reading of Horak et al. Fig. 3, not a reported result; no number** | truncation |
| DSE decoupling | propagator mass | ~~consistent with \(a<0\)~~ **UNVERIFIED (DSE papers not examined)** | truncation |

~~All four windows agree on the local instability of the symmetric point under the stated conventions.~~ The lattice results remain the most direct gauge-invariant evidence; they still require a controlled continuum extrapolation before the projection can be regarded as truncation-free.

> **Correction (2026-12-05):** The four rows are not four measurements of one quantity. Only the first is a measurement of a lattice distribution; it gives a>0 for the loops measured (see above). The others are an inference (propagator), a qualitative reading of one figure (FRG) and an unexamined claim (DSE). The remaining sentence below (lattice results as the most direct gauge-invariant evidence) stands only for what was measured: positive curvature at R ≤ 4, β ≤ 6, L ≤ 12.


## References
- Cao, Nissim, Sheffield, arXiv:2509.04688 (area law in ’t Hooft regime).
- Tomar, arXiv:2611.38488 (3d U(1) area law at every coupling).
- Standard large-volume Landau-gauge studies (e.g. UKQCD, Adelaide, etc.).
