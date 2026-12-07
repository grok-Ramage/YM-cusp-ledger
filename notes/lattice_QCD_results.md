# Lattice QCD results for the cusp ledger

> **Correction (2026-12-06):** every number or significance statement in this note that comes from our `lattice-mc` runs has error bars pending recheck (unfreeze gate); see `EVIDENCE_REGISTER.md`.


Pure SU(3) Yang–Mills lattice calculations provide the gauge-invariant, non-perturbative reference for the mass gap and for the curvature of Wilson-loop effective potentials. Full QCD (with dynamical quarks) is mentioned only where it affects the pure-gauge quantities of interest.

## 1. Glueball spectrum and mass gap

Continuum-extrapolated glueball masses in pure SU(3) gauge theory are positive and discrete. Representative values (Athenodorou & Teper, JHEP 11 (2020) 172 and related SU(N) studies):
- lightest scalar \(0^{++}\): \(m_{0^{++}}\approx 1.5\text{--}1.7\,\mathrm{GeV}\) (roughly \(3.4\sqrt{\sigma}\));
- tensor \(2^{++}\): approximately 50 % heavier;
- higher states follow with a clear gap above the lightest glueball.

These masses are extracted from the exponential decay of correlators of gauge-invariant operators built from Wilson loops or plaquettes. The existence of a strictly positive lightest mass is the lattice realisation of the mass gap \(\Delta m>0\). In the language of the ledger it corresponds to the system sitting on the gapped branch \(x_+>0\) of the effective potential. **[UNVERIFIED interpretation (2026-12-05): no effective potential V_eff(x) with a gapped branch was measured; the glueball values are literature values not re-measured by us.]**

## 2. String tension and area law

The static quark–antiquark potential rises linearly at large distance,
\[
V(R)=\sigma R+\cdots,
\]
with a positive continuum string tension \(\sigma\). Equivalently, large rectangular Wilson loops obey an area law
\[
\langle W(R,T)\rangle\sim\exp(-\sigma RT).
\]
The string tension sets the infrared scale \(\Lambda_{\rm QCD}\sim\sqrt{\sigma}\). ~~For a Wilson loop of fixed physical size of order \(1/\sqrt{\sigma}\) the measure is concentrated on configurations whose centred loop moment \(x\) lies away from the free-theory value, producing a negative curvature \(a_L<0\).~~

> **Correction (2026-12-05):** ~~**CONTRADICTED for the loops we measured; not implied by the area law.**~~ (Relabelled 2026-12-06: **ILL-POSED AS STATED**; the area-law implication still fails, and measured loops still have no informative \(a<0\).) Measured by us (Wilson action, cold starts, local R×R loops; [RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md) on branch `lattice-mc` at commit 694db19, §1, §2, §2d, §7e). Reach: loops R ≤ 4 sites, β ≤ 6 (≈0.37 fm at SU(3) β = 6.0, a ≈ 0.093 fm), L ≤ 12 (12⁴ ≈ 1.1 fm). In 164 fixed-origin local-loop histograms (SU(2) 86, SU(3) 78 = 70 + 8 post-hoc 12⁴) every histogram has exactly one maximum and **no informative fixed-origin curvature is negative**; the only two negative fits (SU(2): −0.032±0.090 at 4⁴ β=2.3; −0.0067±0.13 at 8⁴ β=4) have origins >2σ from the mean and are consistent with 0. The sample-centred a·σ² (the ledger's own definition) is positive in all 164 (0.241–0.833). SU(3), β = 6.0, 12⁴, R = 4: fixed-origin (x=0) a·σ² = 0.406 ± 0.005 (sample-centred 0.390 ± 0.005), ~~~~close to the Haar value 0.38–0.40 (RESULTS §2d)~~~~; R = 3: 0.452 ± 0.005 (x=0 lies 0.04σ and 0.19σ from the sample mean, so for large loops the fixed origin and the mean nearly coincide). No published lattice measurement of this curvature in the scaling region was found (literature search 2026-12-05, not exhaustive). The strict scaling-region version (loops ≈ 1/√σ ≈ 0.45 fm in a ≳ 1.5 fm box) is OUTSIDE OUR REACH.


> **Correction (2026-12-06):** The fixed-origin Wilson-loop curvature claim is **ILL-POSED AS STATED**. The sign of \(a\) at \(x=0\) is not intrinsic. Reasons (see [`notes/wilson_curvature_open.md`](wilson_curvature_open.md)): (i) \(x=0\) is not a stationary point (\(V'(0)\neq 0\)); (ii) the sign of \(a\) depends on the measure or variable (SU(2): the angle variable shifts \(a\) by exactly \(+1\)); (iii) there is no centre symmetry fixing the origin for contractible loops (standard, not re-derived from a source); (iv) bare loops need smearing or flow, so the result is flow-scale dependent. Haar and heat-kernel limits are **KNOWN** (\(a>0\)): Haar SU(2) \(a=+1\), \(a\cdot\sigma^2=0.25\); Haar SU(3) local second derivative \(a\cdot\sigma^2=0.378\), pipeline 0.5\(\sigma\) windowed fit \(0.3925\). ~~\(0.406\pm 0.005\) is close to the Haar value \(0.38\)–\(0.40\).~~ That wording is corrected: \(0.406\pm 0.005\) is about 3% (2.7\(\sigma\) nominal) above the windowed Haar value \(0.3925\). These error bars are subject to the parked error-bar recheck. The narrow genuine gap is **OPEN**, with no published measurement: continuum flowed or smeared SU(3) \(p(x)\) at about 0.3–0.8 fm. arXiv:1106.0974 and 1307.6339 do not measure a contractible Wilson-loop trace distribution (volume-averaged plaquette at finite \(T\); Polyakov / thermal Wilson-loop eigenvalues).


## 3. Gluon condensate

Lattice determinations of the dimension-four gluon condensate \(\langle\frac{\alpha_s}{\pi}G^2\rangle\) yield values of order \(0.01\text{--}0.03\,\mathrm{GeV}^4\) after subtraction of the perturbative series (plaquette analyses, hyperasymptotic approximations). A non-zero condensate is the gauge-invariant counterpart of the non-trivial minimum found in the FRG background-field potential and of the infrared-finite Landau-gauge propagator. It supplies the scale that appears in the relation \(\Delta m\sim B^{1/4}\).

## 4. Ledger reading

| Lattice observable | Continuum status | Ledger implication |
|--------------------|------------------|--------------------|
| Lightest glueball mass | positive, discrete | ~~gapped branch occupied~~ **interpretive, UNVERIFIED** |
| String tension / area law | positive \(\sigma\) | ~~\(a_L<0\) for large loops~~ ~~**CONTRADICTED (R ≤ 4, β ≤ 6, L ≤ 12): fixed-origin a·σ² = 0.406±0.005 at SU(3) β=6.0, 12⁴, R=4, near the Haar value 0.38–0.40**~~ **ILL-POSED AS STATED** (Correction 2026-12-06); \(0.406\pm 0.005\) is about 3% (2.7\(\sigma\) nominal) above the windowed Haar value \(0.3925\) (local second derivative \(0.378\)); error bars subject to the parked recheck |
| Gluon condensate | non-zero | ~~non-trivial minimum of \(V_{\rm eff}\)~~ **interpretive, UNVERIFIED (identification with V_eff of x not derived)** |
| Landau-gauge \(D(0)\) | finite, non-zero | decoupling, ~~consistent with \(a<0\)~~ **UNSOURCED (no curvature measured)**; finite D(0) on the largest lattices VERIFIED, infinite-volume D(0) ≠ 0 PARTLY (open); see `lattice_gauge_theory.md` §2 correction |

~~All pure-gauge lattice results examined are consistent with local structural instability of the symmetric point and with a positive mass gap.~~ They remain subject to continuum and infinite-volume extrapolation; they do not by themselves constitute a truncation-free continuum proof.

> **Correction (2026-12-05):** **Not supported for the instability part.** The measured Wilson-loop and plaquette distributions give a>0 (see above) and the only controlled sign change we measured is the Polyakov-loop curvature at deconfinement at finite temperature (RESULTS §3, §7), which is a different coordinate. A positive mass gap in glueball spectra is a literature result not re-measured by us (UNVERIFIED here).


## References
- Athenodorou & Teper, JHEP 11 (2020) 172 (SU(3) glueball spectrum).
- SU(N) continuum spectra, e.g. arXiv:2106.00364.
- Standard plaquette-based condensate extractions and large-volume Landau-gauge propagator studies.
