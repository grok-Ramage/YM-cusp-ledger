# Collective coordinate for the cusp ledger and FRG extraction of curvature

## 1. Precise definition of the collective coordinate \(x\)

The collective coordinate used by the consistency ledger is a centred, gauge-invariant scalar functional of the connection (or of the link variables on the lattice). It is defined so that the push-forward of the stochastic (or lattice) measure onto \(x\) yields an effective potential whose second derivative at the origin is the coefficient \(a\).

### Choice of observable
Two concrete realisations are admitted; both are gauge invariant by construction.

1. **Wilson-loop moment (preferred for lattice and stochastic constructions)**  
   Let \(C\) be a closed curve of fixed physical size \(R\sim 1/\Lambda_{\rm QCD}\) (for example a square of side \(R\)). Define the un-centred observable
   \[
   \Psi(A)=\frac12\operatorname{Re}\operatorname{Tr}W(C,A),
   \]
   where \(W(C,A)\) is the holonomy of \(A\) along \(C\). The collective coordinate is the centred version
   \[
   x=\Psi(A)-\langle\Psi(A)\rangle_{\mu},
   \]
   the subtraction being performed with the equilibrium measure \(\mu\) itself (or with a finite-volume lattice measure that approximates it). Ultraviolet divergences of \(\Psi\) are removed by a stated renormalisation scheme (lattice spacing, heat-kernel smearing, or continuum subtraction at a fixed renormalisation scale).

> **Correction (2026-12-05) (origin definition):** the sample-mean centring makes a>0 near-automatic for any unimodal distribution (explicit_calculations.md §4); measured: the sample-centred a·σ² is positive in all 164 local-loop histograms (0.241–0.833; [RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md) §1–§2). To keep the notes consistent, the origin of x is **a point fixed independently of the sample** (a symmetry point such as P=0 for the Z_N-symmetric Polyakov loop, or F=0 for the FRG field strength, as in explicit_calculations.md §4 and §2 below). The mean-subtracted form above is retained for reference only and is not the origin used in any measurement reported here.


2. **Field-strength modulus (preferred for background-field FRG)**  
   Let \(\bar F_{\mu\nu}^a\) be a covariantly constant background field strength. Define
   \[
   x=\sqrt{\frac12\bar F_{\mu\nu}^a\bar F^{a\mu\nu}}-\langle\sqrt{\tfrac12 F^2}\rangle.
   \]
   Again the mean is subtracted so that the origin corresponds to the symmetric reference point.

In both cases the engineering dimension of \(x\) is recorded explicitly (dimensionless for the Wilson loop, mass dimension 2 for the field strength).

### Push-forward measure and effective potential
Given a probability measure \(\mu\) on the space of connections (the equilibrium measure of the renormalised Langevin dynamics, or a lattice measure), the push-forward is the probability measure on the real line
\[
\nu(dx)=\mu\bigl(\{A:x(A)\in dx\}\bigr).
\]
The effective potential is
\[
V_{\rm eff}(x)=-\log\nu(dx)
\]
(up to an irrelevant additive constant). The curvature coefficient of the ledger is
\[
a=\partial_x^2 V_{\rm eff}(0).
\]
A negative value \(a<0\) records the local structural instability of the origin under the chosen regularisation and truncation. **[Correction (2026-12-05): meaningful only if the origin is fixed independently of the sample; see the origin note above.]**

### Scope
The definition is subordinate to the existence of a controlled continuum measure on which the same functional can be evaluated without truncation. On lattice ensembles and inside FRG truncations the sign of \(a\) is a well-defined diagnostic; it does not by itself constitute a continuum theorem.

## 2. FRG truncation: background-field effective potential for constant field strength

The concrete truncation examined is the background-field computation of the effective potential for a covariantly constant field strength performed by Horak, Ihssen, Papavassiliou, Pawlowski, Weber & Wetterich (SciPost Phys. 13, 042 (2022), arXiv:2201.09747).

### Setup
- Gauge group \(SU(3)\), pure Yang–Mills.
- Background-field gauge with a covariantly constant background \(\bar F_{\mu\nu}^a\).
- The effective average action is projected onto the background-field effective potential
  \[
  \mathcal{W}_k(F^a)=\frac1{\mathcal V}\Gamma_k\bigl[A(F^a),0\bigr],
  \]
  where \(A(F)\) is the gauge field that produces the constant field strength \(F\).
- Ghost and gluon propagators are taken from a prior high-precision FRG solution in Landau gauge and extended to the background by the background-field method.
- The flow is the Wetterich equation evaluated on this ansatz; the resulting ordinary differential equation for \(\mathcal{W}_k(F)\) is integrated from a perturbative ultraviolet initial condition down to \(k\to0\).

### Extraction of the curvature
The infrared effective potential \(\mathcal{W}_{\rm eff}(F)\) obtained at \(k=0\) possesses a non-trivial minimum at a finite value of the field-strength invariant. ~~Expanding about the origin (the symmetric point \(F=0\)) yields a negative second derivative~~

> **Correction (2026-12-05):** **Qualitative reading of Horak et al. (arXiv:2201.09747) Fig. 3, not a reported result; no number.** What the paper reports: a non-trivial minimum of W_eff(F^a) at ⟨F⟩² = 0.98(11) GeV⁴ in the n³ direction (eq. 70) and a saddle at 0.85(11) GeV⁴ in the n⁸ direction (eq. 71), giving m_gap = 0.312(27) GeV; it states no curvature sign at the origin and does not use the words instability or negative curvature. Fig. 3 (W vs F² at k→0) falls from ≈0 at F²=0 to ≈−12 at F²≈1 GeV⁴; if W is smooth in F this implies ∂²W/∂F²(0) < 0 in the variable x ∝ √(F²). The n⁸ saddle is at finite F and says nothing about the origin. The result is truncation-dependent and the authors call it qualitative.

\[
a\sim\partial_F^2\mathcal{W}_{\rm eff}(0)<0
\]
inside the truncation **[qualitative reading only, not a reported result; see correction above]**. The location of the minimum supplies a colour-octet condensate whose associated gluon-mass scale is consistent with lattice determinations of the decoupling mass.

### Ledger reading
Under the coordinate convention \(x\propto\sqrt{F^2}-\langle\sqrt{F^2}\rangle\), the FRG truncation produces \(a<0\). ~~This is a local-instability signal of the same type recorded by lattice measurements of Wilson-loop distributions in the scaling region.~~ The result remains inside a truncation (background-field projection plus input propagators) and is therefore entered in the consistency ledger with that scope attached. It does not replace a truncation-free continuum projection.

> **Correction (2026-12-05):** **CONTRADICTED/UNSOURCED.** No lattice measurement of a Wilson-loop-distribution curvature in the scaling region exists in the literature we found, and our own measurements give a>0 for R ≤ 4, β ≤ 6, L ≤ 12 (see lattice_gauge_theory.md correction, [RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md)). The FRG and lattice entries are not measurements of one quantity.

> **Correction (2026-12-06):** The lattice Wilson-loop curvature claim itself is **ILL-POSED AS STATED** (the sign of \(a\) at \(x=0\) is not intrinsic). See `wilson_curvature_open.md` and `EVIDENCE_REGISTER.md` rows 2, 4, 5, 25, 26. Haar and heat-kernel limits are **KNOWN** (\(a>0\)); the remaining **OPEN** gap is continuum flowed SU(3) \(p(x)\) at about 0.3–0.8 fm.



## References
- Horak et al., SciPost Phys. 13, 042 (2022), arXiv:2201.09747.
- Earlier background-field FRG studies of the condensate: Reuter & Wetterich, hep-th/9411227, hep-th/9708051; Eichhorn, Gies & Pawlowski, arXiv:1010.2153.

> **Correction (2026-12-05, papers checked):** Eichhorn–Gies–Pawlowski arXiv:1010.2153 was read: minimum ⟨F²⟩ ≈ 0.93 GeV⁴ (eq. 33), self-dual background, independent of the infrared asymptotics of the propagators (see `FRG_curvature_diagnostics.md`). Reuter–Wetterich hep-th/9411227 and hep-th/9708051 were **not** opened: UNVERIFIED. The statement that the Horak gluon-mass scale "is consistent with lattice determinations of the decoupling mass" is **VERIFIED at the paper's own level**: m_gap = 0.312(27) GeV (eq. 75) against the lattice value 0.3536(11) GeV (eq. 76), 1.5σ apart.
