# FRG diagnostics for the curvature coefficient \(a\)

The functional renormalisation group supplies a continuum, truncation-controlled window on the effective potential of a constant field strength. The curvature of that potential at the origin is the coefficient \(a\) of the consistency ledger.

> **Correction (2026-12-05):** the authors of the cited calculation describe the result as qualitative and truncation-dependent (Horak et al.: “we restrict ourselves to a qualitative study”). "Truncation-controlled" should not be read as controlled error: no truncation error is quoted for a. The Horak numbers are ⟨F⟩²=0.98(11) GeV⁴ (minimum), 0.85(11) GeV⁴ (saddle), m_gap=0.312(27) GeV.


## 1. Background-field projection

The effective average action is evaluated on a covariantly constant background field strength \(\bar F_{\mu\nu}^a\):
\[
\mathcal{W}_k(F) = \frac1{\mathcal V}\,\Gamma_k\bigl[A(F),0\bigr].
\]
The flow is the Wetterich equation restricted to this ansatz. Ghost and gluon propagators are imported from a high-precision Landau-gauge solution and extended to the background by the background-field method. Integration from a perturbative ultraviolet initial condition down to \(k\to0\) yields the infrared effective potential \(\mathcal{W}_{\rm eff}(F)\).

## 2. Extraction of curvature

In the truncation of Horak, Ihssen, Papavassiliou, Pawlowski, Weber & Wetterich (SciPost Phys. 13, 042 (2022), arXiv:2201.09747) the infrared potential possesses a non-trivial minimum at finite \(F\). ~~Expanding about the symmetric point gives~~

> **Correction (2026-12-05):** **Qualitative reading of Horak et al. Fig. 3, not a reported result; no number.** The paper reports a minimum (eq. 70, 0.98(11) GeV⁴) and an n⁸ saddle (eq. 71, 0.85(11) GeV⁴), not a curvature at F=0. Reading: W_eff falls from ≈0 at F²=0 to a minimum near F²≈1 GeV⁴, so in x ∝ √(F²) the curvature at the origin is negative if W is smooth in F. Not quantified.

\[
a\sim\partial_F^2\mathcal{W}_{\rm eff}(0)<0.
\]
The location of the minimum corresponds to a colour-octet condensate whose associated mass scale matches lattice determinations of the decoupling gluon mass. An earlier computation (Eichhorn, Gies & Pawlowski, arXiv:1010.2153) already demonstrated a non-trivial minimum for the field-strength invariant ~~once the input propagators are infrared-finite~~.

> **Correction (2026-12-05, papers checked): PARTLY correct; the condition is wrong.** Paper read in full: Eichhorn, Gies & Pawlowski, "Gluon condensation and scaling exponents for the propagators in Yang-Mills theory", arXiv:1010.2153v2 (Phys. Rev. D 83, 045014; an erratum, PRD 83, 069903, exists and was not read). Sect. V, eq. (31) integrates the flow for W_k(F²) on a **self-dual** background with Landau-gauge ghost/gluon propagators as input and finds, for SU(3), a non-trivial minimum at **⟨F²⟩ ≈ 0.93 GeV⁴ = (3.46 Λ_QCD)⁴** (eq. 33, Λ_QCD = 284 MeV; they call it an upper bound for the F² condensate since F² and F F̃ are indistinguishable on this background). So "already demonstrated a non-trivial minimum" is **VERIFIED**. The condition is **CONTRADICTED**: the paper states that the minimum "is mainly driven by the dynamics in the mid-momentum regime, the form of the propagators in the deep infrared is not crucial", and that the condensate "occurs for both the scaling and the decoupling solution, and its value does not significantly depend on the infrared asymptotics" (Sect. V, after eq. 33). It also quotes a ~10 % uncertainty from the choice of Cartan direction. No curvature at F = 0 and no instability statement is made for this potential. The paper's fit, eq. (34), W(F²) = aF² ln(bF²) with a = 0.00528, b = 0.433 GeV⁻⁴, has its minimum at F² = 1/(eb) = 0.850 GeV⁴ (our arithmetic; the numerical minimum is 0.93) and, as a form, dW/dF² → −∞ as F² → 0⁺. That is a property of the fit, not a result near the origin, but it is consistent with the qualitative reading of Horak et al. Fig. 3 above (a<0 in x ∝ √F²).


## 3. Running of the curvature

The scale-dependent curvature
\[
a(k)=\partial_F^2\mathcal{W}_k(0)
\]
~~starts positive in the ultraviolet (perturbative) regime and crosses zero at an intermediate scale of order \(\Lambda_{\rm QCD}\). The sign change is driven by the non-Abelian self-interaction once the regulators drop below the dynamically generated mass. Inside the truncation the infrared fixed point of the flow is the gapped minimum; the origin remains a local maximum.~~

> **Correction (2026-12-05):** **UNSOURCED.** Horak et al. show W_k(F²) for k = 1.5 → 0 GeV (Fig. 3) but we found no extracted a(k), no zero-crossing scale and no statement that the origin is a local maximum. Treat this paragraph as an unverified expectation.


## 4. Ledger reading and scope

Under the coordinate convention \(x\propto\sqrt{F^2}-\langle\sqrt{F^2}\rangle\) the FRG produces \(a<0\). ~~This is a local-instability diagnostic of the same type recorded by lattice Wilson-loop distributions and by the DSE decoupling solution.~~ The result is truncation-dependent (background-field projection plus input propagators) and is entered in the ledger with that scope attached. It does not constitute a truncation-free continuum projection of the full measure onto the collective coordinate.

> **Correction (2026-12-05):** **CONTRADICTED/UNSOURCED.** Our lattice measurements give a>0 for Wilson loops at R ≤ 4, β ≤ 6, L ≤ 12 ([RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md) §2, §2d, §7e); no scaling-region measurement exists in the literature we found; the DSE claim is UNVERIFIED. These are not three measurements of one quantity.

> **Correction (2026-12-06):** The lattice Wilson-loop curvature claim itself is **ILL-POSED AS STATED** (the sign of \(a\) at \(x=0\) is not intrinsic). See `wilson_curvature_open.md` and `EVIDENCE_REGISTER.md` rows 2, 4, 5, 25, 26. Haar and heat-kernel limits are **KNOWN** (\(a>0\)); the remaining **OPEN** gap is continuum flowed SU(3) \(p(x)\) at about 0.3–0.8 fm.



## References
- Horak et al., SciPost Phys. 13, 042 (2022), arXiv:2201.09747.
- Eichhorn, Gies & Pawlowski, arXiv:1010.2153.
- Earlier background-field studies: Reuter & Wetterich, hep-th/9411227, hep-th/9708051.
