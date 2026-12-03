# FRG diagnostics for the curvature coefficient \(a\)

The functional renormalisation group supplies a continuum, truncation-controlled window on the effective potential of a constant field strength. The curvature of that potential at the origin is the coefficient \(a\) of the consistency ledger.

## 1. Background-field projection

The effective average action is evaluated on a covariantly constant background field strength \(\bar F_{\mu\nu}^a\):
\[
\mathcal{W}_k(F) = \frac1{\mathcal V}\,\Gamma_k\bigl[A(F),0\bigr].
\]
The flow is the Wetterich equation restricted to this ansatz. Ghost and gluon propagators are imported from a high-precision Landau-gauge solution and extended to the background by the background-field method. Integration from a perturbative ultraviolet initial condition down to \(k\to0\) yields the infrared effective potential \(\mathcal{W}_{\rm eff}(F)\).

## 2. Extraction of curvature

In the truncation of Horak, Ihssen, Papavassiliou, Pawlowski, Weber & Wetterich (SciPost Phys. 13, 042 (2022), arXiv:2201.09747) the infrared potential possesses a non-trivial minimum at finite \(F\). Expanding about the symmetric point gives
\[
a\sim\partial_F^2\mathcal{W}_{\rm eff}(0)<0.
\]
The location of the minimum corresponds to a colour-octet condensate whose associated mass scale matches lattice determinations of the decoupling gluon mass. An earlier computation (Eichhorn, Gies & Pawlowski, arXiv:1010.2153) already demonstrated a non-trivial minimum for the field-strength invariant once the input propagators are infrared-finite.

## 3. Running of the curvature

The scale-dependent curvature
\[
a(k)=\partial_F^2\mathcal{W}_k(0)
\]
starts positive in the ultraviolet (perturbative) regime and crosses zero at an intermediate scale of order \(\Lambda_{\rm QCD}\). The sign change is driven by the non-Abelian self-interaction once the regulators drop below the dynamically generated mass. Inside the truncation the infrared fixed point of the flow is the gapped minimum; the origin remains a local maximum.

## 4. Ledger reading and scope

Under the coordinate convention \(x\propto\sqrt{F^2}-\langle\sqrt{F^2}\rangle\) the FRG produces \(a<0\). This is a local-instability diagnostic of the same type recorded by lattice Wilson-loop distributions and by the DSE decoupling solution. The result is truncation-dependent (background-field projection plus input propagators) and is entered in the ledger with that scope attached. It does not constitute a truncation-free continuum projection of the full measure onto the collective coordinate.

## References
- Horak et al., SciPost Phys. 13, 042 (2022), arXiv:2201.09747.
- Eichhorn, Gies & Pawlowski, arXiv:1010.2153.
- Earlier background-field studies: Reuter & Wetterich, hep-th/9411227, hep-th/9708051.
