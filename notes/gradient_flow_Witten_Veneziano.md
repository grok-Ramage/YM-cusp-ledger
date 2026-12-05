# Gradient-flow smoothing effects and Witten–Veneziano relation

## 1. Gradient-flow definition of topological charge

The Yang–Mills gradient flow
\[
\partial_t B_\mu = D_\nu G_{\mu\nu}
\]
smooths the gauge field over a radius \(\sqrt{8t}\). For any positive flow time \(t>0\) the topological charge
\[
Q(t)=\frac1{32\pi^2}\int\operatorname{tr}\,G_{\mu\nu}\tilde G^{\mu\nu}
\]
is free of short-distance singularities and requires no additional renormalisation. In the continuum limit the moments of \(Q(t)\) are independent of \(t\). Consequently the topological susceptibility
\[
\chi_t=\frac{\langle Q(t)^2\rangle}{V}
\]
is a universal, regularisation-independent observable once the continuum and infinite-volume limits are taken.

On the lattice different discretisations of the flow (Wilson, Symanzik, Iwasaki, DBW2) affect the rate at which topological sectors stabilise. Over-improved actions (Iwasaki, DBW2) stabilise integer charges at earlier flow times; Wilson and tree-level Symanzik flows require longer evolution. After continuum extrapolation the final value of \(\chi_t\) is independent of the smoothing radius inside the window conventionally used (\(\sqrt{8t}\sim0.2\text{--}0.5\,\mathrm{fm}\)).

## 2. Witten–Veneziano relation

The Witten–Veneziano formula
\[
\chi_t^{\rm YM}\simeq\frac{F^2}{2N_f}\bigl(M_{\eta'}^2+M_\eta^2-2M_K^2\bigr)
\]
relates the pure-gauge topological susceptibility to the mass of the flavour-singlet pseudoscalar. Non-perturbative lattice tests (ETM collaboration and others) compute both sides independently:
- left-hand side from quenched ensembles with spectral projectors or gradient-flow charge;
- right-hand side from full-QCD ensembles including the singlet decay constant.

After continuum and SU(2) chiral extrapolations the two sides agree within uncertainties (typical continuum values \(r_0^4\chi_\infty\approx0.05\)). The agreement holds at leading order in the \(1/N_c\) and chiral expansions; higher-order corrections remain smaller than present statistical and systematic errors.

## 3. Ledger reading

- Gradient flow supplies a controlled, gauge-invariant definition of the topological collective coordinate. Its susceptibility is independent of the smoothing radius in the continuum and is consistent with the mass-gap scale already recorded (\(\chi_t^{1/4}\approx198\,\mathrm{MeV}\)).
- The Witten–Veneziano relation provides an independent cross-check that the same pure-glue infrared measure accounts for a physical, gauge-invariant mass (the \(\eta'\)).
- Both results remain diagnostic: ~~they reinforce \(a<0\) for topological coordinates but~~ stay subordinate to a truncation-free continuum projection onto the original Wilson-loop or field-strength coordinate \(x\).

> **Correction (2026-12-05):** No curvature a was defined or measured for a topological coordinate in this ledger; χ_t>0 is a positive curvature of the vacuum energy in θ (see topological_charge_quark_mass.md correction). Label: UNSOURCED. The sentence's remaining scope statement stands.


## References
- Lüscher, gradient-flow papers (2010–2011) and subsequent lattice implementations.
- Dürr & Fuwa, arXiv:2501.08217 (continuum \(\chi_t\) with gradient flow).
- ETM, JHEP 09 (2015) 020 and PoS LATTICE2015 (2016) 064 (Witten–Veneziano test).
