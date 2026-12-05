# Chiral perturbation theory predictions

Chiral perturbation theory (ChPT) supplies analytic control over the light-quark-mass dependence of topological and condensate observables. It does not compute the pure-glue curvature \(a\) directly, but it fixes the quark-mass control axis that interpolates between the pure Yang–Mills limit and the chiral regime.

## 1. Topological susceptibility

At leading order the topological susceptibility vanishes linearly with the light quark mass:
\[
\chi_t=\frac{m_u m_d}{m_u+m_d}\Sigma+\cdots
\]
(for two flavours; the three-flavour formula is analogous). Higher-order corrections are known through one loop and beyond. Lattice measurements with domain-wall, twisted-mass and Wilson fermions confirm the linear rise for light quarks and the saturation toward the pure-gauge value for heavier quarks. The slope yields an independent extraction of the chiral condensate \(\Sigma\).

## 2. Witten–Veneziano relation

In the large-\(N_c\) limit the pure-gauge topological susceptibility accounts for the bulk of the \(\eta'\) mass:
\[
\chi_t^{\rm YM}\simeq\frac{F^2}{2N_f}(M_{\eta'}^2+M_\eta^2-2M_K^2).
\]
Lattice tests (quenched \(\chi_t\) versus full-QCD meson masses and singlet decay constants) find agreement within uncertainties after continuum and chiral extrapolations. This links the finite pure-glue susceptibility already entered in the ledger to a physical, gauge-invariant mass gap.

## 3. Condensates and the pure-glue limit

ChPT organises the quark condensate and its mass dependence, but the dimension-four gluon condensate and the Wilson-loop string tension are chiral singlets. Their leading temperature dependence is weak (starting at \(T^8\) for the gluon condensate). In the heavy-quark limit the theory approaches pure Yang–Mills, recovering the finite \(\chi_t\), the positive string tension, and the non-trivial minimum of the field-strength effective potential.

## 4. Ledger reading

- Quark mass is an external control parameter, distinct from the FRG scale \(k\) or the lattice spacing. A sign change or magnitude change of topological curvature induced by \(m_q\) must not be read as a change in the pure-glue dynamics.
- The pure Yang–Mills limit of ChPT is consistent with the entries already recorded: finite \(\chi_t\), positive glueball masses, area law~~, and \(a<0\) for Wilson-loop or field-strength coordinates~~.

> **Correction (2026-12-05):** a<0 is not a recorded result for Wilson-loop coordinates (measured a>0 for R ≤ 4, β ≤ 6, L ≤ 12; [RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md)) and is only a qualitative reading of Horak et al. Fig. 3 for the field-strength coordinate. UNVERIFIED: the ChPT consistency statement itself was not examined.

- ChPT itself remains an effective theory valid for momenta and quark masses below the chiral scale; it does not replace a continuum projection of the full measure onto the collective coordinate \(x\).

## References
- Leutwyler–Smilga relations for \(\chi_t\).
- One-loop ChPT for topological susceptibility (e.g. arXiv:0903.2146).
- Lattice confirmation of Witten–Veneziano: ETM collaboration, JHEP 09 (2015) 020 and related works.
