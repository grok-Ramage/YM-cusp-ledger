# Topological charge and quark mass

Topological charge supplies a second gauge-invariant infrared probe, complementary to the Wilson-loop and field-strength coordinates already used for the curvature \(a\). Its susceptibility is sensitive to the quark mass and to the presence of a mass gap.

## 1. Pure Yang–Mills

In pure SU(3) gauge theory the topological susceptibility
\[
\chi_t=\frac1V\langle Q^2\rangle
\]
is finite and non-zero in the continuum limit. Recent high-precision continuum and infinite-volume extrapolations give
\[
\chi_t^{1/4}\approx198\,\mathrm{MeV}
\]
(or \(\chi_t^{1/4}r_0\approx0.48\)). By the Witten–Veneziano relation this value accounts for the bulk of the \(\eta'\) mass in the large-\(N_c\) limit. A non-vanishing \(\chi_t\) is therefore another lattice manifestation of the mass gap: topological fluctuations are suppressed only by a finite action barrier, yet the spectrum remains gapped.

## 2. Quark-mass dependence

When dynamical quarks are present, chiral perturbation theory predicts that the topological susceptibility vanishes linearly with the light quark mass in the chiral limit:
\[
\chi_t=\frac{m_{ud}\Sigma}{2}+\cdots
\]
(at leading order). Lattice measurements with domain-wall, twisted-mass and Wilson fermions confirm this linear rise for light quarks and the approach to the pure-gauge plateau for heavier quarks. The slope yields an independent determination of the chiral condensate \(\Sigma\). Thus the quark mass acts as a continuous control parameter that interpolates between a topologically active, gapped pure-gauge theory and a chirally restored regime in which topology is suppressed.

## 3. Relation to the cusp ledger

- The topological charge density is gauge-invariant and can be used to define an additional collective coordinate (e.g. a centred, smeared topological density or the global charge on a fixed volume). Its effective potential is periodic in the vacuum angle \(\theta\) and develops a non-trivial minimum once \(\chi_t>0\).
- ~~In pure Yang–Mills the finite susceptibility is consistent with the same local instability of the symmetric point already recorded by the Wilson-loop and field-strength curvatures \(a<0\).~~

> **Correction (2026-12-05):** **Not supported.** (1) No Wilson-loop curvature a<0 is recorded: our measured fixed-origin and sample-centred curvatures are positive for R ≤ 4, β ≤ 6, L ≤ 12 ([RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md) §2, §2d, §7e); the FRG a<0 is only a qualitative reading of one figure. (2) By this repo's own formula ε(θ)=ε₀+χ_t(1−cos θ) (instanton_liquid_topological_susceptibility.md), χ_t>0 is a *positive* curvature of the vacuum energy in θ at θ=0, i.e. a stable minimum, in a different coordinate from the ledger's x. This is reasoning from the repo's formula, not a measurement by us.

- The quark mass provides an external control axis, distinct from the FRG scale \(k\) or the lattice spacing, along which the topological curvature changes sign or magnitude. This must be kept separate in the ledger so that a change induced by \(m_q\) is not misread as a change in the pure-glue dynamics.

## 4. Scope

All results remain inside lattice regularisations or effective theories (ChPT, large-\(N_c\)). They reinforce the diagnostic that the infrared measure is concentrated on topologically non-trivial, gapped configurations, but they do not replace a controlled continuum projection onto the original collective coordinate \(x\).

## References
- High-precision pure-gauge susceptibility: arXiv:2501.08217.
- Quark-mass dependence and ChPT: JLQCD domain-wall results (arXiv:1705.10906), SESAM/T\(\chi\)L, etc.
- Witten–Veneziano relation.
