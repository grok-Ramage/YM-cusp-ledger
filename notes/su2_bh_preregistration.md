# SU(2) two-knob (β, h) scan: pre-registration

Written 2026-12-05, about 19:20 EST (00:20 UTC on 2026-12-06), **before any (β, h) scan data, validation data or power-test output existed.**
The only runs made before this file were 5-sweep timing benchmarks of the new kernel (no observables kept).
Branch `su2-two-knob`, created from `lattice-mc` at 694db19. Ledger scope: **YM-cusp-ledger only**; nothing here is compared with the optical or samephys ledgers.

## 0. Question
Does the SU(2), N_t = 4 Polyakov-loop effective potential V_eff(P) = −ln p(P), at the **fixed origin P = 0**, show a cusp
(A3) structure in the two-knob plane (β, h) with its endpoint at (β_c, 0), and are the exponents at the endpoint
consistent with Landau mean field, with the 3D Ising class (Svetitsky–Yaffe), or unresolved?

Expectation from the literature (this is a **replication target, not a discovery**): the SU(2) N_t = 4 transition is
second order in the 3D Ising class. Verified sources: Engels, Mashkevich, Scheideler & Zinovjev, PLB 365 (1996) 219,
hep-lat/9509091 (EMSZ96): β_c(N_t = 4) = 2.29895(10) (Eq. 26), g_r = ⟨L⁴⟩/⟨L²⟩² − 3 = −1.403(16) at β_c for
N_σ → ∞, 1/ν = 0.63(1). Svetitsky & Yaffe, NPB 210 (1982) 423 (cited as ref. 9 of EMSZ96; not re-read here).
No SU(2) measurement of δ from an explicit Polyakov-loop source was located; if one exists it was not checked.

## 1. Action and observable
S = β Σ_p (1 − ½ Re Tr U_p) − h Σ_x P(x), P(x) = ½ Tr Π_t U_0(t, x) (same normalisation as `Lattice.polyakov_field`).
Order parameter per configuration: P̄ = N_s⁻³ Σ_x P(x) (real for SU(2)). V = N_s³.
Exact identity used throughout: p_h(P̄) ∝ p_0(P̄) · exp(h V P̄). Consequences, stated in advance:
- The curvature a = V_eff''(0) is **independent of h** (a linear tilt has no curvature). a(h) = a(0) is therefore an
  implementation check, not physics.
- At fixed V, the whole h-dependence of the histogram shape follows from p_0. The independent physical content of the
  h > 0 runs is (i) the critical isotherm ⟨P̄⟩(h) at h V large, where p_0 is never sampled, and (ii) volume dependence.

Kernel: `code/ym/su2bh.py` (numba, quaternion SU(2)). Every temporal link sees the combined staple
β A + h Q (Q = rest of its Polyakov line); this is a sum of SU(2) elements, so Kennedy–Pendleton heat-bath and
overrelaxation are exact. One sweep = 1 heat-bath + 2 overrelaxation passes over all links in a fixed sequential order.
Note against the task brief: the source enters the conditional of the temporal link on **every** time slice, not on
one fixed slice, since P(x) depends on all N_t temporal links at x.

## 2. Validation (all pre-specified; each must PASS before production data are analysed)
| id | check | pass rule |
|---|---|---|
| V1 | β = 0, h ∈ {0.5, 1, 2}: single-site ⟨P(x)⟩ = I₂(h)/I₁(h) (exact; Haar density √(1−x²) e^{hx}) | \|z\| < 3 each |
| V2 | 2⁴ lattice (N_t = 2, N_s = 2): independent Metropolis with the **total action recomputed from scratch** using `lattice.py` matrices, at (β, h) = (2.0, 0.5) and (1.0, 2.0); compare ⟨plaq⟩, ⟨P̄⟩, ⟨P̄²⟩ | \|z\| < 3 each |
| V3 | h = 0 reproduction: 8⁴ β = 2.25 plaquette vs 0.586199(19) (Vairinhos & de Forcrand, `refs.py`); N_t = 4 runs at h = 0 vs `results/polyakov_Nt4.csv` (plaq, ⟨\|P̄\|⟩, B4) for every (β, N_s) present in both | each \|z\| < 3 and ≥ 80% with \|z\| < 2 |
| V4 | linear response, β = 2.20 (confined), N_s = 8, 12, 16: ⟨P̄⟩_h / h at h = 0.0025, 0.005 vs χ₀ = V⟨P̄²⟩_{h=0} | \|z\| < 2 (h = 0.0025); h = 0.005 reported |
| V5 | tilt identity: for every (β, N_s) with h = 0 and h > 0 runs, histogram at h vs reweighted h = 0 histogram (χ² over bins with ≥ 20 expected counts, using τ_int-inflated variances), and a(h) vs a(0) | p > 0.01 for ≥ 90% of comparisons |
| V6 | thermalisation: dropping the first 0 / 10 / 25% of measurements moves ⟨P̄⟩ by < 2σ | each run; failures flagged |

## 3. Grid (production)
N_t = 4. One sweep as in §1. Measurement after every sweep (P̄, plaquette, spatial/temporal plaquettes).
- **I. Critical isotherm**: β = β_c = 2.29895; N_s ∈ {8, 12, 16, 24};
  h ∈ {0} ∪ {h_k = 0.0025 · 2^{k/2}, k = 0 … 12} (0.0025 … 0.16).
- **B. Cusp plane**: β ∈ {2.20, 2.25, 2.28, 2.32, 2.35, 2.40}; N_s ∈ {8, 12, 16}; h ∈ {0, 0.0025, 0.005, 0.01, 0.02};
  plus N_s = 24 at h = 0 for β ∈ {2.28, 2.32}.
- **N_s = 24 is an extension beyond the brief (8, 12, 16)**, made possible because the numba kernel is about 35× faster than
  the numpy code (16³×4: 0.033 s per sweep on this box). It is decided here, before data.
- Statistics: thermalisation 2000 sweeps (N_s ≤ 16), 4000 sweeps (N_s = 24), cold start for h > 0, cold start at h = 0.
  Measurements: N_meas = max(40 000, N_power) per point, where N_power is the minimum from the power test (§6) scaled by
  the measured τ_int; if that is infeasible in about 24 h of 8 box cores, the plan is scaled down and the change is
  recorded in an amendment committed **before** production starts.

## 4. Estimators
- ⟨P̄⟩(h) (signed; h > 0) and χ(h) = V(⟨P̄²⟩ − ⟨P̄⟩²). At h = 0: ⟨|P̄|⟩, χ_|P| = V(⟨P̄²⟩ − ⟨|P̄|⟩²), B4 = ⟨P̄⁴⟩/⟨P̄²⟩².
- Errors: blocked bootstrap, 400 resamples, block length = max(1, ⌈4 τ_int(P̄)⌉) measurements; τ_int with the
  Madras–Sokal window c = 6 (`stats.tau_int`).
- V_eff: histogram of P̄ with bin width σ_P/6 (σ_P = rms of P̄ about the **fixed origin 0**), V = −ln counts.
  At h = 0 the histogram is Z2-symmetrised (exact symmetry); at h > 0 it is not.
  a = V''(0) from `stats.curvature_fixed_origin` (window |P̄| < 0.5 σ_P, ≥ 1000 entries, ≥ 4 bins), origin **P = 0 fixed**,
  never the sample mean.
  Barrier ΔV = V(0) − min V, with V(0) from the central bin; censored (reported as a lower bound) if the central bin is empty.
- h_bi(β, N_s): the largest h at which the tilted density p_0(P̄) e^{hVP̄} is still bimodal, computed from the
  symmetrised h = 0 histogram smoothed as in `stats.mode_info` (h_bi = max slope of V_0 on the inner flank divided by V).
  Defined only where the h = 0 barrier is uncensored.

## 5. Decision rules (all pre-specified)
Ising reference values (derived from Kos, Poland, Simmons-Duffin & Vichi, JHEP 08 (2016) 036, arXiv:1603.04436:
Δσ = 0.5181489(10), Δε = 1.412625(10)): η = 2Δσ − 1 = 0.0362978, δ = (5 − η)/(1 + η) = 4.789841(11),
1/δ = 0.208775, χ slope 1/δ − 1 = −0.791225, ν = 1/(3 − Δε) = 0.629971, y_h = 3 − Δσ = 2.481851.
Mean field: δ = 3, 1/δ = 1/3, χ slope −2/3. Critical B4: Ising 1.597(16) (EMSZ96 g_r + 3); Landau mean field at the
critical point (p ∝ e^{−c x⁴}) B4 = Γ(5/4)Γ(1/4)/Γ(3/4)² = 2.1884 (derived here).

**D1 magnetisation exponent.** Weighted least-squares fit ln⟨P̄⟩ = c + s ln h on the largest N_s (24), over
h_k with k ≤ 10 (h ≤ 0.08) that pass the finite-size filter |⟨P̄⟩_24 − ⟨P̄⟩_16| < 2σ_comb, requiring ≥ 4 points.
σ_s from the blocked bootstrap of the whole fit. Classification:
"consistent with Ising" if |s − 0.20878| ≤ 2σ_s and |s − 1/3| > 2σ_s; "consistent with mean field" if the reverse;
otherwise "unresolved". Also "unresolved" if χ²/dof > 3 or if dropping the two largest or the two smallest admitted h
moves s by more than 2σ_s (window instability).
**D2 susceptibility slope.** Same fit with ln χ(h); references −0.79122 and −0.66667; same rules.
**D3 Binder cumulant at β_c.** B4 at h = 0, N_s = 24 and 16 (each). Ising if |B4 − 1.597| ≤ 2σ_tot and
|B4 − 2.188| > 2σ_tot; mean field if the reverse; σ_tot² = σ_stat² + 0.016² + (∂B4/∂β · 10⁻⁴)², the last from the
existing β-slope. Corrections to scaling are positive in EMSZ96 (finite-N_s B4 above 1.597): reported, not corrected.
**D4 finite-volume bimodality width.** For each β ∈ {2.28, 2.32} where h_bi is defined for ≥ 3 volumes: fit
ln h_bi = c + q ln N_s. Mean field (true spinodal) predicts q = 0; short-range ordering predicts q < 0 (−y_h near β_c,
→ −1 deep in the ordered phase). "Inconsistent with mean field" if q < 0 at ≥ 3σ; "consistent with mean field" if |q| ≤ 2σ_q
and σ_q < 0.3; otherwise unresolved.
**C. Cusp detected** iff all of:
C1 at h = 0, a(0) > 0 at ≥ 2σ for β ≤ 2.25 on every N_s (single well);
C2 at h = 0, ΔV > 0 at ≥ 3σ for at least one β ≥ 2.32 on every N_s ≥ 12 (double well), and no β ≤ 2.25 point with ΔV > 0 at ≥ 3σ;
C3 V5 passes (the h-direction structure is the exact tilt of p_0, so the coexistence line is h = 0 for β > β_c);
C4 h_bi(β) at fixed N_s is non-decreasing in β over the β > β_c points where it is defined (the bimodal wedge opens from the endpoint).
"Cusp not detected" if C1 or C2 fails with adequate power (§6); otherwise "unresolved".
**Overall class verdict**: Ising if ≥ 2 of D1–D4 say Ising/inconsistent-with-MF and none says mean field; mean field if
≥ 2 say mean field and none says Ising; otherwise unresolved.

## 6. Power test (synthetic, before production)
Synthetic P̄ samples, drawn by inverse-CDF from known densities, with N_eff = N_meas/(2τ) independent samples:
- Ising-like truth: p_L(P̄ | h) ∝ exp[−F(x) + h̃ x], x = P̄ N_s^{β/ν} (β/ν = Δσ), h̃ = h N_s^{y_h}, F(x) = −(r/2)x² + g|x|^{δ+1}
  with δ = 4.7898; r and g tuned so that at h = 0 B4 = 1.60 and σ_P matches the measured β = 2.30, N_s = 16 value (0.168).
- Mean-field truth: p ∝ exp[−V(g' P̄⁴ − r' P̄²/2) + hVP̄] tuned to the same σ_P at N_s = 16 and h = 0.
- Barrier truth (for C2): Landau double well with ΔV ∈ {0, 0.4, 0.8, 1.7} (the measured range at β = 2.30–2.32).
Criteria: for each truth, run the **same** D1/D2/D3/C2 code on 200 synthetic replicas; required: correct classification
≥ 80% for D1 and D3, and σ_s ≤ 0.062 (|1/3 − 0.2088| ≥ 2σ_s); C2 detection ≥ 80% at ΔV = 0.8 with false detection
≤ 5% at ΔV = 0. Output: the minimum N_eff (and so N_meas given τ_int) and N_s meeting the criteria.
The power test covers **statistical** power only. Corrections to scaling are not modelled; they are probed by the D1/D2
window-stability rule. A null result without power is reported as inconclusive.

## 7. Outputs
Raw npz per point (`results/raw/su2bh/`, not committed; SHA-384 in `results/SHA384SUMS_su2bh_raw`), analysis in
`code/ym/su2bh_analysis.py`, report `results/SU2_TWO_KNOB.md`, PNG + SVG plots, per-check table with a
`prespecified` column. Anything added after data are seen is labelled post hoc.
