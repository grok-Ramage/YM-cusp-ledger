# Amendment A1 to `su2_bh_preregistration.md` (pre-production)

Written 2026-12-05, about 19:35 EST (00:35 UTC on 2026-12-06), **after** the synthetic power test and validation checks V1/V2,
and **before any production (β, h) data existed**. The only lattice data that existed at this point were the V1 (β = 0) and V2 (2⁴)
validation runs. Original rules stay in force where not changed here, and all original rules are still computed and reported.
Why amend: §6 of the pre-registration requires a scaled-down or changed plan if the power test fails. It did, for D1 and D2.

## Power test outcome (synthetic; 200 replicas per cell; `results/su2bh/power_test.json`, `power_test_amendment1.json`)
Truths: an Ising-like FSS density (δ = 4.7898, B4 = 1.60, σ_P(N_s = 16) = 0.12) and Landau mean field at the critical point
(σ_P(16) = 0.12), N_s = 16 and 24 for the isotherm. N_eff = independent samples per point.

| rule | truth | N_eff 250 | 500 | 1000 | 2000 | 4000 | meets ≥ 80%? |
|---|---|---|---|---|---|---|---|
| D1 (original) | Ising | 4% | 5.5% | 0.5% | 0% | 0% | **no** |
| D1 (original) | MF | 31.5% | 38.5% | 21.5% | 4% | 0% | **no** |
| D2 (original) | Ising | 73% | 71% | 80.5% | 79% | 69.5% | **no** |
| D2 (original) | MF | 46.5% | 42% | 56% | 60.5% | 65.5% | **no** |
| D3 (B4, N_s = 24) | Ising | 95.5% | 97% | 97% | 99% | – | yes |
| D3 (B4, N_s = 24) | MF | 92.5% | 95.5% | 96% | 97% | – | yes |
| D1' (A1, below) | Ising | 100% | 100% | 100% | 100% | 100% | yes |
| D1' (A1) | MF | 100% | 100% | 100% | 100% | 100% | yes |
| D2' (A1) | Ising | 0% | 0.5% | 3.5% | 7% | 25% | **no** |
| D2' (A1) | MF | 0% | 0.5% | 2.5% | 5% | 19% | **no** |
| D5 (A1, below) | Ising | 99.5% | 100% | 100% | 100% | – | yes |
| D5 (A1) | MF | 96% | 100% | 100% | 100% | – | yes |

C2 (barrier ΔV > 0 at ≥ 3σ, N_s = 16-like σ_P): detection rate at ΔV = 0 / 0.4 / 0.8 / 1.7:
N_eff 250: 0 / 0 / 5.5% / 51%; 500: 0 / 7% / 49.5% / 99.5%; **1000: 0 / 29.5% / 95% / 100%**; 2000: 0.5% / 77.5% / 100% / 100%;
4000: 0 / 97.5% / 100% / 100%. Requirement (≥ 80% at ΔV = 0.8, ≤ 5% false) is met from **N_eff ≥ 1000**.

Why the original D1 fails: even the noise-free Ising-like synthetic density has an *effective* exponent 0.195–0.203 over the
fit window at N_s = 24 (asymptotic 1/δ = 0.2088), and the mean-field one 0.334–0.36. With bootstrap errors of about 0.002, the
pure-power-law χ² and the 2σ finite-size filter reject the fit or the classification. That is a systematic limit
(approach to asymptotic scaling), not a statistical one, so more statistics makes it worse.

## Changes
1. **D1, D2 as originally written: kept and reported, labelled "failed power test", excluded from the overall verdict.**
2. **D1' (replaces D1 in the verdict).** Same data, same fit window (k ≤ 10). Finite-size filter: |⟨P̄⟩₂₄ − ⟨P̄⟩₁₆| < 2% of ⟨P̄⟩₂₄
   (fixed; does not tighten with statistics). σ = (bootstrap σ × √max(1, χ²/dof)) ⊕ (largest slope shift when the
   lowest or highest admitted h is dropped). "Consistent with X" if |s − X| ≤ 2σ + tol with **tol = ¼ |1/3 − 0.2088| = 0.0311**;
   a class is assigned only if exactly one of Ising / MF is consistent. (`su2bh_decide.fit_powerlaw_v2`, `classify_tol`.)
   Plain meaning: at N_s ≤ 24, an exponent is only classified to within a quarter of the Ising–MF gap.
3. **D2'**: the same rule applied to χ(h). It **fails** the power criterion, so it is reported and excluded from the verdict.
4. **D5 (new).** At β_c, h = 0: slope of ln⟨P̄²⟩ vs ln N_s, N_s ∈ {8, 12, 16, 24}. Ising −2Δσ = −1.0363; Landau MF −1.5.
   Same σ construction (drop smallest / largest N_s for the systematic) and the same `classify_tol` rule (tol = 0.116).
   Not independent of EMSZ96's β/ν determination: this is a replication.
5. **Overall verdict** uses D1', D3, D4, D5: Ising if ≥ 2 say Ising (or inconsistent with mean field for D4) and none says MF;
   MF if ≥ 2 say MF and none says Ising; otherwise unresolved. **D4 has no power test** (not modelled); if it is unresolved,
   it counts as uninformative.
6. **Statistics.** 4 independent chains (alternately cold and hot start) of 40 000 measurements at every h = 0 point at β_c,
   and at β ∈ {2.28, 2.32, 2.35} for N_s ∈ {12, 16} and β ∈ {2.28, 2.32} for N_s = 24; 1 chain of 40 000 elsewhere.
   **No chain is extended after its data are seen** (no optional stopping). A C2 point whose measured N_eff = N/(2τ_int) is below
   1000 is reported as underpowered.
7. Job list `code/jobs_su2bh.json` (185 jobs, generator `code/make_jobs_su2bh.py`), measured cost on this box with measurements
   0.057 s / sweep at 16³×4 and 0.136 s / sweep at 24³×4, about 100 core-hours, about 12–13 h on 8 cores.

## Validation results available before this amendment (pre-specified rules from §2)
- V1 (β = 0 exact): h = 0.5, 1, 2: z = −1.01, +0.03, −2.15. **PASS** (all |z| < 3).
- V2 (2⁴, independent brute-force Metropolis): (β, h) = (2.0, 0.5): z = −0.51 (plaq), −1.42 (P̄), −1.80 (P̄²);
  (1.0, 2.0): z = +1.56, +2.23, +2.30. **PASS** by the rule (|z| < 3). The second set sits at 2.2–2.3σ, all with the same sign;
  this tension is noted and a longer Metropolis run is scheduled as a **post-hoc** check.
