# SU(2) two-knob (β, h) scan: results

**Scope:** YM-cusp-ledger only. SU(2) Wilson action plus a Polyakov-loop source, N_t = 4, N_s ∈ {8, 12, 16, 24}. Nothing here is compared with the optical or samephys ledgers.
**Plan:** pre-registration `notes/su2_bh_preregistration.md` (commit 402af72, 2026-12-05 19:21:30 EST), then amendment A1 `notes/su2_bh_preregistration_amendment1.md` (03fa76e, 19:35:22 EST). Both were committed before any production data existed.
**Data:** 185 jobs, 40 000 measurements each (one per sweep), 4 chains at the key h = 0 points. Production ran from 2026-12-05 19:35:31 EST to 2026-12-06 20:28:08 EST. SHA-384 sums of all 185 raw files were taken at 20:29:18 EST, before any analysis (`results/SHA384SUMS_su2bh_raw`).
**Analysis:** `code/ym/su2bh_analysis.py`, committed in f90c051 before any production file was examined, plus the two post-hoc fixes listed in §6. Output is `results/su2bh/analysis.json`.
**Status of the result:** the literature (Engels, Mashkevich, Scheideler & Zinovjev 1996) already puts this transition in the 3D Ising class. **This is a replication, not a discovery.**

## 1. Verdict in plain words
~~- **Universality class: consistent with 3D Ising, inconsistent with Landau mean field.**~~ - **Universality class: consistent with 3D Ising under the pre-set rules D1', D3, D4, D5 (amendment A1); D4 and D5 are inconsistent with Landau mean field by their pre-set criteria. This is a replication of Engels et al. 1996, not a demonstration.** *(Correction 2026-12-06)* This follows the pre-registered A1 rule, and every verdict-bearing test that returned a class said Ising: D1', D3 (N_s = 16 and 24), D4 at β = 2.32, and D5. D4 at β = 2.28 was undefined. No test said mean field.
  - The strongest single number is D5. ⟨P̄²⟩ ∝ N_s^s with s = −1.050 ± 0.017, against Ising −1.036 and mean field −1.5.
- **Cusp / endpoint structure: the pre-registered "cusp detected" rule does NOT pass.** Two of its sub-conditions fail:
  - **C1 fails at one point.** The fixed-origin curvature at N_s = 8, β = 2.25 is a = 22 ± 42. It is positive but not resolved at 2σ.
  - **C2 (strict) fails at N_s = 24.** The only β ≥ 2.32 run there (β = 2.32) has a nearly empty central bin: the full-sample estimate is ΔV ≈ 10.8, but the central bin is empty in more than 10% of bootstrap resamples, so the pre-registered estimator marks it censored and gives no error. The barrier is too deep for the estimator, so it cannot count as a ≥ 3σ detection.
  ~~- **What this means:** neither failure is evidence *against* an endpoint. One is an imprecise curvature at the smallest lattice; the other is a barrier too deep to measure. Under the pre-registered rules the formal outcome is still "not detected".~~ **What this means:** the two failures are limits of the estimator (one imprecise curvature, one censored barrier); they neither support nor exclude an endpoint. The formal outcome under the pre-registered rules is **cusp not detected (FAIL)**. *(Correction 2026-12-06)*
  - **Post hoc, labelled as such:** counting a censored barrier as a double well, C2 passes. In the data, every condition other than C1 at that one point then holds: single well for β ≤ 2.25, double well for β ≥ β_c, the h-direction obeying the exact tilt identity (V5), and a bimodal wedge that opens with β (C4).
~~- **Coexistence line and endpoint.**~~ - **Coexistence line and endpoint (descriptive; the pre-registered cusp test FAILED, so no endpoint is claimed as detected).** *(Correction 2026-12-06)*
  - The line is h = 0 for β > β_c. This is fixed by the exact Z2 symmetry together with the tilt identity, which V5 verifies.
  ~~- The endpoint is at β_c.~~ The literature endpoint is β_c = 2.29895(10) (EMSZ96); this scan did not determine it. *(Correction 2026-12-06)* At β_c itself the h = 0 histogram is already double-peaked on every volume (a < 0, barrier 0.71–0.84; §3), ~~as expected for 3D Ising, where the critical order-parameter distribution is bimodal.~~ in line with the 3D Ising expectation of a bimodal critical distribution (the quantitative test is D3, B4). *(Correction 2026-12-06)* Landau mean field at T_c would be single-welled with B4 = 2.19.
  - The bimodal region at fixed volume, h < h_bi(β, N_s), **shrinks with volume**: h_bi ∝ N_s^(−1.78 ± 0.05) at β = 2.32. ~~So the finite-volume "cusp" is a short-range finite-size effect, not a mean-field spinodal.~~ By D4's pre-set criterion this scaling is inconsistent with mean field; no further interpretation is made. *(Correction 2026-12-06)*
- **Unresolved tension (not in the verdict):** the susceptibility slope D2' = −0.698 ± 0.010 sits on the mean-field side. It is also inconsistent with the scaling relation s_χ = s_P − 1 = −0.767 implied by D1'. D2 and D2' failed the power test and are excluded, so this is reported as **unresolved**; the cause is not known.

## 2. Validation and check table

| id | check | result | numbers | pre-specified? |
|---|---|---|---|---|
| V1 | β = 0 exact ⟨P⟩ = I₂(h)/I₁(h) | PASS | z = −1.01, +0.03, −2.15 (h = 0.5, 1, 2) | yes (402af72) |
| V2 | 2⁴ independent brute-force Metropolis | PASS | (2.0, 0.5): z = −0.51, −1.42, −1.80; (1.0, 2.0): z = +1.56, +2.23, +2.30 | yes |
| V2-ph | longer Metropolis re-check at (β, h) = (1.0, 2.0): 4 chains × 31 000 sweeps vs 600 000 heat-bath sweeps | PASS | plaq 0.27555(39) vs 0.27614(8), z = −1.47; P̄ 0.5352(11) vs 0.5359(2), z = −0.54; P̄² 0.3052(11) vs 0.3056(2), z = −0.33. The earlier 2.2–2.3σ tension is not reproduced | **post hoc** |
| V3 | h = 0 reproduction of `lattice-mc` (`polyakov_Nt4.csv`: plaq, ⟨\|P̄\|⟩, B4) and the 8⁴ plaquette | **FAIL** (cause unresolved; lattice-mc side: error bars pending recheck (unfreeze gate)) | 43 comparisons, 91% within 2σ, max \|z\| = 5.21. Outliers: N_s = 8, β = 2.35: ⟨\|P̄\|⟩ 0.2196(12) vs 0.2303(21), z = −4.5; B4 1.2400(65) vs 1.1813(92), z = +5.2. N_s = 16, β = 2.25: ⟨\|P̄\|⟩ 0.0301(3) vs 0.0265(10), z = +3.6. N_s = 12, β = 2.40 plaq z = +2.1. 8⁴ plaquette 0.586263(38) vs 0.586199(19) (Vairinhos & de Forcrand), z = +1.5 | yes |
| V4 | linear response at β = 2.20: ⟨P̄⟩_h/h vs χ₀ = V⟨P̄²⟩₀ | PASS | h = 0.0025: N_s = 8: 1.68(31) vs 2.051(23), z = −1.20; 12: 2.11(15) vs 2.058(26), z = +0.33; 16: 2.04(11) vs 2.074(25), z = −0.27. At h = 0.005 (reported only): z = +0.91, +2.44, +1.21 | yes |
| V5 | tilt identity p_h ∝ p₀ e^{hVP̄} (two-sample χ², Kish ESS ≥ 100) | PASS | 72 compared, 71 with p > 0.01 (99%). The one failure: N_s = 16, β = 2.35, h = 0.0025 (χ² = 4915 for 7 dof), where the h = 0 chains never tunnel (§4). 52 pairs not compared (Kish ESS < 100) | yes |
| V5a | a(h) = a(0) at the fixed origin | reported | 39 pairs, 97% within 2σ, max \|z\| = 2.37 | yes (no threshold) |
| V6 | thermalisation: dropping 10% / 25% moves the mean by < 2σ | PASS | 184 / 184 N_t = 4 chains | yes |
| V6-ch | cold vs hot chains at the 4-chain h = 0 points (Z2-even observables) | agree | ⟨\|P̄\|⟩ max \|z\| = 1.32; plaquette max \|z\| = 2.41 (N_s = 12, β = 2.35). Signed P̄ differs where chains stay in one Z2 sector (N_s = 16, β = 2.35: two chains at +0.225, two at −0.225; N_s = 24, β = 2.32: three at +0.174, one at −0.174) | yes (A1 item 6, reported only) |

**On the V3 failure, stated honestly.**
- The pre-registered rule (each |z| < 3) fails, and **the cause is unresolved.** One plausible contributor is the error bar of the old `lattice-mc` run at N_s = 8, β = 2.35. That run used 1500 measurements, one every 2 sweeps (3000 sweeps), and quoted τ = 1.48. The new run sees τ ≈ 181 measurements at the same point, because Z2 tunnelling is slow, ~~so the old error is very likely underestimated. That is a likelihood, not a demonstrated cause.~~ The τ ≈ 181 is τ_int of the signed P̄ (Z2-odd), whereas ⟨|P̄|⟩ and B4 are Z2-even, so the two τ values are not like-for-like. Whether the old error is underestimated is untested: the lattice-mc error bars are pending the error-bar recheck (unfreeze gate), which has not been run. V3 stays FAIL with its cause unresolved. *(Correction 2026-12-06)*
- The two codes are independent: the old one is a numpy checkerboard, the new one is numba and sequential. The plaquette agrees everywhere within 2.2σ.

## 3. Decision rules: numbers

Ising references are derived from Δσ = 0.5181489(10), Δε = 1.412625(10) (Kos, Poland, Simmons-Duffin & Vichi, JHEP 08 (2016) 036): 1/δ = 0.20878, slope of χ = −0.79122, −2β/ν = −1.03630. Mean field: 1/3, −2/3, −1.5. B4: Ising 1.597(16) (EMSZ96 g_r = −1.403(16)); Landau MF at T_c 2.1884.

| rule | in verdict? | estimate | class |
|---|---|---|---|
| D1 (original): ln⟨P̄⟩ vs ln h, N_s = 24, β_c, 2σ finite-size filter | no (failed power test) | s = 0.2290 ± 0.0005, χ²/dof = 10.4, 7 points | unresolved (χ²/dof > 3) |
| **D1'** (A1): 2% finite-size filter, σ = stat ⊕ window shift, tolerance 0.0311 | **yes** | s = 0.2331 ± 0.0045 (stat 0.0018 after the χ² scale factor, χ²/dof = 31.6; sys 0.0041), 8 points | **Ising** (0.024 from Ising, 0.100 from MF; limit 2σ + tol = 0.040) |
| D2 (original): ln χ vs ln h | no | s = −0.703 ± 0.007, χ²/dof = 1.9 | unresolved (window shift −0.729 > 2σ) |
| D2' (A1) | no (failed power test) | s = −0.698 ± 0.010, 4 points | "mf" by the rule; **unresolved tension**, see §1 |
| **D3**: B4 at β_c, h = 0 | **yes** | N_s = 16: 1.616 ± 0.013 (slope term 0.003); N_s = 24: 1.579 ± 0.019 (slope term 0.006) | **Ising** (both) |
| **D4**: h_bi ∝ N_s^q | **yes** | β = 2.32: q = −1.78 ± 0.05 (N_s = 8, 12, 16: h_bi = 0.00677(27), 0.00328(5), 0.00197(2)); β = 2.28: undefined (one volume) | **inconsistent with MF** (β = 2.32) |
| **D5**: ln⟨P̄²⟩ vs ln N_s at β_c, h = 0 | **yes** | s = −1.0495 ± 0.0174 (χ²/dof = 1.7) | **Ising** (0.8σ from −1.036; 26σ from −1.5) |

Pre-registered vote: D1' Ising, D3 Ising, D4 (β = 2.32) Ising, D4 (β = 2.28) unresolved, D5 Ising, none MF → **Ising**.

β_c, h = 0 values per volume:

| N_s | B4 | ⟨P̄²⟩ | ⟨\|P̄\|⟩ | a at P̄ = 0 | barrier ΔV | τ_int (meas.) | N_eff |
|---|---|---|---|---|---|---|---|
| 8 | 1.6438(64) | 0.025991(149) | 0.14422(54) | −77(8) | 0.708(25) | 32 | 2526 |
| 12 | 1.6252(101) | 0.016767(157) | 0.11608(71) | −122(16) | 0.735(35) | 75 | 1084 |
| 16 | 1.6164(130) | 0.012444(148) | 0.10008(79) | −166(26) | 0.741(49) | 119 | 684 |
| 24 | 1.5789(188) | 0.008389(159) | 0.08274(100) | −310(49) | 0.841(63) | 347 | 265 |

- B4 falls toward 1.597 as N_s grows, ~~consistent with EMSZ96's positive correction-to-scaling term.~~ (no test of a correction-to-scaling term was made; descriptive only). *(Correction 2026-12-06)* All four volumes are double-welled at β_c, ~~with a barrier of 0.7–0.84 that grows only slowly with volume.~~ with barriers 0.708(25), 0.735(35), 0.741(49), 0.841(63) for N_s = 8, 12, 16, 24 (no volume-scaling test was pre-specified). *(Correction 2026-12-06)*
- **Literature comparison (replication):** the β_c used is EMSZ96's 2.29895(10). The B4 values agree with their g_r^∞ + 3 = 1.597(16) at N_s = 24 (−0.9σ_tot) and N_s = 16 (+0.9σ_tot). ~~D5 reproduces the Ising β/ν: 0.525(9) here against 0.5181 from the bootstrap.~~ D5 gives β/ν = 0.525(9), 0.8σ from the conformal-bootstrap value 0.5181 (D5 is a pre-set A1 rule). *(Correction 2026-12-06)*
- **N_eff caveat:** at N_s = 24, N_eff = 265 at β_c lies just above the power test's lower N_eff for D3 and D5 (250).

## 4. C conditions (cusp)

| condition | result | detail |
|---|---|---|
| C1: a(0) > 0 at ≥ 2σ for β ≤ 2.25, every N_s | **FAIL** | passes at 5 of 6 points (e.g. N_s = 16, β = 2.25: a = 677 ± 221). Fails at N_s = 8, β = 2.25: a = 22 ± 42 |
| C2a: ΔV > 0 at ≥ 3σ for some β ≥ 2.32, every N_s ≥ 12 (strict) | **FAIL** | N_s = 12: β = 2.32 ΔV = 2.57(5), 2.35 ΔV = 5.93(27); N_s = 16: β = 2.32 ΔV = 4.26(16); N_s = 24: β = 2.32 censored (full-sample ΔV ≈ 10.8 from a nearly empty central bin; empty in > 10% of resamples, so no error) |
| C2a, counting censored as a double well | PASS | **post hoc** sensitivity check |
| C2b: no β ≤ 2.25 point with ΔV > 0 at ≥ 3σ | PASS | largest is N_s = 8, β = 2.25: ΔV = 0.023(22) |
| C3: V5 passes | PASS | 99% |
| C4: h_bi non-decreasing in β above β_c, at fixed N_s | PASS after post-hoc fix 2 (§6); FAIL before it | N_s = 8: 0.00677 → 0.00893 → 0.01048 (β = 2.32, 2.35, 2.40); N_s = 12: 0.00328 → 0.00418 (2.40 censored). Other uncensored values are in `analysis.json` |

**Ergodicity caveat.** At β ≥ 2.35 (N_s ≥ 12) and at β = 2.32 (N_s = 24) the h = 0 chains do not tunnel between the ±P̄ sectors (V6-ch). Their τ_int and N_eff for Z2-odd quantities are therefore not meaningful: the small τ values there (2–12) reflect trapping, not fast decorrelation. The Z2-symmetrised histograms rest on the exact symmetry in those runs, not on observed tunnelling. Points that tunnel slowly (N_s = 16, β = 2.32: τ ≈ 1925, N_eff ≈ 55; N_s = 12, β = 2.32: N_eff ≈ 241) fall below A1's N_eff ≥ 1000 power level for C2. ~~They are detections nonetheless, but their errors are less reliable.~~ Their ≥ 3σ status therefore rests on error bars that are less reliable than A1's power level assumes. *(Correction 2026-12-06)*

## 5. Plots (`results/su2bh/plots/`)
SVG files are committed. The PNG copies stay on the box (`/workspace/ym-lattice/su2bh-wt/results/su2bh/plots/*.png`) because the commit connector accepts text only; their SHA-384 sums are in `results/SHA384SUMS_su2bh`.
- `veff_grid`: V_eff(P̄) = −ln p, fixed origin P̄ = 0, for β ∈ {2.20, 2.25, 2.28, β_c, 2.32, 2.35, 2.40} × N_s ∈ {8, 12, 16} × h ≤ 0.02.
- `B4_vs_beta`: B4 against β per N_s, with Ising and MF reference lines.
- `isotherm_betac`: ⟨P̄⟩ and χ against h at β_c, log-log, with the fit window marked.
- `P2_vs_Ns`: the D5 fit against the Ising and MF slopes.
- `coexistence_map`: the (β, h) plane, showing the h = 0 coexistence line, the endpoint, and h_bi(β) per N_s (uncensored points only; censored points marked ×).

## 6. Deviations (all post hoc, after data were seen)
1. **Memory fix in the analysis.** The committed analysis cached bootstrap indices for every point (about 0.5 GB per 4-chain point). The first run was killed by the kernel OOM killer after 95 of 149 points. The fix frees the cache after each point. The indices are generated identically, so no estimator or error changes; the analysis output is deterministic.
2. **C4 used censored h_bi values.** The pre-registration (§4) defines h_bi only where the h = 0 barrier is uncensored. The committed C4 code also used censored points, where the smoothing fills empty bins. The fix applies the rule exactly as D4 already did. Effect: C4 goes from FAIL (h_bi decreasing from β = 2.35 to 2.40 at N_s = 12 and 16, both censored) to PASS. No other number in `analysis.json` changed; this was checked by diffing against the pre-fix output, `analysis_before_C4fix.json` (box only; before/after C4 values in `results/su2bh/C4fix_effect.json`). The plot was changed the same way.
3. **V2-ph:** the longer Metropolis re-check is post hoc, as announced in A1.
4. **Signed-P̄ cold/hot comparison and the C2 censored variant** are extra looks, labelled post hoc.
5. **Brief vs pre-registration:** N_s = 24 was added and the source acts on every time slice. Both were decided in the pre-registration, before any data.

## 7. Log note (not a deviation)
- Wall-clock durations in `logs-su2bh/production.log` are inflated by pauses of the box, not by slow code. Pauses were seen overnight from about 21:16 Dec 5 to 04:43 Dec 6, about 17:00–18:07, about 18:21–18:53 and about 19:33–20:15 EST, with shorter slowdowns besides.
- Evidence: worker CPU time tracked process elapsed time, and a direct sample during the run showed the normal rate (about 60 measurements per second at 12³×4).
- The cause is unknown; no published policy explaining it was found.
- The data are unaffected: each job is a deterministic sequence of sweeps that resumed exactly where it stopped.

## 8. Reproduce
From `code/`:
- `/workspace/venv-su2bh/bin/python -m ym.su2bh_analysis --raw ../results/raw/su2bh --out ../results/su2bh`
- then `-m ym.su2bh_plots ../results/su2bh`
- and `-m ym.su2bh_validate_posthoc` for V2-ph.

Hashes: `results/SHA384SUMS_su2bh_raw` (raw npz, taken before analysis) and `results/SHA384SUMS_su2bh` (outputs).
