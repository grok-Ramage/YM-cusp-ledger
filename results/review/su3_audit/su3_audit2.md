# SU(3) audit, part 2 (post hoc, after Thomas's review t30u, 2026-12-04)

Everything here was chosen after the data had been seen; it is exploratory and does not enter the validation pass rate. Saved raw data only; no new simulations.

## 1. Jacobian-corrected radial profile V(r) = −log[p(r)/r]

r = |P| (invariant under the Z3 rotation and the Z3×C symmetrisation, so the 2D symmetrised density and the rotated |P| give the same radial profile). Bins dr = s/k with s = std|P| and k = 3, 4, 6. Two tests, block bootstrap (blocks ≥ 4 τ_int(|P|), 200 resamples):
* **Landau fit:** weighted fit V(r) = c + a2 r² + a4 r⁴ + a6 r⁶ to bins with ≥ 5 counts; 'dip' = the fitted V has a local maximum at r > 0 followed by a lower-or-equal local minimum (barrier = V(r_max) − V(r_min2)). Reported: fraction of resamples with such a barrier, and the barrier (median and 16–84% range over resamples, 0 if none).
* **Direct bins:** largest rise ΔV = max over bins i<j of [V(r_j) − V(r_i)] that is followed by a fall ≥ 2 σ_bin later — i.e. a significant local maximum; reported as the fraction of resamples where it occurs.
A peak of p(|P|) near 0.03 that disappears after dividing by r is the 2D measure, not a phase: for a disordered 2D Gaussian V(r) rises monotonically from r = 0.

| beta | Ns | ergodic (dwell rule) | k | Landau dip fraction | barrier median [16–84%] | direct local-max fraction |
|---|---|---|---|---|---|---|
| 5.68 | 10 | Y | 3 | 6% | 0.000 [0.000–0.000] | 4% |
| 5.68 | 10 | Y | 4 | 8% | 0.000 [0.000–0.000] | 11% |
| 5.68 | 10 | Y | 6 | 9% | 0.000 [0.000–0.000] | 32% |
| 5.68 | 6 | Y | 3 | 0% | 0.000 [0.000–0.000] | 2% |
| 5.68 | 6 | Y | 4 | 0% | 0.000 [0.000–0.000] | 6% |
| 5.68 | 6 | Y | 6 | 0% | 0.000 [0.000–0.000] | 42% |
| 5.68 | 8 | Y | 3 | 0% | 0.000 [0.000–0.000] | 0% |
| 5.68 | 8 | Y | 4 | 0% | 0.000 [0.000–0.000] | 40% |
| 5.68 | 8 | Y | 6 | 0% | 0.000 [0.000–0.000] | 64% |
| 5.70 | 6 | Y | 3 | 1% | 0.000 [0.000–0.000] | 34% |
| 5.70 | 6 | Y | 4 | 1% | 0.000 [0.000–0.000] | 59% |
| 5.70 | 6 | Y | 6 | 2% | 0.000 [0.000–0.000] | 95% |
| 5.70 | 8 | N | 3 | 29% | 0.000 [0.000–0.077] | 86% |
| 5.70 | 8 | N | 4 | 18% | 0.000 [0.000–0.010] | 92% |
| 5.70 | 8 | N | 6 | 24% | 0.000 [0.000–0.056] | 100% |
| 5.70 | 10 | N | 3 | 11% | 0.000 [0.000–0.000] | 88% |
| 5.70 | 10 | N | 4 | 13% | 0.000 [0.000–0.000] | 93% |
| 5.70 | 10 | N | 6 | 22% | 0.000 [0.000–0.777] | 100% |

Plot: `results/review/su3_audit/radial_profile_jacobian_568_570.png`.

## 2. Sector flips: raw vs dwell-filtered (classification is POST HOC / exploratory)

Hysteresis sector history as in part 1 (threshold |P| > 0.05). Dwell filter: a sector segment counts only if it lasts ≥ ceil(τ_int(|P|)) measurements (or ≥ ceil(2τ_int)); consecutive surviving segments in the same sector are merged, so A→B→A blips shorter than the dwell are not flips. **Ergodic (post hoc):** ≥ 5 dwell-filtered flips (τ dwell) **and** every sector population ≥ 0.10. All three ingredients (≥5 flips, the 10% clause, the dwell rule) were chosen after seeing the data. Confined runs (> 80% of samples at |P| < 0.05) are n/a.

| beta | Ns | tau_int | raw flips | dwell ≥ τ | dwell ≥ 2τ | populations | ergodic |
|---|---|---|---|---|---|---|---|
| 5.50 | 6 | 0.5 | 92 | 92 | 89 | 0.26 / 0.32 / 0.42 | n/a (confined) |
| 5.50 | 8 | 0.6 | 5 | 5 | 4 | 0.10 / 0.20 / 0.70 | n/a (confined) |
| 5.50 | 10 | 0.5 | 0 | 0 | 0 | nan / nan / nan | n/a (confined) |
| 5.60 | 6 | 2.1 | 95 | 76 | 64 | 0.33 / 0.32 / 0.35 | Y |
| 5.60 | 8 | 1.6 | 42 | 41 | 38 | 0.38 / 0.19 / 0.44 | n/a (confined) |
| 5.60 | 10 | 1.0 | 4 | 4 | 4 | 0.60 / 0.00 / 0.40 | n/a (confined) |
| 5.65 | 6 | 7.1 | 78 | 24 | 13 | 0.27 / 0.37 / 0.36 | Y |
| 5.65 | 8 | 8.4 | 40 | 27 | 12 | 0.41 / 0.15 / 0.44 | Y |
| 5.65 | 10 | 6.2 | 25 | 25 | 23 | 0.20 / 0.24 / 0.56 | Y |
| 5.68 | 6 | 4.3 | 52 | 18 | 12 | 0.25 / 0.37 / 0.38 | Y |
| 5.68 | 8 | 11.6 | 28 | 8 | 6 | 0.15 / 0.67 / 0.18 | Y |
| 5.68 | 10 | 15.1 | 20 | 11 | 8 | 0.31 / 0.28 / 0.41 | Y |
| 5.70 | 6 | 6.1 | 42 | 15 | 11 | 0.38 / 0.44 / 0.18 | Y |
| 5.70 | 8 | 10.5 | 4 | 3 | 3 | 0.07 / 0.49 / 0.44 | **N** |
| 5.70 | 10 | 7.1 | 0 | 0 | 0 | 1.00 / 0.00 / 0.00 | **N** |
| 5.72 | 6 | 11.2 | 27 | 8 | 8 | 0.09 / 0.40 / 0.51 | **N** |
| 5.72 | 8 | 10.0 | 6 | 0 | 0 | 0.99 / 0.00 / 0.01 | **N** |
| 5.72 | 10 | 6.0 | 0 | 0 | 0 | 1.00 / 0.00 / 0.00 | **N** |
| 5.75 | 6 | 5.3 | 14 | 5 | 5 | 0.29 / 0.47 / 0.24 | Y |
| 5.75 | 8 | 5.0 | 0 | 0 | 0 | 1.00 / 0.00 / 0.00 | **N** |
| 5.75 | 10 | 2.2 | 0 | 0 | 0 | 1.00 / 0.00 / 0.00 | **N** |
| 5.80 | 6 | 5.0 | 21 | 11 | 6 | 0.33 / 0.43 / 0.24 | Y |
| 5.80 | 8 | 1.8 | 0 | 0 | 0 | 1.00 / 0.00 / 0.00 | **N** |
| 5.80 | 10 | 1.9 | 0 | 0 | 0 | 1.00 / 0.00 / 0.00 | **N** |
| 5.90 | 6 | 4.0 | 10 | 4 | 2 | 0.60 / 0.20 / 0.20 | **N** |
| 5.90 | 8 | 1.4 | 0 | 0 | 0 | 1.00 / 0.00 / 0.00 | **N** |
| 5.90 | 10 | 1.5 | 0 | 0 | 0 | 1.00 / 0.00 / 0.00 | **N** |

## 3. chi_max: restated

Near the peak (5.65–5.72) the non-ergodic runs are: Ns=8 β=5.7, Ns=10 β=5.7, Ns=6 β=5.72, Ns=8 β=5.72, Ns=10 β=5.72. A stuck run samples only intra-sector fluctuations, so its χ is biased low, and **reweighting from a run that does not visit the other states is not valid**. The part-1 reweighted value at Ns = 10 also rests on a Kish effective sample of 42.
**Result: the χ_max volume exponent is inconclusive (non-ergodic points, pre-asymptotic volumes).** The earlier statement that Ns³ is disfavoured is withdrawn: χ_max ∝ V holds only for L ≫ ξ, and at Nt = 4 the transition is weak, so Ns = 6–10 is probably pre-asymptotic.

Optional refit, ergodic runs only, no reweighting (largest grid χ per Ns among ergodic runs in 5.65–5.72): Ns=6: 0.746(0.043) at β=5.7, Ns=8: 1.219(0.088) at β=5.68, Ns=10: 1.815(0.268) at β=5.68.
Slope g = 1.72 ± 0.25 from 3 points. Caveats: the grid (0.02–0.03) can miss the true peak, which narrows like 1/V, so these are lower bounds on χ_max; with 3 points and pre-asymptotic volumes this does not discriminate between orders either.

## 4. B4 provenance and convention

Single convention throughout: **B4 = ⟨|P|⁴⟩/⟨|P|²⟩²**. For an isotropic 2D Gaussian |P|² is exponential, so ⟨|P|⁴⟩ = 2⟨|P|²⟩² and B4 = 2 exactly (Monte-Carlo check with 2×10⁶ draws: 2.0002).
B4 → 1 for a sharp ordered ring, and B4 > 2 for a mixture of a centre peak and a ring. The first-order signature is therefore a **maximum above 2** near β_c (equivalent to a minimum of U = 1 − B4/2 style cumulants). The part-1 wording 'minimum not resolved' referred to the ordered-side limit and is withdrawn.
**All B4 values are raw (unreweighted), each at its run's own β.** The 3.45(60) is Ns = 10 at β = 5.65 (raw, not reweighted).

| Ns | β=5.6 | β=5.65 | β=5.68 | β=5.7 | β=5.72 | max on grid |
|---|---|---|---|---|---|---|
| 6 | 2.78(0.25) | 2.07(0.13) | 1.69(0.07) | 1.60(0.08) | 1.40(0.07) n-e | 2.78(0.25) at 5.60, 3.1σ above 2 |
| 8 | 2.20(0.09) | 2.66(0.19) | 1.85(0.13) | 1.32(0.06) n-e | 1.21(0.04) n-e | 2.66(0.19) at 5.65, 3.4σ above 2 |
| 10 | 1.96(0.07) | 3.45(0.57) | 2.32(0.24) | 1.15(0.03) n-e | 1.10(0.01) n-e | 3.45(0.57) at 5.65, 2.5σ above 2 |

'n-e' = non-ergodic run (post hoc dwell rule). The Ns = 10, β = 5.65 value comes from a run that is 80% inside |P| < 0.05 with a long tail; its large error reflects that tail.

## 5. β = 6.0 (and 5.7) zero-temperature plaquette by orientation; directional Polyakov loops

**What was stored:** per configuration the code saved the total plaquette, the average over the 3 planes containing direction 0 (`plaq_t`) and the average over the 3 planes not containing it (`plaq_s`), plus the Polyakov loop along direction 0 only. **The six individual plane averages and the Polyakov loops along directions 1–3 were not stored**, so they cannot be reported from saved data. The t/s split is the available test of directional ordering.

| run | plaq (all 6) | planes with dir 0 (3) | planes without dir 0 (3) | t − s | ⟨abs P_0⟩ |
|---|---|---|---|---|---|
| su3_zt_L12_b5.700_cold | 0.549094(104) | 0.549067(102) | 0.549121(110) | -53(51)×10⁻⁶ | 0.0071 |
| su3_zt_L12_b6.000_cold | 0.593658(49) | 0.593683(53) | 0.593632(52) | +51(48)×10⁻⁶ | 0.0078 |
| su3_zt_L4_b5.700_cold | 0.559583(546) | 0.559268(561) | 0.559897(618) | -628(465)×10⁻⁶ | 0.1262 |
| su3_zt_L4_b6.000_cold | 0.596922(374) | 0.596744(418) | 0.597101(435) | -357(415)×10⁻⁶ | 0.1823 |
| su3_zt_L6_b5.700_cold | 0.549895(456) | 0.549957(435) | 0.549834(499) | +123(222)×10⁻⁶ | 0.0335 |
| su3_zt_L6_b6.000_cold | 0.594681(182) | 0.594781(189) | 0.594580(223) | +201(192)×10⁻⁶ | 0.0656 |
| su3_zt_L8_b5.700_cold | 0.549303(332) | 0.549242(323) | 0.549363(342) | -121(132)×10⁻⁶ | 0.0141 |
| su3_zt_L8_b5.700_hot | 0.548918(302) | 0.548898(307) | 0.548937(317) | -39(112)×10⁻⁶ | 0.0147 |
| su3_zt_L8_b6.000_cold | 0.594421(106) | 0.594445(110) | 0.594398(128) | +47(107)×10⁻⁶ | 0.0301 |

(errors τ_int-corrected, in units of the last digits.)

