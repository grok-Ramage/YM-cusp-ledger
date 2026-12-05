# SU(3) audit (post hoc, after Thomas's review t29u, 2026-12-04)

Everything in this file was chosen **after** the SU(3) data had been seen. It is exploratory and does not enter the validation pass rate.

## 1. Plaquette audit (zero temperature)

Normalisation (code read, `lattice.py`): `plaquette_field` = (1/N) Re Tr U_p at every site; `plaquette()` averages it over all sites and divides the sum over the 6 planes mu<nu by 6. That is the standard <(1/3) Re Tr U_p>, the same quantity as Boyd96's P0 column (REFERENCES.md line 91). Thermalisation sweeps are stored separately (`therm_plaq`) and never enter `plaq`.

| run | N meas | mean (all) | drop 10% | drop 25% | drop 50% | tau_int (meas) | naive err | tau-corrected err | blocked bootstrap err (b=4tau) | blocking err b=1,4,16,64 | <abs P_t> |
|---|---|---|---|---|---|---|---|---|---|---|---|
| su3_zt_L4_b5.700_cold | 600 | 0.559583 | 0.559958 | 0.560234 | 0.559658 | 0.95 | 0.000396 | 0.000546 | 0.000551 | 0.000396, 0.000530, 0.000582, 0.000547 | 0.1262 |
| su3_zt_L4_b6.000_cold | 600 | 0.596922 | 0.596921 | 0.596853 | 0.597342 | 0.59 | 0.000344 | 0.000374 | 0.000408 | 0.000344, 0.000399, 0.000430, 0.000349 | 0.1823 |
| su3_zt_L6_b5.700_cold | 600 | 0.549895 | 0.549793 | 0.549944 | 0.550367 | 2.14 | 0.000221 | 0.000456 | 0.000343 | 0.000221, 0.000334, 0.000411, 0.000478 | 0.0335 |
| su3_zt_L6_b6.000_cold | 600 | 0.594681 | 0.594590 | 0.594566 | 0.594516 | 0.75 | 0.000148 | 0.000182 | 0.000167 | 0.000148, 0.000163, 0.000192, 0.000191 | 0.0656 |
| su3_zt_L8_b5.700_cold | 600 | 0.549303 | 0.549343 | 0.549427 | 0.549431 | 3.92 | 0.000119 | 0.000332 | 0.000281 | 0.000119, 0.000188, 0.000286, 0.000301 | 0.0141 |
| su3_zt_L8_b5.700_hot | 600 | 0.548918 | 0.549036 | 0.549269 | 0.549301 | 2.68 | 0.000130 | 0.000302 | 0.000236 | 0.000130, 0.000199, 0.000278, 0.000276 | 0.0147 |
| su3_zt_L8_b6.000_cold | 600 | 0.594421 | 0.594465 | 0.594515 | 0.594596 | 0.78 | 0.000085 | 0.000106 | 0.000103 | 0.000085, 0.000101, 0.000097, 0.000094 | 0.0301 |

Plot: `results/review/su3_audit/plaquette_history_zt.png`.

## 2. Z3 ergodicity per finite-T run (Nt=4)

Sector = arg P rounded to the nearest of 0, 2pi/3, 4pi/3. Hysteresis: the current sector changes only when |P| > 0.05 in a new sector; a change counts as one flip. 'near origin' = fraction with |P| < 0.05. Populations use all configurations with |P| > 0.05. N_eff = N/(2 tau_int(|P|)). Variant with threshold 0.03 in the last flip column. Runs with < 5 flips, **or** with any sector population below 0.10 (rule tightened by me after seeing that 6 noise flips can coexist with populations 0.99/0.00/0.01), are flagged non-ergodic (N); runs with > 80% of configurations inside |P| < 0.05 are confined, where sector flips are meaningless (n/a). Non-ergodic runs: their lobe weights and 2D curvature are unreliable and they must not be used for barrier estimates.

| beta | Ns | flips (thr 0.05) | flips (thr 0.03) | pop sector 0 / 1 / 2 | near origin | tau_int(abs P) | N_eff | ergodic |
|---|---|---|---|---|---|---|---|---|
| 5.50 | 6 | 92 | 287 | 0.26 / 0.32 / 0.42 | 0.83 | 0.5 | 968 | n/a (confined) |
| 5.50 | 8 | 5 | 105 | 0.10 / 0.20 / 0.70 | 0.99 | 0.6 | 816 | n/a (confined) |
| 5.50 | 10 | 0 | 18 | nan / nan / nan | 1.00 | 0.5 | 993 | n/a (confined) |
| 5.60 | 6 | 95 | 227 | 0.33 / 0.32 / 0.35 | 0.61 | 2.1 | 237 | Y |
| 5.60 | 8 | 42 | 177 | 0.38 / 0.19 / 0.44 | 0.87 | 1.6 | 321 | n/a (confined) |
| 5.60 | 10 | 4 | 80 | 0.60 / 0.00 / 0.40 | 0.99 | 1.0 | 501 | n/a (confined) |
| 5.65 | 6 | 78 | 146 | 0.27 / 0.37 / 0.36 | 0.27 | 7.1 | 70 | Y |
| 5.65 | 8 | 40 | 104 | 0.41 / 0.15 / 0.44 | 0.51 | 8.4 | 60 | Y |
| 5.65 | 10 | 25 | 95 | 0.20 / 0.24 / 0.56 | 0.80 | 6.2 | 80 | Y |
| 5.68 | 6 | 52 | 67 | 0.25 / 0.37 / 0.38 | 0.14 | 4.3 | 116 | Y |
| 5.68 | 8 | 28 | 51 | 0.15 / 0.67 / 0.18 | 0.23 | 11.6 | 43 | Y |
| 5.68 | 10 | 20 | 51 | 0.31 / 0.28 / 0.41 | 0.47 | 15.1 | 33 | Y |
| 5.70 | 6 | 42 | 56 | 0.38 / 0.44 / 0.18 | 0.11 | 6.1 | 82 | Y |
| 5.70 | 8 | 4 | 8 | 0.07 / 0.49 / 0.44 | 0.06 | 10.5 | 48 | **N** |
| 5.70 | 10 | 0 | 2 | 1.00 / 0.00 / 0.00 | 0.02 | 7.1 | 71 | **N** |
| 5.72 | 6 | 27 | 43 | 0.09 / 0.40 / 0.51 | 0.06 | 11.2 | 45 | **N** |
| 5.72 | 8 | 6 | 8 | 0.99 / 0.00 / 0.01 | 0.02 | 10.0 | 50 | **N** |
| 5.72 | 10 | 0 | 0 | 1.00 / 0.00 / 0.00 | 0.00 | 6.0 | 84 | **N** |
| 5.75 | 6 | 14 | 18 | 0.29 / 0.47 / 0.24 | 0.02 | 5.3 | 95 | Y |
| 5.75 | 8 | 0 | 0 | 1.00 / 0.00 / 0.00 | 0.00 | 5.0 | 100 | **N** |
| 5.75 | 10 | 0 | 0 | 1.00 / 0.00 / 0.00 | 0.00 | 2.2 | 231 | **N** |
| 5.80 | 6 | 21 | 36 | 0.33 / 0.43 / 0.24 | 0.04 | 5.0 | 99 | Y |
| 5.80 | 8 | 0 | 0 | 1.00 / 0.00 / 0.00 | 0.00 | 1.8 | 275 | **N** |
| 5.80 | 10 | 0 | 0 | 1.00 / 0.00 / 0.00 | 0.00 | 1.9 | 265 | **N** |
| 5.90 | 6 | 10 | 13 | 0.60 / 0.20 / 0.20 | 0.01 | 4.0 | 126 | Y |
| 5.90 | 8 | 0 | 0 | 1.00 / 0.00 / 0.00 | 0.00 | 1.4 | 358 | **N** |
| 5.90 | 10 | 0 | 0 | 1.00 / 0.00 / 0.00 | 0.00 | 1.5 | 328 | **N** |

Note: in the confined phase (low beta) the cloud is centred on 0, so 'flips' there are just noise around the origin, not tunnelling between ordered states; the count is only an ergodicity diagnostic for runs where lobes exist.

## 3. Z3-rotated analysis

Each configuration's P is multiplied by the Z3 phase that brings arg P into (-pi/3, pi/3). |P| is unchanged by this; the rotated Re P is the order parameter in the real sector, and the sector populations are reported separately in section 2.
Dip depth = -log(p_min / p_lower), where p_lower is the smaller of the two highest maxima of the smoothed histogram (40 bins over [0, q99.9], Gaussian smoothing 1.5 bins) and p_min the smallest value between them. 0 means unimodal. Errors: block bootstrap (blocks >= 4 tau_int, 200 resamples); 'bimodal %' is the fraction of resamples with two maxima. A dip is censored if the raw count in the minimum bin is 0.

| beta | Ns | dip |P| | err | bimodal % | dip rotated Re P | err | bimodal % | censored | ergodic |
|---|---|---|---|---|---|---|---|---|---|
| 5.60 | 6 | 0.00 | 0.04 | 14 | 0.00 | 0.06 | 24 | no | Y |
| 5.60 | 8 | 0.00 | 0.00 | 8 | 0.00 | 0.06 | 28 | no | n/a |
| 5.60 | 10 | 0.00 | 0.04 | 26 | 0.00 | 0.06 | 4 | no | n/a |
| 5.65 | 6 | 0.01 | 0.06 | 94 | 0.04 | 0.08 | 98 | no | Y |
| 5.65 | 8 | 0.07 | 0.10 | 96 | 0.09 | 0.12 | 96 | no | Y |
| 5.65 | 10 | 0.00 | 0.07 | 40 | 0.00 | 0.07 | 42 | no | Y |
| 5.68 | 6 | 0.01 | 0.05 | 84 | 0.00 | 0.05 | 94 | no | Y |
| 5.68 | 8 | 0.09 | 0.09 | 100 | 0.05 | 0.08 | 100 | no | Y |
| 5.68 | 10 | 0.01 | 0.14 | 98 | 0.10 | 0.19 | 96 | no | Y |
| 5.70 | 6 | 0.30 | 0.13 | 100 | 0.15 | 0.14 | 99 | no | Y |
| 5.70 | 8 | 0.00 | 0.02 | 34 | 0.02 | 0.11 | 87 | no | N |
| 5.70 | 10 | 0.27 | 0.26 | 58 | 0.60 | 0.35 | 57 | no | N |
| 5.72 | 6 | 0.00 | 0.04 | 52 | 0.00 | 0.07 | 76 | no | N |
| 5.72 | 8 | 0.01 | 0.14 | 54 | 0.00 | 0.08 | 54 | no | N |
| 5.72 | 10 | 0.00 | 0.00 | 0 | 0.00 | 0.00 | 0 | no | N |
| 5.75 | 6 | 0.00 | 0.01 | 26 | 0.00 | 0.03 | 54 | no | Y |
| 5.75 | 8 | 0.00 | 0.00 | 0 | 0.00 | 0.00 | 0 | no | N |
| 5.75 | 10 | 0.00 | 0.01 | 0 | 0.00 | 0.00 | 0 | no | N |
| 5.80 | 6 | 0.04 | 0.07 | 92 | 0.11 | 0.08 | 99 | no | Y |
| 5.80 | 8 | 0.00 | 0.00 | 0 | 0.00 | 0.00 | 0 | no | N |
| 5.80 | 10 | 0.00 | 0.00 | 0 | 0.00 | 0.00 | 0 | no | N |

**Ns² test:** a dip-vs-Ns² fit needs a nonzero dip at the same beta on at least 3 volumes.
- beta=5.65: nonzero |P| dip at Ns = [6, 8]: 0.01(0.06), 0.07(0.10)
- beta=5.68: nonzero |P| dip at Ns = [6, 8, 10]: 0.01(0.05), 0.09(0.09), 0.01(0.14)
- beta=5.7: nonzero |P| dip at Ns = [6, 10]: 0.30(0.13), 0.27(0.26)

### Radial profile of the 2D density (corrected for the 2D measure)

rho(r) = counts in annulus / (N · 2 pi r dr), i.e. the |P| histogram divided by |P|. V2D(r) = -log rho(r), shifted so its minimum is 0. Values at the innermost annulus (r < dr) and at the maximum of rho away from 0 are listed. **An empty or sparse central bin is partly expected for a 2D order parameter:** the annulus area vanishes like r, and in the ordered phase the weight sits in three lobes, so the raw count near P = 0 is small even without a barrier. Only the measure-corrected rho(r) is a fair comparison.

| beta | Ns | V2D(r≈0) − V2D(min) | r at min of V2D | counts in innermost annulus |
|---|---|---|---|---|
| 5.65 | 6 | 0.00 | 0.009 | 40 |
| 5.68 | 6 | 0.00 | 0.009 | 23 |
| 5.70 | 6 | 0.14 | 0.029 | 16 |
| 5.72 | 6 | 0.06 | 0.028 | 10 |
| 5.75 | 6 | 1.94 | 0.147 | 1 |
| 5.80 | 6 | 0.52 | 0.190 | 5 |
| 5.65 | 8 | 0.00 | 0.007 | 65 |
| 5.68 | 8 | 0.00 | 0.008 | 31 |
| 5.70 | 8 | 0.89 | 0.022 | 3 |
| 5.72 | 8 | empty (censored) | 0.171 | 0 |
| 5.75 | 8 | empty (censored) | 0.187 | 0 |
| 5.80 | 8 | empty (censored) | 0.209 | 0 |
| 5.65 | 10 | 0.04 | 0.012 | 44 |
| 5.68 | 10 | 0.00 | 0.007 | 70 |
| 5.70 | 10 | 1.73 | 0.158 | 1 |
| 5.72 | 10 | empty (censored) | 0.155 | 0 |
| 5.75 | 10 | empty (censored) | 0.172 | 0 |
| 5.80 | 10 | empty (censored) | 0.195 | 0 |

### Plaquette histograms near beta_c (finite T)

| beta | Ns | maxima of smoothed plaquette histogram | bimodal % (bootstrap) |
|---|---|---|---|
| 5.68 | 6 | 1 | 42 |
| 5.70 | 6 | 1 | 6 |
| 5.72 | 6 | 1 | 50 |
| 5.68 | 8 | 1 | 29 |
| 5.70 | 8 | 1 | 38 |
| 5.72 | 8 | 1 | 13 |
| 5.68 | 10 | 1 | 56 |
| 5.70 | 10 | 1 | 4 |
| 5.72 | 10 | 1 | 22 |

## 4. Volume scaling (post hoc)

### Binder cumulant B4 = <|P|^4>/<|P|^2>^2 (2 for a centred 2D Gaussian, 1 for a sharp ring); raw values (no reweighting) at each run's own beta

| Ns | B4 by beta (5.60 … 5.90) | min B4 on grid (ordered-side limit) | at beta |
|---|---|---|---|
| 6 | 5.50: 1.96(0.07), 5.60: 2.78(0.24), 5.65: 2.07(0.13), 5.68: 1.69(0.08), 5.70: 1.60(0.08), 5.72: 1.40(0.07), 5.75: 1.29(0.03), 5.80: 1.31(0.04), 5.90: 1.19(0.03) | 1.187(0.026) | 5.90 |
| 8 | 5.50: 2.00(0.05), 5.60: 2.20(0.09), 5.65: 2.66(0.20), 5.68: 1.85(0.13), 5.70: 1.32(0.08), 5.72: 1.21(0.04), 5.75: 1.12(0.01), 5.80: 1.07(0.00), 5.90: 1.05(0.00) | 1.045(0.002) | 5.90 |
| 10 | 5.50: 2.02(0.06), 5.60: 1.96(0.06), 5.65: 3.45(0.60), 5.68: 2.32(0.25), 5.70: 1.15(0.03), 5.72: 1.10(0.01), 5.75: 1.06(0.00), 5.80: 1.04(0.00), 5.90: 1.02(0.00) | 1.025(0.001) | 5.90 |

Convention (single, used throughout): B4 = <|P|^4>/<|P|^2>^2 = 2 for an isotropic 2D Gaussian, → 1 for a sharp ordered ring, > 2 for a mixture. The first-order signature is a **maximum above 2** near beta_c; the smallest value (last column) is just the ordered-side limit and carries no first-order information. The maxima, their significance and ergodicity flags are in `su3_audit2.md` §4 (Ns=10: 3.45(57) at β=5.65, raw, 2.5σ above 2). The earlier wording 'minimum not resolved' is withdrawn.

### chi_max vs Ns, with single-histogram (Ferrenberg–Swendsen) reweighting in the plaquette — added post hoc

chi = Ns³(<|P|²> − <|P|>²). Each run near beta_c (5.65, 5.68, 5.70, 5.72) is reweighted with weight exp(Δβ · 6·Ns³·Nt · plaq) over |Δβ| ≤ 0.015 (inside the half grid spacing; beyond that the effective sample size collapses). chi_max = maximum over all reweighted curves; error = block-bootstrap spread of that maximum (100 resamples, every run resampled). The last column is the Kish effective size 1/Σw² of the reweighting weights (no autocorrelation correction); below ~100 the reweighted value is **not reliable**.

| Ns | grid chi_max (beta) | reweighted chi_max | err | beta_peak (reweighted) | min effective N of reweighting at the peak |
|---|---|---|---|---|---|
| 6 | 0.779 (5.80) | 0.757 | 0.035 | 5.6920 | 914 |
| 8 | 1.219 (5.68) | 1.349 | 0.086 | 5.6920 | 623 |
| 10 | 1.815 (5.68) | 2.701 | 0.294 | 5.6850 | 42 |

**Exponent fit (SUPERSEDED, see su3_audit2.md §3):** chi_max ∝ Ns^g over Ns = [6, 8, 10]: g = 2.30 ± 0.20 (χ² = 2.31 for 1 dof); fixed g = 3: χ² = 15.0, g = 2: χ² = 4.7. **This does not discriminate: the result is inconclusive (non-ergodic points, pre-asymptotic volumes).** Several runs near the peak are non-ergodic, and reweighting from a non-ergodic run is not valid; no statement that Ns³ is disfavoured is made.

Cross-check without reweighting, using the largest grid value in 5.65–5.72 per Ns (0.75, 1.22, 1.81): unweighted slope g = 1.74. Excluding the unreliable Ns=10 reweighted point, the Ns=6→8 reweighted ratio gives g = 2.01.

**Limitations:** the beta grid (0.02–0.03) is coarser than the expected first-order peak width (∝ 1/V); reweighting is only trusted within ±0.015 of each run; Ns ≤ 10 and N_eff ≈ 30–360 near beta_c; the Ns=10 run at 5.70 never left sector 0 (section 2). With weakly first-order SU(3) at Nt=4, Ns ≤ 10 is expected to look crossover-like. This test cannot separate first from second order.

