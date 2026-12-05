# SU(3) audit, part 3 (post hoc, after Thomas's review t31u, 2026-12-04)

Exploratory; saved data only; no new production simulations.

## 1. Power test of the dip pipeline

Synthetic radial model: g(r) = exp(−r²/2s²) + exp(−(r−r0)²/2s²), a disordered peak at 0 plus an ordered ring at r0 with equal depth; 2D density p(r) ∝ r·g(r) (the Z3 angular structure does not enter, because the pipeline uses |P| only). The injected barrier in V(r) = −log[p(r)/r] = −log g(r) is set through s/r0; barrier 0 is the merged, flat-topped case s = r0/2.
r0 = mean |P| of the β = 5.72 run at the same Ns (ordered side). Samples: N = 1000 'measurements' from a Metropolis chain on r, thinned so that τ_int(r) matches the real run (Ns = 6: β = 5.70; Ns = 8, 10: β = 5.68). Pipeline: exactly the part-2 code (bins std/4, Landau fit c + a2 r² + a4 r⁴ + a6 r⁶ and direct bins, block bootstrap with blocks ceil(4τ_int) ≥ 2τ_int, 100 resamples per synthetic run here). 40 synthetic runs per cell.
**Detection** = the Landau second minimum appears in ≥ 95% of bootstrap resamples (strict) or ≥ 50% (lenient); direct-bin detection = local maximum in ≥ 95% of resamples. The barrier-0 row is the false-positive rate.

| Ns | r0 | τ_int target / achieved | injected barrier | s/r0 | Landau ≥95% | Landau ≥50% | direct ≥95% |
|---|---|---|---|---|---|---|---|
| 6 | 0.147 | 6.1 / 5.1 | 0.0 | 0.500 | 0% | 8% | 12% |
| 6 | 0.147 | 6.1 / 5.4 | 0.1 | 0.410 | 0% | 5% | 18% |
| 6 | 0.147 | 6.1 / 6.1 | 0.2 | 0.381 | 0% | 0% | 38% |
| 6 | 0.147 | 6.1 / 6.6 | 0.3 | 0.358 | 0% | 8% | 50% |
| 6 | 0.147 | 6.1 / 6.9 | 0.5 | 0.325 | 0% | 0% | 75% |
| 8 | 0.153 | 11.6 / 8.7 | 0.0 | 0.500 | 0% | 8% | 8% |
| 8 | 0.153 | 11.6 / 9.4 | 0.1 | 0.410 | 0% | 15% | 25% |
| 8 | 0.153 | 11.6 / 10.2 | 0.2 | 0.381 | 0% | 5% | 28% |
| 8 | 0.153 | 11.6 / 11.2 | 0.3 | 0.358 | 0% | 5% | 42% |
| 8 | 0.153 | 11.6 / 11.1 | 0.5 | 0.325 | 0% | 0% | 68% |
| 10 | 0.158 | 15.1 / 10.6 | 0.0 | 0.500 | 0% | 12% | 10% |
| 10 | 0.158 | 15.1 / 13.8 | 0.1 | 0.410 | 0% | 18% | 20% |
| 10 | 0.158 | 15.1 / 14.0 | 0.2 | 0.381 | 2% | 12% | 35% |
| 10 | 0.158 | 15.1 / 15.2 | 0.3 | 0.358 | 0% | 2% | 38% |
| 10 | 0.158 | 15.1 / 16.3 | 0.5 | 0.325 | 0% | 5% | 60% |

## 2. Sector assignment near the origin (threshold |P| > 0.05)

For every raw hysteresis flip we check the measurement just before the flip is registered: if it had |P| < 0.05 (sector undefined there, so the previous sector was carried), the flip went **through the origin region**; otherwise it was a direct jump **around the ring** between consecutive measurements. For dwell-filtered flips (dwell ≥ τ_int) we check whether |P| fell below 0.05 anywhere between the last measurement of the old segment and the first of the new one.

| beta | Ns | time at abs P < 0.05 | raw flips: via origin / around ring | dwell flips: via origin / around ring |
|---|---|---|---|---|
| 5.50 | 6 | 0.83 | 85 / 7 | 85 / 7 |
| 5.50 | 8 | 0.99 | 4 / 1 | 4 / 1 |
| 5.50 | 10 | 1.00 | 0 / 0 | 0 / 0 |
| 5.60 | 6 | 0.61 | 80 / 15 | 70 / 6 |
| 5.60 | 8 | 0.87 | 42 / 0 | 41 / 0 |
| 5.60 | 10 | 0.99 | 4 / 0 | 4 / 0 |
| 5.65 | 6 | 0.27 | 50 / 28 | 22 / 2 |
| 5.65 | 8 | 0.51 | 38 / 2 | 25 / 2 |
| 5.65 | 10 | 0.80 | 25 / 0 | 25 / 0 |
| 5.68 | 6 | 0.14 | 35 / 17 | 13 / 5 |
| 5.68 | 8 | 0.23 | 27 / 1 | 8 / 0 |
| 5.68 | 10 | 0.47 | 19 / 1 | 11 / 0 |
| 5.70 | 6 | 0.11 | 21 / 21 | 10 / 5 |
| 5.70 | 8 | 0.06 | 2 / 2 | 2 / 1 |
| 5.70 | 10 | 0.02 | 0 / 0 | 0 / 0 |
| 5.72 | 6 | 0.06 | 14 / 13 | 6 / 2 |
| 5.72 | 8 | 0.02 | 2 / 4 | 0 / 0 |
| 5.72 | 10 | 0.00 | 0 / 0 | 0 / 0 |
| 5.75 | 6 | 0.02 | 6 / 8 | 4 / 1 |
| 5.75 | 8 | 0.00 | 0 / 0 | 0 / 0 |
| 5.75 | 10 | 0.00 | 0 / 0 | 0 / 0 |
| 5.80 | 6 | 0.04 | 5 / 16 | 5 / 6 |
| 5.80 | 8 | 0.00 | 0 / 0 | 0 / 0 |
| 5.80 | 10 | 0.00 | 0 / 0 | 0 / 0 |
| 5.90 | 6 | 0.01 | 1 / 9 | 1 / 3 |
| 5.90 | 8 | 0.00 | 0 / 0 | 0 / 0 |
| 5.90 | 10 | 0.00 | 0 / 0 | 0 / 0 |

In the confined runs (β ≤ 5.68) most of the time is spent at |P| < 0.05 and most flips pass through the origin region: there the sector label is phase noise of a disordered cloud, not tunnelling between ordered states. Above β_c the only ergodic runs are Ns = 6 at 5.70, 5.75 (borderline) and 5.80, so the dip test has informative data at a single small volume.

