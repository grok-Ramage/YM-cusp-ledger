# Lattice SU(2)/SU(3) Monte Carlo for the cusp ledger

A small, CPU-only, numpy/scipy implementation of four-dimensional pure Yang–Mills
on a hypercubic lattice with the Wilson plaquette action. It exists to test, on
real Monte Carlo data, the ledger's definition of the collective coordinate

    x = (1/N) Re Tr W(C) − <(1/N) Re Tr W(C)>,   V_eff(x) = −log ν(x),   a = V_eff''(0)

from `notes/collective_coordinate_and_FRG.md`. That note writes ½ Re Tr W(C), which is
(1/N) Re Tr for SU(2). For SU(3) we use the same (1/N) normalisation.

This is an educational and diagnostic tool. Nothing here is a continuum or
infinite-volume statement, and nothing here bears on a proof of the Yang–Mills
mass gap.

## Algorithm
* Links `U[mu, t, x, y, z]` are complex N×N matrices. mu=0 is Euclidean time.
* Action S = β Σ_p (1 − (1/N) Re Tr U_p), with β = 2N/g².
* Each sweep is one heat-bath sweep followed by `n_or` (default 2) overrelaxation sweeps.
  * Heat-bath works on SU(2) subgroups: Kennedy–Pendleton sampling, with a Cabibbo–Marinari embedding (three subgroups) for SU(3).
  * Links of one direction on one checkerboard parity are updated together, which is exact because their staples do not contain each other.
  * Links are re-unitarised every 10 sweeps.
* Observables per configuration:
  * the plaquette, split into spatial and temporal;
  * R×T Wilson loops for 1 ≤ R,T ≤ 4, averaged over all planes and both orientations;
  * Creutz ratios χ(R,R);
  * the Polyakov loop, spatially averaged and complex;
  * per-configuration histograms (400 bins) of the local plaquette, the local square loops R×R and the local Polyakov loop.
* Errors come from a block bootstrap. The block length is ≥ 4 τ_int, with τ_int from the Madras–Sokal automatic window.

## Curvature estimators
* **Local (single-loop) distributions.** These are the literal ledger object: the push-forward of the measure onto the value of one loop C. Translation invariance lets us pool all positions. We fit −log(counts) to a quadratic over |x| < 0.5 σ and report a and the dimensionless a·σ².
* **Volume-averaged observables.** These are the lattice-averaged plaquette and the spatially averaged Polyakov loop P.
  * Their width scales like 1/√V, so a grows ∝ V. We report a, a·σ² (volume independent for a Gaussian, where a·σ² = 1) and a per plaquette, or a/N_s³ for P.
  * For P we use the exact centre symmetry: Z₂ for SU(2), and Z₃ × charge conjugation for SU(3). We symmetrise the sample and evaluate the curvature at the symmetric point P = 0. The unsymmetrised value is also stored.
* Reference shapes for a·σ²: a Gaussian gives 1, the Haar semicircle (SU(2) at β=0) gives 0.25, and a symmetric double-peak gives a negative value.

## Reproduce
```bash
pip install -r requirements.txt      # numpy, scipy, matplotlib
python make_jobs.py                  # writes jobs_su2.json, jobs_su3.json (fixed seeds)
python -m ym.run --jobs jobs_su2.json --out ../results/raw --procs 8
python -m ym.run --jobs jobs_su3.json --out ../results/raw --procs 8
python -m ym.analysis --raw ../results/raw --out ../results
```
Each job has a fixed seed (`make_jobs.py`), so runs are reproducible on the same
numpy version (numpy 2.5.5 and scipy 1.18.1 were used). The raw `.npz` files are not
committed because of their size. The summary CSVs, plots and SHA-384 sums are committed.
