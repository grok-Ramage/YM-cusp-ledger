# Topological susceptibility calculations and instanton liquid models

## 1. Instanton liquid models

The interacting instanton liquid model (IILM) treats the infrared vacuum as a dilute ensemble of instantons and anti-instantons with density \(n\approx1\,\mathrm{fm}^{-4}\) and mean size \(\langle\rho\rangle\approx1/3\,\mathrm{fm}\). In the pure-gauge (quenched) theory the topological susceptibility is essentially the instanton density,
\[
\chi_t\approx n,
\]
which evaluates to \(\chi_t^{1/4}\approx180\text{--}200\,\mathrm{MeV}\), in quantitative agreement with continuum lattice results (\(\approx198\,\mathrm{MeV}\)).

With light dynamical quarks the fermions suppress net topological charge; \(\chi_t\) falls linearly with the quark mass in the chiral regime, again matching the Leutwyler–Smilga / ChPT prediction and lattice measurements. Grand-canonical Monte Carlo realisations of the IILM have been calibrated against zero-temperature lattice \(\chi_t\) and extended to finite temperature, producing a smooth interpolation between the low-\(T\) liquid and the high-\(T\) dilute instanton gas.

## 2. Dilute instanton gas and higher cumulants

In the dilute-gas approximation the free energy is purely cosinusoidal,
\[
\varepsilon(\theta)=\varepsilon_0+\chi_t(1-\cos\theta),
\]
and all higher cumulants are fixed by the single parameter \(\chi_t\) (in particular the interaction parameter \(b_2=-1/12\)). Lattice measurements show that this description holds only at high temperature (\(T\gtrsim300\,\mathrm{MeV}\) in full QCD, somewhat lower in pure glue). At zero and low temperature the higher cumulants deviate significantly from the dilute-gas values, indicating strong interactions among the topological objects — precisely the regime modelled by the interacting liquid.

## 3. Fractional instantons and other variants

Fractional-instanton liquids have been proposed as a unified microscopic picture of both confinement and a finite topological susceptibility. While they reproduce the correct order of magnitude for \(\chi_t\), they remain semi-classical models and do not replace the first-principles continuum lattice determinations already entered in the ledger.

## 4. Ledger reading

- Instanton-liquid calculations supply a semi-classical cross-check that a non-zero pure-glue topological susceptibility of the observed magnitude is natural once the infrared measure is concentrated on topologically non-trivial configurations.
- They are consistent with the continuum lattice value and with the mass-gap scale, but they are effective models. The controlled continuum projection onto the Wilson-loop or field-strength coordinate \(x\) remains the primary diagnostic.
- The failure of the dilute-gas approximation at low temperature reinforces that the infrared dynamics are strongly interacting — ~~the same regime in which the local curvature \(a<0\) is recorded~~.

> **Correction (2026-12-05):** no local curvature a<0 is recorded for Wilson loops (measured a>0 for R ≤ 4, β ≤ 6, L ≤ 12; [RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md)); only a qualitative reading of one FRG figure. The remaining claim (strongly interacting infrared dynamics) is UNVERIFIED here.


## References
- Wantz, Nucl. Phys. B 829 (2010) 48 (IILM grand-canonical calibrations).
- Schäfer & Shuryak, Rev. Mod. Phys. 70 (1998) 323 (instanton liquid review).
- Lattice continuum \(\chi_t\): Dürr & Fuwa, arXiv:2501.08217.
- High-\(T\) dilute-gas regime: recent continuum lattice studies.
