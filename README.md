# YM-cusp-ledger

Consistency ledger for the Yang–Mills mass gap reframed as structural stability of a Thom cusp.

## Purpose

Record, for a stated gauge-invariant collective coordinate \(x\), whether different continuum and lattice methods agree that the curvature coefficient
\[
a = \partial_x^2 V_{\rm eff}(0)
\]
of the effective potential obtained by push-forward of the measure is negative. A negative sign records local structural instability of the gapless point \(x=0\).

The ledger is diagnostic. It remains subordinate to the existence of a controlled continuum measure on which the same projection can be performed without truncation.

## Contents

- `notes/collective_coordinate_and_FRG.md` — precise definition of \(x\) (Wilson-loop moment or field-strength modulus) and extraction of \(a<0\) from the background-field FRG effective potential of Horak et al. (arXiv:2201.09747).
- Further notes on Dyson–Schwinger equations, lattice comparisons, and stochastic-measure projections will be added as the work evolves.

## Relation to other Grok-Ramage work

This repository is the dedicated home for the cusp-ledger investigation. ~~Cross-references from Grok-Ramage01 (and related repositories) are permitted and expected; they should point to specific notes or commits here rather than duplicating content.~~

> **Correction (2026-12-05):** Narrowed: a pointer to a note or commit here is only a pointer (grade C2, parallel ledgers). It is not evidence for, and must not be used to transfer a result to, another ledger; no cross-ledger claim is made in this repository.


Daily updates are pushed at end of day.

## Correction (2026-12-05)
- The purpose above asks whether methods "agree that" a is negative. Evidence status as of 2026-12-05 is in `EVIDENCE_REGISTER.md`: for lattice Wilson loops our measurements give a>0 (R ≤ 4, β ≤ 6, L ≤ 12; [RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md)), no scaling-region lattice measurement exists in the literature we found, and the FRG a<0 is a qualitative reading of one figure in Horak et al. No agreement between methods is established.
- This ledger is parallel to the other Grok-Ramage ledgers (grade C2 in CHART_COMPARABILITY.md); no bridge exists and none is claimed.

> **Correction (2026-12-06):** The lattice Wilson-loop curvature claim (sign of \(a\) at the fixed origin \(x=0\)) is **ILL-POSED AS STATED**; that sign is not intrinsic. See `EVIDENCE_REGISTER.md` rows 2, 4, 5, 25, 26 and `notes/wilson_curvature_open.md`. Haar and heat-kernel limits are **KNOWN** (\(a>0\)). The remaining **OPEN** gap is continuum flowed SU(3) \(p(x)\) at about 0.3–0.8 fm. ~~Our 0.406±0.005 sits at the Haar value 0.38–0.40~~ is corrected: it is about 3% (2.7σ nominal) above the windowed Haar value 0.3925 (error bars subject to the parked recheck). arXiv:1106.0974 and 1307.6339 do not measure a contractible-loop trace distribution.
