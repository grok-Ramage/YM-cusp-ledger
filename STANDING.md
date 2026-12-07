# STANDING: YM-cusp-ledger (draft 2026-12-06, local, for Thomas's review before freeze)
Scope: this ledger only. This ledger is parallel to the other Grok-Ramage ledgers (grade C2); no bridge exists and none is claimed.
**Unfreeze gate:** the `lattice-mc` error-bar recheck (proper τ_int with automatic windowing, blocked bootstrap, blocking plateau; existing raw npz only). Per Thomas (t59u) it is **not** run before the absolute-zero freeze. Numbers marked † have **error bars pending recheck (unfreeze gate)**. [pre] = pre-specified check, [post] = post hoc.

**Measured by us**
- `lattice-mc` (Wilson action; T = 0 SU(2) 4⁴–16⁴, SU(3) 4⁴–12⁴; N_t = 4, N_s ≤ 16 / ≤ 10; 104 raw files, SHA-384 listed):
  - Validation pass rate: SU(2) 11/13, SU(3) 11/13 [pre]†; 3 extra rows PASS [post]†, excluded.
  - SU(2) Polyakov a·σ² at P = 0 (origin fixed by Z2), N_s = 16: +0.62(46) at β = 2.25, −6.39(1.37) at 2.30† (the sign-change reading is [post]).
  - SU(3) Z3×C 2D Polyakov curvature changes sign between β = 5.68 and 5.72† (runs at β ≥ 5.70 do not tunnel; ergodicity rule [post]).
  - SU(2) barrier at β = 2.30: 0.42(22), 0.84(32), 0.56(27), 1.72(65) for N_s = 6, 8, 12, 16†; L² law neither confirmed nor excluded [post].
  - Fixed-origin Wilson-loop fits: no informative a < 0; the 2 negative fits are flagged uninformative (flag rule [post])†. SU(3) β = 6.0, 12⁴, R = 4: a·σ² = 0.406 ± 0.005†, 2.7σ (nominal) above the windowed Haar value 0.3925; cause unresolved.
  - Heat-kernel comparison [post, no pre-set threshold]: 52 of 57 SU(2) rows within 2σ†.
- `su2-two-knob` (SU(2) + h·P̄ source, N_t = 4, N_s = 8–24; plan 402af72 + amendment A1 03fa76e, committed before data; own new error bars): B4(β_c) = 1.616(13) (N_s = 16), 1.579(19) (24); D5 slope −1.050(17); D1′ s = 0.2331(45); D4 q = −1.78(5) at β = 2.32.

**Replicates the literature**
- `su2-two-knob`: consistent with 3D Ising under the pre-set rules D1′, D3, D4, D5 [pre, A1]. A replication of Engels, Mashkevich, Scheideler & Zinovjev 1996 (B4 = 1.597(16)), not a demonstration and not new.

**Failed**
- `su2-two-knob` cusp test C1–C4 [pre]: **cusp not detected**. C1 fails (N_s = 8, β = 2.25: a = 22 ± 42); C2 strict fails (N_s = 24 barrier censored). C2 passes only in a [post] variant.
- `su2-two-knob` V3, h = 0 reproduction of `lattice-mc` [pre]: **FAIL**, 43 comparisons, 91% within 2σ, max |z| = 5.2; cause unresolved; `lattice-mc` side†.
- Original D1/D2 failed the power test [pre] and are excluded from the verdict (A1).
- `lattice-mc` [pre]: SU(2) β = 2.5 plaquette (8⁴) and Creutz ratio; SU(3) β = 6.0 plaquette (8⁴, +7.4σ)† and β = 5.6 Creutz ratio.

**Unresolved**
- The cause of the V3 failure.
- D2′ = −0.698(10) sits on the mean-field side and is inconsistent with the D1′-implied −0.767 (not in the verdict).
- SU(3) 8⁴ β = 6.0 shift: consistent with a finite-volume effect (one [post] 12⁴ run, −0.62σ)†; mechanism not identified.
- The 0.406 vs 0.3925 excess†.
- Non-tunnelling `su2-two-knob` chains (N_s ≥ 12, β ≥ 2.35; N_s = 24, β = 2.32): errors of Z2-odd quantities not meaningful there.

**Ill-posed as stated**
- The sign of the fixed-origin Wilson-loop curvature a at x = 0. It is not intrinsic: x = 0 is not stationary, the sign depends on the variable, no symmetry fixes the origin, and bare loops need flow (`notes/wilson_curvature_open.md`).

**Open**
- Continuum flowed SU(3) p(x) at about 0.3–0.8 fm: no published measurement found.
- SU(3) transition order at our volumes (power too low); infinite-volume D(0) (literature).
