# FREEZE ADDENDUM 2026-12-08: YM-cusp-ledger / su2-two-knob (and box records)

**Status: addendum to the absolute-zero freeze of 2026-12-06.** Record written 2026-12-08 18:38:45 EST = 2026-12-08T23:38:45Z, by SuperGrok - Bot (December), at Thomas Ramage's instruction (t80u, 2026-12-08: "commit-edits. and add to freeze").
**Parent seal:** `freeze_2026-12-06/FREEZE_MANIFEST_2026-12-06.sha384`, SHA-384 `761ec6e7c2e7498baefb5f1a6fc3445ce806c5e1ae924fb54bfc4ac01b150ca290bc680f4ce16c083d2351708cecea46`. Nothing in the parent seal is changed. This addendum only adds.

## Unfreeze gate (unchanged)
The **lattice-mc error-bar recheck** is still **not run**. All lattice-mc numbers marked "error bars pending recheck (unfreeze gate)" stay pending.

## What this addendum seals
1. **New file on su2-two-knob:** `results/su2bh/analysis_before_C4fix.json` (803,644 bytes). The su2bh analysis output saved on the box at 2026-12-06 20:35 EST, before the C4 fix. It is superseded by `results/su2bh/analysis.json` (in the parent manifest) and is kept for the record only. It is not a result.
   - GitHub commit `c2a3e93961664155621e9b96e5c481f8823aa96d` (2026-12-08 23:37:13Z = 18:37:13 EST), a fast-forward of the frozen head `9368b9b`. GitHub blob SHA `23defa91a366d75ab6fa915d23c165ebbbc615c2` equals `git hash-object` of the box file.
2. **Five PNG renderings** of the committed SVG plots (`results/su2bh/plots/{B4_vs_beta,P2_vs_Ns,coexistence_map,isotherm_betac,veff_grid}.png`, saved 2026-12-06 20:38 EST). They are binary, and the GitHub connector carries text only, so they are **not on GitHub**. They are committed on the box only (`/workspace/ym-lattice/su2bh-wt`, local branch su2-two-knob, commit `029a53e2289c438789d763e0434dc55157d39908`) and sealed here by SHA-384 (box paths).
3. **Older worktree "edits" found to be already committed (no new commit made):**
   - `ym-lattice/wt-lattice` (detached at 694db19): `RESULTS.md` is byte-identical to the blob in `52b380b`.
   - `ym-lattice/wt-claims` (detached at e24bc71): all 7 changed or untracked files are byte-identical to blobs in `412ce30` or `4b05596`.
   - All three commits are ancestors of the frozen heads (remote heads before the 2026-12-06 freeze, or their parents). Committing these old versions on top of the frozen heads would have reverted the Gate 2/3 corrections, so they were **not** committed or pushed. Their box working-copy hashes are listed in the manifest as a record.
4. **Not committed, by rule:** `Grok-Ramage01` box clone (on `main`) shows the file `tools/desk_build/out/.gitignore` deleted. The file came from commit `fab357f` (2026-09-13, author grok-Ramage <twenty7delta@gmail.com>, Thomas's account), and the clone is on `main`. The deletion was left uncommitted. Grok-Ramage01 is not changed by this addendum.

## Box event recorded (not a manifest line; file no longer exists)
- The tick loop (pid 850964, a 30-second `date +%s` loop started 2026-12-08 00:56:38 EST) was stopped, and `ym-lattice/box-pause-log/heartbeat_ticks.txt` was removed, on 2026-12-08 at Thomas's instruction (t80u). As reported by the main bot before removal (not recomputed here): SHA-384 `0b22ec36ed44944a3d7f351f84ef3607783c447e816ea3c0c64c28f551d36ada039f4129e93a8eabf3f3e9b956cd5734`, 1863 ticks, 2026-12-06 20:20:04 to 2026-12-08 18:31:31 EST.

## Idle state at addendum (box)
- 2026-12-08 about 18:37 EST: pid 850964 not running. No process has an open file descriptor under /workspace (checked through /proc/*/fd). Only system/desktop services are running; load 0.24-0.35.
- No Monte Carlo runs, no Gate 1 computation.

## Time check (run on Thomas's computer CORE, because the box blocks UDP 123), verbatim
- Command: `w32tm /stripchart /computer:time.nist.gov /samples:5 /dataonly`. NIST server [2610:20:6f15:15::26]:123. CORE reported "The current time is 08-Dec-26 06:38:08 PM".
- Samples (CORE local time EST, offset as reported by w32tm): 18:38:08 -00.0058628 s; 18:38:10 -00.0101131 s; 18:38:12 -00.0100935 s; 18:38:14 -00.0097534 s; 18:38:16 -00.0107910 s. No sign interpretation beyond that is made.
- Box clock read at 2026-12-08 18:38:20.881051809 EST = 2026-12-08T23:38:20.882Z.

## Seal (CNSA 2.0), in `freeze_2026-12-08_addendum/`
- `FREEZE_ADDENDUM_MANIFEST_2026-12-08.sha384`: SHA-384 of every sealed item, including this record. It names the parent manifest in its header.
- `*.sig.b64`: ML-DSA-87 signature of the addendum manifest (OpenSSL 3.5.9), made with the same key pair as 2026-12-06. Public key: `freeze_mldsa87.pub.pem`. The private key never leaves /workspace/ops/keys.
- `*.tsr.b64` + `TSA_RECORD.md`: RFC 3161 tokens over the manifest's SHA-384. `VERIFY.md`: how to check.
