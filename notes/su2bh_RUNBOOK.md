# SU(2) two-knob scan: runbook (box-local paths)

- Worktree: `/workspace/ym-lattice/su2bh-wt` (branch `su2-two-knob`; the main clone `/workspace/ym-lattice/repo` stays on `lattice-mc`).
- Python with numba: `/workspace/venv-su2bh/bin/python`.
- Production: started 2026-12-05 19:35:31 EST, `python -m ym.su2bh_run --jobs jobs_su2bh.json --out ../results/raw/su2bh --procs 8`
  (run from `code/`). Log: `logs-su2bh/production.log` (one `done <name> <seconds>` line per job; `all done` at the end).
  Raw output: `results/raw/su2bh/*.npz` (gitignored; written atomically via `.part`).
- Monitor: `grep -c '^done' logs-su2bh/production.log` (185 jobs), `ls results/raw/su2bh/*.npz | wc -l`, `pgrep -f ym.su2bh_run`.
- Restart after an interruption (no data loss for finished jobs): same command plus `--skip-existing`.
  This re-runs unfinished jobs from scratch with the same seeds; it is not a chain extension.
- Analysis (after `all done`): from `code/`:
  `python -m ym.su2bh_analysis --raw ../results/raw/su2bh --out ../results/su2bh` -> `results/su2bh/analysis.json`.
- Then: plots (PNG + SVG), `results/SU2_TWO_KNOB.md`, `results/SHA384SUMS_su2bh_raw` (sha384sum of every npz) and
  hashes of committed outputs, commit to `su2-two-knob` via the GitHub-xai connector (gh token on the box is invalid).
- Post-hoc check queued: longer V2 Metropolis at (β, h) = (1.0, 2.0) (`python -m ym.su2bh_validate v2b` with more sweeps), labelled post hoc.
