#!/usr/bin/env bash
# Launch the SU(3) Cabibbo–Marinari run in the background (nohup), skipping jobs whose .npz already exists.
# Refuses to start if an SU(3) run, or a waiter that will start one, is already alive.
set -euo pipefail
cd "$(dirname "$0")"
if pgrep -f "ym.run --jobs jobs_su3.json" >/dev/null; then
  echo "An SU(3) run (or a waiter that will start one) is already running:" >&2
  pgrep -af "ym.run --jobs jobs_su3.json" >&2
  exit 1
fi
if pgrep -f "ym.run --jobs jobs_su2.json" >/dev/null && [[ "${1:-}" != "--concurrent" ]]; then
  echo "SU(2) run still active; both would share the 8 CPUs. Pass --concurrent to start anyway." >&2
  exit 1
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup python3 -m ym.run --jobs jobs_su3.json --out ../results/raw --procs 8 --skip-existing \
  >> ../results/run_su3.log 2>&1 &
echo "SU(3) run started, PID $!  (log: results/run_su3.log)"
