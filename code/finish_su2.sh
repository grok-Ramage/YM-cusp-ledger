#!/usr/bin/env bash
# Rerun the full analysis + plots once every SU(2) job (and, if present, SU(3) jobs) has produced its .npz,
# then write SHA-384 sums of all committed result files.
# Usage: cd code && ./finish_su2.sh [--force]   (--force: analyse whatever exists now)
set -euo pipefail
cd "$(dirname "$0")"
RAW=../results/raw
missing=$(python3 - <<'PY'
import json, os
jobs = json.load(open("jobs_su2.json"))
print(sum(not os.path.exists(os.path.join("../results/raw", j["name"] + ".npz")) for j in jobs))
PY
)
if [[ "$missing" != "0" && "${1:-}" != "--force" ]]; then
  echo "SU(2): $missing of $(python3 -c 'import json;print(len(json.load(open("jobs_su2.json"))))') jobs not finished yet; rerun later or pass --force." >&2
  exit 1
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -m ym.analysis --raw "$RAW" --out ../results
python3 -m ym.review --raw "$RAW" --out ../results/review   # checks from Thomas's review (SU(2) and SU(3))
python3 -m ym.su3_firstorder --raw "$RAW" --out ../results/review   # exploratory first-order diagnostics (SU(3))
# NOTE: su3_audit draws bootstrap resamples from one seeded stream in run order, so adding runs shifts its error digits; its committed output is the round-1 (t29u) version.
python3 -m ym.su3_audit   # post hoc SU(3) audit after review t29u (plaquette, Z3 ergodicity, rotated |P|, B4, chi_max)
python3 -m ym.su3_audit2  # post hoc part 2 after review t30u (Jacobian profile, dwell-filtered flips, B4 provenance, plaquette t/s split)
python3 -m ym.su3_audit3  # post hoc part 3 after review t31u (power test, hysteresis near origin)
python3 -m ym.su3_L12     # post hoc 12^4 follow-up (beta=6.0 plaquette finite-volume test; planes, 4-direction P)
cd ../results
# SHA-384 of every result file that is committed (raw .npz are not committed; their sums go in a separate file)
find . -type f \( -name '*.csv' -o -name '*.md' -o -name '*.json' -o -name '*.png' -o -name '*.svg' -o -name '*.log' \) \
  ! -name SHA384SUMS | LC_ALL=C sort | xargs sha384sum > SHA384SUMS
( cd raw && LC_ALL=C ls *.npz | xargs sha384sum ) > SHA384SUMS_raw_npz
echo "analysis done; $(wc -l < SHA384SUMS) result files hashed, $(wc -l < SHA384SUMS_raw_npz) raw files hashed"
