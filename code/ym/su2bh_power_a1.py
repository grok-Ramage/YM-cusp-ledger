import json, os
from .su2bh_power import run_amendment
rows = run_amendment(200)
json.dump(rows, open("/workspace/ym-lattice/su2bh-wt/results/su2bh/power_test_amendment1.json", "w"), indent=1, default=float)
