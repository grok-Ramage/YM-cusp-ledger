"""Job spec for the decisive SU(3) 12^4 runs at beta=6.0 (and 5.7 for contrast). Written 2026-12-04 after review t31u.
NOT RUN. Uses the extended measurement (six plane averages, Polyakov loop in all four directions).
Estimated cost: see RESULTS.md section 7d."""
import json
jobs = [dict(name=f"su3_zt_L12_b{b:.3f}_cold", N=3, dims=[12] * 4, beta=b, ntherm=500, nmeas=600, every=2,
             seed=s, start="cold", loops=True) for b, s in ((6.0, 3201), (5.7, 3202))]
json.dump(jobs, open("jobs_su3_L12.json", "w"), indent=1)
