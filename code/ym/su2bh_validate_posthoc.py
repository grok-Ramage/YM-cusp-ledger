"""POST HOC (added 2026-12-06 after V2 at (beta,h)=(1.0,2.0) passed at 2.2-2.3 sigma): longer independent Metropolis
re-check, 4 independent Metropolis chains x 31000 sweeps (4x the original statistics), same estimators as su2bh_validate.v2."""
import json, os, sys
import numpy as np
from multiprocessing import Pool
from .su2bh_validate import obs_metropolis, obs_su2bh, mean_err, OUT


def one(seed):
    pl, P, acc = obs_metropolis(1.0, 2.0, 31000, seed=seed)
    return pl, P, acc


if __name__ == "__main__":
    with Pool(4) as p:
        res = p.map(one, [101, 202, 303, 404])
    hpl, hP = obs_su2bh(1.0, 2.0, 600000, seed=505)
    out = dict(beta=1.0, h=2.0, posthoc=True, chains=4, acceptance=[r[2] for r in res], rows=[])
    for name, f in (("plaq", lambda r: r[0]), ("P", lambda r: r[1]), ("P2", lambda r: r[1] ** 2)):
        per = [mean_err(f(r)) for r in res]
        m = np.mean([x[0] for x in per]); e = np.sqrt(np.sum([x[1] ** 2 for x in per])) / len(per)
        hb = {"plaq": hpl, "P": hP, "P2": hP ** 2}[name]; mb, eb, tb = mean_err(hb)
        z = (m - mb) / np.hypot(e, eb)
        out["rows"].append(dict(obs=name, metropolis=m, metropolis_err=e, per_chain=[x[:2] for x in per],
                                heatbath=mb, heatbath_err=eb, z=float(z), pass_=bool(abs(z) < 3)))
        print(out["rows"][-1], flush=True)
    json.dump(out, open(os.path.join(OUT, "validation_v2b_posthoc.json"), "w"), indent=1, default=float)
