"""Run SU(2)+source jobs (ym.su2bh) and save raw per-measurement series (npz, atomic write).

Usage: python -m ym.su2bh_run --jobs jobs.json --out ../results/raw/su2bh [--procs 8] [--skip-existing]
Job: {"name","Nt","Ns","beta","h","ntherm","nmeas","every","seed","start"}
"""
import argparse, json, os, time
import numpy as np
from multiprocessing import Pool


def run_job(job):
    from .su2bh import SU2Source, plaquette_planes, polyakov_sites
    t0 = time.time()
    L = SU2Source(job["Nt"], job["Ns"], job["beta"], job["h"], job["seed"], job.get("start", "cold"), job.get("nor", 2))
    therm_P = np.zeros(job["ntherm"]); therm_plaq = np.zeros(job["ntherm"])
    for i in range(job["ntherm"]):
        L.sweep()
        therm_P[i] = polyakov_sites(L.U, L.Nt, L.up).mean(); therm_plaq[i] = L.plaquette()
    nm = job["nmeas"]
    P = np.zeros(nm); pt = np.zeros(nm); ps = np.zeros(nm)
    for k in range(nm):
        for _ in range(job["every"]):
            L.sweep()
        P[k] = polyakov_sites(L.U, L.Nt, L.up).mean()
        pt[k], ps[k] = plaquette_planes(L.U, L.up)
    out = os.path.join(job["out"], job["name"] + ".npz")
    with open(out + ".part", "wb") as fh:
        np.savez_compressed(fh, job=json.dumps(job), P=P, plaq=(pt + ps) / 2, plaq_t=pt, plaq_s=ps,
                            therm_P=therm_P, therm_plaq=therm_plaq, seconds=time.time() - t0)
    os.replace(out + ".part", out)
    return job["name"], time.time() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--procs", type=int, default=8); ap.add_argument("--skip-existing", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    jobs = json.load(open(a.jobs))
    for j in jobs:
        j["out"] = a.out
    if a.skip_existing:
        jobs = [j for j in jobs if not os.path.exists(os.path.join(a.out, j["name"] + ".npz"))]
    jobs.sort(key=lambda j: -j["Nt"] * j["Ns"] ** 3 * (j["ntherm"] + j["nmeas"] * j["every"]))
    print(f"{len(jobs)} jobs, {a.procs} procs, start {time.strftime('%Y-%m-%d %H:%M:%S %Z')}", flush=True)
    with Pool(a.procs) as p:
        for name, sec in p.imap_unordered(run_job, jobs):
            print(f"done {name} {sec:.0f}s {time.strftime('%H:%M:%S')}", flush=True)
    print("all done", time.strftime('%Y-%m-%d %H:%M:%S %Z'), flush=True)


if __name__ == "__main__":
    main()
