"""Run one Monte Carlo job and save raw per-configuration data (npz).

Usage: python -m ym.run --jobs jobs.json --out ../results/raw [--procs 8]
Each job: {"name","N","dims":[Lt,Lx,Ly,Lz],"beta","ntherm","nmeas","every",
           "seed","start","loops":true/false}
"""
import argparse, json, os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool
from .lattice import Lattice

NBINS = 400


def hist_range(N):
    return (-1.0, 1.0) if N == 2 else (-0.5, 1.0)


def run_job(job):
    t0 = time.time()
    N = job["N"]; dims = tuple(job["dims"])
    lat = Lattice(N, dims, job["beta"], seed=job["seed"], start=job.get("start", "cold"),
                  n_or=job.get("n_or", 2))
    lo, hi = hist_range(N)
    edges = np.linspace(lo, hi, NBINS + 1)
    pedges = np.linspace(-1.0, 1.0, NBINS + 1)
    Rmax = min(4, min(dims[1:]) // 2) if job.get("loops") else 0
    therm_plaq = []
    for i in range(job["ntherm"]):
        lat.sweep()
        therm_plaq.append(lat.plaquette())
    nm = job["nmeas"]
    plaq = np.zeros(nm); plaq_s = np.zeros(nm); plaq_t = np.zeros(nm)
    poly = np.zeros(nm, dtype=np.complex128)
    # added 2026-12-04 after review t31u: all six plane averages (order (0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
    # and the Polyakov loop along all four directions, so directional ordering can be tested
    plaq_planes = np.zeros((nm, 6)); poly_dirs = np.zeros((nm, 4), dtype=np.complex128)
    W = np.zeros((nm, Rmax + 1, Rmax + 1))
    loc_plaq = np.zeros((nm, NBINS), dtype=np.int32)
    loc_poly = np.zeros((nm, NBINS), dtype=np.int32)
    loc_loop = np.zeros((nm, Rmax + 1, NBINS), dtype=np.int32)  # square RxR local loops
    for k in range(nm):
        for _ in range(job["every"]):
            lat.sweep()
        ps, pt, cnt = 0.0, 0.0, np.zeros(NBINS, dtype=np.int64)
        ip = 0
        for mu in range(4):
            for nu in range(mu + 1, 4):
                f = lat.plaquette_field(mu, nu)
                plaq_planes[k, ip] = f.mean(); ip += 1
                cnt += np.histogram(f, edges)[0]
                if mu == 0:
                    pt += f.mean()
                else:
                    ps += f.mean()
        plaq_t[k] = pt / 3; plaq_s[k] = ps / 3; plaq[k] = (ps + pt) / 6
        loc_plaq[k] = cnt
        pf = lat.polyakov_field()
        poly[k] = pf.mean()
        poly_dirs[k, 0] = poly[k]
        for mu in range(1, 4):
            poly_dirs[k, mu] = lat.polyakov_field_dir(mu).mean()
        loc_poly[k] = np.histogram(pf.real, pedges)[0]
        if Rmax:
            lines = {(mu, R): lat.line(mu, R) for mu in range(4) for R in range(1, Rmax + 1)}
            for R in range(1, Rmax + 1):
                for T in range(1, Rmax + 1):
                    s = 0.0; c = np.zeros(NBINS, dtype=np.int64)
                    for mu in range(4):
                        for nu in range(4):
                            if mu == nu:
                                continue
                            f = lat.wilson_loop_field(mu, nu, R, T, lines)
                            s += f.mean()
                            if R == T and mu < nu:
                                c += np.histogram(f, edges)[0]
                    W[k, R, T] = s / 12
                    if R == T:
                        loc_loop[k, R] = c
    out = os.path.join(job["out"], job["name"] + ".npz")
    with open(out + ".part", "wb") as fh:  # atomic: readers never see a half-written .npz
        np.savez_compressed(fh, job=json.dumps(job), therm_plaq=np.array(therm_plaq),
                        plaq=plaq, plaq_s=plaq_s, plaq_t=plaq_t, poly=poly, W=W,
                        plaq_planes=plaq_planes, poly_dirs=poly_dirs,
                        loc_plaq=loc_plaq, loc_poly=loc_poly, loc_loop=loc_loop,
                        edges=edges, pedges=pedges, seconds=time.time() - t0)
    os.replace(out + ".part", out)
    return job["name"], time.time() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--skip-existing", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    jobs = json.load(open(a.jobs))
    for j in jobs:
        j["out"] = a.out
    if a.skip_existing:
        jobs = [j for j in jobs if not os.path.exists(os.path.join(a.out, j["name"] + ".npz"))]
    # longest first (volume * sweeps * N^2)
    jobs.sort(key=lambda j: -np.prod(j["dims"]) * (j["ntherm"] + j["nmeas"] * j["every"]) * j["N"] ** 2)
    with Pool(a.procs) as p:
        for name, sec in p.imap_unordered(run_job, jobs):
            print(f"done {name} {sec:.0f}s", flush=True)


if __name__ == "__main__":
    main()
