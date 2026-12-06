"""Pre-registered validation V1 (beta = 0 exact) and V2 (independent brute-force Metropolis on 2^4).
Usage: python -m ym.su2bh_validate v1|v2a|v2b|v2hb  -> writes results/su2bh/validation_<tag>.json"""
import sys, json, time, os
import numpy as np
from scipy.special import iv
from .stats import tau_int, bootstrap

OUT = os.path.join(os.path.dirname(__file__), "..", "..", "results", "su2bh")


def mean_err(x):
    x = np.asarray(x); t = tau_int(x); nb = max(1, int(np.ceil(4 * t)))
    return float(x.mean()), float(bootstrap(lambda i: x[i].mean(), len(x), nb, nboot=400)), float(t)


def v1():
    from .su2bh import SU2Source, polyakov_sites
    res = []
    for h in (0.5, 1.0, 2.0):
        L = SU2Source(4, 4, 0.0, h, seed=int(100 * h) + 7)
        for _ in range(200): L.sweep()
        P = []
        for _ in range(20000):
            L.sweep(); P.append(polyakov_sites(L.U, 4, L.up).mean())
        m, e, t = mean_err(P); ex = iv(2, h) / iv(1, h)
        res.append(dict(h=h, measured=m, err=e, tau=t, exact=ex, z=(m - ex) / e, pass_=abs((m - ex) / e) < 3))
        print(res[-1], flush=True)
    return res


PARAMS = {"v2a": (2.0, 0.5), "v2b": (1.0, 2.0)}


def obs_su2bh(beta, h, nmeas, seed):
    from .su2bh import SU2Source, polyakov_sites
    L = SU2Source(2, 2, beta, h, seed=seed)
    for _ in range(2000): L.sweep()
    pl, P = [], []
    for _ in range(nmeas):
        L.sweep(); pl.append(L.plaquette()); P.append(polyakov_sites(L.U, 2, L.up).mean())
    return np.array(pl), np.array(P)


def obs_metropolis(beta, h, nsweep, seed, eps=0.6):
    """Independent check: complex-matrix links from lattice.py, total action recomputed from scratch for every proposal."""
    from .lattice import Lattice, quat_to_mat, random_su2_quat
    rng = np.random.default_rng(seed)
    lat = Lattice(2, (2, 2, 2, 2), beta, seed=seed, start="cold")
    nplaq = 6 * 16

    def action():
        return beta * nplaq * (1.0 - lat.plaquette()) - h * lat.polyakov_field().real.sum()
    S = action(); acc = 0; pl, P = [], []
    for sw in range(nsweep):
        for mu in range(4):
            for idx in np.ndindex(2, 2, 2, 2):
                old = lat.U[(mu,) + idx].copy()
                a = np.concatenate([[1.0], eps * rng.uniform(-1, 1, 3)]); a /= np.linalg.norm(a)
                R = quat_to_mat(a)
                if rng.random() < 0.5:
                    R = R.conj().T
                lat.U[(mu,) + idx] = R @ old
                Sn = action()
                if rng.random() < np.exp(min(0.0, S - Sn)):
                    S = Sn; acc += 1
                else:
                    lat.U[(mu,) + idx] = old
        if sw >= 1000:
            pl.append(lat.plaquette()); P.append(lat.polyakov_field().real.mean())
        if sw % 2000 == 0:
            print("metro", sw, acc / ((sw + 1) * 64), flush=True)
    return np.array(pl), np.array(P), acc / (nsweep * 64)


def v2(tag):
    beta, h = PARAMS[tag]
    t0 = time.time()
    mpl, mP, accr = obs_metropolis(beta, h, 31000, seed=11)
    hpl, hP = obs_su2bh(beta, h, 300000, seed=12)
    res = dict(beta=beta, h=h, metropolis_acceptance=accr, seconds=time.time() - t0, rows=[])
    for name, a, b in (("plaq", mpl, hpl), ("P", mP, hP), ("P2", mP ** 2, hP ** 2)):
        ma, ea, ta = mean_err(a); mb, eb, tb = mean_err(b)
        z = (ma - mb) / np.hypot(ea, eb)
        res["rows"].append(dict(obs=name, metropolis=ma, metropolis_err=ea, metropolis_tau=ta,
                                heatbath=mb, heatbath_err=eb, heatbath_tau=tb, z=z, pass_=bool(abs(z) < 3)))
        print(res["rows"][-1], flush=True)
    return res


if __name__ == "__main__":
    tag = sys.argv[1]
    r = v1() if tag == "v1" else v2(tag)
    json.dump(r, open(os.path.join(OUT, f"validation_{tag}.json"), "w"), indent=1, default=float)
