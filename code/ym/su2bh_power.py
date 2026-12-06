"""Pre-registered synthetic power test (notes/su2_bh_preregistration.md §6).
Synthetic samples of P (volume-averaged Polyakov loop) from known densities, N_eff independent draws,
analysed with the SAME decision code as production (ym.su2bh_decide)."""
import json, os, sys
import numpy as np
from scipy.optimize import brentq
from .su2bh_decide import (H_GRID, KMAX_FIT, D_ISING, D_MF, classify_slope, fit_powerlaw, barrier_estimate,
                           classify_b4, B4_ISING, B4_MF)

DS = 0.5181489; YH = 3 - DS; DELTA = 4.789841
SIGMA16 = 0.12           # measured sigma_P at beta = 2.30, N_s = 16 is 0.1224 (polyakov_Nt4.csv); anchor
PGRID = np.linspace(-1, 1, 400001)


_CDF = {}


def sample(logp, n, rng, key=None):
    if key is not None and key in _CDF:
        c = _CDF[key]
    else:
        lp = logp - logp.max(); w = np.exp(lp); c = np.cumsum(w); c /= c[-1]
        if key is not None:
            _CDF[key] = c
    return np.interp(rng.random(n), c, PGRID)


def moments(logp):
    w = np.exp(logp - logp.max()); w /= w.sum()
    m2 = np.sum(w * PGRID ** 2); m4 = np.sum(w * PGRID ** 4); m1 = np.sum(w * PGRID)
    return m1, m2, m4


# ---- Ising-like FSS truth: p(P|h,N) ~ exp(-F(x) + h N^{y_h} x), x = P N^{Delta_sigma}, F = -(r/2)x^2 + g|x|^{delta+1}
def ising_logp(N, h, r, g):
    x = PGRID * N ** DS
    return -(-(r / 2) * x ** 2 + g * np.abs(x) ** (DELTA + 1)) + h * N ** YH * x


def tune_ising():
    # B4 = 1.60 and sigma_P(16) = SIGMA16; F is scale-free in x, so tune shape (r with g=1) then rescale x
    def b4(r):
        x = np.linspace(-6, 6, 200001); lp = (r / 2) * x ** 2 - np.abs(x) ** (DELTA + 1)
        w = np.exp(lp - lp.max()); return np.sum(w * x ** 4) * np.sum(w) / np.sum(w * x ** 2) ** 2
    r = brentq(lambda r: b4(r) - 1.60, 0.0, 10.0)
    x = np.linspace(-6, 6, 200001); lp = (r / 2) * x ** 2 - np.abs(x) ** (DELTA + 1)
    w = np.exp(lp - lp.max()); sx = np.sqrt(np.sum(w * x ** 2) / w.sum())
    # x_phys = lam * x_shape with lam chosen so sigma_x,phys = SIGMA16 * 16^DS  -> r_phys = r/lam^2, g_phys = lam^-(delta+1)
    lam = SIGMA16 * 16 ** DS / sx
    return r / lam ** 2, lam ** (-(DELTA + 1))


# ---- Landau mean-field truth at the critical point: p ~ exp(-V g' P^4 + h V P), V = N^3
def mf_logp(N, h, g):
    V = N ** 3
    return -V * g * PGRID ** 4 + h * V * PGRID


def tune_mf():
    return brentq(lambda g: np.sqrt(moments(mf_logp(16, 0.0, g))[1]) - SIGMA16, 1e-6, 1e3)


def landau_barrier_logp(N, dV, sigma=SIGMA16):
    """Double well -ln p = dV * ( (P/P0)^2 - 1 )^2 (barrier dV at P = 0), P0 tuned so rms = sigma; dV = 0: quartic."""
    if dV == 0:
        g = brentq(lambda g: np.sqrt(moments(-g * PGRID ** 4)[1]) - sigma, 1e-3, 1e8)
        return -g * PGRID ** 4
    P0 = brentq(lambda P0: np.sqrt(moments(-dV * ((PGRID / P0) ** 2 - 1) ** 2)[1]) - sigma, 1e-3, 0.99)
    return -dV * ((PGRID / P0) ** 2 - 1) ** 2


def isotherm_replica(truth, pars, neff, rng, sizes=(16, 24)):
    """Return dict N -> (mean, err, chi, chi_err) arrays over H_GRID (k<=KMAX_FIT) using iid draws."""
    out = {}
    hs = H_GRID[:KMAX_FIT + 1]
    for N in sizes:
        m = []; e = []; c = []; ce = []
        for h in hs:
            key = (truth, N, h)
            lp = None if key in _CDF else (ising_logp(N, h, *pars) if truth == "ising" else mf_logp(N, h, pars))
            s = sample(lp, neff, rng, key)
            m.append(s.mean()); e.append(s.std(ddof=1) / np.sqrt(neff))
            V = N ** 3; chi = V * s.var(ddof=1)
            # error of variance for iid: var * sqrt(2/(n-1)) * (kurtosis-corrected)
            k4 = np.mean((s - s.mean()) ** 4) / s.var() ** 2
            c.append(chi); ce.append(chi * np.sqrt((k4 - 1) / neff))
        out[N] = tuple(np.array(v) for v in (m, e, c, ce))
    return hs, out


def run(nrep=200, seed=2026):
    rng = np.random.default_rng(seed)
    ipars = tune_ising(); gmf = tune_mf()
    res = dict(ising_pars=list(ipars), mf_g=gmf, rows=[])
    for neff in (250, 500, 1000, 2000, 4000):
        for truth in ("ising", "mf"):
            cnt = {"D1": {}, "D2": {}}; s1 = []; s2 = []
            for rep in range(nrep):
                hs, d = isotherm_replica(truth, ipars if truth == "ising" else gmf, neff, rng)
                for key, (yi, ei) in (("D1", (0, 1)), ("D2", (2, 3))):
                    f = fit_powerlaw(hs, d[24][yi], d[24][ei], d[16][yi], d[16][ei])
                    refs = (1 / D_ISING, 1 / D_MF) if key == "D1" else (1 / D_ISING - 1, 1 / D_MF - 1)
                    cl = classify_slope(f, *refs)
                    cnt[key][cl] = cnt[key].get(cl, 0) + 1
                    (s1 if key == "D1" else s2).append(f["sigma"] if f else np.nan)
            row = dict(test="isotherm", truth=truth, neff=neff, D1=cnt["D1"], D2=cnt["D2"],
                       D1_median_sigma=float(np.nanmedian(s1)), D2_median_sigma=float(np.nanmedian(s2)))
            print(row, flush=True); res["rows"].append(row)
    # D3: Binder cumulant at h=0, N=24 (Ising truth B4=1.60, MF truth 2.19 by construction)
    for neff in (250, 500, 1000, 2000):
        for truth in ("ising", "mf"):
            cnt = {}
            for rep in range(nrep):
                lp = ising_logp(24, 0.0, *ipars) if truth == "ising" else mf_logp(24, 0.0, gmf)
                s = sample(lp, neff, rng)
                idx = rng.integers(0, neff, size=(200, neff))
                b = (s ** 4).mean() / (s ** 2).mean() ** 2
                bb = (s[idx] ** 4).mean(1) / (s[idx] ** 2).mean(1) ** 2
                cl = classify_b4(b, bb.std(ddof=1), 0.0)
                cnt[cl] = cnt.get(cl, 0) + 1
            row = dict(test="B4", truth=truth, neff=neff, D3=cnt); print(row, flush=True); res["rows"].append(row)
    # C2 barrier detection power at N=16-like sigma
    for neff in (250, 500, 1000, 2000, 4000):
        for dV in (0.0, 0.4, 0.8, 1.7):
            lp = landau_barrier_logp(16, dV); det = 0; vals = []
            for rep in range(nrep):
                s = sample(lp, neff, rng)
                b, be, cens = barrier_estimate(s, rng=rng)
                vals.append(b)
                det += int((not cens) and be > 0 and b / be >= 3)
            row = dict(test="C2", dV_true=dV, neff=neff, detect_rate=det / nrep, median_dV=float(np.nanmedian(vals)))
            print(row, flush=True); res["rows"].append(row)
    return res


if __name__ == "__main__":
    r = run(int(sys.argv[1]) if len(sys.argv) > 1 else 200)
    out = os.path.join(os.path.dirname(__file__), "..", "..", "results", "su2bh", "power_test.json")
    json.dump(r, open(out, "w"), indent=1, default=float)


def run_amendment(nrep=200, seed=7):
    """Power of the amended rules D1', D2' and the new D5 on the same synthetic truths."""
    from .su2bh_decide import fit_powerlaw_v2, classify_v2, classify_tol, fit_d5, D5_ISING, D5_MF
    rng = np.random.default_rng(seed)
    ipars = tune_ising(); gmf = tune_mf()
    rows = []
    for neff in (250, 500, 1000, 2000, 4000):
        for truth in ("ising", "mf"):
            cnt = {"D1'": {}, "D2'": {}, "D1_tol": {}, "D2_tol": {}}; sg = {"D1'": [], "D2'": []}; sv = {"D1'": [], "D2'": []}
            for rep in range(nrep):
                hs, d = isotherm_replica(truth, ipars if truth == "ising" else gmf, neff, rng)
                for key, (yi, ei) in (("D1'", (0, 1)), ("D2'", (2, 3))):
                    f = fit_powerlaw_v2(hs, d[24][yi], d[24][ei], d[16][yi], d[16][ei])
                    refs = (1 / D_ISING, 1 / D_MF) if key == "D1'" else (1 / D_ISING - 1, 1 / D_MF - 1)
                    cl = classify_v2(f, *refs); cnt[key][cl] = cnt[key].get(cl, 0) + 1
                    kt = key[:2] + "_tol"; cl = classify_tol(f, *refs); cnt[kt][cl] = cnt[kt].get(cl, 0) + 1
                    sg[key].append(f["sigma"] if f else np.nan); sv[key].append(f["s"] if f else np.nan)
            row = dict(test="isotherm_A1", truth=truth, neff=neff, **{k: cnt[k] for k in cnt},
                       **{k + "_median_s": float(np.nanmedian(sv[k])) for k in sv},
                       **{k + "_median_sigma": float(np.nanmedian(sg[k])) for k in sg})
            print(row, flush=True); rows.append(row)
    Ns = (8, 12, 16, 24)
    for neff in (250, 500, 1000, 2000):
        for truth in ("ising", "mf"):
            cnt = {}; sv = []; sg = []
            for rep in range(nrep):
                m2 = []; e2 = []
                for N in Ns:
                    key = (truth, N, 0.0)
                    lp = None if key in _CDF else (ising_logp(N, 0.0, *ipars) if truth == "ising" else mf_logp(N, 0.0, gmf))
                    s = sample(lp, neff, rng, key); q = s ** 2
                    m2.append(q.mean()); e2.append(q.std(ddof=1) / np.sqrt(neff))
                f = fit_d5(Ns, m2, e2); cl = classify_v2(f, D5_ISING, D5_MF)
                cnt[cl] = cnt.get(cl, 0) + 1; sv.append(f["s"]); sg.append(f["sigma"])
                cl = "tol_" + classify_tol(f, D5_ISING, D5_MF); cnt[cl] = cnt.get(cl, 0) + 1
            row = dict(test="D5", truth=truth, neff=neff, D5=cnt, median_s=float(np.median(sv)), median_sigma=float(np.median(sg)))
            print(row, flush=True); rows.append(row)
    return rows

