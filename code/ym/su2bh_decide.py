"""Pre-registered estimators and decision rules (notes/su2_bh_preregistration.md §4-5), shared by the
power test and the production analysis."""
import numpy as np

H_GRID = np.array([0.0025 * 2 ** (k / 2) for k in range(13)])
KMAX_FIT = 10                      # h <= 0.08 in the D1/D2 fit
D_ISING = 4.789841                 # from Delta_sigma = 0.5181489(10), KPSV 2016
D_MF = 3.0
B4_ISING, B4_ISING_ERR = 1.597, 0.016   # EMSZ96 g_r = -1.403(16), +3
B4_MF = 2.188439615


def fit_powerlaw(h, y24, e24, y16, e16, boot=None):
    """D1/D2 fit: ln y = c + s ln h on N_s = 24 points passing the FSS filter |y24 - y16| < 2 sigma_comb.
    Returns dict(s, sigma, chi2dof, n, idx, s_drop_hi, s_drop_lo) or None if < 4 points.
    sigma: from `boot` (array of bootstrap y24 replicas, shape (nboot, nh)) if given, else from the WLS covariance."""
    h = np.asarray(h); y24 = np.asarray(y24); e24 = np.asarray(e24)
    ok = (np.abs(y24 - np.asarray(y16)) < 2 * np.hypot(e24, np.asarray(e16))) & (y24 > 0)
    idx = np.where(ok)[0]
    if len(idx) < 4:
        return None

    def wls(ii, y=y24):
        x = np.log(h[ii]); yy = np.log(y[ii]); w = (y[ii] / e24[ii]) ** 2
        X = np.vstack([np.ones_like(x), x]).T
        A = X.T @ (X * w[:, None]); b = X.T @ (w * yy)
        cov = np.linalg.inv(A); c = cov @ b
        chi2 = np.sum(w * (yy - X @ c) ** 2)
        return c[1], np.sqrt(cov[1, 1]), chi2 / max(1, len(ii) - 2)
    s, sig, c2 = wls(idx)
    if boot is not None:
        bs = [wls(idx, y=b)[0] for b in boot if np.all(b[idx] > 0)]
        sig = float(np.std(bs, ddof=1))
    s_hi = wls(idx[:-2])[0] if len(idx) >= 6 else np.nan
    s_lo = wls(idx[2:])[0] if len(idx) >= 6 else np.nan
    return dict(s=float(s), sigma=float(sig), chi2dof=float(c2), n=int(len(idx)), idx=idx.tolist(),
                s_drop_hi=float(s_hi), s_drop_lo=float(s_lo))


def classify_slope(f, ref_ising, ref_mf):
    if f is None:
        return "unresolved"
    s, sg = f["s"], f["sigma"]
    if f["chi2dof"] > 3:
        return "unresolved"
    for alt in (f["s_drop_hi"], f["s_drop_lo"]):
        if np.isfinite(alt) and abs(alt - s) > 2 * sg:
            return "unresolved"
    ci = abs(s - ref_ising) <= 2 * sg; cm = abs(s - ref_mf) <= 2 * sg
    if ci and not cm:
        return "ising"
    if cm and not ci:
        return "mf"
    return "unresolved"


def classify_b4(b4, err_stat, slope_term):
    st = np.sqrt(err_stat ** 2 + B4_ISING_ERR ** 2 + slope_term ** 2)
    ci = abs(b4 - B4_ISING) <= 2 * st; cm = abs(b4 - B4_MF) <= 2 * st
    if ci and not cm:
        return "ising"
    if cm and not ci:
        return "mf"
    return "unresolved"


def veff_hist(P, symmetrise=True):
    """Histogram per §4: bin width sigma_P/6 with sigma_P = rms about the fixed origin 0; a bin centred on 0."""
    P = np.asarray(P)
    sig = np.sqrt(np.mean(P ** 2))
    w = sig / 6
    n = int(np.ceil(1.0 / w)) + 1
    edges = (np.arange(-n, n + 1) + 0.5) * w
    edges = np.concatenate([[-n * w - 0.5 * w], edges]) if False else (np.arange(-n - 1, n + 1) + 0.5) * w
    c, _ = np.histogram(P, edges)
    if symmetrise:
        c = c + c[::-1]
    centers = 0.5 * (edges[1:] + edges[:-1])
    return centers, c, sig


def barrier_from_counts(centers, c):
    i0 = int(np.argmin(np.abs(centers)))
    if c[i0] == 0:
        return np.nan, True
    V = -np.log(np.where(c > 0, c, np.nan))
    return float(V[i0] - np.nanmin(V)), False


def barrier_estimate(P, rng=None, nboot=200, block=1):
    """Delta V = V(0) - min V from the symmetrised histogram; blocked-bootstrap error. Returns (dV, err, censored)."""
    P = np.asarray(P)
    cen, c, sig = veff_hist(P)
    dV, cens = barrier_from_counts(cen, c)
    if cens:
        return np.nan, np.nan, True
    rng = rng or np.random.default_rng(1)
    n = len(P); nb = n // block; vals = []
    edges_c = cen
    for _ in range(nboot):
        st = rng.integers(0, nb, nb) * block
        ii = (st[:, None] + np.arange(block)[None, :]).ravel()
        # same binning as the full sample (fixed edges), so the estimator is resampled, not re-binned
        w = edges_c[1] - edges_c[0]
        edges = np.concatenate([edges_c - w / 2, [edges_c[-1] + w / 2]])
        cb, _ = np.histogram(P[ii], edges); cb = cb + cb[::-1]
        d, ce = barrier_from_counts(edges_c, cb)
        if not ce:
            vals.append(d)
    if len(vals) < 0.9 * nboot:
        return dV, np.nan, True     # central bin empty in > 10% of resamples: treat as censored
    return dV, float(np.std(vals, ddof=1)), False


# ------------------------------------------------------------------------------------------------
# AMENDMENT A1 (written after the synthetic power test, before any production data; see
# notes/su2_bh_preregistration_amendment1.md).  The original D1/D2 rules above are kept and reported.
# ------------------------------------------------------------------------------------------------
FSS_REL_TOL = 0.02          # D1'/D2' finite-size filter: |y24 - y16| / y24 < 2 % (fixed, does not tighten with statistics)
D5_ISING = -2 * 0.5181489   # slope of ln<P^2> vs ln N_s at beta_c, h = 0  (-2 beta/nu)
D5_MF = -1.5                # Landau mean field with V = N_s^3: <P^2> ~ V^{-1/2}


def fit_powerlaw_v2(h, y24, e24, y16, e16, boot=None):
    h = np.asarray(h, float); y24 = np.asarray(y24, float); e24 = np.asarray(e24, float); y16 = np.asarray(y16, float)
    ok = (np.abs(y24 - y16) < FSS_REL_TOL * np.abs(y24)) & (y24 > 0)
    idx = np.where(ok)[0]
    if len(idx) < 4:
        return None
    return _fit_v2(np.log(h[idx]), y24[idx], e24[idx], None if boot is None else np.asarray(boot)[:, idx], idx)


def _fit_v2(x, y, e, boot, idx):
    def wls(ii, yy_=None):
        yy = np.log(y[ii] if yy_ is None else yy_[ii]); w = (y[ii] / e[ii]) ** 2; xx = x[ii]
        X = np.vstack([np.ones_like(xx), xx]).T
        A = X.T @ (X * w[:, None]); cov = np.linalg.inv(A); c = cov @ (X.T @ (w * yy))
        return c[1], np.sqrt(cov[1, 1]), np.sum(w * (yy - X @ c) ** 2) / max(1, len(ii) - 2)
    allii = np.arange(len(x))
    s, sig, c2 = wls(allii)
    if boot is not None:
        bs = [wls(allii, yy_=b)[0] for b in boot if np.all(b > 0)]
        sig = float(np.std(bs, ddof=1))
    sig_stat = sig * np.sqrt(max(1.0, c2))          # PDG-style scale factor instead of rejecting the fit
    alts = []
    if len(x) >= 5:
        alts = [wls(allii[:-1])[0], wls(allii[1:])[0]]
    sig_sys = max([abs(a - s) for a in alts], default=0.0)
    return dict(s=float(s), sigma_stat=float(sig_stat), sigma_sys=float(sig_sys),
                sigma=float(np.hypot(sig_stat, sig_sys)), chi2dof=float(c2), n=int(len(x)),
                idx=[int(i) for i in idx])


def classify_v2(f, ref_ising, ref_mf):
    if f is None:
        return "unresolved"
    s, sg = f["s"], f["sigma"]
    ci = abs(s - ref_ising) <= 2 * sg; cm = abs(s - ref_mf) <= 2 * sg
    if ci and not cm:
        return "ising"
    if cm and not ci:
        return "mf"
    return "unresolved"


def fit_d5(Ns, m2, e2, boot=None):
    """D5: ln<P^2> = c + s ln N_s at beta_c, h = 0 (all N_s); systematic = shift when the smallest / largest N_s is dropped."""
    Ns = np.asarray(Ns, float)
    return _fit_v2(np.log(Ns), np.asarray(m2, float), np.asarray(e2, float), boot, list(range(len(Ns))))


TOL_FRAC = 0.25   # A1: an effective exponent at N_s <= 24 is only classified to within 1/4 of the Ising-MF gap


def classify_tol(f, ref_ising, ref_mf):
    """A1 rule: consistent with X if |s - X| <= 2 sigma + tol, tol = TOL_FRAC * |ref_ising - ref_mf|;
    a class is assigned only if exactly one reference is consistent."""
    if f is None:
        return "unresolved"
    tol = TOL_FRAC * abs(ref_ising - ref_mf)
    ci = abs(f["s"] - ref_ising) <= 2 * f["sigma"] + tol
    cm = abs(f["s"] - ref_mf) <= 2 * f["sigma"] + tol
    if ci and not cm:
        return "ising"
    if cm and not ci:
        return "mf"
    return "unresolved"
