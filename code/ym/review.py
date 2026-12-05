"""Checks requested in Thomas's review of the SU(2) write-up (2026-12-04, ~21:10 EST).
All criteria below were set AFTER that review (i.e. after the data had been seen) and are labelled so.

python -m ym.review --raw ../results/raw --out ../results/review
 1. Polyakov barrier height dV = V(0) - V(x_peak), V = -log p of the Z2-symmetrised histogram of the
    spatially averaged Polyakov loop (Nt=4), with bin-width robustness, blocked bootstrap, censoring, L^2 fits.
 2. Impact of the fit-window support rule on all local-histogram curvature fits.
 3. Tail/statistical-reach flags for fixed-origin fits.
"""
import argparse, glob, json, os
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .stats import tau_int, block_indices, curvature_from_hist, hist_moments, curvature_fixed_origin
from .analysis import u_single_plaquette, nblock_for

NBOOT = 200
KS = (6, 4, 10)          # bins per peak width s_w = std(|P|); 6 = primary, 4 and 10 = robustness
NT = 4


# ----------------------------------------------------------------------------- 1. barrier
def barrier_one(x, h, xmax):
    """x: raw P samples (one per config). Symmetrised histogram with bin width h, a bin centred on 0.
    Returns dict(dV, x_peak, V0, Vpk, n0, censored).  V0 from the central bin; Vpk from a weighted quadratic fit of
    -log counts over bins within 0.75 s_w of the smoothed maximum on the x>0 side."""
    xs = np.concatenate([x, -x])
    nb = int(np.ceil(xmax / h)) + 2
    edges = h * (np.arange(-nb, nb + 1) + 0.5)
    cnt = np.histogram(xs, edges)[0].astype(float)
    c = 0.5 * (edges[1:] + edges[:-1])
    p = cnt / (len(xs) * h)
    i0 = int(np.argmin(np.abs(c)))  # centre bin index (c[i0] == 0)
    assert abs(c[i0]) < 1e-9 * max(h, 1e-30) + 1e-12
    pos = slice(i0, len(c))
    sm = gaussian_filter1d(cnt, 1.0)
    ipk = i0 + int(np.argmax(sm[pos]))
    sw = np.std(np.abs(x))
    half = max(2, int(round(0.75 * sw / h)))
    lo, hi = max(i0, ipk - half), min(len(c), ipk + half + 1)
    sel = np.arange(lo, hi); sel = sel[cnt[sel] > 0]
    if ipk == i0 or len(sel) < 3:
        xpk, Vpk = c[ipk], -np.log(max(p[ipk], 1e-300))
    else:
        X = np.vstack([np.ones(len(sel)), c[sel] - c[ipk], (c[sel] - c[ipk]) ** 2]).T
        w = np.sqrt(cnt[sel])
        co, *_ = np.linalg.lstsq(X * w[:, None], -np.log(p[sel]) * w, rcond=None)
        if co[2] > 0:
            xv = -co[1] / (2 * co[2]); xpk = c[ipk] + xv; Vpk = co[0] - co[1] ** 2 / (4 * co[2])
        else:
            xpk, Vpk = c[ipk], -np.log(p[ipk])
    n0 = cnt[i0]
    V0 = -np.log(p[i0]) if n0 > 0 else np.nan
    return dict(dV=V0 - Vpk, x_peak=abs(xpk), V0=V0, Vpk=Vpk, n0=n0, censored=n0 == 0)


def barrier_run(r):
    j = r["job"]; Ns = j["dims"][1]
    x = r["poly"].real
    nb, tau = nblock_for(np.abs(r["poly"]), r["plaq"])
    neff = len(x) / (2 * tau)
    sw = np.std(np.abs(x))
    xmax = np.max(np.abs(x)) + sw
    out = dict(Ns=Ns, beta=j["beta"], nconf=len(x), tau=tau, neff=neff, s_w=sw)
    rng = np.random.default_rng(777)
    for k in KS:
        h = sw / k
        b = barrier_one(x, h, xmax)
        if b["censored"]:
            # 95% Poisson upper limit (3 effective counts) on the central-bin probability -> lower bound on dV
            p0_up = 3.0 / (neff * h)
            b["dV_lower"] = -np.log(p0_up) - b["Vpk"]; b["dV_err"] = np.nan
        else:
            vals = []
            for _ in range(NBOOT):
                bb = barrier_one(x[block_indices(len(x), nb, rng)], h, xmax)
                if not bb["censored"]:
                    vals.append(bb["dV"])
            b["dV_err"] = np.std(vals, ddof=1) if len(vals) > 10 else np.nan
            b["n_boot_censored"] = NBOOT - len(vals)
            b["dV_lower"] = np.nan
        out[k] = b
    return out


# ----------------------------------------------------------------------------- 1b. SU(3) barrier (Z3)
Z3 = np.exp(2j * np.pi / 3)


def z3_sym(z):
    rot = np.concatenate([z, z * Z3, z * Z3 ** 2])
    return np.concatenate([rot, np.conj(rot)])          # exact Z3 x charge conjugation (6 copies)


def barrier_one_su3(z, h, xmax, sw):
    """Slice of the Z3-symmetrised 2D density of P along the positive real axis (strip |Im P| < h/2), square bins h x h,
    one bin centred on P = 0.  dV = V(0) - V(x_peak), V = -log p.  Also counts maxima of the smoothed slice for x >= 0
    (a maximum at P=0 together with one at x>0 = coexistence of the symmetric and a broken phase)."""
    zs = z3_sym(z)
    strip = zs[np.abs(zs.imag) < h / 2].real
    nb = int(np.ceil(xmax / h)) + 2
    edges = h * (np.arange(-nb, nb + 1) + 0.5)
    cnt = np.histogram(strip, edges)[0].astype(float)
    c = 0.5 * (edges[1:] + edges[:-1])
    p = cnt / (len(zs) * h * h)
    i0 = int(np.argmin(np.abs(c)))
    sm = gaussian_filter1d(cnt, 1.0)
    pos = sm[i0:]
    ipk = i0 + int(np.argmax(pos))
    # maxima on x >= 0 (mirror the x<0 neighbour of the centre so a maximum at 0 is detectable)
    from scipy.signal import find_peaks
    ext = np.concatenate([pos[1:4][::-1], pos, [0, 0]])
    pk, _ = find_peaks(ext, prominence=0.05 * max(ext.max(), 1e-12))
    pk = pk - 3
    has_center = bool(np.any(np.abs(pk) <= 1)); has_outer = bool(np.any(pk > 1))
    half = max(2, int(round(0.75 * sw / h)))
    lo, hi = max(i0, ipk - half), min(len(c), ipk + half + 1)
    sel = np.arange(lo, hi); sel = sel[cnt[sel] > 0]
    if ipk == i0 or len(sel) < 3:
        xpk, Vpk = c[ipk], -np.log(max(p[ipk], 1e-300))
    else:
        X = np.vstack([np.ones(len(sel)), c[sel] - c[ipk], (c[sel] - c[ipk]) ** 2]).T
        w = np.sqrt(cnt[sel])
        co, *_ = np.linalg.lstsq(X * w[:, None], -np.log(p[sel]) * w, rcond=None)
        if co[2] > 0:
            xpk = c[ipk] - co[1] / (2 * co[2]); Vpk = co[0] - co[1] ** 2 / (4 * co[2])
        else:
            xpk, Vpk = c[ipk], -np.log(p[ipk])
    n0 = cnt[i0]
    V0 = -np.log(p[i0]) if n0 > 0 else np.nan
    return dict(dV=V0 - Vpk, x_peak=abs(xpk), V0=V0, Vpk=Vpk, n0=n0, censored=n0 == 0,
                coexist=has_center and has_outer, n_strip=len(strip))


def barrier_run_su3(r):
    j = r["job"]; Ns = j["dims"][1]
    z = r["poly"]
    nb, tau = nblock_for(np.abs(z), r["plaq"])
    neff = len(z) / (2 * tau)
    sw = np.std(np.abs(z))
    xmax = np.max(np.abs(z)) + sw
    out = dict(Ns=Ns, beta=j["beta"], nconf=len(z), tau=tau, neff=neff, s_w=sw)
    rng = np.random.default_rng(778)
    for k in KS:
        h = sw / k
        b = barrier_one_su3(z, h, xmax, sw)
        if b["censored"]:
            b["dV_lower"] = -np.log(3.0 / (neff * h * h)) - b["Vpk"]; b["dV_err"] = np.nan
        else:
            vals = []
            for _ in range(NBOOT):
                bb = barrier_one_su3(z[block_indices(len(z), nb, rng)], h, xmax, sw)
                if not bb["censored"]:
                    vals.append(bb["dV"])
            b["dV_err"] = np.std(vals, ddof=1) if len(vals) > 10 else np.nan
            b["dV_lower"] = np.nan
        out[k] = b
    return out


def fit_L2(L, y, e):
    f = lambda L, c, s: c + 2 * s * L ** 2
    p, C = curve_fit(f, L, y, sigma=e, absolute_sigma=True)
    chi2 = np.sum(((y - f(L, *p)) / e) ** 2)
    return p, np.sqrt(np.diag(C)), chi2, len(L) - 2


def fit_pow(L, y, e):
    f = lambda L, A, q: A * L ** q
    try:
        p, C = curve_fit(f, L, y, p0=(y[0] / L[0] ** 2, 2.0), sigma=e, absolute_sigma=True, maxfev=20000)
    except Exception:
        return None
    chi2 = np.sum(((y - f(L, *p)) / e) ** 2)
    return p, np.sqrt(np.diag(C)), chi2, len(L) - 2


# ----------------------------------------------------------------------------- 2+3. rule impact, reach
def local_fits(r):
    j = r["job"]; N = j["N"]; beta = j["beta"]; L = j["dims"][1]
    c = 0.5 * (r["edges"][1:] + r["edges"][:-1])
    nb, tau = nblock_for(r["plaq"])
    rows = []
    rng = np.random.default_rng(4242)
    idxs = [block_indices(len(r["plaq"]), nb, rng) for _ in range(NBOOT)]
    for R in range(1, r["loc_loop"].shape[1]):
        h = r["loc_plaq"] if R == 1 else r["loc_loop"][:, R]
        tot = h.sum(0)
        m, sg, _, _ = hist_moments(c, tot)
        origins = [("zero", 0.0, 0.5), ("zero_w1", 0.0, 1.0),
                   ("strongcoupling", (beta / 4) ** (R * R) if N == 2 else np.nan, 0.5),
                   ("usp", u_single_plaquette(N, beta) ** (R * R), 0.5),
                   ("samplecentred", None, 0.5)]
        for name, x0, w in origins:
            if x0 is not None and not np.isfinite(x0):
                continue
            def fit(hh, rule):
                if x0 is None:   # sample-centred: origin = this (re)sample's own mean
                    mm, ss, _, _ = hist_moments(c, hh)
                    a, s2, n = curvature_fixed_origin(c, hh, mm, width_sigma=w, min_counts=1000, enforce_support=rule)
                else:
                    a, s2, n = curvature_fixed_origin(c, hh, x0, width_sigma=w, min_counts=1000, enforce_support=rule)
                return a * s2 * s2, n
            res = {}
            for rule in (True, False):
                v, n = fit(tot, rule)
                bs = [fit(h[ii].sum(0), rule)[0] for ii in idxs]
                bs = np.array([b for b in bs if np.isfinite(b)])
                res[rule] = (v, np.std(bs, ddof=1) if len(bs) > 2 else np.nan, n)
            xo = m if x0 is None else x0
            dx = c[1] - c[0]
            clipped = (xo - w * sg < c[0] - dx / 2) or (xo + w * sg > c[-1] + dx / 2)
            rows.append(dict(N=N, L=L, beta=beta, start=j["start"], R=R, origin=name, x0=xo, dist_sigma=(xo - m) / sg,
                             window_sigma=w, clipped=clipped, n_window=res[False][2], n_window_eff=res[False][2] / (2 * tau),
                             tau=tau, with_rule=res[True][:2], without_rule=res[False][:2]))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default="../results/raw"); ap.add_argument("--out", default="../results/review")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    runs = []
    for f in sorted(glob.glob(os.path.join(a.raw, "su*.npz"))):
        d = dict(np.load(f)); d["job"] = json.loads(str(d["job"])); runs.append(d)
    poly = {}
    for line in open(os.path.join(a.out, "..", "polyakov_Nt4.csv")).read().splitlines()[1:]:
        t = line.split(","); poly[(int(t[0]), int(t[1]), float(t[2]))] = t
    hdr = open(os.path.join(a.out, "..", "polyakov_Nt4.csv")).readline().strip().split(",")
    col = {k: i for i, k in enumerate(hdr)}
    # ---- 1. barrier
    for N in (2, 3):
        Bn = [(barrier_run if N == 2 else barrier_run_su3)(r) for r in runs if not r["job"]["loops"] and r["job"]["N"] == N]
        if Bn:
            barrier_report(Bn, N, poly, col, a.out)
    rule_and_reach(runs, a.out)


def barrier_report(B, N, poly, col, outdir):
    class _A: pass
    a = _A(); a.out = outdir
    sfx = "" if N == 2 else "_su3"
    B.sort(key=lambda b: (b["beta"], b["Ns"]))
    with open(os.path.join(a.out, "polyakov_barrier" + sfx + ".csv"), "w") as f:
        f.write("Ns,beta,a,a_err,a_sigma2,a_sigma2_err,nconf,tau_int,N_eff,s_w=std|P|," + ",".join(
            f"dV_k{k},dV_err_k{k},dV_lower_k{k},x_peak_k{k},n_center_k{k},censored_k{k},coexist_k{k}" for k in KS) + "\n")
        for b in B:
            t = poly[(N, b["Ns"], b["beta"])]
            f.write(f"{b['Ns']},{b['beta']},{t[col['a_P']]},{t[col['a_P_err']]},{t[col['a_P_sigma2']]},{t[col['a_P_sigma2_err']]},{b['nconf']},{b['tau']:.2f},{b['neff']:.1f},{b['s_w']:.5f},"
                    + ",".join(f"{b[k]['dV']:.4f},{b[k]['dV_err']:.4f},{b[k]['dV_lower']:.3f},{b[k]['x_peak']:.5f},{b[k]['n0']:.0f},{int(b[k]['censored'])},{b[k].get('coexist', '')}" for k in KS) + "\n")
    # markdown table (primary binning k=6, with k=4/k=10 dV for robustness)
    T = ["| β | Ns | a | a_err | a·σ² | dV (k=6) | dV_err | dV k=4 / k=10 | x_peak | N_eff | censored |" + (" centre+Z3 maxima coexist (k=4/6/10) | B4(|P|) | χ |" if N == 3 else ""),
         "|---|---|---|---|---|---|---|---|---|---|---|" + ("---|---|---|" if N == 3 else "")]
    for b in B:
        t = poly[(N, b["Ns"], b["beta"])]; p = b[6]
        fa = lambda s: "n/a" if s == "nan" else f"{float(s):.3g}"
        dv = f"> {p['dV_lower']:.2f}" if p["censored"] else f"{p['dV']:.3f}"
        dve = "—" if p["censored"] else f"{p['dV_err']:.3f}"
        rob = " / ".join((f">{b[k]['dV_lower']:.2f}" if b[k]["censored"] else f"{b[k]['dV']:.3f}") for k in (4, 10))
        T.append(f"| {b['beta']} | {b['Ns']} | {fa(t[col['a_P']])} | {fa(t[col['a_P_err']])} | {fa(t[col['a_P_sigma2']])} | {dv} | {dve} | {rob} | {p['x_peak']:.4f} | {b['neff']:.0f} | {'yes' if p['censored'] else 'no'} |"
                 + ((" " + "/".join("Y" if b[k]["coexist"] else "n" for k in (4, 6, 10)) + f" | {float(t[col['B4']]):.3f} | {float(t[col['chi']]):.3f} |") if N == 3 else ""))
    # fits per beta
    F = ["| β | binning k | points used (Ns) | censored (excluded) | L² fit: c | σ_s (lattice units) | χ²/dof | σ/T³ = Nt²·σ_s | power law A·L^q: q | χ²/dof |", "|---|---|---|---|---|---|---|---|---|---|"]
    fits = {}
    for beta in sorted(set(b["beta"] for b in B)):
        if beta < (2.30 if N == 2 else 5.68): continue
        for k in KS:
            bb = [b for b in B if b["beta"] == beta]
            use = [b for b in bb if not b[k]["censored"] and np.isfinite(b[k]["dV_err"]) and b[k]["dV_err"] > 0]
            cen = [b["Ns"] for b in bb if b[k]["censored"]]
            if len(use) < 3:
                F.append(f"| {beta} | {k} | {','.join(str(b['Ns']) for b in use)} | {','.join(map(str, cen)) or '—'} | fewer than 3 uncensored points: no fit | | | | | |")
                continue
            L = np.array([b["Ns"] for b in use], float); y = np.array([b[k]["dV"] for b in use]); e = np.array([b[k]["dV_err"] for b in use])
            p, pe, chi2, dof = fit_L2(L, y, e)
            pw = fit_pow(L, y, e)
            fits[(beta, k)] = (p, pe, chi2, dof, L, y, e, pw)
            pws = f"{pw[0][1]:.2f}±{pw[1][1]:.2f} | {pw[2] / max(pw[3], 1):.2f} (dof {pw[3]})" if pw else "fit failed | "
            F.append(f"| {beta} | {k} | {','.join(str(int(l)) for l in L)} | {','.join(map(str, cen)) or '—'} | {p[0]:.3f}±{pe[0]:.3f} | {p[1]:.5f}±{pe[1]:.5f} | {chi2:.2f}/{dof} | {NT**2 * p[1]:.3f}±{NT**2 * pe[1]:.3f} | {pws} |")
    open(os.path.join(a.out, "polyakov_barrier_table" + sfx + ".md"), "w").write("\n".join(T) + "\n\n" + "\n".join(F) + "\n")
    # plot
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5))
    for beta in sorted(set(b["beta"] for b in B)):
        if beta < (2.28 if N == 2 else 5.65): continue
        bb = [b for b in B if b["beta"] == beta]
        L2 = np.array([b["Ns"] ** 2 for b in bb], float)
        unc = [i for i, b in enumerate(bb) if not b[6]["censored"]]
        cen = [i for i, b in enumerate(bb) if b[6]["censored"]]
        l = axs[0].errorbar(L2[unc], [bb[i][6]["dV"] for i in unc], [bb[i][6]["dV_err"] for i in unc], fmt="o", ms=4, label=f"β={beta}")
        colr = l[0].get_color()
        if cen:
            axs[0].plot(L2[cen], [bb[i][6]["dV_lower"] for i in cen], "^", color=colr, ms=7, mfc="none")
        if (beta, 6) in fits:
            p = fits[(beta, 6)][0]; xx = np.linspace(0, 270, 50); axs[0].plot(xx, p[0] + 2 * p[1] * xx, "-", color=colr, lw=0.8)
        for k, mk in ((4, "x"), (10, "+")):
            axs[1].plot(L2[unc], [bb[i][k]["dV"] for i in unc], mk, color=colr)
        axs[1].plot(L2[unc], [bb[i][6]["dV"] for i in unc], "o", color=colr, ms=4, mfc="none", label=f"β={beta}")
    axs[0].set_xlabel("Ns²"); axs[0].set_ylabel("dV = V(0) − V(x_peak),  V = −log p")
    axs[0].set_title(f"SU({N}) Nt=4 Polyakov barrier vs Ns² (k=6 bins/peak width)\nlines: dV = c + 2σ_s Ns² fits; open triangles: censored lower bounds", fontsize=9)
    axs[0].axhline(0, color="k", lw=0.6); axs[0].legend(fontsize=7)
    axs[1].set_xlabel("Ns²"); axs[1].set_title("bin-width robustness: o k=6, x k=4, + k=10", fontsize=9); axs[1].axhline(0, color="k", lw=0.6); axs[1].legend(fontsize=7)
    fig.tight_layout()
    for ext in ("png", "svg"): fig.savefig(os.path.join(a.out, f"polyakov_barrier_vs_L2{sfx}.{ext}"), dpi=110)
    plt.close(fig)


def rule_and_reach(runs, outdir):
    class _A: pass
    a = _A(); a.out = outdir
    rows = []
    for r in runs:
        if r["job"]["loops"]:
            rows += local_fits(r)
    def sig(v, e): return np.isfinite(v) and np.isfinite(e) and e > 0 and abs(v) / e > 2
    with open(os.path.join(a.out, "local_fit_rule_and_reach.csv"), "w") as f:
        f.write("N,L,beta,start,R,origin,x0,dist_from_mean_sigma,window_sigma,window_clipped_by_support,n_window,n_window_eff(÷2tau_int),"
                "as2_with_rule,err_with_rule,as2_without_rule,err_without_rule,sign_changed,significance_changed,uninformative\n")
        flips = []; nclip = 0; uninf = []
        for w in rows:
            (v1, e1), (v0, e0) = w["with_rule"], w["without_rule"]
            sc = (np.sign(v1) != np.sign(v0)) if (np.isfinite(v1) and np.isfinite(v0)) else (np.isfinite(v1) != np.isfinite(v0))
            gc = sig(v1, e1) != sig(v0, e0)
            un = (w["origin"] != "samplecentred") and (abs(w["dist_sigma"]) > 2 or w["n_window"] < 200)
            nclip += w["clipped"]
            if w["clipped"] or sc or gc: flips.append((w, sc, gc))
            if un: uninf.append(w)
            w["uninf"] = un
            f.write(f"{w['N']},{w['L']},{w['beta']},{w['start']},{w['R']},{w['origin']},{w['x0']:.5f},{w['dist_sigma']:.3f},{w['window_sigma']},{int(w['clipped'])},{w['n_window']:.0f},{w['n_window_eff']:.0f},"
                    f"{v1:.4f},{e1:.4f},{v0:.4f},{e0:.4f},{int(bool(sc))},{int(bool(gc))},{int(un)}\n")
    nh = len(set((w["N"], w["L"], w["beta"], w["start"], w["R"]) for w in rows))
    M = [f"Local histograms: {nh}. Histogram-origin fits: {len(rows)} (origins: x=0 with 0.5σ and 1σ windows, (β/4)^(R²), u_single^(R²), sample mean).",
         f"Fits whose window is clipped by the support (rule active): {nclip}.", "",
         "| N | L | β | start | R | origin | x0 | with rule | without rule | sign change | significance change |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for w, sc, gc in flips:
        (v1, e1), (v0, e0) = w["with_rule"], w["without_rule"]
        M.append(f"| {w['N']} | {w['L']} | {w['beta']} | {w['start']} | {w['R']} | {w['origin']} | {w['x0']:.4f} | {v1:.3f}±{e1:.3f} | {v0:.3f}±{e0:.3f} | {'YES' if sc else 'no'} | {'YES' if gc else 'no'} |")
    M += ["", "Uninformative fixed-origin fits (criterion set after Thomas's review, 2026-12-04: |x0 − mean| > 2σ or < 200 counts in the window):", "",
          "| N | L | β | start | R | origin | x0 | (x0−mean)/σ | counts in window | effective (÷2τ_int) | a·σ² (with rule) |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for w in sorted(uninf, key=lambda w: (w["L"], w["beta"], w["R"], w["origin"])):
        v1, e1 = w["with_rule"]
        M.append(f"| {w['N']} | {w['L']} | {w['beta']} | {w['start']} | {w['R']} | {w['origin']} | {w['x0']:.4f} | {w['dist_sigma']:.2f} | {w['n_window']:.0f} | {w['n_window_eff']:.0f} | {v1:.3f}±{e1:.3f} |")
    open(os.path.join(a.out, "rule_impact_and_reach.md"), "w").write("\n".join(M) + "\n")
    print("done", len(rows), "local fits;", nclip, "clipped;", len(flips), "listed;", len(uninf), "uninformative")


if __name__ == "__main__":
    main()
