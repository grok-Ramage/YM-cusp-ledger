"""Analysis of the SU(2) two-knob scan (pre-registration + amendment A1).
Usage: python -m ym.su2bh_analysis --raw ../results/raw/su2bh --out ../results/su2bh
Written and committed before any production npz was examined; anything added later is marked POST HOC."""
import argparse, glob, json, os, re
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.stats import chi2 as chi2dist
from .stats import tau_int, curvature_fixed_origin
from . import su2bh_decide as D

BC = 2.29895
NBOOT = 400


# ------------------------------------------------------------------ loading
def load(raw):
    pts = {}
    for f in sorted(glob.glob(os.path.join(raw, "*.npz"))):
        z = np.load(f, allow_pickle=False); job = json.loads(str(z["job"]))
        key = (job["Nt"], job["Ns"], round(job["beta"], 5), round(job["h"], 8))
        pts.setdefault(key, []).append(dict(job=job, P=z["P"], plaq=z["plaq"], therm_P=z["therm_P"], file=os.path.basename(f)))
    return pts


class Point:
    """All chains of one (Nt, Ns, beta, h). Block bootstrap resamples blocks inside each chain."""
    def __init__(self, key, chains, seed=0):
        self.Nt, self.Ns, self.beta, self.h = key
        self.V = self.Ns ** 3
        self.chains = chains
        self.P = [c["P"] for c in chains]
        self.taus = [tau_int(p) for p in self.P]
        self.tau = float(np.mean(self.taus))
        self.n = int(sum(len(p) for p in self.P))
        self.neff = float(sum(len(p) / (2 * t) for p, t in zip(self.P, self.taus)))
        self.block = max(1, int(np.ceil(4 * max(self.taus))))
        self.rng = np.random.default_rng(seed + int(1e5 * self.beta) + self.Ns * 7 + int(1e7 * self.h))
        self._idx = None

    def boot_indices(self):
        if self._idx is None:
            self._idx = []
            for _ in range(NBOOT):
                per = []
                for p in self.P:
                    nb = len(p) // self.block
                    st = self.rng.integers(0, nb, nb) * self.block
                    per.append((st[:, None] + np.arange(self.block)[None, :]).ravel())
                self._idx.append(per)
        return self._idx

    def allP(self, per=None):
        if per is None:
            return np.concatenate(self.P)
        return np.concatenate([p[i] for p, i in zip(self.P, per)])

    def stat(self, fn):
        v = fn(self.allP())
        b = np.array([fn(self.allP(per)) for per in self.boot_indices()])
        return v, np.nanstd(b, axis=0, ddof=1), b


def obs_basic(pt):
    out = dict(Nt=pt.Nt, Ns=pt.Ns, beta=pt.beta, h=pt.h, nchains=len(pt.P), n=pt.n, tau=pt.tau,
               taus=[float(t) for t in pt.taus], neff=pt.neff, block=pt.block)
    fns = dict(P=lambda x: x.mean(), absP=lambda x: np.abs(x).mean(), P2=lambda x: (x ** 2).mean(),
               chi=lambda x: pt.V * x.var(), chi_abs=lambda x: pt.V * ((x ** 2).mean() - np.abs(x).mean() ** 2),
               B4=lambda x: (x ** 4).mean() / (x ** 2).mean() ** 2)
    boots = {}
    for k, fn in fns.items():
        v, e, b = pt.stat(fn); out[k] = float(v); out[k + "_err"] = float(e); boots[k] = b
    pl = np.concatenate([c["plaq"] for c in pt.chains]); tp = tau_int(pl)
    out["plaq"] = float(pl.mean()); out["plaq_err"] = float(pl.std(ddof=1) * np.sqrt(2 * tp / len(pl)))
    return out, boots


# ------------------------------------------------------------------ V_eff at fixed origin P = 0
def veff_point(pt, symmetrise):
    P = pt.allP()
    cen, c, sig = D.veff_hist(P, symmetrise=symmetrise)
    a, _, nin = curvature_fixed_origin(cen, c, 0.0, width_sigma=0.5, min_counts=1000, min_bins=4, enforce_support=True)
    ab = []
    w = cen[1] - cen[0]; edges = np.concatenate([cen - w / 2, [cen[-1] + w / 2]])
    for per in pt.boot_indices():
        cb, _ = np.histogram(pt.allP(per), edges)
        if symmetrise:
            cb = cb + cb[::-1]
        ab.append(curvature_fixed_origin(cen, cb, 0.0, 0.5, 1000, 4, True)[0])
    ab = np.array(ab, float)
    a_err = float(np.nanstd(ab, ddof=1)) if np.isfinite(ab).sum() > 10 else np.nan
    res = dict(sigma_P=float(sig), a=float(a), a_err=a_err, bin_width=float(w))
    if symmetrise:
        # barrier (pre-registered estimator; blocks resampled within chains via the concatenated series)
        dV, cens = D.barrier_from_counts(cen, c)
        dvb = []
        for per in pt.boot_indices():
            cb, _ = np.histogram(pt.allP(per), edges); cb = cb + cb[::-1]
            d, ce = D.barrier_from_counts(cen, cb)
            dvb.append(np.nan if ce else d)
        dvb = np.array(dvb)
        frac_c = float(np.mean(~np.isfinite(dvb)))
        censored = bool(cens or frac_c > 0.1)
        res.update(dV=float(dV) if not cens else np.nan, dV_err=float(np.nanstd(dvb, ddof=1)) if not censored else np.nan,
                   dV_censored=censored, dV_lower_bound=float(-np.log(1.0 / max(1, c.max()))) if cens else np.nan)
        hb, hbe = h_bi(cen, c, pt.V, edges, pt)
        res.update(h_bi=hb, h_bi_err=hbe)
    res["centers"] = cen.tolist(); res["counts"] = c.tolist()
    return res


def _hbi_from_counts(cen, c, V):
    """max slope of the smoothed V_0 on the inner flank (-P_min, 0) divided by V (pre-registration §4)."""
    dx = cen[1] - cen[0]; sig = np.sqrt(np.sum(cen ** 2 * c) / c.sum())
    ks = max(3.0, 0.1 * sig / dx)
    s = gaussian_filter1d(c.astype(float), ks)
    if np.any(s[np.abs(cen) < 2 * sig] <= 0):
        return np.nan
    V0 = -np.log(np.where(s > 0, s, np.nan))
    neg = np.where(cen < 0)[0]
    if len(neg) < 3:
        return np.nan
    imin = neg[np.nanargmin(V0[neg])]
    i0 = int(np.argmin(np.abs(cen)))
    if imin >= i0 - 1:
        return 0.0                     # minimum at the origin: single well, no bimodal region
    dV = np.gradient(V0, dx)
    return float(np.nanmax(dV[imin:i0 + 1]) / V)


def h_bi(cen, c, V, edges, pt):
    v = _hbi_from_counts(cen, c, V)
    if not np.isfinite(v):
        return np.nan, np.nan
    b = []
    for per in pt.boot_indices():
        cb, _ = np.histogram(pt.allP(per), edges); cb = cb + cb[::-1]
        b.append(_hbi_from_counts(cen, cb, V))
    b = np.array(b, float)
    return v, float(np.nanstd(b, ddof=1)) if np.isfinite(b).sum() > 10 else np.nan


# ------------------------------------------------------------------ validation helpers
def therm_check(pt, h0):
    out = []
    for c in pt.chains:
        x = np.abs(c["P"]) if h0 else c["P"]
        t = tau_int(x); vals = []
        for frac in (0.0, 0.1, 0.25):
            y = x[int(frac * len(x)):]
            vals.append((float(y.mean()), float(y.std(ddof=1) * np.sqrt(2 * t / len(y)))))
        shift = max(abs(v[0] - vals[0][0]) / vals[0][1] for v in vals[1:])
        out.append(dict(file=c["file"], start=c["job"].get("start"), means=vals, max_shift_sigma=float(shift),
                        pass_=bool(shift < 2)))
    return out


def tilt_check(p0, ph):
    """V5: histogram at h vs h = 0 histogram reweighted by exp(h V P). Two-sample chi^2 with tau-inflated variances.
    Implementation detail fixed before data: compared only if the Kish effective size of the reweighted h = 0 sample >= 100."""
    x0 = p0.allP(); xh = ph.allP(); V = p0.V; h = ph.h
    lw = h * V * x0; w = np.exp(lw - lw.max())
    kish = w.sum() ** 2 / np.sum(w ** 2) / (2 * p0.tau)
    if kish < 100:
        return dict(h=h, kish=float(kish), compared=False)
    sig = np.sqrt(np.mean(xh ** 2)); bw = sig / 6
    lo, hi = min(xh.min(), x0.min()), max(xh.max(), x0.max())
    edges = np.arange(lo - bw, hi + 2 * bw, bw)
    n0, _ = np.histogram(x0, edges, weights=w); n02, _ = np.histogram(x0, edges, weights=w ** 2)
    nh, _ = np.histogram(xh, edges)
    p1 = n0 / w.sum(); v1 = n02 / w.sum() ** 2 * 2 * p0.tau
    Nh = len(xh); p2 = nh / Nh; v2 = np.maximum(nh, 1) / Nh ** 2 * 2 * ph.tau
    sel = (Nh * p1 >= 20)
    c2 = float(np.sum((p1[sel] - p2[sel]) ** 2 / (v1[sel] + v2[sel]))); dof = int(sel.sum() - 1)
    pval = float(chi2dist.sf(c2, dof)) if dof > 0 else np.nan
    m_rw = float(np.sum(w * x0) / w.sum()); m_h = float(xh.mean())
    return dict(h=h, kish=float(kish), compared=True, chi2=c2, dof=dof, p=pval, pass_=bool(pval > 0.01),
                mean_reweighted=m_rw, mean_direct=m_h)


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--raw", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--csv-old", default=os.path.join(os.path.dirname(__file__), "..", "..", "results", "polyakov_Nt4.csv"))
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    raw = load(a.raw)
    pts = {k: Point(k, v) for k, v in raw.items()}
    S = dict(points=[], checks=[])
    basics = {}; boots = {}
    for k, pt in sorted(pts.items()):
        o, b = obs_basic(pt); basics[k] = o; boots[k] = b
        if pt.Nt == 4:
            o["veff"] = veff_point(pt, symmetrise=(pt.h == 0.0))
            o["therm"] = therm_check(pt, pt.h == 0.0)
        pt._idx = None   # POST-HOC FIX (2026-12-06): release cached bootstrap indices (~0.5 GB per 4-chain point); the
                         # first run was killed for lack of memory after 95 points. Indices are generated once per point, in
                         # the same order, before release, so no estimator or error changes.
        S["points"].append(o)
        print("point", k, "n", pt.n, "tau %.1f" % pt.tau, "neff %.0f" % pt.neff, flush=True)

    def chk(cid, desc, measured, reference, ok, prespec=True, src="pre-registration 402af72"):
        S["checks"].append(dict(id=cid, check=desc, measured=measured, reference=reference,
                                result=("PASS" if ok else "FAIL") if ok is not None else "n/a",
                                prespecified=prespec, source=src))

    # V3 h = 0 reproduction
    import csv
    old = {}
    if os.path.exists(a.csv_old):
        for r in csv.DictReader(open(a.csv_old)):
            if r["N"] == "2":
                old[(int(r["Ns"]), round(float(r["beta"]), 5))] = r
    zs = []
    for (Nt, Ns, beta, h), o in basics.items():
        if Nt == 4 and h == 0.0 and (Ns, beta) in old:
            r = old[(Ns, beta)]
            for q, qo in (("plaq", "plaq"), ("absP", "absP"), ("B4", "B4")):
                z = (o[q] - float(r[qo])) / np.hypot(o[q + "_err"], float(r[qo + "_err"]))
                zs.append(dict(Ns=Ns, beta=beta, obs=q, new=o[q], new_err=o[q + "_err"], old=float(r[qo]),
                               old_err=float(r[qo + "_err"]), z=float(z)))
    k8 = (8, 8, 2.25, 0.0)
    if k8 in basics:
        o = basics[k8]; z = (o["plaq"] - 0.586199) / np.hypot(o["plaq_err"], 0.000019)
        zs.append(dict(Ns=8, beta=2.25, obs="plaq 8^4 vs Vairinhos-de Forcrand", new=o["plaq"], new_err=o["plaq_err"],
                       old=0.586199, old_err=0.000019, z=float(z)))
    if zs:
        za = np.array([abs(x["z"]) for x in zs])
        chk("V3", "h=0 reproduction vs polyakov_Nt4.csv (plaq, <|P|>, B4) and 8^4 plaquette", f"{len(zs)} comparisons; max |z| = {za.max():.2f}; frac |z|<2 = {np.mean(za < 2):.2f}",
            "each |z|<3 and >=80% with |z|<2", bool(za.max() < 3 and np.mean(za < 2) >= 0.8))
    S["V3"] = zs

    # V4 linear response at beta = 2.20
    v4 = []
    for Ns in (8, 12, 16):
        k0 = (4, Ns, 2.2, 0.0)
        if k0 not in basics:
            continue
        chi0 = Ns ** 3 * basics[k0]["P2"]; chi0e = Ns ** 3 * basics[k0]["P2_err"]
        for h in (0.0025, 0.005):
            kh = (4, Ns, 2.2, h)
            if kh in basics:
                r = basics[kh]["P"] / h; re_ = basics[kh]["P_err"] / h
                z = (r - chi0) / np.hypot(re_, chi0e)
                v4.append(dict(Ns=Ns, h=h, ratio=r, ratio_err=re_, chi0=chi0, chi0_err=chi0e, z=float(z)))
    if v4:
        main4 = [x for x in v4 if x["h"] == 0.0025]
        chk("V4", "linear response beta=2.20: <P>_h/h at h=0.0025 vs chi0 = V<P^2>_0", "; ".join(f"Ns={x['Ns']}: z={x['z']:.2f}" for x in main4),
            "|z|<2 each", bool(all(abs(x["z"]) < 2 for x in main4)))
    S["V4"] = v4

    # V5 tilt identity and a(h) = a(0)
    v5 = []
    for (Nt, Ns, beta, h), pt in pts.items():
        if Nt != 4 or h == 0.0 or (4, Ns, beta, 0.0) not in pts:
            continue
        p0 = pts[(4, Ns, beta, 0.0)]
        r = tilt_check(p0, pt); r.update(Ns=Ns, beta=beta)
        v5.append(r)
    comp = [x for x in v5 if x["compared"]]
    if comp:
        frac = np.mean([x["pass_"] for x in comp])
        chk("V5", "tilt identity p_h ~ p_0 exp(hVP) (two-sample chi^2, Kish ESS>=100)", f"{len(comp)} compared, {np.sum([x['pass_'] for x in comp])} with p>0.01 ({frac:.0%})",
            ">=90% with p>0.01", bool(frac >= 0.9))
    S["V5"] = v5
    # a(h) vs a(0) (part of V5)
    ahz = []
    for (Nt, Ns, beta, h), o in basics.items():
        if Nt == 4 and h > 0 and (4, Ns, beta, 0.0) in basics:
            a0 = basics[(4, Ns, beta, 0.0)]["veff"]; ah = o["veff"]
            if np.isfinite(a0["a"]) and np.isfinite(ah["a"]) and np.isfinite(a0["a_err"]) and np.isfinite(ah["a_err"]):
                ahz.append(dict(Ns=Ns, beta=beta, h=h, a0=a0["a"], a0_err=a0["a_err"], ah=ah["a"], ah_err=ah["a_err"],
                                z=float((ah["a"] - a0["a"]) / np.hypot(ah["a_err"], a0["a_err"]))))
    S["V5_a"] = ahz
    if ahz:
        za = np.array([abs(x["z"]) for x in ahz])
        chk("V5a", "a(h) = a(0) at fixed origin (h-independence of the curvature)", f"{len(ahz)} pairs; frac |z|<2 = {np.mean(za < 2):.2f}; max |z| = {za.max():.2f}",
            "reported with V5 (no separate threshold pre-registered)", None)

    # V6 thermalisation
    th = [t for o in S["points"] if "therm" in o for t in o["therm"]]
    if th:
        npass = sum(t["pass_"] for t in th)
        chk("V6", "thermalisation: dropping 10/25% moves the mean by <2 sigma", f"{npass}/{len(th)} chains pass", "each run; failures flagged",
            bool(npass == len(th)))

    # ---------------- decisions at beta_c
    res = {}
    hs = D.H_GRID[:D.KMAX_FIT + 1]

    def series(Ns, q):
        y = []; e = []; b = []
        for h in hs:
            k = (4, Ns, BC, round(float(h), 8))
            if k not in basics:
                return None
            y.append(basics[k][q]); e.append(basics[k][q + "_err"]); b.append(boots[k][q])
        return np.array(y), np.array(e), np.array(b).T
    s24 = {q: series(24, q) for q in ("P", "chi")}; s16 = {q: series(16, q) for q in ("P", "chi")}
    for q, name, refs in (("P", "D1", (1 / D.D_ISING, 1 / D.D_MF)), ("chi", "D2", (1 / D.D_ISING - 1, 1 / D.D_MF - 1))):
        if s24[q] is None or s16[q] is None:
            continue
        f = D.fit_powerlaw(hs, s24[q][0], s24[q][1], s16[q][0], s16[q][1], boot=s24[q][2])
        res[name] = dict(fit=f, cls=D.classify_slope(f, *refs), note="original rule; FAILED power test, excluded from verdict")
        f2 = D.fit_powerlaw_v2(hs, s24[q][0], s24[q][1], s16[q][0], s16[q][1], boot=s24[q][2])
        res[name + "'"] = dict(fit=f2, cls=D.classify_tol(f2, *refs),
                               note="A1 rule" + ("; FAILED power test, excluded from verdict" if name == "D2" else "; in verdict"))
    # D3 Binder at beta_c
    b4slope16 = None
    if (16, 2.25) in old and (16, 2.3) in old:
        b4slope16 = (float(old[(16, 2.3)]["B4"]) - float(old[(16, 2.25)]["B4"])) / 0.05
    for Ns in (16, 24):
        k = (4, Ns, BC, 0.0)
        if k in basics and b4slope16 is not None:
            st = abs(b4slope16) * (Ns / 16) ** (1 / 0.629971) * 1e-4
            o = basics[k]
            res[f"D3_Ns{Ns}"] = dict(B4=o["B4"], B4_err=o["B4_err"], slope_term=st,
                                     cls=D.classify_b4(o["B4"], o["B4_err"], st))
    # D5
    Nl = [N for N in (8, 12, 16, 24) if (4, N, BC, 0.0) in basics]
    if len(Nl) == 4:
        m2 = [basics[(4, N, BC, 0.0)]["P2"] for N in Nl]; e2 = [basics[(4, N, BC, 0.0)]["P2_err"] for N in Nl]
        bt = np.array([boots[(4, N, BC, 0.0)]["P2"] for N in Nl]).T
        f5 = D.fit_d5(Nl, m2, e2, boot=bt)
        res["D5"] = dict(fit=f5, cls=D.classify_tol(f5, D.D5_ISING, D.D5_MF))
    # D4 h_bi vs Ns
    for beta in (2.28, 2.32):
        rows = []
        for Ns in (8, 12, 16, 24):
            k = (4, Ns, beta, 0.0)
            if k in basics:
                v = basics[k]["veff"]
                if np.isfinite(v.get("h_bi", np.nan)) and v.get("h_bi", 0) > 0 and np.isfinite(v.get("h_bi_err", np.nan)) and not v["dV_censored"]:
                    rows.append((Ns, v["h_bi"], v["h_bi_err"]))
        d4 = dict(points=rows)
        if len(rows) >= 3:
            x = np.log([r[0] for r in rows]); y = np.log([r[1] for r in rows]); w = (np.array([r[1] / r[2] for r in rows])) ** 2
            X = np.vstack([np.ones_like(x), x]).T; cov = np.linalg.inv(X.T @ (X * w[:, None])); c = cov @ (X.T @ (w * y))
            c2 = float(np.sum(w * (y - X @ c) ** 2) / max(1, len(x) - 2))
            q, sq = float(c[1]), float(np.sqrt(cov[1, 1]) * np.sqrt(max(1, c2)))
            cls = "inconsistent with MF" if q < -3 * sq else ("consistent with MF" if abs(q) <= 2 * sq and sq < 0.3 else "unresolved")
            d4.update(q=q, q_err=sq, chi2dof=c2, cls=cls)
        else:
            d4.update(cls="undefined (fewer than 3 volumes with an uncensored barrier)")
        res[f"D4_b{beta}"] = d4
    # C: cusp
    c1 = []; c2l = []
    for (Nt, Ns, beta, h), o in basics.items():
        if Nt != 4 or h != 0.0:
            continue
        v = o["veff"]
        if beta <= 2.25:
            c1.append(dict(Ns=Ns, beta=beta, a=v["a"], a_err=v["a_err"], ok=bool(np.isfinite(v["a"]) and v["a"] > 2 * v["a_err"]),
                           dV=v.get("dV"), dV_err=v.get("dV_err")))
        c2l.append(dict(Ns=Ns, beta=beta, dV=v.get("dV"), dV_err=v.get("dV_err"), censored=v.get("dV_censored"), neff=o["neff"],
                        det=bool((not v.get("dV_censored")) and np.isfinite(v.get("dV_err", np.nan)) and v["dV_err"] > 0 and v["dV"] / v["dV_err"] >= 3),
                        h_bi=v.get("h_bi"), h_bi_err=v.get("h_bi_err")))
    C1 = bool(c1) and all(x["ok"] for x in c1)
    sizes = sorted({x["Ns"] for x in c2l if x["Ns"] >= 12})
    C2a = all(any(x["det"] for x in c2l if x["Ns"] == N and x["beta"] >= 2.32) for N in sizes)          # pre-registered (strict)
    C2a_cens = all(any(x["det"] or x["censored"] for x in c2l if x["Ns"] == N and x["beta"] >= 2.32) for N in sizes)  # sensitivity
    C2b = not any(x["det"] for x in c2l if x["beta"] <= 2.25)
    C3 = bool(comp) and np.mean([x["pass_"] for x in comp]) >= 0.9
    C4 = True; c4rows = []
    for Ns in (8, 12, 16, 24):
        # POST-HOC FIX (2026-12-06): pre-registration §4 defines h_bi only where the h = 0 barrier is uncensored; the committed
        # code used censored points here as well (the smoothing fills the empty central bins). D4 already applied the rule.
        row = sorted([(x["beta"], x["h_bi"]) for x in c2l if x["Ns"] == Ns and x["beta"] > BC and x["h_bi"] is not None
                      and np.isfinite(x["h_bi"]) and not x["censored"]])
        c4rows.append(dict(Ns=Ns, h_bi=row))
        if len(row) >= 2 and any(row[i + 1][1] < row[i][1] for i in range(len(row) - 1)):
            C4 = False
    res["C"] = dict(C1=C1, C2_double_well=C2a, C2_double_well_counting_censored=C2a_cens, C2_none_below=C2b, C3=C3, C4=C4, C1_rows=c1, C2_rows=c2l, C4_rows=c4rows,
                    note="C2_double_well is the pre-registered strict rule; the censored variant is a sensitivity check only")
    res["C"]["verdict"] = "cusp detected" if (C1 and C2a and C2b and C3 and C4) else "see rows"
    votes = []
    for key in ("D1'", "D3_Ns24", "D5"):
        if key in res:
            votes.append(res[key]["cls"])
    for beta in (2.28, 2.32):
        c = res.get(f"D4_b{beta}", {}).get("cls", "")
        votes.append("ising" if c == "inconsistent with MF" else ("mf" if c == "consistent with MF" else "unresolved"))
    ni = votes.count("ising"); nm = votes.count("mf")
    res["verdict_votes"] = votes
    res["verdict"] = "ising" if (ni >= 2 and nm == 0) else ("mf" if (nm >= 2 and ni == 0) else "unresolved")
    S["decisions"] = res
    json.dump(S, open(os.path.join(a.out, "analysis.json"), "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else float(x))
    print(json.dumps({k: (v.get("cls") if isinstance(v, dict) and "cls" in v else None) for k, v in res.items()}, indent=1))
    print("verdict", res["verdict"], votes)
    for c in S["checks"]:
        print(c["id"], c["result"], c["measured"])


if __name__ == "__main__":
    main()
