"""SU(3) audit part 3 after Thomas's review t30u/t31u (2026-12-04). POST HOC. Saved data only.
(a) power test of the Jacobian-corrected dip pipeline on synthetic autocorrelated data;
(b) hysteresis behaviour near the origin. Writes results/review/su3_audit/su3_audit3.{md,json}."""
import glob, json, os
import numpy as np
from .stats import tau_int
RAW = "../results/raw"; OUT = "../results/review/su3_audit"
rng = np.random.default_rng(20261206)
def load(f):
    d = np.load(f, allow_pickle=True); r = {k: d[k] for k in d.files}; r["job"] = json.loads(str(r["job"])); return r
ft = {}
for f in sorted(glob.glob(f"{RAW}/su3_ft_Nt4_*.npz")):
    r = load(f); ft[(r["job"]["dims"][1], r["job"]["beta"])] = r
# ---- dip pipeline: function bodies copied verbatim from su3_audit2.py (profile, landau, direct, bidx)
def bidx(n, b):
    nb = n // b; s = rng.integers(0, nb, nb) * b; return (s[:, None] + np.arange(b)[None]).ravel()
def profile(a, dr, rmax):
    nb = int(np.ceil(rmax / dr)); c, e = np.histogram(a, bins=nb, range=(0, nb * dr)); r = 0.5 * (e[1:] + e[:-1]); return r, c
def landau(r, c):
    m = c >= 5
    if m.sum() < 5: return 0.0
    V = -np.log(c[m] / r[m]); w = np.sqrt(c[m]); x = r[m] ** 2
    A = np.vstack([np.ones_like(x), x, x ** 2, x ** 3]).T; p = np.linalg.lstsq(A * w[:, None], V * w, rcond=None)[0]
    rr = np.linspace(r[m][0], r[m][-1], 400); Vf = p[0] + p[1] * rr ** 2 + p[2] * rr ** 4 + p[3] * rr ** 6
    d = np.diff(Vf); imax = [i for i in range(1, len(d)) if d[i - 1] > 0 and d[i] <= 0]
    if not imax: return 0.0
    i = imax[0]; j = i + np.argmin(Vf[i:]); return float(Vf[i] - Vf[j]) if j > i else 0.0
def direct(r, c):
    m = c >= 5
    if m.sum() < 4: return False
    V = -np.log(c[m] / r[m]); s = 1 / np.sqrt(c[m])
    for i in range(1, len(V) - 1):
        if V[i] - V[i + 1:].min() > 2 * np.hypot(s[i], s[i + 1:][np.argmin(V[i + 1:])]) and V[i] > V[:i].min(): return True
    return False
def pipeline(a, k=4, nboot=100):
    t = tau_int(a); bk = max(1, int(np.ceil(4 * t))); s = a.std(); dr = s / k; rmax = np.quantile(a, 0.995); B = []; D = []
    for _ in range(nboot):
        i = bidx(len(a), bk); rr, cc = profile(a[i], dr, rmax); B.append(landau(rr, cc) > 0); D.append(direct(rr, cc))
    return np.mean(B), np.mean(D), t
# ---- synthetic model: g(r) = exp(-r^2/2s^2) + exp(-(r-r0)^2/2s^2) (disordered peak at 0 + ordered ring at r0, equal depth);
# 2D density p(r) ∝ r g(r); barrier B = -log(g_min/g(r0)) between the two maxima of g, set by s/r0. B = 0: s = r0/2 (merged, flat top).
def g(r, r0, s): return np.exp(-r ** 2 / (2 * s * s)) + np.exp(-(r - r0) ** 2 / (2 * s * s))
def barrier(r0, s):
    rr = np.linspace(0, r0, 2001); v = g(rr, r0, s); return -np.log(v[200:1800].min() / max(v[0], v[-1]))
def s_for(r0, B):
    if B == 0: return r0 / 2
    lo, hi = 0.05 * r0, 0.5 * r0
    for _ in range(60):
        m = 0.5 * (lo + hi); (lo, hi) = (m, hi) if barrier(r0, m) > B else (lo, m)
    return 0.5 * (lo + hi)
def chains(r0, s, step, nch, nmeas, thin):
    x = np.abs(rng.normal(r0 / 2, s, nch)); out = np.empty((nch, nmeas)); lp = lambda y: np.log(np.maximum(y, 1e-300)) + np.log(g(y, r0, s))
    for _ in range(2000): x = mh(x, step, lp)
    for m in range(nmeas):
        for _ in range(thin): x = mh(x, step, lp)
        out[:, m] = x
    return out
def mh(x, step, lp):
    y = np.abs(x + rng.normal(0, step, len(x))); acc = np.log(rng.random(len(x))) < lp(y) - lp(x); return np.where(acc, y, x)
md = ["# SU(3) audit, part 3 (post hoc, after Thomas's review t31u, 2026-12-04)", "", "Exploratory; saved data only; no new production simulations.", ""]
J = {}
# ---- calibrate per Ns: r0 = mean |P| of the run at beta=5.72 (ordered side), tau target = tau_int(|P|) of the ergodic near-beta_c run
cal = {6: (5.70,), 8: (5.68,), 10: (5.68,)}
md += ["## 1. Power test of the dip pipeline", "",
       "Synthetic radial model: g(r) = exp(−r²/2s²) + exp(−(r−r0)²/2s²), a disordered peak at 0 plus an ordered ring at r0 with equal depth; 2D density p(r) ∝ r·g(r) (the Z3 angular structure does not enter, because the pipeline uses |P| only). The injected barrier in V(r) = −log[p(r)/r] = −log g(r) is set through s/r0; barrier 0 is the merged, flat-topped case s = r0/2.",
       "r0 = mean |P| of the β = 5.72 run at the same Ns (ordered side). Samples: N = 1000 'measurements' from a Metropolis chain on r, thinned so that τ_int(r) matches the real run (Ns = 6: β = 5.70; Ns = 8, 10: β = 5.68). Pipeline: exactly the part-2 code (bins std/4, Landau fit c + a2 r² + a4 r⁴ + a6 r⁶ and direct bins, block bootstrap with blocks ceil(4τ_int) ≥ 2τ_int, 100 resamples per synthetic run here). 40 synthetic runs per cell.",
       "**Detection** = the Landau second minimum appears in ≥ 95% of bootstrap resamples (strict) or ≥ 50% (lenient); direct-bin detection = local maximum in ≥ 95% of resamples. The barrier-0 row is the false-positive rate.", "",
       "| Ns | r0 | τ_int target / achieved | injected barrier | s/r0 | Landau ≥95% | Landau ≥50% | direct ≥95% |", "|---|---|---|---|---|---|---|---|"]
NTR = 40
for Ns, (bref,) in cal.items():
    r0 = float(np.abs(ft[(Ns, 5.72)]["poly"]).mean()); tgt = tau_int(np.abs(ft[(Ns, bref)]["poly"]))
    # tune: fixed step = 0.3 s, choose thinning to match tau (tuned at barrier 0.3)
    s3 = s_for(r0, 0.3); step = 0.3 * s3; best = None
    for thin in (1, 2, 3, 5, 8, 12, 18, 27, 40):
        ch = chains(r0, s3, step, 8, 2000, thin); tt = np.mean([tau_int(c) for c in ch])
        if best is None or abs(tt - tgt) < abs(best[1] - tgt): best = (thin, tt)
    thin = best[0]
    for B in (0.0, 0.1, 0.2, 0.3, 0.5):
        s = s_for(r0, B); ch = chains(r0, s, 0.3 * s, NTR, 1000, thin); res = [pipeline(c) for c in ch]
        L = np.array([x[0] for x in res]); D = np.array([x[1] for x in res]); ta = np.mean([x[2] for x in res])
        md.append(f"| {Ns} | {r0:.3f} | {tgt:.1f} / {ta:.1f} | {B:.1f} | {s/r0:.3f} | {100*np.mean(L>=0.95):.0f}% | {100*np.mean(L>=0.5):.0f}% | {100*np.mean(D>=0.95):.0f}% |")
        J[f"{Ns}_{B}"] = dict(r0=r0, tau_target=tgt, tau=ta, s_over_r0=s / r0, landau95=float(np.mean(L >= 0.95)), landau50=float(np.mean(L >= 0.5)), direct95=float(np.mean(D >= 0.95)))
md.append("")
# ---- hysteresis near origin
md += ["## 2. Sector assignment near the origin (threshold |P| > 0.05)", "",
       "For every raw hysteresis flip we check the measurement just before the flip is registered: if it had |P| < 0.05 (sector undefined there, so the previous sector was carried), the flip went **through the origin region**; otherwise it was a direct jump **around the ring** between consecutive measurements. For dwell-filtered flips (dwell ≥ τ_int) we check whether |P| fell below 0.05 anywhere between the last measurement of the old segment and the first of the new one.", "",
       "| beta | Ns | time at abs P < 0.05 | raw flips: via origin / around ring | dwell flips: via origin / around ring |", "|---|---|---|---|---|"]
def seg_flips(h, a, dwell):
    segs = []; s = 0
    for i in range(1, len(h) + 1):
        if i == len(h) or h[i] != h[s]: segs.append((h[s], s, i - 1)); s = i
    kept = [x for x in segs if (x[2] - x[1] + 1) >= dwell and x[0] >= 0]; vo = ar = 0
    for (s1, a1, b1), (s2, a2, b2) in zip(kept, kept[1:]):
        if s1 != s2:
            if a[b1:a2 + 1].min() < 0.05: vo += 1
            else: ar += 1
    return vo, ar
H = {}
for b in sorted({k[1] for k in ft}):
    for Ns in sorted({k[0] for k in ft}):
        P = ft[(Ns, b)]["poly"]; a = np.abs(P); k = np.mod(np.rint(np.angle(P) / (2 * np.pi / 3)), 3).astype(int)
        cur = None; h = np.empty(len(P), int); vo = ar = 0
        for i in range(len(P)):
            if a[i] > 0.05:
                if cur is not None and k[i] != cur:
                    if a[i - 1] < 0.05: vo += 1
                    else: ar += 1
                cur = k[i]
            h[i] = -1 if cur is None else cur
        dv, da = seg_flips(h, a, int(np.ceil(tau_int(a))))
        H[f"{Ns}_{b}"] = dict(near=float(np.mean(a < 0.05)), raw_origin=vo, raw_ring=ar, dwell_origin=dv, dwell_ring=da)
        md.append(f"| {b:.2f} | {Ns} | {np.mean(a<0.05):.2f} | {vo} / {ar} | {dv} / {da} |")
md += ["", "In the confined runs (β ≤ 5.68) most of the time is spent at |P| < 0.05 and most flips pass through the origin region: there the sector label is phase noise of a disordered cloud, not tunnelling between ordered states. Above β_c the only ergodic runs are Ns = 6 at 5.70, 5.75 (borderline) and 5.80, so the dip test has informative data at a single small volume.", ""]
open(f"{OUT}/su3_audit3.md", "w").write("\n".join(md) + "\n")
json.dump(dict(power=J, hysteresis=H), open(f"{OUT}/su3_audit3.json", "w"), indent=1, default=float)
print("done")
