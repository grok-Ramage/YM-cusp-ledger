"""Second SU(3) audit after Thomas's review t30u (2026-12-04). POST HOC / exploratory. Saved raw data only.
Writes results/review/su3_audit/su3_audit2.md (+ json, plots)."""
import glob, json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .stats import tau_int
RAW = "../results/raw"; OUT = "../results/review/su3_audit"; os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261205)
def load(f):
    d = np.load(f, allow_pickle=True); r = {k: d[k] for k in d.files}; r["job"] = json.loads(str(r["job"])); return r
def bidx(n, b):
    nb = n // b; s = rng.integers(0, nb, nb) * b; return (s[:, None] + np.arange(b)[None]).ravel()
ft = {}
for f in sorted(glob.glob(f"{RAW}/su3_ft_Nt4_*.npz")):
    r = load(f); ft[(r["job"]["dims"][1], r["job"]["beta"])] = r
Nss = sorted({k[0] for k in ft}); betas = sorted({k[1] for k in ft})
md = ["# SU(3) audit, part 2 (post hoc, after Thomas's review t30u, 2026-12-04)", "",
      "Everything here was chosen after the data had been seen; it is exploratory and does not enter the validation pass rate. Saved raw data only; no new simulations.", ""]
J = {}
# ------------------------------------------------ 1. Jacobian-corrected radial profile
md += ["## 1. Jacobian-corrected radial profile V(r) = −log[p(r)/r]", "",
       "r = |P| (invariant under the Z3 rotation and the Z3×C symmetrisation, so the 2D symmetrised density and the rotated |P| give the same radial profile). Bins dr = s/k with s = std|P| and k = 3, 4, 6. Two tests, block bootstrap (blocks ≥ 4 τ_int(|P|), 200 resamples):",
       "* **Landau fit:** weighted fit V(r) = c + a2 r² + a4 r⁴ + a6 r⁶ to bins with ≥ 5 counts; 'dip' = the fitted V has a local maximum at r > 0 followed by a lower-or-equal local minimum (barrier = V(r_max) − V(r_min2)). Reported: fraction of resamples with such a barrier, and the barrier (median and 16–84% range over resamples, 0 if none).",
       "* **Direct bins:** largest rise ΔV = max over bins i<j of [V(r_j) − V(r_i)] that is followed by a fall ≥ 2 σ_bin later — i.e. a significant local maximum; reported as the fraction of resamples where it occurs.",
       "A peak of p(|P|) near 0.03 that disappears after dividing by r is the 2D measure, not a phase: for a disordered 2D Gaussian V(r) rises monotonically from r = 0.", "",
       "| beta | Ns | ergodic (dwell rule) | k | Landau dip fraction | barrier median [16–84%] | direct local-max fraction |", "|---|---|---|---|---|---|---|"]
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
cases = [(10, 5.68), (6, 5.68), (8, 5.68), (6, 5.70), (8, 5.70), (10, 5.70)]
erg_dwell = {}  # filled below; compute flips first
def sector_hist(P, thr=0.05):
    k = np.mod(np.rint(np.angle(P) / (2 * np.pi / 3)), 3).astype(int); cur = None; h = np.empty(len(P), int)
    for i, (kk, a) in enumerate(zip(k, np.abs(P))):
        if a > thr: cur = kk
        h[i] = -1 if cur is None else cur
    return k, h
def flips_dwell(h, dwell):
    segs = []; s = 0
    for i in range(1, len(h) + 1):
        if i == len(h) or h[i] != h[s]: segs.append((h[s], i - s)); s = i
    kept = [sec for sec, L in segs if L >= dwell and sec >= 0]; n = 0
    for a_, b_ in zip(kept, kept[1:]):
        if a_ != b_: n += 1
    return n
FL = {}
for key, r in ft.items():
    P = r["poly"]; k, h = sector_hist(P); a = np.abs(P); t = tau_int(a); m = a > 0.05
    raw = sum(1 for i in range(1, len(h)) if h[i] != h[i - 1] and h[i - 1] >= 0)
    d1 = flips_dwell(h, int(np.ceil(t))); d2 = flips_dwell(h, int(np.ceil(2 * t)))
    pops = [float(np.mean(k[m] == s)) if m.any() else float("nan") for s in range(3)]
    conf = np.mean(~m) > 0.8
    ok = None if conf else bool(d1 >= 5 and min(pops) >= 0.10)
    FL[key] = dict(raw=raw, d1=d1, d2=d2, tau=float(t), pops=pops, conf=bool(conf), ok=ok)
for (Ns, b) in cases:
    a = np.abs(ft[(Ns, b)]["poly"]); s = a.std(); bk = max(1, int(np.ceil(4 * tau_int(a)))); rmax = np.quantile(a, 0.995)
    for k in (3, 4, 6):
        dr = s / k; r, c = profile(a, dr, rmax); B = []; D = []
        for _ in range(200):
            i = bidx(len(a), bk); rr, cc = profile(a[i], dr, rmax); B.append(landau(rr, cc)); D.append(direct(rr, cc))
        B = np.array(B); fr = np.mean(B > 0); q = np.percentile(B, [16, 50, 84])
        okl = {None: "n/a", True: "Y", False: "N"}[FL[(Ns, b)]["ok"]]
        md.append(f"| {b:.2f} | {Ns} | {okl} | {k} | {100*fr:.0f}% | {q[1]:.3f} [{q[0]:.3f}–{q[2]:.3f}] | {100*np.mean(D):.0f}% |")
        J[f"profile_{Ns}_{b}_{k}"] = dict(landau_frac=fr, barrier_q=q.tolist(), direct_frac=float(np.mean(D)), central=landau(r, c))
fig, axs = plt.subplots(1, 2, figsize=(12, 4))
for ax, b in zip(axs, (5.68, 5.70)):
    for Ns in Nss:
        a = np.abs(ft[(Ns, b)]["poly"]); dr = a.std() / 4; r, c = profile(a, dr, np.quantile(a, 0.995)); m = c > 0
        V = -np.log(c[m] / r[m] / len(a)); ax.errorbar(r[m], V - V.min(), 1 / np.sqrt(c[m]), marker="o", ms=3, capsize=2, label=f"Ns={Ns}")
    ax.set_title(f"beta={b}: V(r) = -log[p(r)/r] (Jacobian-corrected), bins std/4"); ax.set_xlabel("r = |P|"); ax.legend()
fig.tight_layout(); fig.savefig(f"{OUT}/radial_profile_jacobian_568_570.png", dpi=110); fig.savefig(f"{OUT}/radial_profile_jacobian_568_570.svg"); plt.close(fig)
md += ["", "Plot: `results/review/su3_audit/radial_profile_jacobian_568_570.png`.", ""]
# ------------------------------------------------ 2. flips
md += ["## 2. Sector flips: raw vs dwell-filtered (classification is POST HOC / exploratory)", "",
       "Hysteresis sector history as in part 1 (threshold |P| > 0.05). Dwell filter: a sector segment counts only if it lasts ≥ ceil(τ_int(|P|)) measurements (or ≥ ceil(2τ_int)); consecutive surviving segments in the same sector are merged, so A→B→A blips shorter than the dwell are not flips. **Ergodic (post hoc):** ≥ 5 dwell-filtered flips (τ dwell) **and** every sector population ≥ 0.10. All three ingredients (≥5 flips, the 10% clause, the dwell rule) were chosen after seeing the data. Confined runs (> 80% of samples at |P| < 0.05) are n/a.", "",
       "| beta | Ns | tau_int | raw flips | dwell ≥ τ | dwell ≥ 2τ | populations | ergodic |", "|---|---|---|---|---|---|---|---|"]
for b in betas:
    for Ns in Nss:
        f = FL[(Ns, b)]; md.append(f"| {b:.2f} | {Ns} | {f['tau']:.1f} | {f['raw']} | {f['d1']} | {f['d2']} | " + " / ".join(f"{p:.2f}" for p in f["pops"]) + f" | {'n/a (confined)' if f['ok'] is None else ('Y' if f['ok'] else '**N**')} |")
md.append("")
# ------------------------------------------------ 3. chi
md += ["## 3. chi_max: restated", "",
       "Near the peak (5.65–5.72) the non-ergodic runs are: " + ", ".join(f"Ns={Ns} β={b}" for b in (5.65, 5.68, 5.70, 5.72) for Ns in Nss if FL[(Ns, b)]["ok"] is False) + ". A stuck run samples only intra-sector fluctuations, so its χ is biased low, and **reweighting from a run that does not visit the other states is not valid**. The part-1 reweighted value at Ns = 10 also rests on a Kish effective sample of 42.",
       "**Result: the χ_max volume exponent is inconclusive (non-ergodic points, pre-asymptotic volumes).** The earlier statement that Ns³ is disfavoured is withdrawn: χ_max ∝ V holds only for L ≫ ξ, and at Nt = 4 the transition is weak, so Ns = 6–10 is probably pre-asymptotic.", ""]
pts = []
for Ns in Nss:
    g = {b: Ns ** 3 * np.var(np.abs(ft[(Ns, b)]["poly"])) for b in (5.65, 5.68, 5.70, 5.72) if FL[(Ns, b)]["ok"]}
    if g:
        bb = max(g, key=g.get); a = np.abs(ft[(Ns, bb)]["poly"]); bk = max(1, int(np.ceil(4 * tau_int(a))))
        e = np.std([Ns ** 3 * np.var(a[bidx(len(a), bk)]) for _ in range(200)]); pts.append((Ns, g[bb], e, bb))
md.append("Optional refit, ergodic runs only, no reweighting (largest grid χ per Ns among ergodic runs in 5.65–5.72): " + ", ".join(f"Ns={n}: {v:.3f}({e:.3f}) at β={b}" for n, v, e, b in pts) + ".")
if len(pts) >= 2:
    x = np.log([p[0] for p in pts]); y = np.log([p[1] for p in pts]); w = 1 / (np.array([p[2] / p[1] for p in pts])) ** 2
    A = np.vstack([np.ones_like(x), x]).T; C = np.linalg.inv(A.T @ (w[:, None] * A)); p = C @ A.T @ (w * y)
    md.append(f"Slope g = {p[1]:.2f} ± {np.sqrt(C[1,1]):.2f} from {len(pts)} points. Caveats: the grid (0.02–0.03) can miss the true peak, which narrows like 1/V, so these are lower bounds on χ_max; with 3 points and pre-asymptotic volumes this does not discriminate between orders either.")
    J["chi_ergodic_fit"] = [float(p[1]), float(np.sqrt(C[1, 1]))]
md.append("")
# ------------------------------------------------ 4. B4
md += ["## 4. B4 provenance and convention", "",
       "Single convention throughout: **B4 = ⟨|P|⁴⟩/⟨|P|²⟩²**. For an isotropic 2D Gaussian |P|² is exponential, so ⟨|P|⁴⟩ = 2⟨|P|²⟩² and B4 = 2 exactly"]
z = rng.normal(size=(2, 2_000_000)); r2 = (z ** 2).sum(0); md[-1] += f" (Monte-Carlo check with 2×10⁶ draws: {np.mean(r2**2)/np.mean(r2)**2:.4f})."
md += ["B4 → 1 for a sharp ordered ring, and B4 > 2 for a mixture of a centre peak and a ring. The first-order signature is therefore a **maximum above 2** near β_c (equivalent to a minimum of U = 1 − B4/2 style cumulants). The part-1 wording 'minimum not resolved' referred to the ordered-side limit and is withdrawn.",
       "**All B4 values are raw (unreweighted), each at its run's own β.** The 3.45(60) is Ns = 10 at β = 5.65 (raw, not reweighted).", "",
       "| Ns | " + " | ".join(f"β={b}" for b in (5.60, 5.65, 5.68, 5.70, 5.72)) + " | max on grid |", "|---|" + "---|" * 6]
for Ns in Nss:
    row = []; best = (0, None, 0)
    for b in (5.60, 5.65, 5.68, 5.70, 5.72):
        a = np.abs(ft[(Ns, b)]["poly"]); bk = max(1, int(np.ceil(4 * tau_int(a)))); f = lambda x: np.mean(x ** 4) / np.mean(x ** 2) ** 2
        v = f(a); e = np.std([f(a[bidx(len(a), bk)]) for _ in range(200)]); row.append(f"{v:.2f}({e:.2f}){'' if FL[(Ns,b)]['ok'] is not False else ' n-e'}")
        if v > best[0]: best = (v, b, e)
    md.append(f"| {Ns} | " + " | ".join(row) + f" | {best[0]:.2f}({best[2]:.2f}) at {best[1]:.2f}, {(best[0]-2)/best[2]:.1f}σ above 2 |")
md += ["", "'n-e' = non-ergodic run (post hoc dwell rule). The Ns = 10, β = 5.65 value comes from a run that is 80% inside |P| < 0.05 with a long tail; its large error reflects that tail.", ""]
# ------------------------------------------------ 5. plaquette orientations
md += ["## 5. β = 6.0 (and 5.7) zero-temperature plaquette by orientation; directional Polyakov loops", "",
       "**What was stored:** per configuration the code saved the total plaquette, the average over the 3 planes containing direction 0 (`plaq_t`) and the average over the 3 planes not containing it (`plaq_s`), plus the Polyakov loop along direction 0 only. **The six individual plane averages and the Polyakov loops along directions 1–3 were not stored**, so they cannot be reported from saved data. The t/s split is the available test of directional ordering.", "",
       "| run | plaq (all 6) | planes with dir 0 (3) | planes without dir 0 (3) | t − s | ⟨abs P_0⟩ |", "|---|---|---|---|---|---|"]
for f in sorted(glob.glob(f"{RAW}/su3_zt_L*_b5.700_*.npz") + glob.glob(f"{RAW}/su3_zt_L*_b6.000_*.npz")):
    r = load(f); n = len(r["plaq"])
    def me(x):
        t = tau_int(x); return x.mean(), x.std(ddof=1) * np.sqrt(2 * t / len(x))
    pa, pe = me(r["plaq"]); ta, te = me(r["plaq_t"]); sa, se = me(r["plaq_s"]); da, de = me(r["plaq_t"] - r["plaq_s"])
    md.append(f"| {r['job']['name']} | {pa:.6f}({pe*1e6:.0f}) | {ta:.6f}({te*1e6:.0f}) | {sa:.6f}({se*1e6:.0f}) | {da*1e6:+.0f}({de*1e6:.0f})×10⁻⁶ | {np.abs(r['poly']).mean():.4f} |")
md += ["", "(errors τ_int-corrected, in units of the last digits.)", ""]
open(f"{OUT}/su3_audit2.md", "w").write("\n".join(md) + "\n")
json.dump(dict(J=J, flips={f"{k[0]}_{k[1]}": v for k, v in FL.items()}), open(f"{OUT}/su3_audit2.json", "w"), indent=1, default=float)
print("done")
