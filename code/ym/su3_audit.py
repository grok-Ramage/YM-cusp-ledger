"""SU(3) audit after Thomas's review t29u (2026-12-04). POST HOC / exploratory throughout.
Uses existing raw data only. Writes results/review/su3_audit/*."""
import glob, json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .stats import tau_int

RAW = "../results/raw"; OUT = "../results/review/su3_audit"; os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261204)
NB = 200

def load(f):
    d = np.load(f, allow_pickle=True); r = {k: d[k] for k in d.files}; r["job"] = json.loads(str(r["job"])); return r

def blk_boot(fn, n, b, nboot=NB):
    nbk = n // b; vals = []
    for _ in range(nboot):
        s = rng.integers(0, nbk, nbk) * b
        idx = (s[:, None] + np.arange(b)[None]).ravel(); vals.append(fn(idx))
    return np.array(vals)

def blocking_err(x, b):
    nb = len(x) // b; m = x[:nb * b].reshape(nb, b).mean(1); return m.std(ddof=1) / np.sqrt(nb)

def savefig(fig, name):
    fig.savefig(f"{OUT}/{name}.png", dpi=110); fig.savefig(f"{OUT}/{name}.svg"); plt.close(fig)

md = ["# SU(3) audit (post hoc, after Thomas's review t29u, 2026-12-04)", "",
      "Everything in this file was chosen **after** the SU(3) data had been seen. It is exploratory and does not enter the validation pass rate.", ""]

# ---------------------------------------------------------------- 1. plaquette audit
md += ["## 1. Plaquette audit (zero temperature)", "",
       "Normalisation (code read, `lattice.py`): `plaquette_field` = (1/N) Re Tr U_p at every site; `plaquette()` averages it over all sites and divides the sum over the 6 planes mu<nu by 6. That is the standard <(1/3) Re Tr U_p>, the same quantity as Boyd96's P0 column (REFERENCES.md line 91). Thermalisation sweeps are stored separately (`therm_plaq`) and never enter `plaq`.", "",
       "| run | N meas | mean (all) | drop 10% | drop 25% | drop 50% | tau_int (meas) | naive err | tau-corrected err | blocked bootstrap err (b=4tau) | blocking err b=1,4,16,64 | <abs P_t> |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
zt = {}
for f in sorted(glob.glob(f"{RAW}/su3_zt_L*_b5.700_*.npz") + glob.glob(f"{RAW}/su3_zt_L*_b6.000_*.npz")):
    r = load(f); x = r["plaq"]; n = len(x); t = tau_int(x)
    b = max(1, int(np.ceil(4 * t))); bb = blk_boot(lambda i: x[i].mean(), n, b).std()
    cuts = [x[int(c * n):].mean() for c in (0, .1, .25, .5)]
    zt[r["job"]["name"]] = dict(L=r["job"]["dims"][0], beta=r["job"]["beta"], start=r["job"]["start"], mean=x.mean(), err=bb, tau=t, cuts=cuts, x=x, th=r["therm_plaq"], absP=np.abs(r["poly"]).mean())
    md.append(f"| {r['job']['name']} | {n} | {cuts[0]:.6f} | {cuts[1]:.6f} | {cuts[2]:.6f} | {cuts[3]:.6f} | {t:.2f} | {x.std(ddof=1)/np.sqrt(n):.6f} | {x.std(ddof=1)*np.sqrt(2*t/n):.6f} | {bb:.6f} | " + ", ".join(f"{blocking_err(x,bk):.6f}" for bk in (1, 4, 16, 64)) + f" | {np.abs(r['poly']).mean():.4f} |")
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
for k, v in zt.items():
    a = ax[0] if v["beta"] == 5.7 else ax[1]
    h = np.concatenate([v["th"], v["x"]]); a.plot(np.arange(len(h)), h, lw=0.6, label=k)
for a, b, ref in ((ax[0], 5.7, 0.549214), (ax[1], 6.0, 0.5936846)):
    a.axhline(ref, color="k", ls="--", lw=1, label="Boyd96 large volume"); a.set_title(f"SU(3) plaquette history, beta={b} (thermalisation + measurements)")
    a.set_xlabel("record index (therm sweeps, then every 2nd sweep)"); a.set_ylim(ref - 0.006, ref + 0.012); a.legend(fontsize=7)
savefig(fig, "plaquette_history_zt")
md += ["", "Plot: `results/review/su3_audit/plaquette_history_zt.png`.", ""]

# ---------------------------------------------------------------- finite T data
ft = {}
for f in sorted(glob.glob(f"{RAW}/su3_ft_Nt4_*.npz")):
    r = load(f); ft[(r["job"]["dims"][1], r["job"]["beta"])] = r
Nss = sorted({k[0] for k in ft}); betas = sorted({k[1] for k in ft})

# ---------------------------------------------------------------- 2. sector flips
THR = 0.05
ERG = {None: 'n/a', True: 'Y', False: 'N'}
def sectors(P, thr):
    k = np.mod(np.rint(np.angle(P) / (2 * np.pi / 3)), 3).astype(int)
    cur = None; flips = 0; hist = np.empty(len(P), int)
    for i, (kk, a) in enumerate(zip(k, np.abs(P))):
        if a > thr:
            if cur is not None and kk != cur: flips += 1
            cur = kk
        hist[i] = -1 if cur is None else cur
    return k, flips, hist
md += ["## 2. Z3 ergodicity per finite-T run (Nt=4)", "",
       f"Sector = arg P rounded to the nearest of 0, 2pi/3, 4pi/3. Hysteresis: the current sector changes only when |P| > {THR} in a new sector; a change counts as one flip. 'near origin' = fraction with |P| < {THR}. Populations use all configurations with |P| > {THR}. N_eff = N/(2 tau_int(|P|)). Variant with threshold 0.03 in the last flip column. Runs with < 5 flips, **or** with any sector population below 0.10 (rule tightened by me after seeing that 6 noise flips can coexist with populations 0.99/0.00/0.01), are flagged non-ergodic (N); runs with > 80% of configurations inside |P| < 0.05 are confined, where sector flips are meaningless (n/a). Non-ergodic runs: their lobe weights and 2D curvature are unreliable and they must not be used for barrier estimates.", "",
       "| beta | Ns | flips (thr 0.05) | flips (thr 0.03) | pop sector 0 / 1 / 2 | near origin | tau_int(abs P) | N_eff | ergodic |", "|---|---|---|---|---|---|---|---|---|"]
erg = {}
for b in betas:
    for Ns in Nss:
        if (Ns, b) not in ft: continue
        P = ft[(Ns, b)]["poly"]; k, fl, hist = sectors(P, THR); _, fl3, _ = sectors(P, 0.03)
        a = np.abs(P); m = a > THR; pops = [np.mean(k[m] == s) if m.any() else np.nan for s in range(3)]
        t = tau_int(a); neff = len(P) / (2 * t); conf = np.mean(~m) > 0.8
        e = bool(fl >= 5 and min(pops) >= 0.10) if not conf else None; erg[(Ns, b)] = dict(flips=fl, flips3=fl3, pops=pops, near=np.mean(~m), tau=t, neff=neff, ok=e)
        md.append(f"| {b:.2f} | {Ns} | {fl} | {fl3} | {pops[0]:.2f} / {pops[1]:.2f} / {pops[2]:.2f} | {np.mean(~m):.2f} | {t:.1f} | {neff:.0f} | {'n/a (confined)' if e is None else ('Y' if e else '**N**')} |")
md += ["", "Note: in the confined phase (low beta) the cloud is centred on 0, so 'flips' there are just noise around the origin, not tunnelling between ordered states; the count is only an ergodicity diagnostic for runs where lobes exist.", ""]
fig, axs = plt.subplots(len(Nss), 1, figsize=(12, 2.6 * len(Nss)), sharex=True)
for ax, Ns in zip(axs, Nss):
    for j, b in enumerate([5.68, 5.70, 5.72, 5.75]):
        if (Ns, b) not in ft: continue
        P = ft[(Ns, b)]["poly"]; _, fl, hist = sectors(P, THR)
        ax.plot(np.angle(P * np.exp(0j)) , ".", ms=1.2, label=f"beta={b} ({fl} flips)", alpha=0.7) if False else ax.step(np.arange(len(hist)), hist + 0.08 * j, lw=0.8, label=f"beta={b}: {fl} flips")
    ax.set_yticks([-1, 0, 1, 2]); ax.set_yticklabels(["none yet", "0", "2pi/3", "4pi/3"]); ax.set_title(f"Z3 sector history (hysteresis thr {THR}), Ns={Ns}, Nt=4"); ax.legend(fontsize=7, loc="upper right")
axs[-1].set_xlabel("measurement (every 2nd sweep)"); fig.tight_layout(); savefig(fig, "sector_flip_histories")

# ---------------------------------------------------------------- 3. rotated analysis
def rotate(P):
    k = np.rint(np.angle(P) / (2 * np.pi / 3)); return P * np.exp(-1j * 2 * np.pi / 3 * k)
def peaks_dip(s, lo, hi, nbins=40):
    c, e = np.histogram(s, bins=nbins, range=(lo, hi)); x = 0.5 * (e[1:] + e[:-1])
    ker = np.exp(-0.5 * (np.arange(-4, 5) / 1.5) ** 2); ker /= ker.sum()
    sm = np.convolve(np.pad(c.astype(float), 4), ker, "valid")
    mx = [i for i in range(1, nbins - 1) if sm[i] > sm[i - 1] and sm[i] >= sm[i + 1] and sm[i] > 0.05 * sm.max()]
    if len(mx) < 2: return 0.0, x, c, sm, None
    # two highest maxima
    mx = sorted(sorted(mx, key=lambda i: -sm[i])[:2]); i1, i2 = mx
    imin = i1 + np.argmin(sm[i1:i2 + 1]); low = min(sm[i1], sm[i2])
    if sm[imin] <= 0: return np.inf, x, c, sm, (i1, imin, i2)
    return -np.log(sm[imin] / low), x, c, sm, (i1, imin, i2)
md += ["## 3. Z3-rotated analysis", "",
       "Each configuration's P is multiplied by the Z3 phase that brings arg P into (-pi/3, pi/3). |P| is unchanged by this; the rotated Re P is the order parameter in the real sector, and the sector populations are reported separately in section 2.",
       "Dip depth = -log(p_min / p_lower), where p_lower is the smaller of the two highest maxima of the smoothed histogram (40 bins over [0, q99.9], Gaussian smoothing 1.5 bins) and p_min the smallest value between them. 0 means unimodal. Errors: block bootstrap (blocks >= 4 tau_int, 200 resamples); 'bimodal %' is the fraction of resamples with two maxima. A dip is censored if the raw count in the minimum bin is 0.", "",
       "| beta | Ns | dip |P| | err | bimodal % | dip rotated Re P | err | bimodal % | censored | ergodic |", "|---|---|---|---|---|---|---|---|---|---|"]
dips = {}
for b in betas:
    for Ns in Nss:
        if (Ns, b) not in ft or not (5.6 <= b <= 5.8): continue
        P = ft[(Ns, b)]["poly"]; a = np.abs(P); re = rotate(P).real; hi = np.quantile(a, 0.999)
        res = []
        for s, lo in ((a, 0.0), (re, min(0, re.min()))):
            d0, x, c, sm, ii = peaks_dip(s, lo, hi); bk = max(1, int(np.ceil(4 * tau_int(a))))
            bs = blk_boot(lambda i: peaks_dip(s[i], lo, hi)[0], len(s), bk)
            fin = bs[np.isfinite(bs)]; cens = ii is not None and c[ii[1]] == 0
            res.append((d0, fin.std() if len(fin) else np.nan, 100 * np.mean(bs > 0), cens))
        dips[(Ns, b)] = res
        md.append(f"| {b:.2f} | {Ns} | {res[0][0]:.2f} | {res[0][1]:.2f} | {res[0][2]:.0f} | {res[1][0]:.2f} | {res[1][1]:.2f} | {res[1][2]:.0f} | {'yes' if (res[0][3] or res[1][3]) else 'no'} | {ERG[erg[(Ns,b)]['ok']]} |")
# Ns^2 test
md += ["", "**Ns² test:** a dip-vs-Ns² fit needs a nonzero dip at the same beta on at least 3 volumes."]
for b in betas:
    pts = [(Ns, dips[(Ns, b)][0][0], dips[(Ns, b)][0][1]) for Ns in Nss if (Ns, b) in dips and dips[(Ns, b)][0][0] > 0 and np.isfinite(dips[(Ns, b)][0][0])]
    if len(pts) >= 2: md.append(f"- beta={b}: nonzero |P| dip at Ns = {[p[0] for p in pts]}: " + ", ".join(f"{p[1]:.2f}({p[2]:.2f})" for p in pts))
md.append("")
# |P| histogram plots
fig, axs = plt.subplots(len(Nss), 5, figsize=(16, 3 * len(Nss)))
for i, Ns in enumerate(Nss):
    for j, b in enumerate([5.65, 5.68, 5.70, 5.72, 5.75]):
        ax = axs[i, j]
        if (Ns, b) not in ft: ax.axis("off"); continue
        P = ft[(Ns, b)]["poly"]; a = np.abs(P); re = rotate(P).real
        ax.hist(a, bins=40, density=True, histtype="step", label="|P|"); ax.hist(re, bins=40, density=True, histtype="step", label="rotated Re P")
        ax.set_title(f"Ns={Ns}, beta={b}" + (" (non-ergodic)" if erg[(Ns, b)]["ok"] is False else ""), fontsize=8); ax.tick_params(labelsize=6)
        if i == 0 and j == 0: ax.legend(fontsize=6)
fig.suptitle("SU(3) Nt=4: |P| and Z3-rotated Re P histograms (post hoc)"); fig.tight_layout(); savefig(fig, "absP_histograms")
# radial profile
md += ["### Radial profile of the 2D density (corrected for the 2D measure)", "",
       "rho(r) = counts in annulus / (N · 2 pi r dr), i.e. the |P| histogram divided by |P|. V2D(r) = -log rho(r), shifted so its minimum is 0. Values at the innermost annulus (r < dr) and at the maximum of rho away from 0 are listed. **An empty or sparse central bin is partly expected for a 2D order parameter:** the annulus area vanishes like r, and in the ordered phase the weight sits in three lobes, so the raw count near P = 0 is small even without a barrier. Only the measure-corrected rho(r) is a fair comparison.", "",
       "| beta | Ns | V2D(r≈0) − V2D(min) | r at min of V2D | counts in innermost annulus |", "|---|---|---|---|---|"]
fig, axs = plt.subplots(1, len(Nss), figsize=(15, 4))
for ax, Ns in zip(axs, Nss):
    for b in [5.65, 5.68, 5.70, 5.72, 5.75, 5.80]:
        if (Ns, b) not in ft: continue
        a = np.abs(ft[(Ns, b)]["poly"]); dr = np.std(a) / 3; nb = int(np.ceil(a.max() / dr)); c, e = np.histogram(a, bins=nb, range=(0, nb * dr)); r = 0.5 * (e[1:] + e[:-1])
        rho = c / (len(a) * 2 * np.pi * r * dr); ok = rho > 0; V = -np.log(rho[ok]); V -= V.min(); rr = r[ok]
        ax.plot(rr, V, "o-", ms=3, label=f"beta={b}")
        v0 = f"{V[0]:.2f}" if ok[0] else "empty (censored)"
        md.append(f"| {b:.2f} | {Ns} | {v0} | {rr[np.argmin(V)]:.3f} | {c[0]} |")
    ax.set_title(f"Ns={Ns}: V2D(r) = -log[p(|P|)/|P|]"); ax.set_xlabel("|P|"); ax.legend(fontsize=7)
savefig(fig, "radial_profile_2d")
md.append("")
# plaquette histograms near beta_c
md += ["### Plaquette histograms near beta_c (finite T)", "", "| beta | Ns | maxima of smoothed plaquette histogram | bimodal % (bootstrap) |", "|---|---|---|---|"]
fig, axs = plt.subplots(1, len(Nss), figsize=(15, 4))
for ax, Ns in zip(axs, Nss):
    for b in [5.68, 5.70, 5.72]:
        if (Ns, b) not in ft: continue
        x = ft[(Ns, b)]["plaq"]; lo, hi = np.quantile(x, [0.001, 0.999]); d0, xx, c, sm, ii = peaks_dip(x, lo, hi)
        bk = max(1, int(np.ceil(4 * tau_int(x)))); bs = blk_boot(lambda i: peaks_dip(x[i], lo, hi)[0], len(x), bk)
        md.append(f"| {b:.2f} | {Ns} | {1 if ii is None else 2} | {100*np.mean(bs>0):.0f} |"); ax.hist(x, bins=40, histtype="step", density=True, label=f"beta={b}")
    ax.set_title(f"plaquette, Ns={Ns}, Nt=4"); ax.legend(fontsize=7)
savefig(fig, "plaquette_histograms_ft")
md.append("")

# ---------------------------------------------------------------- 4. volume scaling
def B4(a): return np.mean(a ** 4) / np.mean(a ** 2) ** 2
md += ["## 4. Volume scaling (post hoc)", "", "### Binder cumulant B4 = <|P|^4>/<|P|^2>^2 (2 for a centred 2D Gaussian, 1 for a sharp ring); raw values (no reweighting) at each run's own beta", "", "| Ns | B4 by beta (5.60 … 5.90) | min B4 on grid (ordered-side limit) | at beta |", "|---|---|---|---|"]
fig, ax = plt.subplots(1, 2, figsize=(12, 4)); b4tab = {}
for Ns in Nss:
    bs_, v, ve = [], [], []
    for b in betas:
        if (Ns, b) not in ft: continue
        a = np.abs(ft[(Ns, b)]["poly"]); bk = max(1, int(np.ceil(4 * tau_int(a))))
        bs_.append(b); v.append(B4(a)); ve.append(blk_boot(lambda i: B4(a[i]), len(a), bk).std())
    ax[0].errorbar(bs_, v, ve, marker="o", capsize=2, label=f"Ns={Ns}"); i = int(np.argmin(v)); b4tab[Ns] = (bs_[i], v[i], ve[i])
    md.append(f"| {Ns} | " + ", ".join(f"{b:.2f}: {x:.2f}({e:.2f})" for b, x, e in zip(bs_, v, ve)) + f" | {v[i]:.3f}({ve[i]:.3f}) | {bs_[i]:.2f} |")
ax[0].axhline(2, color="k", ls=":"); ax[0].axhline(1, color="k", ls=":"); ax[0].set_xlabel("beta"); ax[0].set_ylabel("B4(|P|)"); ax[0].legend(); ax[0].set_title("B4 of |P| (note: 2D order parameter, decreasing step, no minimum expected below 1)")
md += ["", "Convention (single, used throughout): B4 = <|P|^4>/<|P|^2>^2 = 2 for an isotropic 2D Gaussian, → 1 for a sharp ordered ring, > 2 for a mixture. The first-order signature is a **maximum above 2** near beta_c; the smallest value (last column) is just the ordered-side limit and carries no first-order information. The maxima, their significance and ergodicity flags are in `su3_audit2.md` §4 (Ns=10: 3.45(57) at β=5.65, raw, 2.5σ above 2). The earlier wording 'minimum not resolved' is withdrawn.", ""]
# chi with Ferrenberg-Swendsen single-histogram reweighting (post hoc)
md += ["### chi_max vs Ns, with single-histogram (Ferrenberg–Swendsen) reweighting in the plaquette — added post hoc", "",
       "chi = Ns³(<|P|²> − <|P|>²). Each run near beta_c (5.65, 5.68, 5.70, 5.72) is reweighted with weight exp(Δβ · 6·Ns³·Nt · plaq) over |Δβ| ≤ 0.015 (inside the half grid spacing; beyond that the effective sample size collapses). chi_max = maximum over all reweighted curves; error = block-bootstrap spread of that maximum (100 resamples, every run resampled). The last column is the Kish effective size 1/Σw² of the reweighting weights (no autocorrelation correction); below ~100 the reweighted value is **not reliable**.", "",
       "| Ns | grid chi_max (beta) | reweighted chi_max | err | beta_peak (reweighted) | min effective N of reweighting at the peak |", "|---|---|---|---|---|---|"]
def rw_curve(r, Ns, idx, grid):
    P = np.abs(r["poly"])[idx]; pl = r["plaq"][idx]; b0 = r["job"]["beta"]; Np = 6 * Ns ** 3 * 4; out = []; neff = []
    for b in grid:
        lw = (b - b0) * Np * (pl - pl.mean()); w = np.exp(lw - lw.max()); w /= w.sum()
        m1 = (w * P).sum(); m2 = (w * P ** 2).sum(); out.append(Ns ** 3 * (m2 - m1 ** 2)); neff.append(1 / (w ** 2).sum())
    return np.array(out), np.array(neff)
chimax = {}
for Ns in Nss:
    runs = [b for b in (5.65, 5.68, 5.70, 5.72) if (Ns, b) in ft]
    def fullmax(rs=None):
        best = (-1, None, None)
        for b in runs:
            r = ft[(Ns, b)]; n = len(r["poly"]); idx = np.arange(n) if rs is None else rs[b]
            g = np.linspace(b - 0.015, b + 0.015, 31); c, ne = rw_curve(r, Ns, idx, g); i = int(np.argmax(c))
            if c[i] > best[0]: best = (c[i], g[i], ne[i])
        return best
    cm, bp, ne = fullmax()
    boots = []
    for _ in range(100):
        rs = {}
        for b in runs:
            n = len(ft[(Ns, b)]["poly"]); bk = max(1, int(np.ceil(4 * tau_int(np.abs(ft[(Ns, b)]["poly"]))))); nbk = n // bk
            s = rng.integers(0, nbk, nbk) * bk; rs[b] = (s[:, None] + np.arange(bk)[None]).ravel()
        boots.append(fullmax(rs)[0])
    grid_chi = {b: Ns ** 3 * np.var(np.abs(ft[(Ns, b)]["poly"])) for b in betas if (Ns, b) in ft}
    gb = max(grid_chi, key=grid_chi.get); chimax[Ns] = (cm, np.std(boots), bp)
    md.append(f"| {Ns} | {grid_chi[gb]:.3f} ({gb:.2f}) | {cm:.3f} | {np.std(boots):.3f} | {bp:.4f} | {ne:.0f} |")
x = np.log(np.array(Nss, float)); y = np.log([chimax[n][0] for n in Nss]); ye = np.array([chimax[n][1] / chimax[n][0] for n in Nss])
W = 1 / ye ** 2; A = np.vstack([np.ones_like(x), x]).T; C = np.linalg.inv(A.T @ (W[:, None] * A)); p = C @ A.T @ (W * y); res = y - A @ p; chi2 = float((W * res ** 2).sum())
gam, gerr = p[1], np.sqrt(C[1, 1])
def chi2_fixed(k):
    c0 = np.sum(W * (y - k * x)) / W.sum(); return float(np.sum(W * (y - c0 - k * x) ** 2))
md += ["", f"**Exponent fit (SUPERSEDED, see su3_audit2.md §3):** chi_max ∝ Ns^g over Ns = {Nss}: g = {gam:.2f} ± {gerr:.2f} (χ² = {chi2:.2f} for 1 dof); fixed g = 3: χ² = {chi2_fixed(3):.1f}, g = 2: χ² = {chi2_fixed(2):.1f}. **This does not discriminate: the result is inconclusive (non-ergodic points, pre-asymptotic volumes).** Several runs near the peak are non-ergodic, and reweighting from a non-ergodic run is not valid; no statement that Ns³ is disfavoured is made.", "",
       "**Limitations:** the beta grid (0.02–0.03) is coarser than the expected first-order peak width (∝ 1/V); reweighting is only trusted within ±0.015 of each run; Ns ≤ 10 and N_eff ≈ 30–360 near beta_c; the Ns=10 run at 5.70 never left sector 0 (section 2). With weakly first-order SU(3) at Nt=4, Ns ≤ 10 is expected to look crossover-like. This test cannot separate first from second order.", ""]
gy = []
for Ns in Nss:
    g = {b: Ns ** 3 * np.var(np.abs(ft[(Ns, b)]["poly"])) for b in (5.65, 5.68, 5.70, 5.72) if (Ns, b) in ft}; gy.append(max(g.values()))
gg = np.polyfit(x, np.log(gy), 1)[0]
md.insert(len(md) - 2, f"Cross-check without reweighting, using the largest grid value in 5.65–5.72 per Ns ({', '.join(f'{v:.2f}' for v in gy)}): unweighted slope g = {gg:.2f}. Excluding the unreliable Ns=10 reweighted point, the Ns=6→8 reweighted ratio gives g = {np.log(chimax[8][0]/chimax[6][0])/np.log(8/6):.2f}.")
md.insert(len(md) - 2, "")
ax[1].errorbar(Nss, [chimax[n][0] for n in Nss], [chimax[n][1] for n in Nss], marker="o", capsize=3, label=f"reweighted chi_max, fit g={gam:.2f}±{gerr:.2f}")
nn = np.linspace(5.5, 10.5, 50)
for k, ls in ((3, "--"), (2, ":")):
    c0 = np.sum(W * (y - k * x)) / W.sum(); ax[1].plot(nn, np.exp(c0) * nn ** k, ls, label=f"best Ns^{k}")
ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlabel("Ns"); ax[1].set_ylabel("chi_max"); ax[1].legend(fontsize=8); ax[1].set_title("chi_max vs Ns (post hoc reweighting)")
fig.tight_layout(); savefig(fig, "B4_vs_beta_and_chimax_vs_Ns")
open(f"{OUT}/su3_audit.md", "w").write("\n".join(md) + "\n")
json.dump(dict(chimax={str(k): v for k, v in chimax.items()}, gamma=[gam, gerr, chi2], b4min={str(k): v for k, v in b4tab.items()},
               erg={f"{k[0]}_{k[1]}": dict(flips=v["flips"], flips3=v["flips3"], pops=v["pops"], near=v["near"], neff=v["neff"], ok=v["ok"]) for k, v in erg.items()}),
          open(f"{OUT}/su3_audit.json", "w"), indent=1, default=float)
print("done")
