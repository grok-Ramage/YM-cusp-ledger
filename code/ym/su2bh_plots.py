"""Plots for the SU(2) two-knob scan from results/su2bh/analysis.json (display only; no decisions here)."""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

BC = 2.29895
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", "..", "results", "su2bh")
S = json.load(open(os.path.join(OUT, "analysis.json")))
PD = os.path.join(OUT, "plots"); os.makedirs(PD, exist_ok=True)
pts = [p for p in S["points"] if p["Nt"] == 4]
D = S["decisions"]
cols = {8: "C0", 12: "C1", 16: "C2", 24: "C3"}


def save(fig, name):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(PD, f"{name}.{ext}"), dpi=130, bbox_inches="tight")
    plt.close(fig)


def get(Ns, beta, h):
    for p in pts:
        if p["Ns"] == Ns and abs(p["beta"] - beta) < 1e-6 and abs(p["h"] - h) < 1e-9:
            return p


# 1. V_eff(P) at the fixed origin P = 0, grid over beta (columns) x Ns (rows), curves for each h
betas = [2.20, 2.25, 2.28, BC, 2.32, 2.35, 2.40]
fig, ax = plt.subplots(3, len(betas), figsize=(3.0 * len(betas), 8.5), sharex=True)
for i, Ns in enumerate((8, 12, 16)):
    for j, b in enumerate(betas):
        a = ax[i, j]
        hs = sorted({p["h"] for p in pts if p["Ns"] == Ns and abs(p["beta"] - b) < 1e-6})
        hs = [h for h in hs if h <= 0.02 + 1e-9]
        for k, h in enumerate(hs):
            p = get(Ns, b, h); v = p["veff"]
            c = np.array(v["counts"], float); x = np.array(v["centers"])
            m = c > 0
            V = -np.log(c[m] / c.max())
            a.plot(x[m], V, ".-", ms=2, lw=0.8, color=plt.cm.viridis(k / max(1, len(hs) - 1)), label=f"h={h:g}")
        a.axvline(0, color="k", lw=0.6, ls=":")
        a.set_ylim(-0.3, 8); a.set_xlim(-0.6, 0.6)
        if i == 0: a.set_title(f"β={b:g}" + (" (β_c)" if b == BC else ""), fontsize=9)
        if j == 0: a.set_ylabel(f"Ns={Ns}\nV_eff = −ln p (rel.)")
        if i == 2: a.set_xlabel("P̄")
        if i == 0 and j == 0: a.legend(fontsize=6)
fig.suptitle("SU(2) Nt=4: V_eff(P̄) = −ln p(P̄); fixed origin P̄=0 (dotted). h=0 curves Z2-symmetrised; h>0 not")
save(fig, "veff_grid")

# 2. B4 vs beta per Ns (h = 0)
fig, a = plt.subplots(figsize=(6, 4.2))
for Ns in (8, 12, 16, 24):
    r = sorted([(p["beta"], p["B4"], p["B4_err"]) for p in pts if p["Ns"] == Ns and p["h"] == 0.0])
    if r:
        r = np.array(r); a.errorbar(r[:, 0], r[:, 1], r[:, 2], fmt="o-", ms=4, capsize=2, color=cols[Ns], label=f"Ns={Ns}")
a.axhline(1.597, color="k", ls="--", lw=0.8, label="Ising 1.597(16) (EMSZ96)")
a.axhline(2.1884, color="gray", ls=":", lw=0.8, label="Landau MF at T_c: 2.188")
a.axvline(BC, color="k", lw=0.5); a.set_xlabel("β"); a.set_ylabel("B4 = ⟨P̄⁴⟩/⟨P̄²⟩²  (h=0)"); a.legend(fontsize=7)
a.set_title("Binder cumulant, SU(2) Nt=4")
save(fig, "B4_vs_beta")

# 3. <P> vs h at beta_c (log-log) + chi
fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
for Ns in (8, 12, 16, 24):
    r = sorted([(p["h"], p["P"], p["P_err"], p["chi"], p["chi_err"]) for p in pts if p["Ns"] == Ns and abs(p["beta"] - BC) < 1e-6 and p["h"] > 0])
    if r:
        r = np.array(r)
        axs[0].errorbar(r[:, 0], r[:, 1], r[:, 2], fmt="o-", ms=3, color=cols[Ns], label=f"Ns={Ns}")
        axs[1].errorbar(r[:, 0], r[:, 3], r[:, 4], fmt="o-", ms=3, color=cols[Ns], label=f"Ns={Ns}")
f = (D.get("D1'") or {}).get("fit")
hh = np.array([0.0025, 0.16])
if f:
    p24 = [p for p in pts if p["Ns"] == 24 and abs(p["beta"] - BC) < 1e-6 and p["h"] > 0]
    y0 = np.exp(np.mean([np.log(p["P"]) - f["s"] * np.log(p["h"]) for p in p24 if 0.01 <= p["h"] <= 0.08]))
    for s, ls, lab in ((1 / 4.789841, "--", "Ising 1/δ=0.2088"), (1 / 3, ":", "MF 1/3")):
        axs[0].plot(hh, y0 * hh ** s * (0.04 ** (f["s"] - s)), "k" + ls, lw=0.8, label=lab)
axs[0].axvspan(0.08, 0.17, color="0.9", zorder=0); axs[0].text(0.085, 0.12, "outside\nfit window", fontsize=7)
for a in axs: a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel("h"); a.legend(fontsize=7)
axs[0].set_ylabel("⟨P̄⟩ at β_c=2.29895"); axs[1].set_ylabel("χ = V(⟨P̄²⟩−⟨P̄⟩²) at β_c")
fig.suptitle("Critical isotherm (reference slopes anchored at h=0.04 on the Ns=24 data)")
save(fig, "isotherm_betac")

# 4. <P^2> vs Ns at beta_c, h = 0
fig, a = plt.subplots(figsize=(5.5, 4.2))
r = np.array(sorted([(p["Ns"], p["P2"], p["P2_err"]) for p in pts if abs(p["beta"] - BC) < 1e-6 and p["h"] == 0.0]))
a.errorbar(r[:, 0], r[:, 1], r[:, 2], fmt="ko", ms=4, capsize=2, label="data, h=0, β_c")
f5 = (D.get("D5") or {}).get("fit")
NN = np.linspace(7, 26, 50)
if f5:
    c = np.exp(np.mean(np.log(r[:, 1]) - f5["s"] * np.log(r[:, 0])))
    a.plot(NN, c * NN ** f5["s"], "C3-", label=f"fit slope {f5['s']:.3f} ± {f5['sigma']:.3f}")
    for s, ls, lab in ((-1.0363, "--", "Ising −2Δσ = −1.036"), (-1.5, ":", "Landau MF −1.5")):
        cc = np.exp(np.mean(np.log(r[:, 1]) - s * np.log(r[:, 0])))
        a.plot(NN, cc * NN ** s, "k" + ls, lw=0.8, label=lab)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel("Ns"); a.set_ylabel("⟨P̄²⟩"); a.legend(fontsize=7)
a.set_title("D5: finite-size scaling of ⟨P̄²⟩ at β_c")
save(fig, "P2_vs_Ns")

# 5. coexistence map in (beta, h)
fig, a = plt.subplots(figsize=(7, 4.8))
for Ns in (8, 12, 16, 24):
    r = sorted([(p["beta"], p["veff"].get("h_bi"), p["veff"].get("h_bi_err")) for p in pts
                if p["Ns"] == Ns and p["h"] == 0.0 and not p["veff"].get("dV_censored") and p["veff"].get("h_bi") is not None and np.isfinite(p["veff"].get("h_bi", np.nan))])
    if r:
        r = np.array(r, float)
        a.errorbar(r[:, 0] + 0.001 * (Ns - 14) / 4, r[:, 1], np.nan_to_num(r[:, 2]), fmt="o-", ms=4, color=cols[Ns], capsize=2,
                   label=f"h_bi(β), Ns={Ns}")
    cen = [p["beta"] for p in pts if p["Ns"] == Ns and p["h"] == 0.0 and p["veff"].get("dV_censored")]
    if cen:
        a.plot(cen, [0] * len(cen), "x", color=cols[Ns], ms=7)
a.plot([BC, 2.42], [0, 0], "k-", lw=3, label="coexistence line h=0 (β>β_c, by Z2)")
a.plot([BC], [0], "r*", ms=14, label="endpoint (β_c, 0), EMSZ96")
gb = sorted({p["beta"] for p in pts}); 
for b in gb:
    hs = sorted({p["h"] for p in pts if abs(p["beta"] - b) < 1e-6 and p["h"] > 0})
    a.plot([b] * len(hs), hs, ".", color="0.7", ms=3)
a.set_yscale("symlog", linthresh=1e-4); a.set_xlabel("β"); a.set_ylabel("h")
a.set_title("Bimodal (two-minimum) region below h_bi(β) at fixed Ns; × = barrier censored (h_bi undefined)")
a.legend(fontsize=6, loc="upper left")
save(fig, "coexistence_map")
print("plots in", PD)
