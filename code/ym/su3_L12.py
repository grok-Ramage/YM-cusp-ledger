"""SU(3) 12^4 follow-up (POST HOC; planned after the 8^4 beta=6.0 plaquette failure, audit t31u).
Uses the same blocked bootstrap (block = ceil(4 tau_int), 200 resamples) as ym.analysis.
python -m ym.su3_L12   (from code/)
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .analysis import load, nblock_for, mean_err, savefig
from .refs import REFS

RAW, OUT = "../results/raw", "../results/review/su3_L12"
PLANES = ["01", "02", "03", "12", "13", "23"]  # mu<nu; direction 0 is the time direction of the job dims


def f(m, e, nd=6):
    return f"{m:.{nd}f}({int(round(e * 10 ** nd))})"


def main():
    os.makedirs(OUT, exist_ok=True)
    runs = [r for r in load(RAW) if r["job"]["N"] == 3 and r["job"]["loops"] and r["job"]["start"] == "cold"]
    ref = {5.7: REFS["su3_plaq_b5.70"], 6.0: REFS["su3_plaq_b6.00"]}
    res, md = {}, ["# SU(3) 12^4 follow-up (POST HOC)", "",
                   "Planned after the 8^4 β = 6.0 plaquette failure (audit t31u). One cold-start run per β, 500 thermalisation sweeps + 600 measurements every 2 sweeps.",
                   "Errors: blocked bootstrap, block = ceil(4 τ_int(plaq)), 200 resamples (same as `ym.analysis`).", ""]
    for b in (5.7, 6.0):
        r = next(r for r in runs if r["job"]["dims"] == [12, 12, 12, 12] and abs(r["job"]["beta"] - b) < 1e-9)
        x = r["plaq"]; nb, tau = nblock_for(x); m, e = mean_err(x, nb)
        R = ref[b]; sig = np.hypot(e, R["err"])
        d = dict(beta=b, n=len(x), tau=tau, nblock=nb, neff=len(x) / (2 * tau), plaq=m, err=e, ref=R["value"], ref_err=R["err"],
                 ref_lattice=R["lattice"], diff_sigma=(m - R["value"]) / sig, seconds=float(r["seconds"]))
        cuts = []
        for frac in (0.0, 0.1, 0.25, 0.5):
            y = x[int(frac * len(x)):]; nb2, t2 = nblock_for(y); mm, ee = mean_err(y, nb2)
            cuts.append(dict(drop=frac, plaq=mm, err=ee, sig=(mm - R["value"]) / np.hypot(ee, R["err"])))
        d["cuts"] = cuts
        pl = r["plaq_planes"]; d["planes"] = []
        for k in range(6):
            mm, ee = mean_err(pl[:, k], nblock_for(pl[:, k])[0]); d["planes"].append((PLANES[k], mm, ee))
        pv = [p[1] for p in d["planes"]]; d["plane_spread"] = max(pv) - min(pv)
        d["plaq_s"] = mean_err(r["plaq_s"], nb); d["plaq_t"] = mean_err(r["plaq_t"], nb)
        dd = r["plaq_t"] - r["plaq_s"]; d["t_minus_s"] = mean_err(dd, nblock_for(dd)[0])
        d["dirs"] = []
        for mu in range(4):
            a = np.abs(r["poly_dirs"][:, mu]); mm, ee = mean_err(a, nblock_for(a)[0])
            c = r["poly_dirs"][:, mu]; re_, rerr = mean_err(c.real, nblock_for(c.real)[0])
            d["dirs"].append((mu, mm, ee, re_, rerr))
        d["poly_check"] = float(np.max(np.abs(r["poly_dirs"][:, 0] - r["poly"])))
        d["therm_tail"] = float(np.mean(r["therm_plaq"][-100:]))
        res[b] = d
        md += [f"## β = {b}", "",
               f"- ⟨P⟩ = **{f(m, e)}**, τ_int = {tau:.2f}, block {nb}, N = {len(x)}, N_eff = N/(2τ) ≈ {len(x) / (2 * tau):.0f}; run time {d['seconds']:.0f} s.",
               f"- Reference {R['value']} ± {R['err']} ({R['lattice']}, {R['source']}): diff = {d['diff_sigma']:+.2f}σ.",
               f"- Last 100 thermalisation sweeps: mean {d['therm_tail']:.6f}.", "",
               "| dropped | ⟨P⟩ | σ from ref |", "|---|---|---|"]
        md += [f"| {int(c['drop'] * 100)}% | {f(c['plaq'], c['err'])} | {c['sig']:+.2f} |" for c in cuts]
        md += ["", "| plane μν | ⟨P_μν⟩ |", "|---|---|"] + [f"| {p} | {f(mm, ee)} |" for p, mm, ee in d["planes"]]
        md += [f"", f"Spread max − min = {d['plane_spread']:.6f}. Time planes (0ν) {f(*d['plaq_t'])}, spatial {f(*d['plaq_s'])}, t − s = {d['t_minus_s'][0] * 1e6:+.0f}({d['t_minus_s'][1] * 1e6:.0f})×10⁻⁶.", "",
               "| direction μ | ⟨abs P_μ⟩ | ⟨Re P_μ⟩ |", "|---|---|---|"]
        md += [f"| {mu} | {mm:.5f}({int(round(ee * 1e5))}) | {re_:+.5f}({int(round(rerr * 1e5))}) |" for mu, mm, ee, re_, rerr in d["dirs"]]
        md += [f"", f"Consistency: max abs(poly_dirs[:,0] − poly) = {d['poly_check']:.1e}.", ""]
    # volume trend at beta = 6.0 (all cold L^4 runs)
    zs = []
    for r in runs:
        dm = r["job"]["dims"]
        if abs(r["job"]["beta"] - 6.0) < 1e-9 and len(set(dm)) == 1:
            nb, _ = nblock_for(r["plaq"]); m, e = mean_err(r["plaq"], nb); zs.append((dm[0], m, e))
    zs.sort(); R = ref[6.0]
    md += ["## Volume trend at β = 6.0 (cold starts)", "", "| L | ⟨P⟩ | σ from 32^4 ref |", "|---|---|---|"]
    md += [f"| {L} | {f(m, e)} | {(m - R['value']) / np.hypot(e, R['err']):+.1f} |" for L, m, e in zs]
    res["trend_b6"] = zs
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.axhspan(R["value"] - R["err"], R["value"] + R["err"], color="C1", alpha=0.35, label=f"Boyd96 32^4: {R['value']}({int(R['err'] * 1e7)})")
    ax.axhline(R["value"], color="C1", lw=0.8)
    ax.errorbar([z[0] for z in zs], [z[1] for z in zs], [z[2] for z in zs], fmt="o-", color="C0", capsize=3, label="this work (cold start)")
    ax.set_xlabel("L (lattice L^4)"); ax.set_ylabel("⟨P⟩"); ax.set_xticks([z[0] for z in zs])
    ax.set_title("SU(3) plaquette vs volume, β = 6.0"); ax.legend(fontsize=8)
    ins = ax.inset_axes([0.5, 0.42, 0.45, 0.3])
    sel = [z for z in zs if z[0] >= 8]
    ins.axhspan(R["value"] - 3 * R["err"], R["value"] + 3 * R["err"], color="C1", alpha=0.35); ins.axhline(R["value"], color="C1", lw=0.8)
    ins.errorbar([z[0] for z in sel], [z[1] for z in sel], [z[2] for z in sel], fmt="o", color="C0", capsize=3)
    ins.set_xticks([z[0] for z in sel]); ins.set_xlim(7, 13); ins.tick_params(labelsize=7); ins.set_title("L ≥ 8 (zoom)", fontsize=7)
    fig.tight_layout(); savefig(fig, OUT, "plaq_vs_L_b6.0"); plt.close(fig)
    md += ["", "Plot: `plaq_vs_L_b6.0.svg` / `.png`.", "",
           "**Caveat:** one cold-start 12^4 run per β, no hot-start partner. The agreement at β = 6.0 rests on N_eff ≈ " + f"{res[6.0]['neff']:.0f} measurements."]
    open(os.path.join(OUT, "su3_L12.md"), "w").write("\n".join(md) + "\n")
    json.dump({str(k): v for k, v in res.items()}, open(os.path.join(OUT, "su3_L12.json"), "w"), indent=1, default=float)
    print("\n".join(md))


if __name__ == "__main__":
    main()
