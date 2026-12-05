"""SU(3) Nt=4: look for first-order signatures in |P| (added after the SU(3) data were seen; exploratory).
For each (Ns, beta): Gaussian-KDE density of |P| (Silverman bandwidth), number of maxima (prominence > 10% of max),
fraction of block-bootstrap resamples that are bimodal, and the number of crossings of the MC history through the
dip between the two maxima (flip-flops).  python -m ym.su3_firstorder --raw ../results/raw --out ../results/review"""
import argparse, glob, json, os
import numpy as np
from scipy.stats import gaussian_kde
from scipy.signal import find_peaks
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .stats import block_indices
from .analysis import nblock_for

def maxima(r, grid):
    k = gaussian_kde(r)
    d = k(grid)
    pk, _ = find_peaks(np.concatenate([[0], d, [0]]), prominence=0.10 * d.max())
    return d, pk - 1

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--raw"); ap.add_argument("--out"); a = ap.parse_args()
    runs = []
    for f in sorted(glob.glob(os.path.join(a.raw, "su3_ft_*.npz"))):
        d = dict(np.load(f)); d["job"] = json.loads(str(d["job"])); runs.append(d)
    runs.sort(key=lambda r: (r["job"]["dims"][1], r["job"]["beta"]))
    rng = np.random.default_rng(99)
    L = ["| Ns | β | N_conf | τ_int(|P|,plaq) | maxima of KDE(|P|) | positions | bimodal fraction (200 block resamples) | flip-flops through the dip |",
         "|---|---|---|---|---|---|---|---|"]
    res = {}
    for r in runs:
        Ns, b = r["job"]["dims"][1], r["job"]["beta"]
        x = np.abs(r["poly"]); grid = np.linspace(0, x.max() * 1.1, 400)
        nb, tau = nblock_for(x, r["plaq"])
        d, pk = maxima(x, grid)
        fr = np.mean([len(maxima(x[block_indices(len(x), nb, rng)], grid)[1]) >= 2 for _ in range(200)])
        flips = ""
        if len(pk) >= 2:
            dip = grid[pk[0] + np.argmin(d[pk[0]:pk[-1] + 1])]
            s = np.sign(x - dip); flips = int(np.sum(s[1:] != s[:-1]))
        res[(Ns, b)] = (grid, d, pk, x)
        L.append(f"| {Ns} | {b} | {len(x)} | {tau:.1f} | {len(pk)} | {', '.join(f'{grid[i]:.3f}' for i in pk)} | {fr:.2f} | {flips} |")
    open(os.path.join(a.out, "su3_first_order.md"), "w").write("\n".join(L) + "\n")
    betas = (5.65, 5.68, 5.70, 5.72)
    Nss = sorted(set(k[0] for k in res))
    fig, axs = plt.subplots(2, len(Nss), figsize=(5 * len(Nss), 7.5))
    for i, Ns in enumerate(Nss):
        for b in betas:
            if (Ns, b) not in res: continue
            g, d, pk, x = res[(Ns, b)]
            axs[0, i].plot(g, d, label=f"β={b}")
            axs[1, i].plot(x, lw=0.5, label=f"β={b}")
        axs[0, i].set_title(f"SU(3) Nt=4 Ns={Ns}: density of |P| (KDE)"); axs[0, i].set_xlabel("|P|"); axs[0, i].legend(fontsize=8)
        axs[1, i].set_title(f"Ns={Ns}: Monte Carlo history of |P|"); axs[1, i].set_xlabel("measurement"); axs[1, i].legend(fontsize=7)
    fig.tight_layout()
    for ext in ("png", "svg"): fig.savefig(os.path.join(a.out, f"su3_absP_density_and_history.{ext}"), dpi=100)
    # raw (unsymmetrised) complex-plane histograms: is the Z3 three-state structure visited directly?
    S = ["", "Raw Z3-sector occupation (sector = nearest of arg P ∈ {0, 2π/3, 4π/3}); all runs started cold, i.e. in sector 0:", "",
         "| Ns | β | sector 0 | sector 1 | sector 2 |", "|---|---|---|---|---|"]
    for (Ns, b), (g, d, pk, x) in sorted(res.items()):
        if b < 5.68: continue
        z = [r for r in runs if r["job"]["dims"][1] == Ns and r["job"]["beta"] == b][0]["poly"]
        sec = np.round(np.angle(z) / (2 * np.pi / 3)) % 3
        S.append(f"| {Ns} | {b} | " + " | ".join(f"{np.mean(sec == k):.3f}" for k in range(3)) + " |")
    open(os.path.join(a.out, "su3_first_order.md"), "a").write("\n".join(S) + "\n")
    pick = [(6, 5.70), (6, 5.75), (6, 5.90), (8, 5.68), (8, 5.70), (10, 5.70)]
    fig, axs = plt.subplots(1, len(pick), figsize=(3.6 * len(pick), 3.8))
    for ax, (Ns, b) in zip(axs, pick):
        z = [r for r in runs if r["job"]["dims"][1] == Ns and r["job"]["beta"] == b][0]["poly"]
        lim = 0.3
        ax.hist2d(z.real, z.imag, bins=60, range=[[-lim, lim], [-lim, lim]], cmap="viridis")
        for k in range(3):
            ax.plot([0, lim * np.cos(2 * np.pi * k / 3)], [0, lim * np.sin(2 * np.pi * k / 3)], "w:", lw=0.6)
        ax.set_aspect("equal"); ax.set_title(f"SU(3) {Ns}³×4 β={b} (raw P)", fontsize=9); ax.set_xlabel("Re P")
    axs[0].set_ylabel("Im P")
    fig.tight_layout()
    for ext in ("png", "svg"): fig.savefig(os.path.join(a.out, f"su3_polyakov_complex_raw.{ext}"), dpi=100)
    print("done")

if __name__ == "__main__":
    main()
