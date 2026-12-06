"""Production job list for the SU(2) two-knob scan (pre-registration §3 + amendment A1 statistics)."""
import json
BC = 2.29895
HK = [round(0.0025 * 2 ** (k / 2), 8) for k in range(13)]
jobs = []; seed = 50000


def add(Ns, beta, h, chains=1, tag=""):
    global seed
    for c in range(chains):
        seed += 1
        jobs.append(dict(name=f"su2bh_Nt4_Ns{Ns}_b{beta:.5f}_h{h:.8f}_c{c}{tag}", Nt=4, Ns=Ns, beta=beta, h=h,
                         ntherm=4000 if Ns >= 24 else 2000, nmeas=40000, every=1, seed=seed,
                         start="cold" if c % 2 == 0 else "hot"))


# I. critical isotherm
for Ns in (8, 12, 16, 24):
    add(Ns, BC, 0.0, chains=4)
    for h in HK:
        add(Ns, BC, h)
# B. cusp plane
for beta in (2.20, 2.25, 2.28, 2.32, 2.35, 2.40):
    for Ns in (8, 12, 16):
        add(Ns, beta, 0.0, chains=4 if (Ns >= 12 and beta in (2.28, 2.32, 2.35)) else 1)
        for h in (0.0025, 0.005, 0.01, 0.02):
            add(Ns, beta, h)
for beta in (2.28, 2.32):
    add(24, beta, 0.0, chains=4)
# V3: 8^4 (Nt = 8) beta = 2.25, h = 0, plaquette vs Vairinhos & de Forcrand
seed += 1
jobs.append(dict(name="su2bh_Nt8_Ns8_b2.25000_h0_V3", Nt=8, Ns=8, beta=2.25, h=0.0, ntherm=2000, nmeas=40000,
                 every=1, seed=seed, start="cold"))
json.dump(jobs, open("jobs_su2bh.json", "w"), indent=0)
cost = {8: 0.005, 12: 0.0155, 16: 0.036, 24: 0.12}
tot = sum((j["ntherm"] + j["nmeas"]) * cost[j["Ns"]] * (2 if j["Nt"] == 8 else 1) for j in jobs)
print(len(jobs), "jobs; estimated", round(tot / 3600, 1), "core-hours;", round(tot / 3600 / 8, 1), "h on 8 cores")
