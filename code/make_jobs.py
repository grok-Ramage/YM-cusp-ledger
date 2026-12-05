"""Generate the job lists used for the results in ../results (fixed seeds)."""
import json

def zt(N, L, beta, seed, start="cold", nmeas=1000):
    return dict(name=f"su{N}_zt_L{L}_b{beta:.3f}_{start}", N=N, dims=[L]*4, beta=beta,
                ntherm=300, nmeas=nmeas, every=2, seed=seed, start=start, loops=True)

def ft(N, Ns, beta, seed, nmeas=1500):
    return dict(name=f"su{N}_ft_Nt4_Ns{Ns}_b{beta:.3f}", N=N, dims=[4, Ns, Ns, Ns], beta=beta,
                ntherm=500, nmeas=nmeas, every=2, seed=seed, start="cold", loops=False)

jobs2, jobs3 = [], []
s = 1000
for b in [0.5, 1.0, 1.5, 2.0, 2.2, 2.25, 2.3, 2.4, 2.5, 2.6, 2.8, 3.0, 4.0, 6.0, 8.0, 12.0]:
    s += 1; jobs2.append(zt(2, 8, b, s))
s += 1; jobs2.append(zt(2, 8, 2.25, s, start="hot"))
for L in [4, 6, 10]:
    for b in [2.3, 2.5]:
        s += 1; jobs2.append(zt(2, L, b, s))
for Ns in [6, 8, 12]:
    for b in [2.1, 2.2, 2.25, 2.28, 2.30, 2.32, 2.35, 2.4, 2.5, 2.6]:
        s += 1; jobs2.append(ft(2, Ns, b, s))
for b in [2.25, 2.30, 2.35]:
    s += 1; jobs2.append(ft(2, 16, b, s))

# SU(3) costs ~1.5x SU(2) per site-sweep (three SU(2) subgroups); statistics
# reduced to fit the CPU budget of one evening on 8 cores.
s = 3000
for b in [1.0, 2.0, 3.0, 4.0, 5.0, 5.5, 5.6, 5.7, 5.8, 6.0, 6.5, 8.0, 12.0, 20.0]:
    s += 1; jobs3.append(zt(3, 8, b, s, nmeas=600))
s += 1; jobs3.append(zt(3, 8, 5.7, s, start="hot", nmeas=600))
for L in [4, 6]:
    for b in [5.7, 6.0]:
        s += 1; jobs3.append(zt(3, L, b, s, nmeas=600))
for Ns in [6, 8, 10]:
    for b in [5.5, 5.6, 5.65, 5.68, 5.70, 5.72, 5.75, 5.8, 5.9]:
        s += 1; jobs3.append(ft(3, Ns, b, s, nmeas=1000))

json.dump(jobs2, open("jobs_su2.json", "w"), indent=1)
json.dump(jobs3, open("jobs_su3.json", "w"), indent=1)
print(len(jobs2), len(jobs3))
