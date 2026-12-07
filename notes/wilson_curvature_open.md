# Why is the Wilson-loop curvature question (audit row Y3) open?
Committed copy (2026-12-06) on branch `claims-audit-corrections`. No new runs. Source of this text: the research note written the same day.
Written 2026-12-06 (America/New_York, EST). Research explanation only. No new lattice runs, no cost, nothing committed to any repo.
Scratch scripts and downloaded papers: `/workspace/wc-research/` (outside every repo).

Labels used throughout: **[SRC]** = stated in a source I read (named in §8). **[OWN-CALC]** = I computed it this session from exact formulas or from existing data; the script is named. **[OWN-REASON]** = my argument, not from a source. **[UNVERIFIED]** = could not check.

## 0. The question, restated
Define x = Re tr W / N for a contractible Wilson loop W, p(x) its distribution over configurations and positions, V(x) = −log p(x), and a = V''(0). Y3 asks whether a < 0 in the scaling/continuum region of pure Yang–Mills.

## 1. Bottom line (details and evidence below)
1. **Mostly ill-posed as stated.** "Curvature at the fixed point x = 0" is not a stationary-point quantity, its value changes with the choice of measure (dx vs dθ), and bare loops have no continuum limit (§3.1, §3.5).
2. **Largely answered at both ends.** For huge loops the distribution is Haar and a > 0 (computed). For small loops it is Gaussian-like and a > 0. The exactly solvable 2D Yang–Mills / heat-kernel family has a > 1 for every size scanned (SU(2)) (§3.3).
3. **A narrow window is genuinely unmeasured.** That window is renormalised (flowed or smeared) loops of about 0.3–0.8 fm in SU(3) in the continuum limit. No paper I found reports p(x) or its curvature there. Everything near it measures something else (§2).
4. **Expectation, not result:** the sign there should be positive, but that is our reasoning, not a measurement.

## 2. What the literature actually measured (item 1)
| Source | What was measured / derived | Gives shape or curvature of p(x) near x = 0? |
|---|---|---|
| Narayanan–Neuberger hep-th/0601210 | 4D SU(N), mostly N = 44 (checks at N = 28), twisted-reduced 7⁴ lattice, Wilson action. **Smeared** loops (APE smearing, n ∝ perimeter²). Eigenvalue density of the untraced loop matrix; a gap at θ = π opens or closes as the loop is dilated; a continuum critical line f_c(l) at Λl ~ 1. Abstract: traces of finite powers of W stay smooth under scaling. [SRC] | **No.** The transition is in the eigenvalue density, not in the distribution of tr W. At N = ∞ tr W/N is not random (factorisation). |
| Narayanan–Neuberger 0711.4551 | 2D: a double-scaling limit of ⟨det(z−W)⟩ with a Pearcey/Airy-type scaling function; critical area t = 4 (Durhuus–Olesen). 3D lattice test, N = 17–47, smeared loops. [SRC] | **No.** |
| Narayanan–Neuberger 0709.4494, 0809.5049 (proceedings) | Summaries of the above; the critical-area equation w = tanh(tw/4) (0809.5049 eq. 10). [SRC, partly read] | **No.** |
| Lohmayer–Neuberger 1109.6683 | 4D SU(29), square loop of side about 0.54 fm viewed at resolution about 0.15 fm. The eigenvalue density is well described by the 2D heat-kernel (HK) form, but the HK form is "definitely ruled out" by a χ² analysis as an exact description. All data in the range 0–1 fm. Large-N "Burgers universality" predictions. [SRC] | **No** (eigenvalue density, N = 29). Useful side fact: HK is approximately right but not exact in 4D. |
| Lohmayer–Neuberger–Wettig 0810.1058 | A random multiplicative **complex**-matrix model with a large-N transition. No lattice data. [SRC, abstract + intro] | **No.** |
| Lohmayer–Neuberger–Wettig 0904.4116 | Exact finite-N smoothed Durhuus–Olesen eigenvalue densities in **2D** SU(N). [SRC, abstract + contents] | **No** (2D, eigenvalues). |
| Lohmayer–Neuberger 1110.3522 | Continuum smearing of loops: for s > 0 no new UV divergences; loops stay SU(N) matrices. [SRC, excerpt] | No (definition paper). |
| **Brzoska–Lenz–Negele–Thies hep-th/0412003** | **SU(2) lattice, the distribution p(ω) of single Wilson-loop values** (Fig. 1; Fig. 3 on 32⁴, a = 0.13 fm). The data coincide "to a high degree of accuracy" with Brownian diffusion on S³: eq. 10–11, p(cos ϑ,t) = sin ϑ · G(ϑ,t) with eigenvalues n²−1. Large loops go to Haar, p → (2/π)√(1−ω²) (eq. 5). Screening is added as a weak potential V(ϑ) with a reflection-symmetry requirement V(π/2−ϑ) = V(ϑ−π/2) (eq. 20–21). The "V" here is a Fokker–Planck drift potential V = −ln χ₀², **not** −ln p. Fig. 2 used APE smearing (10 steps, α = 0.5); the text does not say whether Fig. 1 was smeared. [SRC] | **Closest existing work, but it never quotes a curvature.** If p is the diffusion kernel then a > 0 (§3.3, [OWN-CALC]). The agreement is shown graphically, not as a fit table. |
| Stephenson hep-lat/9807019 | SU(2), 12⁴, β = 2.5, 10,000 configs: distribution of single loops (Fig. 1); large loops approach (2/π)√(1−W₀²). Fourier decomposition tied to centre dominance. Cites "spectral density" of plaquettes by Makeenko–Polikarpov–Veselov (1982) and Belova et al. (1984). [SRC; those two primaries UNVERIFIED] | Distribution measured, but no curvature or V_eff reported. |
| García Vera–Sommer 1805.11070 | 4D SU(N), N = 3,4,5,6,8, **gradient-flowed** square loops W(c) = ⟨W(t = c·t0, R_c = √(8c·t0))⟩ for c = 1/2, 1, 9/4, with √t0 = 0.166 fm (their convention), L ≈ 1.55 fm, continuum and large-N extrapolations. They measure ⟨W⟩ and ⟨W²⟩ (factorisation observable G_W ~ 1/N²). With √t0 = 0.166 fm that is R_c ≈ 0.33, 0.47, 0.70 fm [OWN-CALC arithmetic]. [SRC] | **Not the distribution**, but the **first two moments of a renormalised loop in the continuum**. This is the nearest measurement to a well-posed version of our question. |
| Saito et al. (WHOT-QCD) 1106.0974 | SU(3) with the effective potential of the **volume-averaged plaquette** at finite T (24³×4). Two peaks at the first-order transition. [SRC] | **No.** A volume average is Gaussian by the CLT; this is a different observable from a single contractible loop. |
| Smith–Dumitru–Pisarski–von Smekal 1307.6339 | SU(2) at T ≈ T_c to 2T_c: effective potential of the **Polyakov loop** and of the eigenvalue phases of the **thermal** Wilson loop (fundamental and adjoint). [SRC] | **No.** It is a non-contractible, centre-charged loop; its potential is Z₂-symmetric below T_c (§3.5). |

**Bottom line of §2.** No source reports the distribution or curvature of a renormalised, contractible Wilson-loop trace at a continuum size. Brzoska et al. is the closest but does not state a curvature. García Vera–Sommer is the closest renormalised, continuum measurement but reports only ⟨W⟩ and ⟨W²⟩. Our earlier note's "nearest are 1106.0974 and 1307.6339" holds only in the weak sense that both measure −log p of a loop-like quantity, in a different setting (finite temperature, non-contractible or volume-averaged).

## 3. Why it is hard or ill-posed: each candidate reason, assessed (item 2)

### 3.1 Renormalisation: the raw distribution has no continuum limit — **TRUE, high importance**
- Bare Wilson loops have perimeter and corner (cusp) divergences. Narayanan–Neuberger hep-th/0601210 say smearing is used "in order to eliminate the perimeter and corner divergences" and cite Dotsenko–Vergeles, Nucl. Phys. B169, 527 (1980). [SRC; the primary is UNVERIFIED]. García Vera–Sommer 1805.11070 §2.1 say the same for square loops and cite three works [37–39] for corners. [SRC]
- Flow or smearing cures it: observables built from flowed fields at positive flow time t are renormalised, with "no renormalization scheme or scale dependence beyond t" (1805.11070 §2.1). [SRC] Lüscher 1006.4518 supports the statement for the flowed field. [SRC; the abstract and one section were read]. Lohmayer–Neuberger 1110.3522: for s > 0 smeared loops are finite and stay unitary. [SRC]
- **Consequence for any measured p(x):** the answer depends on the flow or smearing scale (it is a function of c, not a universal number). Narayanan–Neuberger state the critical loop size is non-universal, and only the existence of a critical value in a hadronic range is universal. [SRC: 0711.4551, near their eq. for the critical loop size]
- **Our own data are in the bare, perimeter-dominated regime** [OWN-REASON, with one data point]. At β = 6.0, 12⁴, R = 4, SU(3): ⟨x⟩ = 0.0100 and σ = 0.239, against Haar σ = 0.2357. The loop is 0.37 fm across, yet ⟨W⟩ is tiny. That points to the perimeter self-energy, not the area law, suppressing it, so the distribution is nearly Haar at that size. The general argument (a linear perimeter divergence drives the bare ⟨W⟩ → 0 as a → 0 at fixed physical size, so the bare distribution tends to Haar) is mine, not a source quotation.
- Our earlier "reach limit" (R = 4 is 0.37 fm, smaller than 1/√σ ≈ 0.45 fm) was therefore understating the problem: even where the loop is physically moderate in size, the bare lattice loop is not a continuum quantity.

### 3.2 Signal-to-noise — **PARTLY true, medium importance, but for a different reason than usually quoted**
- [SRC] Lüscher–Weisz hep-lat/0108014: for large loops in confining gauge theory "the signal-to-noise ratio is exponentially decreasing … roughly proportionally to e^{−σA}"; for σ ≃ 1 GeV/fm, an increase of A by 1 fm² at fixed relative error needs about 3×10⁴ times more statistics; their multilevel scheme gives exponential error reduction for **expectation values** of loops and loop correlators.
- [OWN-REASON] The shape of p(x) at x = 0 for a large loop is *not* a tail problem: p(0) is in the bulk and a is measured with ordinary statistics (our 12⁴ R = 4 value has ±0.005 from 600 configs). The hard part is resolving the **deviation from Haar**, which scales like the surviving loop expectation values (~e^{−σA}). To see a relative deviation ε you need about 1/ε² effective independent loops. That is the S/N problem in disguise.
- [OWN-REASON, UNVERIFIED] The multilevel trick applies to products of sub-lattice quantities in expectation values. It is not obvious it extends to a full single-loop distribution. I did not find a paper that does this.
- Where S/N bites in a different way: when loops are small and renormalised (large ⟨W⟩), x = 0 is deep in the tail. See the cost proxy in §5.

### 3.3 Large loops randomise toward Haar, and Haar has positive curvature — **TRUE, high importance; it makes the large-loop answer trivial**
- Haar SU(2): p(x) = (2/π)√(1−x²), V = −½ ln(1−x²) + const, V''(0) = **+1** exactly, σ² = 1/4, so a·σ² = 0.25. [OWN-CALC; matches the closed form in Stephenson eq. 3 and Brzoska eq. 5, [SRC], and the repo's Monte-Carlo Haar check 0.255 in RESULTS.md]
- Haar SU(3), x = (1/3)Re tr U: [OWN-CALC, `su3haar.py`, exact eigenvalue integral; checks E[s²] = 0.4995 (exact 1/2), E[s⁴] = 0.7498 (exact 0.75), skewness 0.711].
  - V_ss at s = Re tr U = 0 is 0.755 (extrapolated h → 0), i.e. V_xx(0) ≈ 6.80, so **a·σ² = 0.378** with σ² = 1/18.
  - The weighted-quadratic fit used in our pipeline on the exact Haar density gives **0.3925** for the 0.5σ window and 0.452 for a 1σ window. The windowed value is what should be compared with our fits.
  - **Correction to our own text:** our measured 0.406 ± 0.005 (β = 6.0, 12⁴, R = 4) is **2.7σ above** the windowed Haar value 0.3925 (quoted error), about +3%, not "right on" Haar. The earlier statement of "0.38–0.40 is the Haar value" fits (0.378 local, 0.3925 windowed). ~~The small excess is plausible given ⟨x⟩ = 0.010 ≠ 0, but I did not decompose it, and the error bars are under the frozen error-bar recheck.~~ The cause of the excess is unresolved (not decomposed), and the error bars are pending recheck (unfreeze gate). *(Correction 2026-12-06)*
- The point is not an extremum: V'(0) = +0.60 per unit s (about +1.8 per unit x) for SU(3), because Haar for SU(3) is skewed. [OWN-CALC]
- **Exactly solvable family (2D YM ⇔ heat kernel on the group).** For SU(2), p(x,t) = HK density × Haar (Brzoska eq. 10–11). [SRC for the form; OWN-CALC below, `haar_heat.py`, checked against a high-precision mpmath series at four values of t]
  - **a(t) ≥ 1 for every t scanned (0.003–6)**; the minimum over the scan is 1.0000005, reached at t ≈ 4.7 as it relaxes to Haar from above. a·σ² is not monotone in t: it peaks near 0.318 at ⟨x⟩ ≈ 0.38 (t ≈ 0.33).
  - Near Haar, with c_n ≡ ⟨χ_{n/2}⟩ (c₁ the fundamental loop expectation ×2, c₂ the adjoint loop expectation): **a ≈ 1 − 8c₂ + 4c₁² + …**. Check at t = 1: exact 1.031679, 3-term 1.031609. In the heat-kernel family c₁ = 2e^{−3t} and c₂ = 3e^{−8t}, so the positive 4c₁² term beats 8c₂ for all t. [OWN-CALC]
  - **What a < 0 would need** [OWN-REASON; the expansion is only valid near Haar]: a large adjoint-loop expectation, ⟨χ_adj⟩ ≳ 1/8 + c₁²/2, with the fundamental loop already small. Equivalently ⟨x²⟩ > 9/32 > Haar's 1/4, so weight pushed toward x = ±1 by more than Haar. This is the signature of centre-vortex-like, near-±1 structure (the Z₂ double well that our Polyakov-loop data show above T_c). For contractible loops in pure YM the adjoint loop obeys a perimeter law and decays (Brzoska §V, eq. 26 [SRC]); Stephenson's thick-vortex picture is also Haar-like at large size [SRC]. I found no evidence of a regime with large ⟨χ_adj⟩ and small ⟨χ_fund⟩.
- **Existing data vs the heat-kernel prediction** [OWN-CALC, `hk_compare.py`, `hk_compare_su2.csv`; reanalysis of our existing SU(2) CSV, no new runs]. For each informative SU(2) fixed-origin row with R ≥ 2 (57 rows), I fixed the single heat-kernel time from the measured ⟨x⟩ (⟨x⟩ = e^{−3t}) and fitted the heat-kernel density with the same window and weights as our pipeline.
  - 57 rows: 52 within 2σ, 55 within 3σ.
  - Of those, 35 are not Haar-dominated (⟨x⟩ > 0.03): 30 within 2σ, 33 within 3σ, mean pull −0.44, rms pull 1.33. By R: R = 2 mean offset −2.6% (17 rows), R = 3 +0.4% (12 rows), R = 4 −0.5% (6 rows).
  ~~- Reading: the SU(2) distribution of our bare loops follows the heat-kernel shape to a few percent with zero free parameters, which supports Brzoska et al.'s diffusion description. It also means "a > 0" is what that shape gives.~~ Reading (post hoc; no threshold was set before the comparison): with zero free parameters, 52 of 57 rows lie within 2σ of the heat-kernel shape, and the mean offsets by R are −2.6% to +0.4%. This is not a test of Brzoska et al.'s diffusion description. error bars pending recheck (unfreeze gate). *(Correction 2026-12-06)* Caveats: rms pull > 1 (errors may be slightly small, or there are small real deviations — Lohmayer–Neuberger find HK not exact at SU(29)); the quoted errors are the ones under the frozen recheck; SU(3) was **not** tested (it has no equatorial symmetry, and I did not compute the SU(3) heat kernel).
- **Large-N caveat** [OWN-REASON, supported by SRC 1805.11070's measured factorisation G_W ~ 1/N²]: as N grows, tr W/N concentrates and p(x) collapses to a point, so "the shape of p(x)" is an O(1)-width object only at small N. The Durhuus–Olesen physics lives in the eigenvalue density, not in p(x).

### 3.4 No theory predicts a sign; nobody motivated the observable — **TRUE, medium importance**
- [SRC] I found no paper that proposes a theoretical value or sign for V_eff''(0) of a Wilson-loop trace distribution. The Horak et al. fRG potential (2201.09747, read in an earlier session) is a potential in the field-strength variable, a different object. (The earlier audit already noted that Horak et al. do not report a sign.)
- [OWN-REASON] The "curvature at the origin" is motivated by an analogy with Landau-type effective potentials for order parameters. A Wilson loop is not an order parameter for a spontaneously broken symmetry at zero temperature, and no control parameter plays the role of temperature (this was already in the audit's reasons against a cusp).
- Absence of a published measurement is weak evidence about physics; it mostly shows nobody asked.

### 3.5 Fixed origin x = 0 is a convention; does a centre symmetry fix a'(0)? — **The convention matters; the centre argument does NOT apply to contractible loops**
- **The point x = 0 is not special for the loop trace** [OWN-REASON]. V'(0) ≠ 0 in general, so V''(0) is not a coordinate-invariant curvature. Using the angle ϑ (x = cos ϑ) instead of x, with the Haar (uniform-on-S³) measure, changes the "curvature at the equator" by exactly +1 for SU(2): V_ϑϑ = a_x + 1. [OWN-CALC, from p(ϑ) = p(x) sin ϑ]. A value a_x ∈ (−1, 0) would therefore flip sign with the measure. The same ambiguity arises for N, for the choice Re tr vs |tr|, and for the dimensionless normalisation (σ², window width, estimator).
- The relevant invariant statement is the density **relative to Haar**, f(x) = p/p_Haar; its log-curvature is zero for Haar and can be either sign.
- **Centre transformation.** [OWN-REASON, standard fact; not re-derived from a source here] A centre transformation multiplies all links crossing a hyperplane by z ∈ Z_N. A contractible loop crosses a hyperplane an even number of times with opposite orientations, so it is invariant. Hence contractible loops are not centre-charged, p(x) need not be symmetric, and ⟨W⟩ > 0 is allowed. Polyakov loops wind once and are charged, so their distribution is symmetric below T_c, as in 1307.6339 (Z₂ for SU(2)).
- **Check on our own numbers** [OWN-CALC]: V'(0) ≠ 0 everywhere informative: heat-kernel V'(0) = −0.199 at ⟨x⟩ = 0.05 (t = 1); SU(3) Haar V'(0) = +1.8 per unit x. So a'(0) = 0 is *not* forced.
- [SRC] Brzoska et al. impose reflection symmetry on the Fokker–Planck potential V(ϑ) in order to get adjoint screening and fundamental-loop asymptotics (eq. 20–25). That is a requirement on a drift potential in the *asymptotic* (t → ∞) distribution, where the odd part of p decays like e^{−λ̃₁ t}. It is not a symmetry of p at finite size. When dynamical quarks are present they discuss the symmetry being violated (eq. 27).

## 4. Ranking of reasons
1. **Ill-posed observable** (§3.5): fixed origin at a non-stationary point, measure-dependent value (+1 shift for SU(2)), estimator/window dependence, no invariant meaning.
2. **No continuum limit without smearing or flow** (§3.1): so the answer is a function of flow scale; our bare data are close to Haar partly for that reason.
3. **Haar and heat-kernel limits give a > 0** (§3.3): the sign question is trivially answered at both ends; a negative sign needs unusual adjoint-heavy structure at intermediate size.
4. **Statistics** (§3.2): resolving the deviation from Haar costs exponentially more at large loops; at small renormalised loops x = 0 is in the tail.
5. **No theory, nobody asked** (§3.4): the reason the gap exists, not why it is hard.

## 5. What a well-posed version would require (item 3)
1. **Observable.** Replace "V''(0)" by a clearly defined quantity. Candidates: (a) the full flowed p(x) compared to the HK (diffusion) prediction with one fitted time, reporting the deviation function; (b) a = V_rel'' for f = p/p_Haar; (c) if keeping a·σ², state the origin, measure, window and estimator. Report the sign only together with these choices. [OWN-REASON]
2. **Scale.** Flow time t = c·t0 and loop size R_c in physical units (García Vera–Sommer convention: c = 1/2, 1, 9/4, √t0 = 0.166 fm, R_c ≈ 0.33, 0.47, 0.70 fm), gauge group SU(3) (and SU(2) as a check), box L ≳ 1.55 fm. [SRC for convention, OWN-CALC for sizes]
3. **Continuum extrapolation.** At least three lattice spacings (for example a ≈ 0.10, 0.075, 0.05 fm, L/a = 16, 21, 31); the loop and the flow time kept fixed in fm.
4. **Statistics, estimate only.** [OWN-REASON; every input below is an assumption]
   - Our existing noise: 600 configs of 12⁴ (physical volume about 1.57 fm⁴) give ±0.005 on a·σ² for R = 4 (blocked bootstrap over configs, RESULTS.md:476; error method itself is part of the frozen recheck). Empirically δ(a·σ²) ≈ 28/√n_window across our SU(3) 12⁴ rows (rough, from the CSV).
   - A 1.55 fm box is 3.7× the volume; reaching ±0.004 per ensemble (so that a three-spacing extrapolation has about ±0.01) needs about 250 independent configs if the 0.5σ window around x = 0 is as populated as for Haar.
   - If the flowed loop is narrow, x = 0 is in the tail and the cost grows by 1/P(window). Heat-kernel SU(2) proxy [OWN-CALC]: ⟨x⟩ = 0.22, 0.41, 0.55, 0.74 gives window probability 0.277, 0.184, 0.091, 0.0068 (Haar 0.315), i.e. cost factors 1.1, 1.7, 3.5, 46. I do **not know** ⟨W⟩ for flowed SU(3) loops at these c (not read from 1805.11070's tables), so this factor is unquantified. The smallest-c point may be hopeless via x = 0 and better done as a shape comparison.
   - Roughly 250–11,000 independent configs per ensemble, nine ensembles (3 spacings × the c values can share one flow trajectory per config).
5. **Cost on this box, order of magnitude.** [OWN-REASON; `box` costs are estimates from our log]
   - Our code (pure numpy): ≤ 1.4×10⁻⁴ s per site-sweep, derived from run_su3_L12.log (4884 s for 500 + 2×600 sweeps on 12⁴, including loop measurements). Gradient flow integrated with RK3 (ε = 0.02, 3 force evaluations per step, each assumed ≈ 1 sweep) needs 310, 551, 1240 steps at a = 0.10, 0.075, 0.05 fm to reach c = 9/4. Flow dominates.
   - Pure-numpy estimate: 4×10⁴ core-hours even at the optimistic 250 configs (about 200 days on 8 cores), and 10⁵–10⁶ at the conservative end. **Not feasible.**
   - If a compiled code about 1000× faster were available (assumption, UNVERIFIED; I did not look for a specific free package or licence): about 40–2,000 core-hours, i.e. about 5–250 hours on 8 cores. **Feasible at zero money cost, but only after writing or obtaining and validating that code.**
   - **Exploratory single-spacing version** (a = 0.10 fm, L/a = 16, 250 configs, no continuum limit): about 600 core-hours with our numpy code, i.e. about 75 hours wall on 8 cores at full speed (about 3 days; the box paused repeatedly during the SU(2) scan, so expect longer). This would only test whether flowed p(x) tracks the heat-kernel shape. It would not answer the continuum question.
   - Zero-cost conditions: our own CPU only; no GPU, cloud or paid code. Pause risk: restartable jobs (we already know each job continues exactly where it stopped).

## 6. Verdict (item 4)
A combination, ordered by weight:
1. **Ill-posed as stated** (primary). The fixed-origin curvature of −log p at a non-stationary point is not invariant, and for bare lattice loops it has no continuum limit.
2. **Trivially answered at both ends.** Haar limit: a > 0 for SU(2) (exactly 1) and SU(3) (V_xx ≈ 6.8, a·σ² = 0.378, windowed 0.3925). Small-loop Gaussian limit: a > 0. The 2D/heat-kernel family: a ≥ 1 for SU(2) at all sizes scanned. ~~Our own 164 histograms agree (no informative negative fit), and for 35 non-Haar-dominated SU(2) rows the heat-kernel shape reproduces the measured a·σ² within a few percent.~~ Our own 164 histograms have no informative negative fit, and for 35 non-Haar-dominated SU(2) rows the heat-kernel shape is within 2σ in 30 cases (post hoc, no pre-set threshold; error bars pending recheck (unfreeze gate)). *(Correction 2026-12-06)*
3. **Genuinely unknown in one narrow place.** The continuum, flowed or smeared, SU(3) distribution at loop sizes of order 0.3–0.8 fm. Nobody I could find has published p(x) there. Expectation (reasoning, not data): positive a, approximately heat-kernel shaped, with deviations of the size Lohmayer–Neuberger saw for the eigenvalue density.
4. **Not "open because deep".** The "open" label in Y3 is better read as "no measurement exists and the quantity is not well defined", not as "an interesting competing hypothesis".

**What would be new if measured:** (i) a continuum-extrapolated, flow-defined distribution p(x; c) for SU(3) at fixed physical sizes, with the deviation from the heat-kernel form quantified (analogous to Lohmayer–Neuberger's SU(29) eigenvalue analysis, but for the single-trace distribution at N = 3); (ii) the first number for the sign and size of a relative curvature, however it turns out. A negative sign would be genuinely surprising: it would need a large adjoint-loop component with a small fundamental one, ~~which looks like centre-vortex physics~~ [OWN-REASON; no physical interpretation is attached] *(Correction 2026-12-06)*. Positive a would be a confirmation of the heat-kernel/Haar picture, not a discovery.

## 7. Corrections to our own prior statements
- "a·σ² = 0.406 ± 0.005 right on the random-matrix value" → it is +3% (2.7σ nominal) above the windowed Haar value 0.3925. The local Haar second derivative is 0.378. The earlier range "0.38–0.40" covers both estimators but not the data point.
- "Nearest papers are 1106.0974 and 1307.6339" → neither measures a contractible Wilson-loop trace distribution (volume-averaged plaquette at finite T; Polyakov loop / thermal Wilson-loop eigenvalues). The closest are Brzoska et al. hep-th/0412003 (distribution, SU(2)), Stephenson hep-lat/9807019 (distribution, SU(2)) and García Vera–Sommer 1805.11070 (flowed, continuum, moments only).
- The reach-limit remark "0.37 fm < 1/√σ" understated the problem: the bare loop is perimeter-dominated (§3.1).

## 8. Sources table
| ID | Source | Status |
|---|---|---|
| hep-th/0412003 | Brzoska, Lenz, Negele, Thies, "Diffusion of Wilson loops", PRD 71, 034008 | **VERIFIED** (full text read, §§I–VII) |
| hep-lat/9807019 | Stephenson, "Wilson loop distributions, higher representations and centre dominance in SU(2)" | **VERIFIED** (abstract, intro, §2 distribution, summary) |
| hep-th/0601210 | Narayanan, Neuberger, "Infinite N phase transitions in continuum Wilson loop operators", JHEP 03 (2006) 064 | **VERIFIED** (abstract, §2 overview and smearing, §2.3) |
| 0711.4551 | Narayanan, Neuberger, "Universality of large N phase transitions in Wilson loop operators in two and three dimensions", JHEP 12 (2007) 066 | **VERIFIED, partly** (abstract, intro, lattice sections by search; not every derivation) |
| 0709.4494 | Narayanan, Neuberger, Lattice 2007 proceedings | **VERIFIED, partly** (excerpts) |
| 0809.5049 | Narayanan, Neuberger, Lattice 2008 proceedings | **VERIFIED, partly** (excerpts: critical area t = 4, eq. 9–12) |
| 1109.6683 | Lohmayer, Neuberger, "Non-analyticity in scale in the planar limit of QCD" | **VERIFIED** (full short letter read) |
| 0810.1058 | Lohmayer, Neuberger, Wettig, "Possible large-N transitions for complex Wilson loop matrices", JHEP 11 (2008) 053 | **VERIFIED, partly** (abstract + intro) |
| 0904.4116 | Lohmayer, Neuberger, Wettig, "Eigenvalue density of Wilson loops in 2D SU(N) YM" | **VERIFIED, partly** (abstract + contents) |
| 1110.3522 | Lohmayer, Neuberger, "Continuous smearing of Wilson loops" (Lattice 2011) | **VERIFIED, partly** (one section) |
| 1805.11070 | García Vera, Sommer, "Large N scaling and factorization in SU(N) Yang–Mills gauge theory" | **VERIFIED** (abstract, §§1–2, §2.4, §5.1.2 excerpts) |
| 1106.0974 | Saito et al. (WHOT-QCD), PRD 84, 054502 | **VERIFIED, partly** (abstract + earlier session skim) |
| 1307.6339 | Smith, Dumitru, Pisarski, von Smekal, PRD 88, 054020 | **VERIFIED, partly** (abstract + intro + earlier session skim) |
| hep-lat/0108014 | Lüscher, Weisz, "Locality and exponential error reduction in numerical lattice gauge theory" | **VERIFIED, partly** (abstract and intro, the S/N statement) |
| 1006.4518 | Lüscher, "Properties and uses of the Wilson flow in lattice QCD" | **VERIFIED, partly** (abstract + excerpt) |
| 1510.07803 | Grozin, Henn, Korchemsky, Marquard, "Three-loop cusp anomalous dimension in QCD…" | **VERIFIED, abstract only**; used only to name the cusp anomalous dimension as the object that governs corner divergences |
| 2201.09747 | Horak et al. | Read in an earlier session (CUSP_LIT.md); not re-read now |
| Dotsenko–Vergeles, Nucl. Phys. B169, 527 (1980) | Perimeter and corner divergences of Wilson loops | **UNVERIFIED** (cited by hep-th/0601210 as ref. 13; no arXiv version) |
| Makeenko–Polikarpov–Veselov 1982; Belova et al. 1984 | Plaquette "spectral density" | **UNVERIFIED** (cited by Stephenson, refs. 9–10) |
| Durhuus–Olesen, Nucl. Phys. B184, 461 (1981) | Original large-N transition in 2D | **UNVERIFIED** (cited via the Narayanan–Neuberger and Lohmayer et al. papers only) |
| Polyakov (1980), Korchemsky–Radyushkin (1987) | Origin of cusp renormalisation | **UNVERIFIED** (not read; not needed for the argument) |
| Centre-transformation invariance of contractible loops | Standard textbook fact | **UNVERIFIED in a source read this session**; own reasoning, §3.5 |

## 9. Own calculations and scripts (all in `/workspace/wc-research/`, none in a repo)
- `haar_heat.py`: SU(2) Haar curvature, heat-kernel a(t), ⟨x⟩, V'(0).
- `su3haar.py`, `su3fit.py`: exact SU(3) Haar density of Re tr U, local and windowed curvature, moment checks.
- `hk_compare.py`, `hk_compare_su2.csv`: heat-kernel vs our existing SU(2) fixed-origin data (existing CSV, no new runs).
- The cost model in §5 and the window-probability proxy were run inline and are reproduced in this note's numbers.

## 10. Unfinished or unverified
- SU(3) heat-kernel / Casimir-scaling shape not computed; SU(3) conclusions rest on Haar and on our 78 histograms.
- ⟨W⟩ of flowed SU(3) loops at c = 1/2, 1, 9/4 not looked up; so the x = 0 tail penalty is unquantified.
- Whether any 2020s paper measures flowed single-loop distributions: my searches found none, but search coverage is limited.
- Error bars in `curvature_local_fixed_origin.csv` are the ones under the frozen error-bar recheck; the "within 2σ/3σ" statements inherit that. **Correction (2026-12-06):** the error-bar recheck is the unfreeze gate; it is not run before the freeze (Thomas, t59u).
