# Explicit calculations and definitions

## 1. Instanton measure for \(k=1\), \(N=2\)

The BPST instanton has eight collective coordinates: four translations \(z_\mu\), one size \(\rho\), and three orientations. The semi-classical one-instanton measure (t’Hooft) in pure SU(2) is
\[
 d\mu_1 = C\, d^4z\, \frac{d\rho}{\rho^5}\, \left(\frac{8\pi^2}{g^2(\rho)}\right)^4 \exp\Bigl(-\frac{8\pi^2}{g^2(\rho)}\Bigr)\, d\Omega\,,
\]
where \(d\Omega\) is the normalised Haar measure on the orientation group and \(C\) is a numerical constant.

One-loop running gives
\[
 \frac{8\pi^2}{g^2(\rho)} = \frac{22}{3}\ln\Bigl(\frac{1}{\rho\Lambda}\Bigr).
\]
The large-\(\rho\) integrand therefore behaves as
\[
 \rho^{7/3}\,\ln^4\Bigl(\frac{1}{\rho\Lambda}\Bigr)\,d\rho.
\]
The integral grows like \(\rho^{10/3}\) up to any infrared cutoff. The one-loop formula itself ceases to be valid at \(\rho\Lambda\sim 1\), where the coupling reaches the Landau pole and the logarithm changes sign. The divergence is therefore the point at which the semi-classical approximation stops being reliable, not a property of the continuum theory. The translational and orientational integrals remain finite.

## 2. Normal form: pitchfork or fold

Dropping the linear term reduces the cusp to the pitchfork
\[
 V=\tfrac14 x^4+\tfrac12 a x^2.
\]
A pitchfork requires a \(\mathbb{Z}_2\) symmetry \(x\to -x\). No such symmetry has been identified for the collective coordinate used in the ledger. Without it, a generic one-variable potential near a degenerate critical point contains a cubic term and is a fold. A cusp appears only when that cubic coefficient is also tuned to zero by a second independent control parameter. No such pair of knobs is identified at zero temperature.

Pure Yang–Mills at zero temperature and infinite volume has no tunable control parameter; \(\Lambda\) only sets the overall scale. Driving a curvature negative requires an external knob. The ledger must name one: temperature, volume, quark mass, or the renormalisation-group scale \(k\).

## 3. Dilaton potential

The standard effective potential is of the form \(\phi^4\ln(\phi/\Lambda)\). It is non-polynomial, so it is not a normal form. Near its minimum the potential is analytic and admits a Taylor expansion, but that expansion describes a stable minimum with positive curvature, not a degenerate critical point. The mapping onto a cusp or pitchfork remains unjustified.

## 4. Definition of \(x\): volume-averaged rate function

A single centred plaquette fails the sign test. Because \(x\) is defined by subtracting its own mean, \(\langle x\rangle=0\) by construction. For any unimodal distribution the rate function \(V_{\rm eff}=-\log\mu(dx)\) is minimised near the mean, so \(a=\partial_x^2 V_{\rm eff}(0)>0\) automatically (for a Gaussian, \(a=1/\mathrm{Var}(x)\)). The origin is defined to be the vacuum; the curvature cannot detect an instability. In addition a single plaquette is dominated by ultraviolet fluctuations.

Repair: use a volume-averaged operator
\[
 \bar P=\frac1V\sum_P\frac12\operatorname{Re}\operatorname{Tr}\,U_P
\]
and the large-deviation rate function
\[
 V_{\rm eff}(x)=-\lim_{V\to\infty}\frac1V\log p(\bar P=x).
\]
In infinite volume this rate function is convex, so its second derivative at any interior minimum is non-negative. A flat region is the signature of a first-order transition (Maxwell construction): the finite-volume rate function is non-convex and its infinite-volume limit is the convex hull. This is the standard lattice description of the deconfinement transition. A genuine signal appears only when a control parameter is varied.

> **Measured (2026-12-05):** the centring statement above is borne out. Sample-centred a·σ² is positive in all 164 local-loop histograms (SU(2) 86, SU(3) 78), range 0.241–0.833; fixed-origin fits at x = 0 give no informative negative value ([RESULTS.md](https://github.com/grok-Ramage/YM-cusp-ledger/blob/694db19abe4c5c81d9b83fbe93db810d1ea74379/RESULTS.md) §1, §2, §2d, §7e). The Polyakov-loop curvature with origin P = 0 fixed by centre symmetry does change sign at deconfinement (§3, §7).


The centred reference point must be a symmetric configuration of a physical symmetry, not the sample mean. A concrete realisation is the Polyakov loop at finite temperature: the \(\mathbb{Z}_N\) centre symmetry defines the symmetric point, the control parameter is \(T\), and the symmetric point is unstable above \(T_c\) and stable below it. That sign change is already established. At zero temperature the centre symmetry is unbroken in the confined vacuum, so the natural symmetric point is already the vacuum. An unstable symmetric point would require a different symmetry or a different control parameter. Whether an analogous structure exists at zero temperature remains open.

## Ledger implication

See the frozen status table.
