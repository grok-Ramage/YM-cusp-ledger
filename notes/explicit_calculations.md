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
A pitchfork requires a \(\mathbb{Z}_2\) symmetry \(x\to -x\). No such symmetry has been identified for the collective coordinate used in the ledger. Without it, a generic one-variable potential near a degenerate critical point contains a cubic term and is a fold (or a cusp once a second control parameter is restored).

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
In infinite volume this rate function is convex, so its second derivative at any interior minimum is non-negative. A genuine signal of instability appears only as a flat region or a first-order structure at finite volume, and only when a control parameter (temperature, volume, …) is varied.

The centred reference point must be a symmetric configuration of a physical symmetry, not the sample mean. A concrete realisation is the Polyakov loop at finite temperature: the \(\mathbb{Z}_N\) centre symmetry defines the symmetric point, the control parameter is \(T\), and the symmetric point is unstable above \(T_c\) and stable below it. That sign change is already established. Whether an analogous structure exists at zero temperature remains open; the ledger does not yet supply it.

## Ledger implication

- Instanton line: infrared growth of the one-loop measure, terminating where the approximation breaks down.
- Normal form: pitchfork only if a \(\mathbb{Z}_2\) is present; otherwise a fold. A physical control parameter must be named.
- Dilaton: non-polynomial; local expansion is stable.
- \(x\): volume-averaged rate function (convex in infinite volume). Polyakov-loop example supplies a known sign change with temperature.
