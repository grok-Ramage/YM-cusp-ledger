# Explicit calculations and definitions

## 1. Instanton measure for \(k=1\), \(N=2\)

The BPST instanton has eight collective coordinates: four translations \(z_\mu\), one size \(\rho\), and three orientations. The semi-classical one-instanton measure (t’Hooft) in pure SU(2) is
\[
 d\mu_1 = C\, d^4z\, \frac{d\rho}{\rho^5}\, \left(\frac{8\pi^2}{g^2(\rho)}\right)^4 \exp\Bigl(-\frac{8\pi^2}{g^2(\rho)}\Bigr)\, d\Omega\,,
\]
where \(d\Omega\) is the normalised Haar measure on the orientation group (volume of SU(2) is finite and does not affect the divergence) and \(C\) is a numerical constant.

One-loop running gives
\[
 \frac{8\pi^2}{g^2(\rho)} = \frac{22}{3}\ln\Bigl(\frac{1}{\rho\Lambda}\Bigr)
\]
(with \(b_0=11N/3=22/3\)). Substituting yields an integrand that behaves at large \(\rho\) as
\[
 \rho^{b_0-5}\,d\rho = \rho^{7/3}\,d\rho\,.
\]
The integral \(\int^\infty \rho^{7/3}\,d\rho\) diverges in the infrared. The divergence enters solely through the running of the coupling inside the exponential and the prefactor; the translational and orientational integrals are finite (or regulated by a finite volume). This is the explicit origin of the caveat.

## 2. Requirements of the cusp normal form

The cusp
\[
 V(x;a,b) = \frac14 x^4 + \frac12 a x^2 + b x
\]
requires
- a single state variable \(x\),
- two independent control parameters \((a,b)\),
- a quartic coefficient that remains positive (so that the potential is bounded below).

If only a single control parameter is available (the linear term absent or identically zero), the normal form reduces to the pitchfork \(V=\frac14 x^4 + \frac12 a x^2\). The ledger currently supplies, at best, a sign for a curvature that can be identified with \(a\). No entry supplies an independent linear coefficient \(b\). The correspondence is therefore to a pitchfork, not to a cusp. The terminology in the ledger is corrected accordingly.

## 3. Dilaton potential

The standard effective potential for the dilaton (or glueball interpolating field) that encodes the trace anomaly is of the form
\[
 V(\phi) \propto \phi^4\ln(\phi/\Lambda)\,,
\]
or a similar non-polynomial expression. It is not a polynomial of degree four with a fixed positive leading coefficient. Mapping it onto the cusp (or pitchfork) normal form is therefore not justified; the functional forms do not match. The dilaton entry, if retained, must be marked as a different potential.

## 4. Precise definition of \(x\)

Fix one computable definition:
\[
 x = \frac{1}{2}\operatorname{Re}\operatorname{Tr}\, U_P - \Bigl\langle\frac12\operatorname{Re}\operatorname{Tr}\, U_P\Bigr\rangle
\]
on a lattice, where \(U_P\) is the plaquette in a fixed plane (or a small Wilson loop of fixed size). Then
\[
 a = \partial_x^2 V_{\rm eff}(0)\,,\qquad V_{\rm eff}(x) = -\log\mu(dx)
\]
names a concrete object: the curvature of the effective potential obtained by pushing the lattice measure forward under this centred plaquette operator. All subsequent statements about \(a\) refer to this definition unless a different operator is explicitly substituted.

## Ledger implication

- Instanton line: IR divergence exhibited by the explicit integral.
- Normal form: pitchfork (only one control parameter available).
- Dilaton: non-polynomial; not a cusp/pitchfork.
- \(x\): centred plaquette moment, as above.
