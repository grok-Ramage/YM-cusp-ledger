# Lattice QCD results for the cusp ledger

Pure SU(3) Yang–Mills lattice calculations provide the gauge-invariant, non-perturbative reference for the mass gap and for the curvature of Wilson-loop effective potentials. Full QCD (with dynamical quarks) is mentioned only where it affects the pure-gauge quantities of interest.

## 1. Glueball spectrum and mass gap

Continuum-extrapolated glueball masses in pure SU(3) gauge theory are positive and discrete. Representative values (Athenodorou & Teper, JHEP 11 (2020) 172 and related SU(N) studies):
- lightest scalar \(0^{++}\): \(m_{0^{++}}\approx 1.5\text{--}1.7\,\mathrm{GeV}\) (roughly \(3.4\sqrt{\sigma}\));
- tensor \(2^{++}\): approximately 50 % heavier;
- higher states follow with a clear gap above the lightest glueball.

These masses are extracted from the exponential decay of correlators of gauge-invariant operators built from Wilson loops or plaquettes. The existence of a strictly positive lightest mass is the lattice realisation of the mass gap \(\Delta m>0\). In the language of the ledger it corresponds to the system sitting on the gapped branch \(x_+>0\) of the effective potential.

## 2. String tension and area law

The static quark–antiquark potential rises linearly at large distance,
\[
V(R)=\sigma R+\cdots,
\]
with a positive continuum string tension \(\sigma\). Equivalently, large rectangular Wilson loops obey an area law
\[
\langle W(R,T)\rangle\sim\exp(-\sigma RT).
\]
The string tension sets the infrared scale \(\Lambda_{\rm QCD}\sim\sqrt{\sigma}\). For a Wilson loop of fixed physical size of order \(1/\sqrt{\sigma}\) the measure is concentrated on configurations whose centred loop moment \(x\) lies away from the free-theory value, producing a negative curvature \(a_L<0\).

## 3. Gluon condensate

Lattice determinations of the dimension-four gluon condensate \(\langle\frac{\alpha_s}{\pi}G^2\rangle\) yield values of order \(0.01\text{--}0.03\,\mathrm{GeV}^4\) after subtraction of the perturbative series (plaquette analyses, hyperasymptotic approximations). A non-zero condensate is the gauge-invariant counterpart of the non-trivial minimum found in the FRG background-field potential and of the infrared-finite Landau-gauge propagator. It supplies the scale that appears in the relation \(\Delta m\sim B^{1/4}\).

## 4. Ledger reading

| Lattice observable | Continuum status | Ledger implication |
|--------------------|------------------|--------------------|
| Lightest glueball mass | positive, discrete | gapped branch occupied |
| String tension / area law | positive \(\sigma\) | \(a_L<0\) for large loops |
| Gluon condensate | non-zero | non-trivial minimum of \(V_{\rm eff}\) |
| Landau-gauge \(D(0)\) | finite, non-zero | decoupling, consistent with \(a<0\) |

All pure-gauge lattice results examined are consistent with local structural instability of the symmetric point and with a positive mass gap. They remain subject to continuum and infinite-volume extrapolation; they do not by themselves constitute a truncation-free continuum proof.

## References
- Athenodorou & Teper, JHEP 11 (2020) 172 (SU(3) glueball spectrum).
- SU(N) continuum spectra, e.g. arXiv:2106.00364.
- Standard plaquette-based condensate extractions and large-volume Landau-gauge propagator studies.
