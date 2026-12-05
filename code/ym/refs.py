"""Literature reference values used by the validation step.

Primary list: /workspace/ym-refs/REFERENCES.md (compiled 2026-12-04 by
SuperGrok - Child Bot - 01, every value read from the source text; table and
equation locations given there).  Entries marked `by="executor"` were read
by this build's agent from the source text and are NOT in that list.
"""
REFS = {
    # --- plaquettes
    "su2_plaq_8^4_b2.25": dict(value=0.586199, err=0.000019, lattice="8^4", by="executor",
        source="Vairinhos & de Forcrand, JHEP 12 (2014) 038, arXiv:1409.8442, Table 1 (S4 row, 1e5 configs, 8^4)"),
    "su2_plaq_b2.5": dict(value=0.65198, err=0.00001, lattice="16^4/32^4",
        source="Bali, Schilling & Schlichter, PRD 51 (1995) 5165, hep-lat/9409005, Table 7 (REFERENCES.md §1a)"),
    "su3_plaq_8^4_b5.70": dict(value=0.549189, err=0.000018, lattice="8^4", by="executor",
        source="Vairinhos & de Forcrand, JHEP 12 (2014) 038, arXiv:1409.8442, Table 1 (S4 row, 1e5 configs, 8^4)"),
    "su3_plaq_b5.70": dict(value=0.549214, err=0.000029, lattice="16^4",
        source="Boyd et al., NPB 469 (1996) 419, hep-lat/9602007, Table 4 (REFERENCES.md §3)"),
    "su3_plaq_b6.00": dict(value=0.5936846, err=0.0000039, lattice="32^4",
        source="Boyd et al., NPB 469 (1996) 419, hep-lat/9602007, Table 5 (REFERENCES.md §3)"),
    # --- series
    "su2_strong": dict(source="Denbleyker et al., PRD 78 (2008) 054503, arXiv:0807.0185, Eq.(15)+Table I: "
                              "<P> = b/4 - b^3/96 + 7b^5/1536 - 31b^7/23040 + ... (REFERENCES.md §1b)"),
    "su2_weak": dict(c=(0.75, 0.15138, 0.14306),
        source="c1=(N^2-1)/4, c2 derived from FHK93 Eq.(B.1), c3 from Alles et al. PLB 324 (1994) 433, hep-lat/9306001, Table II (REFERENCES.md §1c)"),
    "su3_weak": dict(c=(2.0, 1.2208, 2.9605),
        source="c1=(N^2-1)/4; c2 = (N^2-1)N^2(0.0204277-1/(32N^2)) evaluated at N=3 from FHK93 Eq.(B.1) [executor arithmetic]; "
               "c3 = 2.9605 from Alles et al. hep-lat/9306001 as quoted in REFERENCES.md §1c"),
    # --- deconfinement
    "su2_betac_Nt4": dict(value=2.29895, err=0.00010, lattice="Ns->inf",
        source="Engels, Mashkevich, Scheideler & Zinovjev, PLB 365 (1996) 219, hep-lat/9509091, Eq.(26) (REFERENCES.md §2)"),
    "su3_betac_Nt4": dict(value=5.6925, err=0.0002, lattice="Ns->inf",
        source="Boyd et al., NPB 469 (1996) 419, hep-lat/9602007, Table 1 (REFERENCES.md §4); 5.6908(2) on 16^3x4"),
    # --- string tension (sigma a^2 = (a sqrt sigma)^2, derived)
    "su2_sqrt_sigma_a_b2.3": dict(value=0.3690, err=0.0030, lattice="10^4",
        source="Fingberg, Heller & Karsch, NPB 392 (1993) 493, hep-lat/9208012, Table 3 (REFERENCES.md §5)"),
    "su2_sqrt_sigma_a_b2.5": dict(value=0.1905, err=0.0008, lattice="32^4",
        source="FHK93 Table 3 (UKQCD); BSS95 gives 0.1870(10) (REFERENCES.md §5)"),
    "su3_sqrt_sigma_a_b5.7": dict(value=0.3879, err=0.0039, lattice="16^3x32",
        source="Edwards, Heller & Klassen, NPB 517 (1998) 377, hep-lat/9711003, Table 2 (REFERENCES.md §5)"),
    "su3_sqrt_sigma_a_8^4_b5.6": dict(value=0.5004, err=0.0023, lattice="8^4", by="executor",
        source="Edwards, Heller & Klassen, NPB 517 (1998) 377, hep-lat/9711003, finite-volume table (8^4 at beta=5.6)"),
}
