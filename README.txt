Three Repetitions Suffice
========================

This package contains the revised complete manuscript and the numerical
certificate for its concrete RAA bounds.

Manuscript
----------

    RAA_EMSM_simplified.tex
    RAA_EMSM_simplified.pdf

The LaTeX file is self-contained: its bibliography is embedded, and it does
not require external figures. It uses ACM's acmart class with sigconf,
review, and anonymous options. Compile with a normal TeX installation:

    latexmk -pdf RAA_EMSM_simplified.tex

Alternatively, run pdflatex until all cross-references have stabilized.

Numerical verification
----------------------

From the certificate directory, run:

    python -m pip install -r requirements.txt
    python reproduce.py

The only Python dependency is mpmath==1.3.0. See certificate/README.txt for
the individual checks and generated result files. The verifier evaluates
the proved bounds; it does not sample codes.

The recorded complete run checks:

* All 27 upper-bound parameter choices against 2^(-21).
* All nine repetition-two lower bounds against 0.0114.
* The integer noise weights and the displayed noise table.
* The exact moderate-weight sums for r=3 and r=4.
* The signed-walk identities against an independent integer recurrence.
* The retained entropy certificate: 176 rectangles, 704 interval corner
  checks, and exact coverage of all 568 required cells.

The complete proofs, arithmetic rules, and reproduction procedure appear
in the paper. REVISION_NOTES.txt describes the structural changes.

The recorded logs and numerical outputs are included. Reproduction updates
those generated files but leaves the entropy rectangles unchanged.
