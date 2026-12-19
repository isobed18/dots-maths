# Reproducibility

Run `python3 repro/check-supported-rows.py` with the Python standard library. The script checks the scalar inequalities at both cap endpoints for row counts 3–200 and reconstructs exact rational Gram tables. The supported-row routine is generalized from the release 7 checker; it verifies original-input trial energy, matching principal Gram blocks, the glued table and all paid pairs, rather than reading solver tolerances. The small-flank and thin-flank checks solve exact orthant contact laws and verify full shifted PSD by rational elimination. The theorem for continuous inputs and arbitrary dimensions is analytic; the examples are regression checks, not finite substitutes for the proof.

Verify the PDF and text inputs with `sha256sum -c SHA256SUMS`. The PDF was built with XeLaTeX and Latin Modern fonts. 

