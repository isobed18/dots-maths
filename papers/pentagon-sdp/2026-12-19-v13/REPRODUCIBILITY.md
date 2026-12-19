# Exact reproducibility

Run `python3 -B check.py` with no external dependencies. The checker reconstructs the eight labeled representatives by exhaustive graph census, then validates 2048 tangent sign-cut pencils per type. It uses integer Bareiss inertia tests, twelve exact determinant evaluations per critical polynomial, and quadratic-field arithmetic for the physical endpoint. Every critical factor and endpoint mask is listed in the manuscript. The checker also verifies the type-4 deletion masks and the mutually exclusive unstable-coordinate profiles at the physical endpoint. The bipartite case and the subsequent copositive repair are analytic.

Run `sha256sum -c SHA256SUMS` to check the archived bytes. The PDF uses XeLaTeX and Latin Modern. Rebuilt PDFs may have different timestamps and identifiers.
