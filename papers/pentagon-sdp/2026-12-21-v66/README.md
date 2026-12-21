# The three-site omission in the eleven-site E10 radial link

[Manuscript (PDF)](manuscript.pdf) · [LaTeX source](manuscript.tex)

We prove ordinary Gram comparison at original capacity whenever an E10 minimizing law omits exactly the three-site class B, with no restriction on the residuals. The proof uses residual-weighted centering, a three-by-three Z-matrix, and exact control of its two-site principal submatrices.

The manuscript also proves a sufficient B-only companion criterion for the separate A ∪ C omission, and gives an exact threshold for a signed coefficient box in an alternative centering repair. Neither the full A ∪ C sector nor the full E10 link is asserted.

Replay with Python 3, standard library only:

- \`python3 check-deletion.py\`: 512 deletion forms; four exact quadratic-field boundary cases and 412 clipped rational vertices.
- \`python3 check-wall.py\`: alternate centering and the four-omission companion criterion; two banks of 1,024 sign forms.

Verify release files with \`sha256sum -c SHA256SUMS\`.
