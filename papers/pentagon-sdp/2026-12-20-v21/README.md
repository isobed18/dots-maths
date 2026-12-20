# Full independent-angle E39 ordinary comparison

Preprint, 20 December 2026. İshak Bedir Yorgancı, with mathematical and computational assistance from OpenAI Codex.

For the eleven-site pentagon blow-up with class sizes `(1,5,3,1,1)` (E39), ordinary Gram comparison holds at the original capacity throughout the full physical box of independently varying link angles. The proof orders minimizing laws by their mass on four sites and then clears residuals by an edge-trim argument. It adds one maximal parent to the full-box cover (now 52 of 61). It does not prove path-strengthened comparison, the least failure order, or other parent boxes.

- [PDF](full-e39.pdf), [Markdown](full-e39.md), [LaTeX](full-e39.tex)
- [Exact replay](check-e39.py), [SHA-256 manifest](SHA256SUMS)

Run `python3 check-e39.py` (standard library only; do not use `-O`). The checker constructs the specified graph and, using an integer sign screen, verifies all 1,024 balanced tangent forms and the 180 adverse full-tangent cuts. It also checks the rational residual contraction constant. Read the accompanying analytic proof: the checker is not a replacement for the transport and minimum-trim arguments.
