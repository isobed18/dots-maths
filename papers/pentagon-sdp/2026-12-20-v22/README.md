# Ordinary Gram comparisons for six pentagon blow-ups

English preprint, 20 December 2026. İshak Bedir Yorgancı, with mathematical and computational assistance from OpenAI Codex.

For the short-link pentagon blow-up with class sizes `(1,m,3,1,1)`, every independent physical angle table has an ordinary Gram comparison at its original capacity for every integer `5 <= m <= 10`. The eleven-site case `m=5` was released in v21; this release adds one full parent box at each order twelve through sixteen. The result does not claim every parent at these orders, a path-strengthened comparison, a change to the first failure bracket, or the case `m=11`.

- [PDF](full-pentagon.pdf), [English source](full-pentagon.md), [LaTeX](full-pentagon.tex)
- [Exact replay](check-pentagon.py), [SHA-256 manifest](SHA256SUMS)

Run `python3 check-pentagon.py` with the standard library, without `-O`. It exhausts all relevant sign cuts by complement symmetry and class permutations, checks the strict tangent slices by exact integer elimination, and verifies the rational row-bound constants. The proof in the preprint is needed in addition to the replay.
