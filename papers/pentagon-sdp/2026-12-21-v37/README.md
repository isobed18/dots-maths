# The exact-A0 branch of the three-omission problem in E13

Preprint · 21 December 2026 · İshak Bedir Yorgancı. Mathematical and computational assistance: OpenAI Codex.

[PDF](manuscript.pdf) · [LaTeX](manuscript.tex) · [Exact replay](e13-exact-A0-replay.tar.gz) · [SHA-256](SHA256SUMS)

This release proves ordinary Gram comparison at the original capacity for the E13 terminal law omitting A0 and the two C sites when A0 is exact and both C sites have positive residual. Full relative relabeling leaves 714 signed three-law charts: 678 exact integer dual exclusions and 36 opposite-F exclusions. The case of positive A0 residual is not covered. The total closed E13 terminal orbits remain 12/21, and full eleven-site ordinary coverage remains 56/61.

Extract the archive and run `sh replay/replay.sh`. The checker needs Python 3 and Node.js, not a numerical solver or network access. It uses the earlier E13 sign wall and the double-C endpoint and middle estimates from releases 30, 35 and 36.
