# A terminal support reduction for E32

22 December 2026 — release 86. [Preprint (PDF)](manuscript.pdf) · [LaTeX source](manuscript.tex) · [Exact replay](check-terminal.py).

The sign atlas for E32 forces every law that omits at least two sites of class A to be the unique earliest law in the A-mass order. If such a law is terminal in a minimal fixed-capacity downward trim, it is unique and the trim is SPN. Combined with the earlier terminal and order-free results, this covers 15 of 18 possible terminal omission orbits. Only q10, q18 and q34 remain to close the full E32 comparison.

Replay using Python's standard library: `python3 -I -B -S check-terminal.py`. The included exact v74 checker is an unchanged copy, used through its SHA-256-pinned sign atlas and floor-screen functions. `sha256sum -c SHA256SUMS` verifies the package.
