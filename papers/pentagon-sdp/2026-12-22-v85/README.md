# Original-capacity comparison for the three-site q50 omission

22 December 2026 — release 85. [Preprint (PDF)](manuscript.pdf) · [LaTeX source](manuscript.tex) · [Exact rational replay](check-donor.py).

The q50 omission orbit of E32 (two sites of B and one of F, or its reflection) satisfies ordinary Gram comparison at its original capacity for every independent physical weight and every residual pattern. The proof uses the original simplex minimum to control mixed-sign exterior directions; it does not require a second minimizing law or a uniform residual-ratio or live-weight restriction. A pressure-one enlargement removes the three live bridge sites from the donor maximization, and two exact interval checks handle the remaining opposite-singleton case. This completes the q50 scope left partial in releases 81–83; it does not complete the whole E32 parent.

To replay the rational inequalities with Python's standard library:

```sh
python3 -I -B -S check-donor.py
python3 -I -B -S check-control.py
sha256sum -c SHA256SUMS
```

The inputs and interval cover are specified in Section 3 of the manuscript. The preceding core bound and transfer results are in the immutable releases [81](https://github.com/isobed18/dots-maths/tree/f99f4514dea3ee645d4c2917b14ddd9b0534cf16/papers/pentagon-sdp/2026-12-22-v81) and [82](https://github.com/isobed18/dots-maths/tree/e426c8f258813a651462f5663bfaed467b04fdfa/papers/pentagon-sdp/2026-12-22-v82).

The exact physical control has live weight 443/200 and residuals (35,1,2)/1000 in B,B,F order, outside both release 83 regions. Its unit-pressure calibrated raw matrix is positive definite and establishes the same unique minimizing law for the original input.
