# Full comparison for two double-A omissions of E15

Actual q1025 and q1029 minimizing laws give ordinary Gram comparison at original capacity throughout the physical D–F coefficient range, extending the weak-coupling result of release 113. This closes both omission orbits without terminal-order assumptions, bringing the E15 terminal ledger to 14/21.

[Preprint PDF](manuscript.pdf) · [LaTeX source](manuscript.tex)

```sh
python3 -I -B -S check-weak-DF.py
python3 -I -B -S check-full-DF.py
python3 -I -B -S check-full-DF-q1025-q1029.py
python3 -I -B -S check-independent-q1025-q1029.py
sha256sum -c SHA256SUMS
```
