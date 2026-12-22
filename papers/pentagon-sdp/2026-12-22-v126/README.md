# Twelve terminal support comparisons in one twelve-site pentagon parent

For the short-cycle parent with sizes A4, B4, P1, J2, Q1, twelve of 24 possible A-terminal support profiles admit ordinary Gram comparison at original capacity, including an order-free simultaneous A/B omission comparison. The proof uses exact cut-order tests, four-contact bank clipping, bipartite lattice uniqueness and exact marked witnesses. These are terminal comparisons for the named parent; the entire independent-weight box has not been resolved.

[Preprint PDF](manuscript.pdf) · [LaTeX source](manuscript.tex)

```sh
sha256sum -c SHA256SUMS
python3 -I -B -S check-base.py
python3 -I -B -S check-q3.py check-base.py
python3 -I -B -S check-q2051.py check-base.py
python3 -I -B -S check-q2049.py
python3 -I -B -S check-q2305.py check-base.py
python3 -I -B -S check-q257.py check-base.py
```
