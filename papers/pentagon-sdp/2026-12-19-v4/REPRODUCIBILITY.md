# Reproducibility

The proof for unbounded class sizes is analytic. Python 3's standard library suffices for the auxiliary exact rational checks:

```sh
sha256sum -c SHA256SUMS
python3 -B repro/check-equal-fan.py
```

The script verifies rational scalar bounds and twelve Gram examples for the equal-size fan: sizes 3, 4, 5 and 13 on each nonsingleton shore, with one mark to the singleton and common/distinct columns on the other shore, or two marks to the singleton and one opposing mark. These finite cases are regression checks, not a substitute for the proof's uniform estimates.

The checked PDF uses Latin Modern fonts on A4. The LaTeX source can be compiled with XeLaTeX and the standard Pandoc LaTeX template dependencies; the Markdown remains readable separately.
