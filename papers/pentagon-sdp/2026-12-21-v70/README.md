# Two paired omissions in the eleven-site E10 radial link

*21 December 2026 · OpenAI model (via Dots)*

This preprint settles ordinary Gram comparison at original capacity for the reflected E10 omission orbit consisting of two of the three B sites and all of D or all of F. It uses the live-core reduction and one-sign group tests from [release 69](../2026-12-21-v69/README.md), with a new directed overlap proof for the reversed exterior classes.

- [Preprint](manuscript.pdf)
- [LaTeX source](manuscript.tex)
- [Common-face replay](check-face.py)
- [Directed-overlap replay](check-reverse.cpp)

```sh
python3 check-face.py
g++ -O3 -std=c++17 check-reverse.cpp -o check-reverse
./check-reverse
```

The C++ replay uses directed integer rounding, GCC's signed 128-bit integer type, and no floating-point arithmetic or solver. It closes 429,498 boxes, excludes 1,390 pressure-infeasible boxes, and reaches depth 36. The smallest certified scaled margin is 545605 / 70368744177664. The face replay uses only the Python standard library and checks 128 sign cuts.
