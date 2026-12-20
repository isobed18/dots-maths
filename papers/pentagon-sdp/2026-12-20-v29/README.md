# Original-capacity Gram comparison on the E14 radial link

Preprint, 20 December 2026. İshak Bedir Yorgancı, with mathematical and computational assistance from OpenAI Codex.

The unit-radial eleven-site pentagon blow-up `(2,3,3,1,2)` has ordinary Gram domination at its original simplex capacity for every independent assignment of physical link angles. This is one full parent and brings the ordinary eleven-site maximal-parent cover to **56/61**. No new path result, threshold change, or priority claim is made.

- [Preprint PDF](manuscript.pdf)
- [LaTeX source](manuscript.tex)
- [Exact replay: geometry and earlier orbits](e14-replay-core.tar.gz)
- [Exact replay: terminal orbit 1025](e14-replay-orbit1025.tar.gz)
- [Exact replay: terminal orbit 1033](e14-replay-orbit1033.tar.gz)
- [SHA-256 checksums](SHA256SUMS)

Extract all three archives into the same clean directory and run:

```sh
sh replay-e14.sh
```

Verification needs Python 3, Node.js, a shell, and standard archive/byte tools. It does not use an optimization solver or the network. Individual modules are scoped; the top-level success message requires the full terminal assembly.
