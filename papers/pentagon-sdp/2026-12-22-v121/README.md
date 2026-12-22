# Ordinary Gram comparison through eleven radial sites

All 61 maximal triangle-free graphs on eleven vertices admit ordinary Gram comparison at the original capacity for every independent link angle in \([\pi/2,\pi]\). The exact capacity-preserving padding argument extends the result to every smaller vertex count. A previously certified thirteen-site counterexample places the first failure within this metric class at either twelve or thirteen sites.

[Preprint PDF](manuscript.pdf) · [LaTeX](manuscript.tex)

## Proof appendices

- [Baseline: 34 nonbipartite and five complete bipartite parents](appendices/baseline.md)
- [Tangent-inertia bound](appendices/tangent-inertia.md)
- [E4](appendices/E4.md), [E7](appendices/E7.md), [E11](appendices/E11.md) ([exact replay guide](appendices/E11-replay.md))
- [E26](appendices/E26.md), [E30](appendices/E30.md), [E33](appendices/E33.md), [E34](appendices/E34.md)
- [E35](appendices/E35.md), [E36](appendices/E36.md), [E37](appendices/E37.md), [E38](appendices/E38.md)

## Previously published boxes

The eleven additional parent proofs are [E3](../2026-12-20-v27/README.md), [E9](../2026-12-20-v26/README.md), [E10](../2026-12-22-v114/README.md), [E12](../2026-12-20-v20/README.md), [E13](../2026-12-21-v62/README.md), [E14](../2026-12-20-v29/README.md), [E15](../2026-12-22-v120/README.md), [E16](../2026-12-22-v119/README.md), [E25](../2026-12-20-v28/README.md), [E32](../2026-12-22-v89/README.md) and [E39](../2026-12-20-v21/README.md). The upper bound is the [thirteen-site obstruction in release 12](../2026-12-19-v12/README.md).

## Exact reproduction

All scripts use standard-library Python. From this directory:

```sh
sha256sum -c SHA256SUMS
sh replay/run-all.sh
```

The certificates and proofs establish ordinary comparison, without requiring the comparison table to satisfy path inequalities.
