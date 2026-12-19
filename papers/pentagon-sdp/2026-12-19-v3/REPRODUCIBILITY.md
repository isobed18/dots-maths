# Reproduction notes

The statements concern ordinary SDP at the original input normalization. The programs below use exact Python standard-library arithmetic. Run them from `repro/`.

| Check | Command | Verified scope |
| --- | --- | --- |
| Three-edge support census | `python3 -B check-case-cover.py` | 18,018 supports across feasible ordered shore sizes, with the elementary contrast bounds |
| Singleton source, target of size three | `python3 -B c5-three-paid-sn-three-site-star.py` | 84 occupancies, 99 tetrahedra, deepest subdivision 5 |
| Singleton source, larger target | `python3 -B c5-three-paid-singleton-source-large-target.py` | 126 occupancies; one sorted tetrahedron for each |
| Path with a size-two shore | `python3 -B c5-three-paid-fork-size-two.recovered.py` | 50 reflected and 126 ordered occupancies; 72 + 235 dyadic boxes |
| Path cover audit | `python3 -B audit-fork-leaf-cover.py` | Same 176 occupancies and 307 leaves; writes a regenerated `leaf-cover.json` |

The path program imports its adjacent exact-arithmetic helper `c5-common-singleton-mixed-through13.py`. The audit regenerates `leaf-cover.json` with SHA-256 `0b840d45d44f2787b91531d801c5e00dc73fec71730620b75ce437d23c6a9b19`. The JSON is not needed as an input.

The equitable ingredient, at-most-two comparison, nonsingleton-source star, and rational fourteen-site witness are unchanged from [release 1](../2026-12-19-v1/REPRODUCIBILITY.md). Run that release's block-constant and fourteen-site exact checks to reproduce the inherited numerical components. [The main note](one-rectangle-three-pairs.md) provides the reductions; [the exact supplement](proofs/exact-completions.md) describes chart acceptance. Digests of this release's inputs and outputs are in [SHA256SUMS](SHA256SUMS).
