# A single residual class for an eleven-site Gram repair

Preprint, 21 December 2026 (release 45). When the E13 terminal law omits
two A sites and the singleton D, any putative obstruction has an actual
strongest-edge witness with positive D mass and residuals confined to B.
The article closes all singleton terminal charges, including both twin A
choices by one-law deletion, and gives a quantitative balanced-residual
comparison criterion. The remaining mixed-charge cases are open. The
full E13 terminal orbit and parent counts stay 14/21 and 56/61 respectively.

- [Preprint PDF](manuscript.pdf) and [XeLaTeX source](manuscript.tex)
- [Solver-free replay archive](e13-q521-replay.tar.gz) and [SHA-256 manifest](SHA256SUMS)

```sh
sha256sum -c SHA256SUMS
mkdir -p replay
tar -xzf e13-q521-replay.tar.gz -C replay
cd replay
sha256sum -c SHA256SUMS
python3 -B -S five-cell.py
python3 -B -S projected-wall.py
python3 -B -S singleton-A.py
```

The three scripts check five scalar cells, 1,024 projected-wall forms, and
1,980 clipped tangent forms over ten singleton shelves. For the inherited
local pair boxes, use the [release 31 verifier](https://github.com/isobed18/dots-maths/tree/b22e8c81ed425c9d19da808554e099298e9f0e44/papers/pentagon-sdp/2026-12-20-v31).
