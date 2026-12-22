# Full original-capacity Gram comparison for E10

Every allowed independent link coefficient of the eleven-site E10 radial link admits ordinary Gram comparison at original capacity. The proof closes the two final selected full-B support types (q5 and q261), completing the seven-case ledger of release 92. This brings the maximal-parent ledger to 59 of 61.

[Preprint PDF](manuscript.pdf) · [LaTeX source](manuscript.tex)

Exact standard-library replay:
```sh
python3 -I -B -S check-selected-q5.py
python3 -I -B -S check-selected-q261.py
sha256sum -c SHA256SUMS
```

The two verifiers share the immutable order checker from release 90; their weight certificates are supplied alongside them. The q5 replay also certifies all 98 ordered coexistence exclusions used by the q261 atlas.
