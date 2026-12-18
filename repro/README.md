# Reproduce the proof certificates

Companion to [the preprint](../papers/odd-cycle-complements/paper.pdf). Check the downloads with `sha256sum -c SHA256SUMS.txt` from this directory before extracting them.

## Appendix A: MAX(8) through MAX(13)

[Download the finite certificates](appendix-a-finite-certificates.tar.gz). In an empty working directory, extract the archive and run `sh verify-finite.sh` with Python 3. The script checks all eleven sectors with integer arithmetic. The `finite/` directory also contains the separate NumPy integer checkers. Use the same data file and width argument as in `verify-finite.sh`.

## Appendix B.5: Balanced split

[Download the audits](appendix-b5-balanced-audits.tar.gz). In the extracted `balanced/` folder, run `python3 strip-audit.py`, `python3 sharpened-audit.py` and `python3 independent-audit.py`. This is the original balanced tail starting at m = 347. The Version 2 extension to m = 75 is checked separately below.

## Appendices B.6–B.7: Diameter-chain proof

[Download the certified diameter-chain proof bundle](b7-ptolemy-certificate.tar.gz). Its README describes the two suffix-radial audits, the 202 normalized rectangle checks and the independent 251-rectangle reconstruction. It includes the rational inputs and checkers; numerical Cholesky only proposes factors, and exact row residuals determine acceptance.

For an end-to-end direct integer check of the normalized boxes after extraction:

```sh
OPENBLAS_NUM_THREADS=1 python3 normalized_ptolemy.py normalized-ptolemy-cert.json 202
```

The preprint proves the geometric statement without spectral assumptions. The graph-tensor exponent interpretation retains Tomar’s hypotheses.

## Appendix B.8: Nonuniform balanced cover

[Download the balanced-split proof bundle](b8-balanced-certificate.tar.gz). The README gives exact replay commands. The bundle checks the nonuniform perimeter cover, independent parameter coverage, the angular integral, and two height-conditioned quadratures. It requires Python 3 and NumPy, and no network access. This proves the balanced split from m = 75, not the conjecture at every size.


## Appendices B.9–B.12: balanced tail from 38 and pentagons

[Download the Version 3 exact proof bundle](b9-b12-balanced-v3.tar.gz). The bundle pins the m = 40 parent chart and the m = 39 and m = 38 patches by SHA-256, proves the strip in two exact quadratures, reconstructs exact parent energies, replays the patch, independently checks real-parameter coverage, and verifies the pentagon identities. See README.txt in the archive. The m = 39 guard applies conditionally under the high-chord assumption. No numerical optimizer is required for replay.

## Appendix B.13: exact finite tail from 37 down to 27

[Download the exact tail bundle](b13-tail-v4.tar.xz). It supplies eleven
size-specific replays, their pinned rational chart data and the
finite-count geometric strip checkers. The README gives the replay order.
The larger-size base cases remain in the Version 3 bundle above. The
newest certificate starts the unrestricted tail at 55 labels (`m = 27`).

## Appendices B.14 and B.15: heptagons and nonagons

[Download the Crofton and Euclidean certificates](b14-b15-crofton-v4.tar.gz).
Run the standard-library Python checkers in the two certificate
directories as described in the README. The checks verify integer
polynomial identities, not a numerical sample. Both cases allow
coincident labels, all closer-cap ties, and the closed high-chord boundary.

## Appendices B.20 and B.23: eleven and thirteen labels

[Eleven-label fixed certificates](balanced-hendecagon-b20.tar.gz) and
[thirteen-label fixed certificates](balanced-tridecagon-b23.tar.gz).
Verify each archive manifest and use its README. Both contain only
standard-library integer replays and mathematical material. They cover
the closed high-chord boundary and a common split for all closer-cap
ties. The thirteen-label archive also checks the separate quantitative
far-chain length bound; the original integer multipliers are unchanged.

## Appendix C: fifteen labels on small supports

[Exact replay instructions and checksums](seven-sites/README.md) for the bounded-support case and six seven-site occupations. These are not an unrestricted fifteen-label proof.
