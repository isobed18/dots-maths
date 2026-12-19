# Reproduction

Run `python3 -B check.py` with Python 3 and no dependencies. It enumerates 4095 supports at each of seven rational centers, verifies global and deleted-face minima, exact integer negative witnesses, strict tangent-deletion tests, every subcut endpoint of each noncentral cut-supported box, and the ten slab deletion tests. It checks the seven adverse cut masks at a rational overcap. The main argument gives the stability and positive semidefinite comparison conclusions from those finite computations. Only the ordinary comparison is asserted.

Verify the immutable material with `sha256sum -c SHA256SUMS`. The PDF was compiled with XeLaTeX and Latin Modern; rebuilds may change PDF metadata.
