# Reproducibility

Run `node replay.cjs` (Node.js with BigInt support; no package installs). The replay checks the projected cut and deletion classification, 14,287 bipartite-support intersections (12,098 distinct), the relevant cap-sum arithmetic and the three exact scalar contradictions. The manuscript supplies the structural reduction. The replay is not an all-family solver.

For a fresh PDF, use XeLaTeX on `full-type6.tex` with Latin Modern Roman and Latin Modern Math installed. `SHA256SUMS` describes the distributed originals; a rebuilt PDF need not be byte-identical.
