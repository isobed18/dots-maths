# Reproducibility

Keep `replay.cjs` and `multipliers.json.gz` together and run `node replay.cjs` (Node.js with BigInt and its built-in gzip library; no external dependencies). Default replay does not run a solver and does not write files. It checks the cut census, geometric one-edge caps and terminal arithmetic stated in the paper. The manuscript supplies the reduction to the finite cases.

The gzip file contains 899 routing/combination records. Seven preliminary rows defer to stronger product relaxations; the remaining 892 records certify contradictions with nonnegative multipliers. The replay reconstructs all rows and verifies the integer margins; its printed margins for the first-level systems use denominator (10^{18}), and the product-system margin uses denominator (10^{21}).

For a fresh PDF build, use XeLaTeX with Latin Modern Roman and Latin Modern Math installed. The Markdown can also be converted with Pandoc using `markdown+tex_math_single_backslash`. `SHA256SUMS` describes the distributed originals; a rebuilt PDF is not expected to be byte-identical.
