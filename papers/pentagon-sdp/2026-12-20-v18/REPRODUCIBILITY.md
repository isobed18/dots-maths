# Reproducibility

Place [geometry.cjs](geometry.cjs), [replay.cjs](replay.cjs), and [multipliers.json.gz](multipliers.json.gz) in one directory. Verify all release files against [SHA256SUMS](SHA256SUMS), then run:

```sh
node replay.cjs
```

The replay needs only Node.js. It recomputes the sign and deletion census, chart exclusions, finite interval reductions, and 298 exact nonnegative-integer certificates. No optimizer, randomness, or network access is used. Its final line is `{"integerFarkas":298,"status":"PASS"}`.
