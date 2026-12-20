# Reproducibility

Download the numbered parts next to this file. Verify the individual [SHA-256 checksums](SHA256SUMS), concatenate the parts in lexicographic order into the replay archive, and extract it:

```sh
sha256sum -c SHA256SUMS
cat e12-complete-replay.tar.gz.part-* > e12-complete-replay.tar.gz
tar -xzf e12-complete-replay.tar.gz
sh replay-complete/replay.sh
```

The replay uses Python 3.10+, Node.js 22+, and a POSIX shell. It regenerates the support inventory, interval boxes, sign charts and final exact systems. It verifies sparse nonnegative integer/rational combinations without an optimizer or network access. The terminal line is `PASS FULL PHYSICAL E12 ordinary Gram comparison`.

The new replay handles the overlapping strips from (1/4) to (3/8) and from (.35) to the physical cap. For the already-published low range use the [independent release 19 replay](https://github.com/isobed18/dots-maths/tree/6a599139c00dc7a7498723c9fd7808c615760eb2/papers/pentagon-sdp/2026-12-20-v19/).
