# Reproducibility

From this directory, use Python 3's standard library:

```sh
sha256sum -c SHA256SUMS
python3 -B repro/check-three-class-gram.py
```

The checker constructs rational supported inverse trial laws, tests the edge minors, fills the residual path with rational Gram entries, restores the pivot, and explicitly lifts and corrects the fine Gram. It replays 378 examples (156 with at least one scaled input row), including unequal flanks, single and multiple matching marks, and verifies all required long and short entries. It checks exact positivity by fraction arithmetic. The finite replay is not the proof of the unbounded class-size statement.

The PDF is A4, with Latin Modern serif and math fonts. The LaTeX source uses XeLaTeX and standard Pandoc template packages.
