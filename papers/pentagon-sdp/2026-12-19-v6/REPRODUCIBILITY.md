# Reproducibility

Use Python 3's standard library:

```sh
sha256sum -c SHA256SUMS
python3 -B repro/check-transport-and-stars.py
```

The script verifies 486 exact fine Grams for prescribed-margin transport, weighted full rows and proper stars (174 with a clipped singleton input row). An additional 22 Grams exercise simpler full-row cases. The general joint-trial checker builds another 216 fine Grams and checks the supported trial energies on the actual inputs, glue overlaps, full-row inequalities and the additional opposite singleton contact; that contact is clipped in 71 cases. These 724 exact rational replays corroborate the analytic proof; they are not an exhaustive check of unbounded sizes.

The PDF uses A4 and Latin Modern fonts; its LaTeX is buildable with XeLaTeX and standard Pandoc template packages.
