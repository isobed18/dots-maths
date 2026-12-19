# Reproducibility

Use Python 3 with its standard library:

```sh
sha256sum -c SHA256SUMS
python3 -B repro/check-two-full-rows.py
python3 -B repro/check-zero-payment-rectangle.py
python3 -B repro/check-simultaneous-transport.py
```

The first script verifies 264 exact fine Gram examples for two full rows, including 148 with inactive-tail edits and 196 with the right trial selected. It rechecks actual-input trial energy and both additional singleton contacts. It also verifies 78 balanced all-short Grams. The second script verifies 12,928 exact fine Gram examples with zeroed subrectangles, singular separators and supported trial laws. The third script verifies 216 fine Gram examples with simultaneous transports and 1,032 zero contrast-paid cells across their three other quadrants. The finite checks corroborate but do not replace the analytic proofs.

The PDF uses A4 and Latin Modern text and math fonts. The LaTeX source builds using XeLaTeX and standard Pandoc template packages.
