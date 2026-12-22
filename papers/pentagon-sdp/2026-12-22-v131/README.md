# Singleton residual repair and symmetry-compressed family certificates

This preprint closes three full independently weighted twelve-site maximal triangle-free links, S71, S88 and S102, for ordinary Gram comparison at the original capacity.

- S71: 32 compatible families; 31 signed-row exclusions and one stable-sign singleton-residual deletion.
- S88: 70 families; exact generalized singleton screen and signed-row exclusions.
- S102: 82,493 families; 16 simultaneous floor patterns, 65 certified pair/floor orbit representatives expanding to 368 instances, covering every family.

The canonical parent numbering is that of Release 125. The full-parent cover is 67/147.

Run the standard-library exact proof replay (may take a few minutes):

```sh
python3 -I -B -S replay/check.py
sha256sum -c SHA256SUMS
```

The manuscript uses English throughout; no numerical optimizer is needed for the replay.
