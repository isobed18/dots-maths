# E15 ordinary Gram comparison at original capacity

The manuscript closes the full independently weighted eleven-site E15 radial link. It proves the final seven support profiles without selection and combines them with the fourteen previously verified terminal profiles. The theorem is ordinary and at the original capacity; it makes no path-strengthened claim.

- `manuscript.pdf` / `manuscript.tex`: statement and proof.
- `check-e15-census.py`: 83 labeled degree-legal supports, 21 profiles.
- `check-B-zero.py`: pinned release 113, 1,024 unrestricted B-zero cut tests.
- `check-e15-all-common-pairs.py`: exact common-core inverse-pair inequalities.
- `check-q773-q260-doff.py`: five exact D-off sign banks, 512 orthants, 446 unrestricted strict forms, two aggregate-order exclusions, and 66,304 exact clipped vertices.
- `SHA256SUMS`: package manifest.

The four checkers require only Python’s standard library. Run with `python3 -I -B -S CHECKER.py`. The last checker covers all seven final profiles through the sign templates in the manuscript.
