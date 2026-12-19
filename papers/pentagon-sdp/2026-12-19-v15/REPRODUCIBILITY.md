# Reproduction

Run both commands from this release directory:

```sh
python3 -B geometry.py
node replay.cjs
```

No dependencies or LP solver. The Python script checks the exact tangent cuts, weak deletions, inherited slabs, and previous-release intersections. The Node default replay reconstructs the necessary contact systems and checks pre-stored normalized nonnegative rational multipliers. The 668 stored records are in the gzip file next to the verifier. Seven preliminary records lead to tighter McCormick tests. The script checks strict BigInt margins, not a floating optimizer's conclusion. The optional `--record` mode searches for candidate multipliers by floating simplex and overwrites the gzip; it is not needed for verification.

Expected outputs include:
- opposite: 32 interval exclusions
- pure: 240 support/sign pairs, 960 expanded charts, 12 final certificates; minimum 32133112855308721 at scale 10^18
- triple (opposite interior): 2700 charts, 39 early survivors, 37 certificates; minimum 37408964955935581 at scale 10^18
- twoMixed: 320 support/sign pairs, 1280 charts, 201 and 197 interval/cut survivors, seven product refinements; minima 4072256628303885 at scale 10^18 and 5953449251864830246 at scale 10^21
- sameInterior: 1728 charts, 415 certificates; minimum 16459553569034052 at scale 10^18
- release 14: 14287 intersections (12098 distinct graphs), all strictly PD on the tangent

`sha256sum -c SHA256SUMS` verifies the immutable package. The PDF uses XeLaTeX and Latin Modern; rebuilt PDFs can differ in metadata.
