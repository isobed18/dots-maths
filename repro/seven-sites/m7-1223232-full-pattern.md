# Complete planar balanced-split proof for occupation 1223232

**Proposition.** Suppose fifteen Euclidean labels occupy seven distinct sites with multiplicities \((1,2,2,3,2,3,2)\) in proper convex cyclic boundary order, up to rotation or reversal. If the actual high-chord numerator \(H=27D-735S\ge0\), one actual consecutive seven-label far block has strictly positive balanced score for every legal nearer-cap tie allocation. This concerns [Tomar v5 §10.2, Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), not unrestricted \(m=7\).

## Exact route and finite covers

Index the original supports from 0 through 6 in canonical cyclic order. The distance \(d\) is the listed unchanged anchor chord and \(\alpha\) is the length of the moved seam.

| Move | Anchors | Reduced anchored chart | \(q\) in \(\alpha/d\le1/q\) | H-loss factor | Bisections |
|---|---|---|---:|---:|---:|
| 4→3 | 0,3 | 122532 | 14 | 378 | 48,954 |
| 4→5 | 1,5 | 223521 | 14 | 378 | 54,758 |
| 1→0 | 0,4 | 323232 | 14 | 486 | 66,568 |
| 2→3 | 3,6 | 523212 | 14 | 486 | 49,948 |
| 1→2 | 2,5 | 432321 | 15 | 594 | 51,941 |
| 6→5 | 2,5 | 232512 | 14 | 594 | 56,327 |
| 0→6 | 1,4 | 223233 | 20 | 270 | 52,400 |

The exact route follows by half-Crofton. The 21 original circular cut masses are nonnegative with positive total \(S/2\); they express each distance and \(H/2\) linearly. Under failure of all seven rows, every linear row \(q\alpha-d\) is nonnegative, as are \(H/2\), the cut masses, and all Euclidean Ptolemy differences. The [detached exact archive](m7-1223232-exact.tar.gz) gives a positive sum of 18 Ptolemy rows and 80 products of nonnegative linear rows. All 231 homogeneous quadratic coefficients are strictly negative, ranging from \(-939797318897\) to \(-81472162\). This contradicts positive total cut mass. Some actual \(q\alpha<d\) is therefore available. Independent polarization checks every coefficient from exact weighted distances.

For six charts the [directional cover](m7-1222323-full-pattern.md) with original pooled focal and post-cut high-chord bounds already completes. Per-start/count directional allowances and the restored cap-gap intervals are computed for the actual indicated lift, not for a presumed nearer assignment in the collapsed polygon. All admissible actual counts, including those made possible by ties, remain enclosed. Every accepted score for one block is strict for those counts. The original move marks the only possibly displaced support in the restored aperture and six-run disk tests. Source generation, outward coordinates, exact leaf vectors and UBSan replay are pinned in the archive.

The hard chart 432321 uses an extra actual spatial predicate. Its unique directed move is 1→2. After normalized placement of the surviving anchors at \(O=(0,0)\) and \((1,0)\), the original support order is \([0,1,2,3,4,5,U]\) in the reduced-site numbering; the counts in that order are \((2,3,2,3,2,1,2)\). The restored site \(U\) is immediately before \(O\), on the lower arc of the chosen clockwise coordinates. This gives the enclosing displacement rectangle \([-epsilon,epsilon]\times[-epsilon,0]\), with \(\epsilon\) the exact outward grid pad for \(1/15\). This enclosure follows from the unchanged survivor chord and convex cyclic order; it is not a guess of the sign of either horizontal displacement.

On a fixed reduced-coordinate box the predicate partitions that entire rectangle into dyadic closed rectangles as necessary, subdividing the restored coordinates only. A rectangle is discharged by a strict impossibility (outside the allowed displacement disk, impossible clockwise orientation, or negative upper bound on actual \(H\)), or by a certified positive block using all seven original support coordinates. The actual nearer-cap gap intervals retain each possible original consecutive count; if those intervals contradict monotonicity, the rectangle is impossible. Otherwise the predicate bounds \(7E_k\) with its integer cap-linked distance row for every retained count at one chosen actual start. Endpoint signed inequalities are strict when they remove counts, so no tie is lost. An inability to certify one subrectangle makes the whole predicate fail rather than silently accept it. The chosen start may vary across rectangles; every actual restored input is in at least one of them. This is direct original geometry, not a deduction from the collapsed score for these extra accepts.

All arithmetic is directed on the integer \(2^{40}\) grid, with wide determinant and disk tests. The exact checks use the route-specific normalized denominators and H losses, plus strictly necessary initial lens restrictions. All seven UBSan replays finish with no unresolved or capped leaves and 380,896 bisections. In particular the hard 432321 chart closes at the tighter \(1/15\) ratio forced by the verified polynomial; earlier ⁠\(1/14\) and scalar-only capping attempts are not part of this proof. This proves the stated occupation, not the full fifteen-label conjecture.
