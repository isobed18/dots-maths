# Complete planar balanced-split proof for the 1222323 support pattern

**Proposition.** Suppose fifteen Euclidean labels on seven distinct sites have multiplicities \((1,2,2,2,3,2,3)\), up to cyclic shifts and reversal, in proper convex cyclic boundary order. Let \(D\) sum unordered pair distances, let \(S\) be the perimeter, and let \(H=27D-735S\). If \(H\ge0\), there is one actual consecutive seven-label far block with strictly positive balanced score for every legal nearer-cap tie allocation, in [Tomar v5 §10.2, Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57). There is no short-edge or given-count premise. This is one occupation, the third fully certified here; it is not unrestricted \(m=7\).

## 1. Exact route selection

Index the original sites 0 through 6 in the displayed order. In each row let \(\alpha\) be the length of the specified moving edge and \(d\) the distance between the surviving anchor pair. The seven routes, listed in the archived multiplier order, are:

| Edge begins at | Move | Surviving anchors | Anchored reduced chart | Denominator \(q\) |
|---:|---|---|---|---:|
| 4 | 5 to 4 | 1, 4 | `222531` | 16 |
| 6 | 0 to 6 | 3, 6 | `232422` | 20 |
| 5 | 5 to 6 | 2, 6 | `223512` | 16 |
| 0 | 1 to 0 | 0, 4 | `322323` | 16 |
| 2 | 2 to 3 | 3, 6 | `432312` | 16 |
| 3 | 3 to 4 | 0, 4 | `122523` | 16 |
| 1 | 1 to 2 | 2, 5 | `423231` | 16 |

Half-Crofton gives a nonnegative vector of 21 circular cut masses, modulo complement, with sum \(S/2>0\). Distances are their separating sums. The coefficient of a width-\(w\) cut in \(H/2\) is \((27w(15-w)-1470)/2\). Suppose every displayed route is unavailable, even with the inclusive failures \(q\alpha-d\ge0\). The seven failures, \(H/2\), and the individual cut masses are nonnegative linear rows. Every Ptolemy difference is nonnegative for the actual Euclidean four-point metric.

The [exact routing archive](m7-1222323-routing-exact.tar.gz) records 19 Ptolemy rows and 89 products of the nonnegative linear rows, all with positive integer multipliers. Their sum is a homogeneous cut polynomial with all 231 monomial coefficients strictly negative, between \(-632702837926\) and \(-14141966\). This contradicts the positive total cut mass, so at least one \(q\alpha<d\). Exact direct expansion and independent scalar polarization both give the stated coefficients. The algebraic step does not by itself give any score bound.

## 2. Planar directional chart proof

Apply a routed contraction, preserving the label positions. The precise chosen lift for the corresponding reduced chart is generated from the original support order, moved tranche, and survivor anchor pair. Each reduced order uses anchors in slots 0 and 3. All seven original routes, the width-seven separating cuts, and the indices in the restored six-run test are explicitly checked. The singleton move uses \(q=20\); the other moves relocate two labels and use \(q=16\). The [directional replay](m7-1222323-directional-exact.tar.gz) pins the generated C++ and checks seven finite closed interval covers.

The [directional transport method](m7-directional-transfer-compression.md) applies to the selected original lift, with new coefficients computed from exactly its six changed cut types. In particular the per-start/per-count score lower subtracts a valid directional allowance for the same algebraic count; the collapsed configuration need not have that count as a legal nearest-cap assignment. Asymmetric gap bounds preserve every possibly legal actual count, including exact ties. Convex cyclic monotonicity makes charges the same for tied allocations with equal counts. Every accepted score is strictly positive on the selected original block for all of these counts. The remaining geometry cases are the restored aperture and restored six-run/seam tests, evaluated for the actual points. The moved-to support used for disk padding is determined from the original lift rather than guessed from the new multiplicity; this matters for `322323`, where the target's reduced multiplicity is three. These tests use only the chosen contraction and leave the unchanged survivor anchors in place.

Two safe original-high-chord tightenings accelerate the cover:

1. **Original focal budget.** For a surviving nonanchor \(Y\), the lens excess \(\tau_Y=(|OY|+|BY|-d)/2\) equals the mass of original cuts isolating \(Y\) from both anchors. For any chosen subset, the checked original cut inequalities give \(B_0\sum_Y\mathbf1_{Y|OB}\le21\mathbf1_{O|B}-g_c+M_0\mathbf1_{\mathrm{seam}}\). Thus \(\sum_Y\tau_Y/d\le(21+M_0/q)/B_0\). Individual bounds give outward initial ellipses; pooled bounds reject boxes only if even the lower endpoints exceed the necessary pooled bound for every allowable lift.
2. **Post-cut high-chord bound.** For each lifted changed-cut type, place its line mass into its resulting collapsed cut. Within a nontrivial post-cut class the sum of incoming changed mass is at most the observable collapsed cut mass. The maximum high-chord increment over that class therefore bounds the total increment after integrating the same line measure. Trivial post-cuts have nonpositive increment here and can be dropped for an upper bound. Reject only if the directed upper bound on *actual* high chord is negative for every lift. This is separate from the weaker normalized \(H_0\ge-H_{\mathrm{loss}}\alpha\) screening used by the base chart.

Both filters follow necessary conditions, so they cannot silently substitute an abstract cut metric for real convex-order geometry. Each covers all true placements even if the two predicates retain different placements on a box; ignoring that logical intersection can only weaken rejection.

| Reduced chart | \(q\) | \(H_{\rm loss}\) | Exact bisections | Max depth |
|---|---:|---:|---:|---:|
| `222531` | 16 | 378 | 29,241 | 46 |
| `232422` | 20 | 270 | 27,799 | 30 |
| `223512` | 16 | 378 | 31,836 | 30 |
| `322323` | 16 | 486 | 34,619 | 31 |
| `432312` | 16 | 486 | 58,320 | 66 |
| `122523` | 16 | 486 | 46,730 | 34 |
| `423231` | 16 | 594 | 51,279 | 40 |

The exact grid scale is \(2^{40}\), with outward \(\lceil2^{40}/q\rceil\) for the movement. The largest initial original lens excess ratio is \(139/320<1/2\); all normalized coordinates therefore lie in the rectangles with \(-1/2\le x\le3/2\), \(|y|<1\), up to outward grid rounding. This is substantially inside the range used for the prior directed Taylor arithmetic. The high-chord post-cut rows have absolute pair coefficients below 3,000, and the new pooled rational comparison is made in wide arithmetic. All seven replays ran with undefined-behavior sanitization and completed, totaling 279,824 bisections. A cap or unresolved box is not counted as success. Any actual eligible route from Step 1 is therefore certified by Step 2. The theorem concerns this occupation only; in particular, the earlier five-route `3213312` remains unresolved.
