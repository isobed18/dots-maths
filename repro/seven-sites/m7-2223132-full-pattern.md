# Complete planar balanced-split proof for seven-site occupation 2223132

**Proposition.** Let fifteen Euclidean labels lie in proper convex cyclic boundary order on seven distinct sites of multiplicities `2223132` up to dihedral equivalence. Let \(D\) be the sum of their unordered pair distances, \(S\) their perimeter, and \(H=27D-735S\). If \(H\ge0\), then an actual seven-label far block has strictly positive balanced score simultaneously for every legal nearer-cap tie allocation, in the framework of [Tomar, *Euclidean Prices for Tensors and Graphs*, v5 §10.2, Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57). This is a second complete seven-support occupation, not the unrestricted \(m=7\) case.

## 1. Exact routing with no assumed short edge

Use the canonical order with supports 0 through 6 and let \(\alpha_i\) denote the length of the edge beginning at site \(i\). For each edge, choose a directed full-site move and two surviving anchor sites, whose distance is \(d_i>0\):

| Edge | Collapse | Surviving anchors | Anchored chart | Denominator \(q_i\) |
|---:|---|---|---|---:|
| 0 | 0 to 1 | 1, 4 | `132423` | 18 |
| 1 | 1 to 2 | 2, 5 | `313422` | 18 |
| 2 | 2 to 3 | 3, 6 | `222513` | 18 |
| 3 | 4 to 3 | 0, 3 | `222432` | 20 |
| 4 | 4 to 5 | 1, 5 | `222432` | 20 |
| 5 | 6 to 5 | 2, 5 | `222513` | 18 |
| 6 | 6 to 0 | 0, 3 | `313422` | 18 |

Half-Crofton gives nonnegative circular cut weights on the 21 support intervals \([l,r)\), modulo taking complements. The sum of the weights is \(S/2>0\); a cut of width \(w\) contributes a coefficient \((27w(15-w)-1470)/2\) to \(H/2\). Thus every geometric distance, normalized failure row \(q_i\alpha_i-d_i\), and \(H/2\) is linear in the cut weights. All Ptolemy differences from four distinct supports are nonnegative.

Suppose all seven failures \(q_i\alpha_i-d_i\ge0\). The [routing packet](m7-2223132-routing-exact.tar.gz) chooses 19 Ptolemy differences and 69 products of the nonnegative linear rows (high chord, the seven failures, and individual cut weights). Positive integer weights on these 88 terms produce a quadratic whose coefficients on all 231 cut monomials are strictly negative: their extrema are \(-939736678210\) and \(-339265213\). Nonnegative inputs with positive total mass give a strictly negative value, contradicting the sum of nonnegative terms. Therefore some \(\alpha_i/d_i<1/q_i\). The check expands the integer coefficients exactly. Independent polarization at unit and paired-unit cut vectors gives the same coefficients. No floating-point search is part of this verification.

## 2. Exact distinct lifted charts

For the routed edge, move either the indicated two-label tranche or, on edges 3 and 4, the indicated **single label**. The atlas uses the same lines before and after the move. Only the line mass \(\alpha_i\) through the six cuts separating the moved site from its destination can change. For each such cut the exact bit calculus evaluates \(H_0-H\), differences of the algebraic score at every original start and fixed count \(k=0,\ldots,7\), the change of each signed cap gap, and the motion flags for focal and cap distances. No legalization of the collapsed count is assumed. E.g. the high-chord deterioration is at most \(486\alpha_i\) in the three two-label charts and \(216\alpha_i\) in the singleton chart. The loss bounds and asymmetric gap brackets are regenerated and checked by an independent scalar formula in the [directional packet](m7-2223132-directional-exact.tar.gz).

The surviving anchors are unchanged, and in each pinned reduced order at positions 0 and 3 they separate every reduced width-seven cut. Thus the normalized half-Crofton budget of [the preceding directional proof](m7-directional-transfer-compression.md) applies with outward budgets 35, 35, 35 and 27. Use exact grid \(2^{40}\), outward \(\lceil2^{40}/q_i\rceil\), and upper bounds on \(H_0\) to reject only boxes below the corresponding allowed negative high-chord value. No symmetry pruning is used. The exact checker tests all potentially legal original counts and requires a strictly positive margin after their directional allowances. At ties, reordering zero-gap labels to a prefix with the same count preserves the mixed charge on the actual convex arc.

The alternative restored-aperture and restored six-run checks are transfers on the **actual** vertices. Only one site was moved to a neighbor, so the unique reduced support of multiplicity at least four is the only one whose disk-radius term needs padding. The certified six-label run and its one-label extension preserve the two complementary cap indices, independently of collapse. The largest actual support multiplicity is three, so a certified angular block has a nonconstant internal path. This is why the same strict aperture or seam proof applies even when the moved tranche is a singleton. All seven lifted reindexings, width-seven separation, six-run index conditions, directional gap intervals, and 8,640 independent pre/post scalar evaluations are checked in the packet.

| Reduced anchored chart | Required ratio \(\alpha_i/d_i\) | Bisections | Maximum depth |
|---|---:|---:|---:|
| `132423` | \(\le1/18\) | 111,082 | 41 |
| `313422` | \(\le1/18\) | 86,021 | 43 |
| `222513` | \(\le1/18\) | 77,493 | 35 |
| `222432` | \(\le1/20\) | 30,222 | 34 |

All four closed interval runs complete, with exactly 304,818 bisections and zero undefined-behavior sanitizer errors; the full leaf counts and exact source bytes are pinned. Each accepted score box gives a single block for all legal original allocations; each rejected box fails a necessary hypothesis. Since Step 1 supplies an eligible route without any short-edge premise, these charts prove the proposition. The Ptolemy argument alone is a routing theorem in a relaxation; the strictly positive actual split uses planar convex-order geometry in Step 2.
