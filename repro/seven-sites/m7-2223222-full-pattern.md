# Complete planar balanced-split certificate for the 2223222 support pattern

**Proposition.** Let fifteen Euclidean labels occur in proper convex cyclic boundary order, at seven distinct supports with multiplicities \((2,2,2,3,2,2,2)\), up to rotation and reversal. Let \(D\) be the sum of the unordered pair distances and \(S\) the perimeter. If \(H=27D-735S\ge0\), there is one actual consecutive seven-label far block with **strictly positive** balanced score for every legal nearer-cap tie allocation, in the sense of [Tomar v5, §10.2](https://hexagonmath.org/pdf/2612.00226v5#page=57). There is no short-edge, thickness, cap-angle, or chosen-count premise. This is one complete seven-support pattern, not all seven-support patterns or the unrestricted case \(m=7\).

## 1. Preferred adjacent contractions

Number the supports \(0,\ldots,6\) in the displayed cyclic order, and denote the edge length from \(i\) to \(i+1\bmod7\) by \(\alpha_i\). For each edge use the following indicated two-label contraction, with anchor length \(d_i\) between the listed unchanged supports. Dihedral reindexing of a reduced chart does not alter distances or the legal score.

| \(i\) | Move | Surviving anchor supports | Reduced chart | \(k_i\) |
| --- | --- | --- | --- | ---: |
| 0 | 0 to 1 | 1, 4 | `232422` | 16 |
| 1 | 1 to 2 | 2, 5 | `223422` | 16 |
| 2 | 2 to 3 | 3, 6 | `222522` | 18 |
| 3 | 4 to 3 | 0, 3 | `222522` | 18 |
| 4 | 5 to 4 | 1, 4 | `223422` | 16 |
| 5 | 6 to 5 | 2, 5 | `232422` | 16 |
| 6 | 0 to 6 | 3, 6 | `322422` | 16 |

These are the particular anchored charts in the [directional transfer certificate](m7-directional-transfer-compression.md), whose [detached four-chart replay](m7-directional-transfer-compression-exact.tar.gz) uses those denominators. If \(k_i\alpha_i\le d_i\) for any row, that certificate applies to the original polygon. In particular it restores the moved support before using its direct positive aperture or seam tests, and incorporates all possibly legal **original** counts in score transfer. No claim about preserving closer-cap counts on collapse is used.

## 2. The Ptolemy routing identity

Use half-Crofton cut weights \(w_{lr}\ge0\) on the 21 intervals \([l,r)\subset\{0,\ldots,6\}\), \(0\le l<r\le6\). A cut and its complement represent the same bipartition. Almost every line meets a convex polygon boundary along two separating crossings or has no separating effect; hence the weights are nonnegative and express each distance as the sum of the weights separating its two endpoints. This also holds for weak cyclic boundary order, either directly or by the same cut formula on the closure. The sum of the weights is \(S/2>0\). For the smaller number \(j\in\{1,\ldots,7\}\) of labels on either side, the coefficient of that weight in \(H/2\) is
\[
 h_j=\frac{27j(15-j)-1470}{2}.
\]
Indeed it contributes to \(j(15-j)\) unordered pair distances and to two cyclic perimeter edges.

Suppose no preferred contraction is available, so all seven linear rows \(F_i=k_i\alpha_i-d_i\) are positive. It is enough to refute the even weaker system with \(F_i\ge0\). Its nonnegative linear rows are \(H/2\), the seven \(F_i\), and the 21 individual cut weights. Each of the 105 Euclidean Ptolemy quadratic differences is also nonnegative: for every four distinct supports, each sum of two of the three pair-products of distances is at least the third.

The [exact multiplier packet](m7-2223222-ptolemy-exact.tar.gz) supplies positive integer coefficients on 16 such Ptolemy rows and 75 products of nonnegative linear rows. In the linear products at least one factor is among \(H/2,F_0,\ldots,F_6\). Fully expanded in the 21 cut variables, **every one** of the 231 degree-two monomial coefficients is negative: the maximum coefficient is \(-194434822\). The weighted sum is therefore strictly negative whenever some \(w_{lr}>0\), but each selected row or product was nonnegative. This contradiction proves that some \(F_i<0\), so the corresponding directional certificate applies, in fact with strict normalized slack in the routing inequality. Its all-legal original-score guarantee finishes the proof.

The archive contains the positive integer multiplier list, its exact Python expansion checker, and the receipt. Floating-point linear programming served only to discover the multiplier vector; it is not used by the verifier or by the proof. The routing argument alone identifies a contraction in the circular Ptolemaic relaxation. The subsequent positive-score statement uses the Euclidean directional charts, not a claim that every metric in that relaxation has a positive split. No assertion about other occupations follows.
