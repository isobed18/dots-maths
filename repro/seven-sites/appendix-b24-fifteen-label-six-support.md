# B.24. Closed high-chord fifteen-label polygons on at most six support sites

**Proposition.** Let fifteen Euclidean labels be in convex cyclic boundary order, with at most six distinct support sites. Write \(D\) for their unordered pair-distance sum and \(S\) for their perimeter. If \(27D-735S\ge0\), some consecutive seven-label far block has nonnegative actual balanced score simultaneously for every closer-cap tie choice. This is support-limited evidence for [Tomar's Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), not an unrestricted proof at \(m=7\) or a new graph-tensor exponent.

A collapsed polygon gives zero. In a nonzero collinear convex-order input one can choose the seven labels highest in a linear coordinate as a cyclic interval, extending the strictly larger coordinate interval through equal coordinates. The caps lie weakly below all its far labels. The cap viewing angle vanishes almost everywhere on nonzero far sides, so the polarized inequality of B.22 applies for every closer-cap tie. For noncollinear input a repeated support site is one cyclic run.

## Crofton budget for width seven

Write \(W=S/2\). The coefficients of \((27D-1470W)/2\) in the cut masses that sum to \(W\) are
\[
 (-546,-384,-249,-141,-60,-6,21).
\]
Thus in the noncollapsed closed high-chord class a cut of width seven has positive total mass. For each canonical multiplicity pattern the checker constructs a chord separating every width-seven cut, normalizes its nonzero length to one, and applies the same Crofton budget as B.22 with right side \(21\). For smaller widths the coefficient \(q_X\) is the corresponding magnitude above plus \(21\) for a cut separating the anchors. Each non-anchor site isolates only smaller-width cuts from both anchors and has half-detour at most \(21/q_i\), where \(q_i\ge6\). The outward boxes \([-\delta_i,1+\delta_i]\), \(|y_i|\le\sqrt{\delta_i(1+\delta_i)}\), \(\delta_i=21/q_i\), include arbitrary overhang.

There are \(1,7,19,56,111,185\) canonical cyclic multiplicities up to six support sites, respectively. A run of seven gives a direct zero score at \(1,7,16,34,38,32\) of those entries. A noncollapsed input without any width-seven cut violates high chord, excluding \(0,0,3,7,7,3\) entries. Every one of the remaining \(15,66,150\) charts uses a common anchor. The exact checker uses the same closed-box predicates, weak high-chord boundary and tie-aware signed score and polarized side bounds as B.22, with \(m=7\) and the coefficients above. A proof leaf either rejects the box for every possible configuration or uses one far block for all admissible closer-cap assignments in that box.

## Exact replay and ranges

The fixed-point denominator is \(2^{40}\). The largest normalized half-detour bound is \(3.5\); each coordinate radius is below \(4.001\cdot2^{40}\), and center and perturbation pair norms are each below \(12\cdot2^{40}\). The tangent error is capped in the wide type before narrowing, below \(24\cdot2^{40}\). With at most 15 terms, score and chord row coefficients below 2500, all center-plus-radius row totals and angle sums are respectively below \(2{,}000{,}000\) and \(3{,}000{,}000\) times the denominator (signed 64-bit). Unscaled products, including the outward angle products, are below \(2^{105}\) and use the wide type. No floating-point value affects an accepted leaf.

The independent arbitrary-integer Python check separately closes the complete four- and five-site classes, and a six-site low-coefficient chart with \(q_i=6\). All 231 nontrivial deterministic anchor charts were also replayed without caps or unresolved leaves using checked integer arithmetic and the undefined-behavior sanitizer. The four-, five-, and six-support groups give 337, 34,417 and 2,356,606 bisections, respectively. The independently enumerated census and precise per-chart leaf tallies are in B24. This proof has no conclusion for seven or more support sites.
