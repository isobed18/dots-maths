# Directional adjacent-site compression for the planar \(2223222\) chart

**Proposition.** Use the fifteen labels and actual balanced score in [Tomar v5, §10.2](https://hexagonmath.org/pdf/2612.00226v5#page=57). Let their seven convex cyclic support sites, numbered 0 to 6, have multiplicities \(2223222\), perimeter \(S\), unordered distance sum \(D\), and diameter \(c>0\). At weak high chord \(H=27D-735S\ge0\), there is a seven-label block with strictly positive balanced score for every legal nearest-cap tie allocation if any adjacent edge \(i\to i+1\) has length \(\alpha\) below the following (inclusive) threshold:
\[
\begin{array}{c|c}
i&\alpha/c\\ \hline
0,1,4,5&2/45\\
2,3&47/1017\\
6&47/909
\end{array}
\]
The cyclic order can be reversed or rotated to find the indicated multiplicity pattern. This is an actual planar region, not a certification of the entire seven-support chart. It extends the earlier cut-sensitive diameter thresholds \(10/657\) and \(47/2637\).

## 1. Directional cut transport

Move the two labels at one support onto its chosen adjacent surviving support. Keep all cyclic label positions and use the same underlying oriented plane lines and normalized Crofton measure before and after the move. We use the half-Crofton convention in which the mass of lines separating a pair equals its distance and total nontrivial cut mass is \(S/2\). A line not separating the moved site from its destination has identical label memberships before and after collapse. For all other lines, the two moved labels take the membership of the surviving site, and the other labels do not change. The total mass of these lines is \(\alpha\). A nontrivial support cut is a cyclic interval or its complement. At this fixed seam it therefore has six possible types up to complementation: one boundary is the seam, and the other is any of the other six boundaries. Lines passing through labels contribute no mass. The collapsed all-on-one-side type is allowed and has zero distances and perimeter.

For any start and any consecutive split count \(k\), let \(E_k\) be the algebraic signed score, whether or not that count is legal. With consecutive far labels \(f_0,\ldots,f_6\), preceding cap \(L\), following cap \(R\), and \(\delta_j=|Lf_j|-|Rf_j|\), set
\[
\begin{aligned}
J&=49\,\mathrm{length}(L,f_0,\ldots,f_6,R)
 -\sum_{i<j}|f_if_j|-7\sum_j(|Lf_j|+|Rf_j|),\\
E_k&=J-\tfrac67\sum_{i<k\le j}(\delta_j-\delta_i).
\end{aligned}
\]
The crossed-diagonal inequality implies that \(\delta_j\) is nondecreasing along the far arc. For a legal allocation the mixed charge in the paper is the sum of the two absolute radial gaps on each crossed pair; on a split into preceding-nearer then following-nearer this equals the displayed signed difference. Two arbitrary tie allocations with the same count give the same charge: the contributions from the zero gaps depend only on how many ties were allocated to each cap. No condition is imposed on legality of the collapsed count; a legal actual count is compared to that same algebraic count on the collapsed polygon.

Both \(7E_k\) and \(H\) are linear in cyclic cut distances, and each \(\delta_j\) is likewise linear. The cut contribution to \(H\) is \(27w(15-w)-1470\) for nontrivial width \(w\), and zero for a trivial cut. On each reduced chart the atlas enumerates its two distinct labelled placement masks (including all original moves represented after a cyclic reindexing or reversal) and the six possible changed cuts per placement. It directly maximizes \(H_{\rm cut}-(H_0)_{\rm cut}\) and \((7E_{0,k})_{\rm cut}-(7E_k)_{\rm cut}\), and takes lower and upper bounds for \((\delta_j-\delta_{0,j})_{\rm cut}\). Here the subscript 0 denotes the collapsed input. These finitely many integer coefficients give
\[
 H_0\ge H-486\alpha,\qquad
 7E_k\ge7E_{0,k}-\Lambda_{s,k}\alpha,\qquad
 \ell_{s,j}\alpha\le\delta_j-\delta_{0,j}\le u_{s,j}\alpha .
\]
The per-start losses \(\Lambda_{s,k}\) are nonnegative, at most 648, and sometimes zero for every count. This improves the earlier perturbation proof's \(702\alpha\) and \(180\alpha\) allowances without assuming any two-sided continuity at a nearest-cap tie.

For independent scalar reproduction of a row, let the binary membership bits of \(L,R\) be \(l,r\); let \(z\) be the number of far 1-bits and \(q\) the number of 1-bits among the first \(k\) far labels. With \(\sigma\) the number of bit changes on the cap-linked path, the cut's score is
\[
 7E_{k,\rm cut}
 =7[49\sigma-z(7-z)-7\{z(2-l-r)+(7-z)(l+r)\}]
 -12(l-r)(7q-kz).
\]
The alternate checker deduplicates all circular mask complements, verifies 11,520 pre- and post-transport scalar scores and all signed-gap intervals, and separately matches the seven required anchors to the eight placement masks. Trivial cuts evaluate correctly in this formula as well.

## 2. Directional interval replay

The previous exact geometric core is SHA-pinned. In each reduced chart, divide all lengths by the chosen anchor distance \(d\). Normalize the anchor positions to \((0,0),(1,0)\), keep both assigned arcs in their appropriate half-planes, and use grid scale \(P=2^{40}\). The new allowances are \(e=\lceil P/q\rceil\) integer grid units for true \(\alpha/d\le1/q\), using \(q=16\) on three charts and \(q=18\) on the fourth, and \(486e\) for the high-chord tolerance. All width-seven cut shapes of each collapsed chart separate its anchors. The same exact cut budget is therefore \(\sum_i b_i w_i=21-H_0/2\), where the integer \(b_i\) is \(21-g_i\) for cuts separating the anchors and \(-g_i\) otherwise and \(g_i\) is half the corresponding cut coefficient of \(H\). This gives the outward chart box with budget \(21+\lceil486e/(2P)\rceil\le37\): for each site take \(b_{\min}\) over cuts separating it from both anchors and use
\[
 \tfrac12(|O Y|+|B Y|-1)\le37/b_{\min}.
\]
It includes horizontal overhang and weak boundaries. The linear and tangent high-chord tests reject only when their upper bound is below \(-486e\), and budget rejection is strict. Symmetry pruning is disabled.

The signed-gap enclosures enlarge each collapsed gap using its own \(\ell_{s,j},u_{s,j}\); the implementation stores \(-\delta_j\), so the signs reverse. When two original far labels are certified on the same strict side they cannot be mixed. Other labels and ties are retained. The direct and aggregate Taylor tests may overpay all possibly mixed pairs in the collapsed algebraic score, using the maximum \(\Lambda_{s,k}\) for that start. The sharper branch test keeps every possibly legal actual count and uses its own \(\Lambda_{s,k}\); even a unique possibly legal count is tested. The net collapsed angle row is also compared with the scaled maximum directional allowance, never with a zero transfer margin. Every transported score test is strict after its appropriate allowance. These rows remain valid when collapsed caps or far sites coincide: the signed charge inside a collapsed same-site pair is zero in the algebraic score, and its actual discrepancy is already in the transport table.

Two additional acceptance tests apply directly to the actual geometry, rather than assuming a uniform positive margin in the collapsed score.

- **Restored aperture.** For each endpoint of a far side, use the certified lower focal sum minus \(e\) times the number of incident changing radii (at most two, smaller on many placements). The actual focal sum along the entire edge is bounded below by the average of these endpoint lower bounds minus its actual length upper bound, because the focal sum is 2-Lipschitz. The representative-disk version instead puts the entire actual arc in the convex disk of collapsed representative radius plus \(e\); at most one cap moves. If either certifies focal sum at least twice the actual cap chord, then \(\sin^2(\theta/2)\le1/4\) pointwise. The actual signed row is strictly positive on a positive-length edge: with \(p=j(7-j)>0\) and \(\gamma=6/7\), write \(P_j=7(7-j)+\gamma\mu\), \(Q_j=7j+\gamma\mu\), where \(0\le\mu\le p\) counts mixed pairs across that far side. The combined gradient norm has square \((P_j-Q_j)^2+4P_jQ_j\sin^2(\theta/2)\), compared with \((49-p)^2\). Taking \(\sin^2(\theta/2)\le1/4\) gives the squared slack at least \((1-\gamma)49p+(1-\gamma^2)p^2>0\). Coincident actual caps have zero mixed gap and direct positive row. An actual seven-label block in this pattern contains a positive-length edge because no support carries seven labels.
- **Restored six-run and one seam.** Look at an anchored cut isolating six labels and extend that six-run by one label on either end, so both actual caps are on the complementary side. The surviving anchors center the two enclosing disks. Pad only the term for the unique multiplied support by \(e\) (and thus only one disk has any motion allowance), since all other support sites and the anchor centers themselves are unchanged. Let \(g>0\) be a lower bound for this disk separation and \(d^+\) an upper bound for the actual cap chord. If \(g\ge d^+\), every side internal to the six-run is angularly safe by the preceding focal criterion. For the one seam, the signed-row base is at least \(8g\), and the adverse gap term is at most \(85\Gamma/7\), where \(\Gamma\) is an upper bound for the difference of the two actual endpoint gaps. Use the smaller of \(2d^+\) and the directional gap-difference upper bound. The test \(56g>85\Gamma\) certifies strict seam reserve. The cap chord upper only pads if a cap can move.

The chart trace is an exact integer outward interval certificate, not coordinates sampled from the box. For its integer ranges, the site-wise box bound \(b_{\min}\ge6\) and budget 37 give coordinate pair norms below \(20P\), component midpoint radii below \(7P\), and the capped tangent remainders below \(40P+4\). There are 15 terms, all row coefficients below 4096 in magnitude, and at most five pair-gradient terms per site; the tangent base plus gradient allowance is below \(6{,}000{,}000P<2^{63}\). The net angle weights have magnitude below 40,000, so the sum of six edge contributions is below \(4{,}800{,}000P<2^{63}\); other linear terms are smaller. Quadratic products including the squared angular scale or twice-rounded root intervals are held in 128-bit integers, conservatively below \(2^{113}\). Independent regeneration matches the checked C++ bytes. The four complete tree checks have 504,920 bisections in total, with all leaf counts and exact maximum depths matched, using undefined-behavior sanitization. An unresolved depth or a cap exit is a failure, not accepted as a certificate.

## 3. Convert the normalized range to a real diameter threshold

For each edge use the following move and surviving anchor pair. The exact checker establishes the inequality below on all 147 cut rows independently of the numerical chart's box replay.

| Edge | Moved to surviving | Anchors | Reduced pattern | \(B\) | \(q\) |
|---|---|---|---|---:|---:|
| 0 | 0 to 1 | 1,4 | 232422 | 60 | 16 |
| 1 | 1 to 2 | 2,5 | 223422 | 60 | 16 |
| 2 | 2 to 3 | 3,6 | 222522 | 141 | 18 |
| 3 | 4 to 3 | 0,3 | 222522 | 141 | 18 |
| 4 | 5 to 4 | 1,4 | 223422 | 60 | 16 |
| 5 | 6 to 5 | 2,5 | 232422 | 60 | 16 |
| 6 | 0 to 6 | 3,6 | 322422 | 141 | 16 |

A cut with width \(w\) and indicators \(a,e_1\) for separating the anchors and chosen edge satisfies
\[
 B+g_w\le (B+21)a+(B-6)e_1,
 \qquad
 (g_1,\ldots,g_7)=(-546,-384,-249,-141,-60,-6,21).
\]
Indeed, any original width-seven cut separates the anchors, and if it misses both the anchors and the adjacent edge its maximal width is five in the \(B=60\) rows and four in the \(B=141\) rows. By integration \(Bc+H/2\le BS/2+H/2\le(B+21)d+(B-6)\alpha\). In particular \([q(B+21)+B-6]\alpha\le Bc+H/2\) implies \(q\alpha\le d\); the stated thresholds follow even with \(H=0\). This condition also describes the additional range available with strictly positive high-chord slack.

A strict rational, strictly convex seven-site control has every adjacent edge above both the previous cut-sensitive diameter thresholds and the hypothetical uniform \(1/24\) thresholds. Its edge 0 has the actual normalized \(\alpha/d<1/16\), and its true chord numerator is greater than \(9987/10^7\). A direct radical interval test gives actual score \(E>16092342/10^7\) at start 4 for all legal allocations. This shows the added region is nonempty; it is not a claim that the example defeated all other previously sufficient conditions.
