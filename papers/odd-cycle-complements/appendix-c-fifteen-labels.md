# Appendix C. Exact balanced splits for fifteen labels on small supports

> **Priority and scope correction, 19 December 2026:** This is the historical Version 6 text. Grenfell’s earlier proof covers the unweighted results. [Read the correction](CORRECTION.md) before relying on statements about what was open.

We prove Proposition 4 of the [main text](manuscript.md). Write $H=27D-735S\ge0$, with $D$ the unordered labeled pair-distance sum and $S$ the perimeter. Use Tomar's actual balanced score ([v5, §10.2](https://hexagonmath.org/pdf/2612.00226v5#page=57)), allowing either nearer-cap assignment at equality.

## C.1. At most six occupied sites

A run of seven coincident labels gives a constant far block with score zero. For nonzero collinear convex-order limits, choose the seven labels largest in a linear coordinate as a cyclic interval, extending through equal coordinates as necessary. The caps lie weakly below the far chain in that coordinate; its nonzero sides see the caps at angle zero. The signed edge bound gives a nonnegative score for every tie allocation.

For noncollinear inputs let $w_X$ be the half-Crofton mass of a circular cut. The coefficient $g_j$ of a width-$j$ cut in $H/2$ is
$$
(g_1,\ldots,g_7)=(-546,-384,-249,-141,-60,-6,21).
$$
If no width-seven cut occurs, high chord is impossible at positive perimeter. Removing these and constant-block patterns leaves $15$, $66$ and $150$ cyclic cases on four, five and six sites. In each there is an anchor chord separating all width-seven cuts; normalize it to one. With $a_X$ the indicator of anchor separation, $b_X=21a_X-g_{|X|}\ge0$ and $\sum_X b_X w_X\le21$. Cuts isolating a surviving site $Y$ from both anchors have coefficient at least $b_Y:=\min b_X\ge6$. Its half-detour $(|OY|+|BY|-1)/2$ is therefore at most $21/b_Y$. The closed focal ellipses give outward boxes even with horizontal overhang. Each leaf excludes necessary Euclidean or high-chord conditions or certifies one block for all possible closer-cap assignments.

The [proof](../../repro/seven-sites/appendix-b24-fifteen-label-six-support.md) and [exact packet](../../repro/seven-sites/balanced-fifteen-label-six-support-b24.tar.gz) cover all 231 charts, with 2,391,360 bisections. The packet includes the shared geometric predicates in their earlier thirteen-label normalization; the replay uses the fifteen-label coefficients above. This part gives nonnegativity, not strict positivity.

## C.2. Force an adjacent contraction on seven sites

A route specifies a directed adjacent move, the labels moved, an unchanged surviving anchor chord of length $d>0$, and a denominator $q$. Write $\alpha$ for the moving-edge length. The seven sites determine 21 circular cut variables modulo complement, of total weight $S/2>0$. Crofton makes $H/2$ and $q\alpha-d$ linear in these weights. If every listed route failed even in the weak sense $q\alpha-d\ge0$, all these rows, the weights, and every Euclidean Ptolemy difference would be nonnegative. For each occupation the supplied positive integer combination of Ptolemy differences and products of nonnegative linear rows has strictly negative coefficients on all 231 quadratic cut monomials. Its value at a nonzero nonnegative cut vector would be strictly negative. Thus some route satisfies $q\alpha<d$.

Each packet specifies the directed route list and both original anchors. These multipliers have a solver-free check: a quadratic is determined by its values at the 21 unit vectors and the 210 sums of distinct pairs of unit vectors. This part selects at least one route, not every edge or a preassigned far block.

## C.3. Verify the score on the original polygon

Keep the original cyclic label indices under a route. Use the same half-Crofton line measure before and after moving the selected labels. Only lines separating the moved site from its destination change cut type; their total mass is $\alpha$. For adjacent sites there are six corresponding original cut types modulo complement. For a fixed start $s$ and prefix count $k$, let $E_{s,k}$ be the algebraic score assigning the first $k$ far labels to the preceding cap. Write $E^0_{s,k}$ for the same expression on the reduced labels, even if that count is not legal there. Enumerating the changed cut coefficients gives
$$
H_0\ge H-h\alpha,\qquad
7E_{s,k}\ge 7E^0_{s,k}-\Lambda_{s,k}\alpha,\qquad
\ell_{s,j}\alpha\le\delta_{s,j}-\delta^0_{s,j}\le u_{s,j}\alpha.
$$
All constants depend on the lift. Along the original convex far arc, the crossed-diagonal inequality makes the signed gaps nondecreasing. Moving tied labels into a prefix of the same count does not change the mixed charge because their signed gaps are zero. A transferred score leaf succeeds only when its outward lower bound is strictly positive for every count still legal on the original polygon.

The anchor focal ellipses also bound the reduced geometry with its allowed loss in $H_0$. Several covers additionally use original pooled focal inequalities: if a cutwise inequality bounds $B_0$ times the number of selected sites isolated from both anchors by $21a_X-g_{|X|}+M_0{\bf1}_{\rm seam}(X)$, then the sum of normalized half-detours is at most $(21+M_0/q)/B_0$. A separate actual high-chord upper bound groups the original cuts by their reduced image and multiplies the observed cut mass by the maximum coefficient increment over all preimages, including unchanged preimages. Trivial images have nonpositive increment in the listed covers. Both tests are exclusions, not score proofs.

Some score leaves instead certify the restored far-chain aperture or a two-disk seam on the actual points. The first bounds the focal sum along each far edge by at least twice the cap chord, which gives a strict signed edge inequality on each nonzero edge. The second extends a six-label run by one adjacent label: its internal sides pass the aperture test and the remaining seam passes when $56g>85\Gamma$, with $g$ the lower disk separation, at least the cap chord, and $\Gamma$ the upper actual endpoint gap difference. The proof notes give these inequalities and their checked indices. Only the moved-to site needs motion padding. In the hard $432321$ reduced chart for $1223232$, the predicate instead restores the moved site in closed rectangles enclosing its displacement disk on the correct side of the surviving chord. Each subrectangle is rejected by a strict original-geometry impossibility or accepted at a single original start for every still-legal count. An unresolved subrectangle makes the predicate fail.

## C.4. Complete replays

The numbers below record closed covers, not exploratory runs. Identical reduced digits from different original occupations do not identify the same lift.

| Original occupation | Ptolemy terms + linear products | Closed charts | Bisections | Proof note |
|:--|--:|--:|--:|:--|
| 2223222 | 16 + 75 | 4 | 504,920 | [Proof](../../repro/seven-sites/m7-2223222-full-pattern.md) |
| 2223132 | 19 + 69 | 4 | 304,818 | [Proof](../../repro/seven-sites/m7-2223132-full-pattern.md) |
| 1222323 | 19 + 89 | 7 | 279,824 | [Proof](../../repro/seven-sites/m7-1222323-full-pattern.md) |
| 1222332 | 16 + 61 | 6 | 247,210 | [Proof](../../repro/seven-sites/m7-1222332-1223322-full-patterns.md) |
| 1223322 | 17 + 50 | 6 | 192,277 | [Proof](../../repro/seven-sites/m7-1222332-1223322-full-patterns.md) |
| 1223232 | 18 + 80 | 7 | 380,896 | [Proof](../../repro/seven-sites/m7-1223232-full-pattern.md) |

The [replay guide](../../repro/seven-sites/README.md) links all exact inputs and checkers. For each listed occupation C.2 supplies an eligible route, and C.3 with its complete cover certifies a strict actual score for one far block for every legal tie assignment. Neither other occupations nor unrestricted fifteen-label polygons are covered.
