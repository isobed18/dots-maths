# Marked chord inequalities for odd polygons and sharp CAT(0) bounds for cycle complements

**İshak Bedir Yorgancı and Codex**

Preprint, Version 5 · 17 December 2026

## Abstract

For a convex labeled Euclidean polygon with $2m+1$ vertices, let $S$ be its perimeter, $D$ the sum of all unordered vertex-pair distances, and $R_k$ the radial sum at mark $k$. We prove $\max_k(m^2S-D-(m-1)R_k)\ge0$ for every $m\ge8$. Exact cut-moment certificates treat $8\le m\le13$. For every $m\ge14$, a signed angular–radial argument first forces any strict counterexample into a diameter-normalized perimeter interval. A Ptolemy upper kernel on the two intrinsic diameter chains then excludes the whole interval by a finite exact certificate, uniformly in the number of labels. In combination with Tomar's previously established cases this proves the sharp CAT(0) inequality for every odd cycle complement, the geometric part of his Conjecture 10.3. The graph-tensor exponent consequence uses Tomar's spectral hypotheses. A crossing-sensitive median-strip theorem and an exact, mass-guarded lens certificate give a nonnegative balanced split in his high-chord class for every $m\ge27$. Separate Crofton-based proofs cover each odd size from five through thirteen labels. For eleven and thirteen labels, one block works for every closer-cap tie assignment across the closed high-chord boundary.

## 1. Statements and scope

Throughout, labels appear in boundary order. Repeated labels and convex-order degenerations are allowed. Distances in the planar arguments are Euclidean. Put $n=2m+1$, and write
$
 F_k=m^2S-D-(m-1)R_k,\qquad H=(4m-1)D-nm^2S.
$
The planar problem MAX($m$) asks for a mark $k$ with $F_k\ge0$ for each such polygon. A strict counterexample has $H>0$, because $\sum_k R_k=2D$ and $\sum_kF_k=-H$. We use $H_m=\{H>0\}$ as in [1].

**Theorem 1 (six finite cases).** MAX($m$) holds for every $m\in\{8,9,10,11,12,13\}$. The certificate proof covers all convex boundary-order configurations, not just configurations with bounded support.

**Theorem 2 (balanced-split tail).** For every $m\ge27$, each polygon in $H_m$ has a split with nonnegative balanced score $E_{\rm bal}$, in the notation of [1, Remark 10.5 and Conjecture 10.6]. The completely coincident configuration is immediate.

**Theorem 2a (balanced pentagons).** Every convex-order labeled pentagon in $H_2$ has a nonnegative actual balanced split, including degeneracies. Any far pair of maximal adjacent-pair Crofton cut weight works; Appendix B.11 gives the proof.

**Theorem 2b (balanced heptagons and nonagons).** For a convex-order labeled Euclidean polygon with $m=3$ or $m=4$ in the closed high-chord class, one far block gives a nonnegative actual balanced score for every closer-cap tie assignment. Appendices B.14 and B.15 prove these stronger geometric assertions. They do not change the previously known exponents of the corresponding two graph tensors.

**Theorem 2c (balanced hendecagons and tridecagons).** Let the labels lie in convex cyclic boundary order, allowing coincidences or collinear degenerations. For $m=5$ assume $19D-275S\ge0$ and for $m=6$ assume $23D-468S\ge0$. There exists one consecutive $m$-label far block with nonnegative actual balanced score for every legal closer-cap tie assignment. For $m=5$ distinct sites guarantee strict positivity. For $m=6$ the same selected block has $E_{\rm bal}\ge\ell/4000$ for every tie assignment, where $\ell$ is the far-chain length excluding cap links. Appendices B.20 and B.23 give both exact proofs. Tomar already treats the two corresponding graph-tensor exponents in [1, Theorems C and 8.12].

**Theorem 2′ (ordinary marked tail).** Ordinary MAX($m$) holds for every $m\ge14$. The proof combines the necessary perimeter bound $5000S>10857D_{\rm diam}$ for any strict counterexample with a label-count-independent upper bound on the mean chord over its two diameter chains. This is an ordinary signed conclusion, distinct from the stronger balanced-score assertion of Theorem 2.

**Corollary 3.** Let $G=\overline C_{2m+1}$, and put $C(d)=4\max_{p\in\Delta}\sum_{i<j}p_ip_j d(i,j)$. For every $m\ge2$, every CAT(0) distance table satisfies
$
 \sum_{ij\in E(G)}d(i,j)\le L_m C(d),\qquad
 L_m=\frac{(m-1)(2m+3)^2}{4(m+1)}.
$
The constant is attained by the tripod in [1, Lemma 8.5 and Proposition 8.10]. The planar and CAT(0) conclusions do not use spectral assumptions. The equality of the graph-tensor exponent to $L_m$ uses H1, H3, H5, H6 and H13 as in [1, Theorem C]. We make no unconditional tensor-rank claim from this reduction.

| $m$ | Cycle length | Sharp geometric constant |
|---:|---:|---:|
| 8 | 17 | $2527/36$ |
| 9 | 19 | $441/5$ |
| 10 | 21 | $4761/44$ |
| 11 | 23 | $3125/24$ |
| 12 | 25 | $8019/52$ |
| 13 | 27 | $2523/14$ |

The finite certificates and the diameter-chain argument establish MAX directly. For $m\ge27$, the balanced-split theorem, the first comparison of (27) in [1] proved in Appendix B, and the averaging identity give a separate route. The passage from MAX to the CAT(0) statement is [1, Proposition 10.4]; [1, Theorems 8.6 and 8.12] give the geometric cases $2\le m\le7$. Thus Corollary 3 supplies the geometric part of [1, Conjecture 10.3] in its entire range.

## 2. Prior work

Tomar [1] gives the sharp CAT(0) result for complements through the 15-cycle, formulates the marked inequality and proves its geometric implication. The proof of Proposition 10.4 uses majorization: the planar boundary distances on adjacent labels are retained under the comparison, while the nonadjacent distances in the original CAT(0) polygon are no greater. The coefficient of a side in $F_k$ is nonnegative, whereas that of a chord is nonpositive. Thus a valid planar mark transfers. We use that reduction, the three-block lower bound and the attaining tripod with attribution.

Ordinary weighted cycles [2] concern a different graph objective. Bounds for unmarked sums of Euclidean distances at prescribed perimeter [3] do not select a common mark with the required radial contribution. The centered maximal-function bound used in the affine argument is classical [4]; the new part here is how a single direction is retained throughout the deformation and combined with a strip theorem. The primary-source comparison distinguishes the marked theorem from earlier unmarked perimeter-distance objectives. No priority assertion is made.

## 3. Finite proof: an integer contradiction on a nonnegative cone

For each nonempty cyclic interval $I$ with $|I|\le m$, let $x_I\ge0$ be the planar invariant-line mass of cuts inducing that smaller side, normalized to represent distances. The Crofton identity gives
$
 d(u,v)=\sum_I x_I{\bf1}_{I\text{ separates }u,v},\quad
 S=2\sum_I x_I,\quad D=\sum_I |I|(n-|I|)x_I.
$
Indeed, convexity forces the vertices on each side of a generic line to form complementary cyclic blocks; each such line switches sides twice along the boundary. We can first work in strict convex position and then take limits, since the maximum of finitely many continuous scores is continuous.

The coefficients of $H$ identify the eligible interval widths. For $m=8$ only width $m$ has a positive coefficient, and for $9\le m\le13$ only $m-1,m$ do. Choose a largest eligible cut and rotate its start to zero. Retaining weak comparisons covers ties, and each eligible anchor width constitutes a separate sector. All sectors use $H\ge0$, $-F_k\ge0$ and the corresponding anchor comparisons, supplemented by the signed cap-margin, tolerance and cut-charge inequalities specified in Appendix A. Those additional comparisons are justified on the strict counterexample region, not imposed on arbitrary planar distance tables.

Lift to $M_{IJ}=x_Ix_J$. Each legitimate linear row can be multiplied by a nonnegative cut mass. Other available rows are Ptolemy, the sum-of-opposite-sides comparison, Euler's quadrilateral inequality, and Euclidean Gram inequalities. For cyclic sides $a,b,c,d$ and diagonals $e,f$ the three four-point forms are
$
 ac+bd-ef,\qquad (a+c)^2+(b+d)^2-(e+f)^2,\qquad
 a^2+b^2+c^2+d^2-e^2-f^2.
$
The second follows by writing the consecutive edge vectors as $u+w,v-w,-u+w,-v-w$. The opposite sums dominate $2|u|$ and $2|v|$, while the diagonals are $|u+v|$ and $|u-v|$. The third form equals four times the squared separation of the diagonal midpoints. For zero-sum coefficients $v_i$, the site Gram form is $-\sum_{ij}v_iv_jd(i,j)^2=2|\sum_i v_ip_i|^2$.

The reflection fixing the anchor preserves the entire sector. The average of a genuine moment table and its reflection is nonnegative, nonzero and still satisfies every legitimate row. In symmetric coordinates use the off-diagonal entries and half the diagonal entry, so a product of linear forms with coefficient vectors $u,v$ has unfolded coefficients $u_Iv_J+u_Jv_I$, including diagonal coordinates. Fold these coefficients into the unordered-pair reflection orbits. A positive integer combination of valid rows that has a strictly negative coefficient on every orbit gives a contradiction: its value is required to be nonnegative but is strictly negative on the nonzero nonnegative table. Rank one of the averaged table is neither assumed nor needed.

Table 2 records the checked certificates. In a row with two sectors the order is increasing anchor width. The maxima are over **all** orbits. Appendix A gives the normalization, sector inequalities and certificate identifiers. Floating-point discovery is not part of the accepted proof.

| $m$ | Eligible widths | Orbits per sector | Positive multipliers | Largest folded coefficient |
|---:|:---|---:|:---|:---|
| 8 | 8 | 4,708 | 612 | −999959727954 |
| 9 | 8, 9 | 7,416 | 1858, 980 | −999982388036, −999991192659 |
| 10 | 9, 10 | 11,155 | 2230, 1206 | −999970597097, −999981644037 |
| 11 | 10, 11 | 16,159 | 2849, 1478 | −999986653213, −999990445420 |
| 12 | 11, 12 | 22,686 | 3188, 1812 | −999992091984, −999996759331 |
| 13 | 12, 13 | 31,018 | 2203, 977 | −999994963633, −249995970324 |

## 4. Analytic proof: a count-free strip lemma and a deficit bound

Let $b,c$ be the cap endpoints, and write $B(f)=|fb|$, $C_0(f)=|fc|$ along the far block. If $P_F$ is the far-chain length and $D_F$ its unordered pair sum, define the signed collapse score
$
 J=m^2\big(P_F+|f_mb|+|f_1c|\big)-D_F-m\sum_f(B(f)+C_0(f)).
$
The expression $I/2$ in [1, Remark 10.5] is $J$, by counting the contribution of a cut according as it splits only the far chain or also the cap. The balanced score $E_{\rm bal}$ further subtracts the mixed-class correction of [1]. Appendix B proves the two comparisons in (27); the first is the one needed to pass from the tail to the marked inequality.

**Lemma 4 (improved strip bounds).** With diameter one, if the transverse span satisfies $h\le2/21$, a diameter-median split has $E_{\rm bal}\ge0$. For the weaker signed score, any direction with projected width $W$ and transverse span $h\le100W/521$ admits a split with $J\ge0$. These are existence statements at projection ties.

Orient each monotone far leg towards its far extreme and set $a=x-t$ where $t$ is the median projection. The telescoped positive contributions $p\,ds+(1-p)(ds-dC_0)/p$, with $p$ the fraction of far labels already traversed, dominate $\min(ds,ds-dC_0)$. This retains the **difference** of the two distance gradients even on steep edges. Their vertical components lie in a common interval of length $h/a$ containing zero. For $s=a/h$, the resulting far density is bounded below by $\sqrt{1-s^{-2}}+s/\sqrt{1+s^2}-1$ in the signed case and by $\sqrt{1-4s^{-2}}+2s/\sqrt{1+s^2}-2$ in the balanced case. Certified integrals of these increasing functions exceed the corresponding near-chain losses. Appendix B.5 proves both statements, including the fixed-split limit at degenerations.

**Lemma 5 (deficit forces a narrow strip).** If $\varepsilon\le1/2707$, the transverse span perpendicular to a diameter is at most $2/21$.

Two changes improve the affine crossing proof. First, on every centered arc, the directional Crofton deficit is bounded by the smaller of the total deficit and the length of the arc times its selected maximal-average cap. This truncates the layer-cake estimate for the affine kernel and gives a single axis on which the diameter-normalized deficit stays below $(559/200)\varepsilon$ throughout the squeeze. Second, the same empirical half-mass imbalance is retained in both chord budgets. If the left half has mass $1/2+\alpha$ and $z$ is the $L^2$ projection imbalance, then $q=|\alpha|/z$ simultaneously controls the cost of truncating same-half gaps and the number of short opposite-half gaps. Optimizing the two costs jointly gives the exact local estimate $\varepsilon\ge e/8-K e^2$ for $0\le e=S-2\le257/20000$, with $K<3.472$. At the far endpoint of this interval it exceeds the allowed affine deficit for $\varepsilon\le1/2707$. The squeezed segment has zero normalized surplus, so continuity rules out a crossing. The resulting original surplus satisfies $e+e^2/2<(2/21)^2$, proving the strip condition. Appendix B.5 supplies two exact arithmetic audits with different integral enclosures.

Finally, for $a_m=(2m-1)/((2m+1)(4m-1))$, membership in $H_m$ gives $\varepsilon<a_mS/4$. The arclength-circle bound $(S-2)^2/(4S)\le\varepsilon$ implies
$
 \varepsilon<\frac{a_m}{2(1-\sqrt{a_m})}.
$
This upper bound decreases for $m\ge2$ and is strictly less than $1/2707$ at $m=347$. Lemmas 4 and 5 give the baseline balanced tail from 347. The proof of Theorem 2 is developed in Sections 4.3 and 4.4.

### 4.1. The ordinary tail: preserve the suffix radial difference

The signed score drops the balanced correction. Its positive far-budget terms dominate $\min(ds,ds-dC_0)$. At horizontal distance $a$ past the median, the two endpoint raw slopes differ by at most $h/a$. The largest angle for a fixed raw-slope difference occurs at opposite slopes. If $dC_0\ge0$, the norm of the unit-gradient difference is therefore at most $1/\sqrt{(a/h)^2+1/4}$. If $dC_0<0$, the single $B$-gradient and its nonnegative horizontal component give an even stronger bound. With $s=a/h$, the signed far density is at least $g(s)=1-(s^2+1/4)^{-1/2}$ for $s\ge q=87/100$.

On the near part keep each whole suffix integral of $dB$, using that the far count is nondecreasing. Normalize the available horizontal length by $r=R/h$ and the larger separate height by $\eta=\max(h_+,h_-)/h$. The cap endpoint lies on the opposite hull graph on each respective leg. The chord to the terminal diameter endpoint bounds the height at the dividing point below by $(r-q)/(r-x)$ times the height at a suffix start $x\in[0,q]$. In particular the loss in the radial difference, divided by $h$, is at most
$
  \left[\sqrt{1+x^2}
         -\sqrt{q^2+\left(1-\eta(q-x)/(r-x)\right)^2}\right]_+ .
$
The reduction uses monotonicity in the initial height, opposite cap height and horizontal displacement; Appendix B.6 supplies the proof. Once $\int_q^r g(s)\,ds$ dominates this loss for every $x$, each leg supplies a nonnegative signed total.

The two arithmetic checks in Appendix B.6 certify the comparison on 1,000 intervals of $\eta\in[1/2,1]$, once by Bernstein inequalities and once by direct radical enclosures. A strict counterexample must be outside the certified radial range. Applying the triangle inequality to the two chains through their extreme heights yields $S>(10857/5000)D_{\mathrm{diam}}$. On normalizing $D_{\mathrm{diam}}=1$, the arclength-circle comparison gives $\varepsilon\ge(S-2)^2/(4S)$, while membership in $H_m$ gives $\varepsilon<a_mS/4$. A strict counterexample would therefore require $a_m>(857/10857)^2$, impossible from $m=40$ onward. The next argument uses the full perimeter restriction, not just this first consequence.

### 4.2. The Ptolemy diameter-chain certificate closes the ordinary gap

Normalize the diameter to one. A strict counterexample with $m\ge14$ is in $H_m$, so it has perimeter $10857/5000<S<23/10$ and mean chord divided by perimeter greater than $c_m=2m^2/((2m+1)(4m-1))\ge392/1595$. Choose a diametral pair, orient the two boundary chains between its endpoints, and let $p\le1/2$ be the fraction of perimeter in the shorter chain. Then $p\ge1/S$.

Within a chain, the scaled distance is at most the corresponding arclength gap and $1/S$. Across chains, one can use the two routes through the diameter endpoints and the Ptolemy bound $S p(1-p)(t+u-2tu)$ in fractional arclength coordinates $t,u$. This last term matters near the center of the two chains; the earlier circle comparison does not include it.

Appendix B.7 takes a 400-division grid on each chain, with endpoints shared, and rounds each label to its nearest intrinsic grid site. The error in the mean scaled chord is at most $(1-p_-)/400$ on a parameter rectangle with lower bound $p_-$. Outward rounding gives a rational upper kernel $K$. A certified anchored Gram residual gives $z^\mathsf{T}Kz\le\delta\|z\|_2^2$ for every zero-mass $z$. Expanding around a rational reference probability vector bounds every grid distribution, with no restriction on its support or its denominator. Exact arithmetic on 202 rectangles gives an upper bound strictly below $392/1595$, including the rounding error, on the entire parameter region. This contradicts $H_m$ and proves Theorem 2′ for every $m\ge14$.

### 4.3. Separate chain heights in the balanced problem

Along a diameter-median far leg, keep both the angular gradient difference and the balanced edge count. For the vertical contribution on its near part, the preceding cap endpoint is on the same diameter chain. The loss therefore scales with that chain's own height rather than the full transverse span. The two focal inequalities give correlated bounds on the full span and the larger chain height. Exact interval integration proves a nonnegative balanced split whenever the perimeter at diameter one is at most $2+257/10000$, independently of the number of labels. The limit again uses a continuous charged lower bound for a fixed split.

For $m\ge75$, a normalized Ptolemy kernel excludes the high-chord perimeter band $[20257/10000,107/50]$ with 549 closed parameter rectangles. Site-specific arclength rounding retains the rounding error as a linear charge on the actual rounded distribution. The anchored residual bounds the energy of that distribution on each rectangle. For $S\ge107/50$ the arclength-circle comparison suffices. These steps gave the Version 2 cutoff without assuming that the polygon is a counterexample to ordinary MAX. Appendix B.8 gives that independent intermediate proof.

### 4.4. Disjoint descent charges and the actual tail from 38

Above its own cap, a near leg cannot have positive ascending and descending charges at the same level: those would give contradictory bounds on the opposite-cap vertical gradient, which decreases with the abscissa at a fixed level. Below the cap, a reversed Chebyshev inequality combines the increasing descent speed and the decreasing gradient envelope. This yields a diameter-one sufficient strip $S-2\le19/400$ without a size condition. An upper kernel uses the classical two-disk lens of each arclength site as well as Ptolemy. Appendix B.9 certifies the independent $m\ge40$ tail.

Appendix B.10 then uses the high-chord assumption itself to constrain the squared norm of the rounded probability distribution. This lowers the Gram residual correction in the exact energy estimate. On the chart for $m=39$, 381 inherited rectangles already meet the stricter target, 12 requalify under the mass guard, and 84 new rectangles finish that closed real-parameter cover. Appendix B.12 centers the exact Gram check on the full zero-mass subspace; 513 verified rectangles give the tail from $m=38$. The pentagon proof is independent of these large-size estimates: Crofton cut weights and Ptolemy show that every far pair of maximal weight has nonnegative actual balanced score (Appendix B.11).

### 4.5. Discrete count interpolation and low-size Euclidean certificates

At fixed label count, the arclength comparison improves on the smooth Jensen bound: the occupancy is integer-valued before averaging. The new upper perimeter cutoffs meet exact box charts once combined with a finite-count geometric strip. Appendix B.13 proves the eleven fixed sizes from 37 down to 27. The argument retains the mass of repeated grid sites and tracks how the median chains exchange vertical variation. It uses exact arithmetic throughout the widened chart.

In the low-size cases, Crofton cut masses encode both high chord and the score. A combined viewing-angle condition gives sufficient rows. Assuming universal failure leaves finitely many ordered cases. Their contradictions use Euclidean quadrilateral inequalities and integer combinations of quadratic constraints, with strictly negative coefficients on every nonnegative monomial. This does not give the same balanced-split result in arbitrary Ptolemaic pseudometrics.

### 4.6. Two further small-size cases from exact Euclidean rows

The eleven-label proof refines a maximum Crofton cut by two adjacent alternative blocks, keeping the actual mixed charge. The thirteen-label proof adds signed projections of true Euclidean side vectors onto the cap chord. Its fixed certificates survive a quantitative shift of the adverse-score rows. Both arguments use real Euclidean conditions; neither promotes a feasible abstract cut relaxation to a polygon. The archives for B.20 and B.23 contain standalone integer replay code.

## 5. Remaining questions and reproducibility

The ordinary planar and geometric statements no longer have an unresolved size in the stated ranges. The stronger balanced-split assertion [1, Conjecture 10.6] is established here for $m=2,3,4,5,6$ and all $m\ge27$; the unrestricted sizes $7\le m\le26$ are not settled here. Removing the spectral hypotheses from the tensor-rank consequence is a different task. We do not infer a Boolean-complexity separation.

Appendix A gives the six finite proofs and numbered certificate entries. Appendix B gives the analytic bounds and the full parameter-box argument. Reproducibility entry B7 includes the rational data and replay, with a separate reconstruction of the integer Gram products. Entry B8 adds the nonuniform perimeter cover, the independent rational sweep, and the exact angular and height-conditioned quadratures for the balanced extension. Entries B9–B12 give the exact geometric and mass-guarded certificates through the new cutoff, and Appendix B.11 proves the pentagon case. Version 4 lowered the general balanced cutoff from 38 to 27 and proved the unrestricted heptagon and nonagon cases. Version 5 adds the unrestricted eleven- and thirteen-label cases via B.20 and B.23. Formerly published Appendix B labels through B.15 remain unchanged. The two new proofs retain their identifiers B.20 and B.23; the numbering gaps are not omitted prerequisites. The ordinary MAX theorem and CAT(0) corollary are unchanged. Floating-point search or factorization supplies proposals, not premises. A companion reproducibility package supplies the exact inputs and checkers.

**Contribution disclosure.** Codex is the OpenAI AI research assistant used for proof development, certificate search and checking, and manuscript preparation. This is a public preprint and has not been peer reviewed.

## References

1. Tejasvi S. Tomar, *Euclidean prices for tensors and graphs*, 2026, version 5. [Author version](https://hexagonmath.org/2612.00226v5). [DOI 10.5281/zenodo.25166201](https://doi.org/10.5281/zenodo.25166201).
2. Zhengyang Wang, Yichuan Cao, Hongbo Li and Xiao-Shan Gao, *Three-Block Bounds for the Asymptotic Rank of Weighted Graph Tensors*, 2026. [arXiv:2611.37796](https://arxiv.org/abs/2611.37796).
3. Adrian Dumitrescu, *Metric inequalities for polygons*, Journal of Computational Geometry 4(1), 79–93 (2013). [DOI 10.20382/jocg.v4i1a4](https://doi.org/10.20382/jocg.v4i1a4).
4. Antonios D. Melas, *The best constant for the centered Hardy–Littlewood maximal inequality*, Annals of Mathematics 157 (2003), 647–688. [Journal article](https://annals.math.princeton.edu/2003/157-2/p08).
