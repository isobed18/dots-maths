---
title: "Ordinary Gram comparison for the low-bridge E12 link"
author: "İshak Bedir Yorgancı"
date: "20 December 2026"
papersize: a4
geometry: margin=0.82in
fontsize: 10pt
colorlinks: false
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
header-includes:
  - \AtBeginDocument{\setlength{\parskip}{3pt}}
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

**Abstract.** We prove ordinary Gram comparison at the original capacity for the eleven-site E12 radial link whenever its bridge decrement is at most \(1/4\). The independent physical edge weights need not be equal. The proof separates minimizing laws that omit a designated site from those that all fill it, and certifies all remaining contact systems with exact interval and rational arithmetic.

## 1. Statement and standard reductions

Number the sites from zero. The E12 link has adjacency masks
\[
(242,773,1162,788,1033,1793,1793,773,234,234,116).
\]
Let \(F\) be symmetric, zero on the diagonal and on nonedges, with independent edge weights in \([0,a]\), where \(a=2-\sqrt2\). Put \(M=2I+F\), \(\lambda=\min_{p\in\Delta}p^{\mathsf T}Mp\) on the probability simplex, and \(K=M-\lambda\mathbf1\mathbf1^{\mathsf T}\).

**Theorem.** If \(F_{27}\le1/4\), there is a PSD matrix with the diagonal of \(K\) and off-diagonal entries at most the corresponding entries of \(K\). More generally this holds when a minimum-total trim of \(F\) at the same \(\lambda\) has its \((2,7)\) entry at most \(1/4\).

The conclusion is equivalent to \(K\) being SPN: any diagonal of the entrywise nonnegative remainder can be added to the PSD summand. Minimize the sum of weights over all edge decreases preserving copositivity at the original \(\lambda\). Compactness gives a minimum trim. It has the same simplex minimum, since a minimizing original law stays minimizing. A comparator for the trim compares the original. In the proof use \(F,M,K\) for the trimmed table.

An inverse-one law is a vector \(u\ge0\) with total mass \(1/\lambda\), residual \(g_u=Mu-\mathbf1\ge0\), and \(g_{u,i}=0\) wherever \(u_i>0\). Every mass is at most \(1/2\). An omitted site must have at least four active neighbors, and site 4 always fills. Each retained positive edge admits a law exact at both endpoints, with at least one endpoint positive, by [Dickinson and Hildebrand, Corollary 25](https://doi.org/10.1016/j.jmaa.2016.01.063). A law with at most one omission, or with two omissions and at least one exact omitted row, proves SPN by [Shaked–Monderer, Lemma 3.2](https://arxiv.org/abs/1604.02172).

A tangent vector has sum zero. On a sign orthant the lower envelope for its quadratic energy uses lower weights on same-sign edges and upper weights on crossing edges. The companion checks the rational outer box with cap \(b=293/500\) and bridge cap \(1/4\). Only 37 sign cuts, up to reversal, have an optimistic tangent form not positive definite. Deletions of 8 and 9 are always strictly positive on the tangent, and every admissible direction with nonpositive energy has strictly matching signs at 8 and 9. Ties in other coordinates may be assigned either sign. In particular the tangent has at most one strictly negative eigenvalue. A law with zero residual then proves SPN by centering along the law and using [Zhou, Lemma 5.4](https://arxiv.org/html/2611.38525v3#S5.SS1).

Two further closure rules are useful. Distinct laws differ along a nonpositive tangent direction. Orient these directions by coordinate 8 increasing. A site whose tangent deletion is strictly positive for the actual table has one fixed strict sign on the normalized nonpositive section: the section at coordinate 8 equal to one is convex. If a law's entire residual is supported at such sites, comparing it with another law shows their signs agree on its residual. Thus the residual-orthogonal tangent is nonnegative; centering along that law shows that \(K\) has at most one negative eigenvalue. If there is only one law, the retained-edge rule instead forces its residual to vanish. The second rule concerns singleton residual \(\{i\}\). The law is a null vector of the principal matrix deleting \(i\). For any hypothetical negative vector of this principal, center along the law; if its signs on the remaining omitted sites are all weakly one-sided, orient it and translate into the orthant, contradicting copositivity. Thus checking the mixed-sign tangent cuts proves this principal PSD, and Shaked–Monderer, Lemma 3.1, completes the comparison.

## 2. The branch with an omitted site 2

Write \(k=2-3a\). An omitted degree-four site forces each of its incident weights at least \(k\). For the three neighbors \(0,3,10\) of vertex 4, write \(f_j=F_{4j}\). At any law,
\(u_j\le(1-f_j u_4)/2\). The exact row at 4 and the monotonicity of \(f-f^2u_4\) on \([0,a]\) yield
\[
u_4\ge \frac{k}{4-3a^2}.
\]
If any other law omits 3 or 10, that incident weight at 4 is at least \(k\). The corresponding neighbor mass in a law omitting 2 is then at most \((1-ku_4)/2\). Since 2 has neighbors \(1,3,7,10\), its omitted contact requires
\[
F_{27}\ge k+\frac{ak^2}{4-3a^2}=\frac{-178+130\sqrt2}{23}>\frac14.
\]
Thus every law fills 3 and 10 in this branch. The exact omission and residual enumeration below, restricted to these conditions and at least one law omitting 2, gives 1,570 necessary families. The companion rejects them all by outward contact intervals.

## 3. The branch with every law filling site 2

In a hypothetical non-SPN trim, let a signature consist of an omission mask \(O\) and positive residual mask \(R\subseteq O\), with \(R\ne\varnothing\). Two laws with the same omission mask differ along a nonpositive direction on its tangent deletion. The full-cap cut census permits repeats in this branch only for the two-site masks \(\{0,10\}\) and \(\{3,10\}\). For a two-site omission both residuals must be positive, by the principal rule. Hence each omission mask determines one realized signature even if it represents more than one law. Retaining one representative per realized signature preserves every witness condition below.

For two laws \(u,v\), their cross energy \(u^{\mathsf T}Kv\) is nonnegative. It is zero exactly when the residual of either law is disjoint from the other's support. In that case their midpoint is a law with omission intersection and residual union. For distinct omission masks, the cut test requires the direction \(v-u\) to admit the signs at exclusive omissions and zeros at common omissions. Realized masks are thus a clique in the compatibility graph. Finally, the union of possible exact edge witnesses must give every omitted site four retained active neighbors. These necessary tests use all realized masks together; they do not assume all candidate configurations occur.

**Order at vertex 7.** If some law omits 7, masses at 7 are nonincreasing in the common strict order of the laws by 8 and 9. For a contradiction, let \(d=v-u\) point in this order with \(d_7=y>0\). The cut list gives \(d_0,d_8,d_9\ge0\). A law omitting 7 forces all its weights to \(0,8,9\) to be at least \(2-2a-1/4>1/2\). Since \(v\) fills 7, its difference contact requires \(d_2=-r<0\). Set \(X=d_0+d_8+d_9\). Row 7 gives \(2y+X/2\le r/4\). The remaining admissible cuts give \(d_1,d_5,d_6\le0\) and \(d_{10}\ge0\). Write \(t=(d_3)_+\), \(z=d_{10}\), \(D=(-d_4)_+\), and \(B=-d_5-d_6\). Comparing the common row at 2, the entering rows 3 and 10, the departing rows 5 and 6, and the common row at 4 gives
\[
\begin{aligned}
2r&\le a(t+z)+y/4, &
2t&\le a(r+D), &
2z&\le a(r+D+B),\\
B&\le a(X+z),&
2D&\le a(X+t+z).
\end{aligned}
\]
With \(X\le r/2\) and \(a<3/5\), these imply \(t+z\le39r/32\), and then \(2r\le61r/80\), a contradiction. The proof includes coordinate ties. In particular a law filling 7 must precede any law omitting it.



```{=latex}
\newpage
```

## 4. Exact completion

The solver-free replay first contracts nonnegative contact products and imposes equality of law totals. For each pair it tries all possible sign charts of the difference, using equal tangent totals and the signs of differences of exact and omitted contact rows. The hull of the surviving chart boxes is still an outer box. Half-box exclusions are justified by exact positivity of their optimistic cut pencils. The replay also uses a mass lower bound obtained by testing explicit probability vectors on the upper-weight matrix. To test positivity on the residual-orthogonal tangent, an unmixed sign cut may delete the entire positive residual support; the orthogonality equation forces those coordinates to vanish. For three laws in order, zero cross energy of the outer laws forces zero cross energy of both inner pairs: the two tangent differences are on one nonpositive Lorentz sheet, so their sum has nonpositive energy and can be null only if both summands are null. In the positive semidefinite tangent case the same conclusion follows directly.

The last boxes are tested by linear outer inequalities. A product of two intervals is relaxed by the four affine McCormick inequalities; additional rows apply these inequalities to signed differences. A tangent cut with upper crossing weights \(U_e\) gives a deficit budget: if reducing crossing edge \(e\) by \(D_e>0\) alone makes the pencil positive definite, then
\(\sum_e (U_e-F_e)/D_e\le1\) is necessary for a nonpositive direction. Otherwise a convex combination of the positive definite pencils dominates the actual crossing entries. Keeping the componentwise minimum of nonnegative budget coefficients over several admissible cuts gives a valid common relaxation.

| All-fill-2 stage | Families remaining |
|:--|--:|
| Contact intervals on the exhaustive mintrim enumeration | 18,739 |
| Chart-specific contact differences and stable-residual closure | 326 |
| Additional interval, half-box, and residual-orthogonal tests | 230 |
| Exact rational multiplier exclusions | 153 |
| Mixed-sign principal test and vertex-7 order | 26 |
| Principal tests and one normalized difference contradiction | 3 |
| Exact directed bound refinements and final exclusions | 0 |

The last pair normalizes each sign half of its nonzero tangent difference to mass one. A nonnegative integer combination of seven directed contact rows must then be at most zero, while the sum of its two minimum coefficients on the sign halves is \(743909\) in the verifier's units. For the final three families, sparse nonnegative integer combinations of rational rows certify directed bounds on individual variables; two boxes then lose all admissible pair charts, and the last box has an exact positive infeasibility margin. Every certificate is replayed from regenerated boxes. The stored integers are proof data, not a numerical solver premise.

This proves the theorem without imposing equality on structural long pairs. It does not cover the high bridge \(F_{27}>1/4\), increase the complete E12 parent count, give a path-strengthened comparison, or settle the least order of ordinary failure.
