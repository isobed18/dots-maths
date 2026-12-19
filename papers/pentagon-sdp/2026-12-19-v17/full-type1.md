---
title: "Ordinary Gram comparison on the full Type 1 radial box"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
geometry: margin=0.94in
papersize: a4
fontsize: 10pt
colorlinks: false
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

**Abstract.** The twelve-site Type 1 radial link satisfies ordinary Gram comparison at the original capacity throughout its independent physical edge-weight box. A singular sign cut at the physical endpoint is handled by continuity. The remaining cuts and the zero laws of a minimum trim give a finite list of cases, all excluded by exact interval and linear certificates.

## 1. Statement and endpoint

Use Type 1 of [Release 13](https://github.com/isobed18/dots-maths/tree/a5c285c8dea545d39378beceea8d961736fc85f2/papers/pentagon-sdp/2026-12-19-v13), with adjacency masks
\[
(114,645,3082,788,3081,897,1665,2146,3112,106,340,404).
\]
Let \(M=2I+F\), where the edge entries of the symmetric matrix \(F\) independently range over \([0,a]\), \(a=2-\sqrt2\), and nonedges have zero entries. Put \(\lambda=\min_{p\in\Delta}p^\mathsf{T}Mp\) and \(K=M-\lambda\mathbf1\mathbf1^\mathsf{T}\). Ordinary Gram comparison at the original capacity is a PSD matrix with the diagonal of \(K\) and off-diagonal entries bounded above by those of \(K\). This is equivalent to \(K\) being SPN (a sum of a PSD matrix and an entrywise nonnegative matrix), by moving any nonnegative diagonal remainder into the PSD term.

**Theorem.** Every Type 1 table in the full physical box admits ordinary Gram comparison at the original capacity.

A tangent vector has coordinate sum zero. On a fixed sign cut, its least possible tangent energy over a uniform weight box occurs by putting the cap on crossing edges and zero elsewhere. Anchor bit 11 off. At the rational overcap \(b=293/500\) the only cuts whose tangent pencils are not positive definite are
\[
 374,\quad 901,\ 916,\ 917,\ 980,\ 981,\ 1925,\ 1941 .
\]
The eight lists of unstable coordinate deletions are respectively \[
\varnothing,\{4,10\},\{0,6\},\{0,4,6,10\},\{0,6\},\{0,6\},\{4,10\},\{4,10\}.
\]

At the physical cap, cut 374 has a null direction: put magnitude \(\sqrt2\) on \(U=\{0,4,6,10\}\), magnitude one elsewhere, and use the cut signs. Its coordinate sum is zero. Each weak vertex has two weak and two other crossing neighbors; each other vertex has one weak and two other crossing neighbors. Thus the cut matrix kills this vector, and it is PSD on the tangent because every coordinate deletion is positive definite at \(b\), hence at \(a\) by interpolation with \(2I\). The null vector has no zero coordinates, so it and one coordinate-deletion space span the tangent. Interpolation with \(2I\) again gives strict tangent positivity for this cut at every smaller cap. It suffices to prove the theorem when all weights are \(<a\), then take the limit from scaled input tables: their minimum shifts converge by uniform convergence on \(\Delta\), and PSD comparators have bounded diagonal and hence bounded entries.

In the strict box only the seven other cuts remain. Up to overall reversal the stable signs are positive on \(P=\{2,7,8,9\}\) and negative on \(Q=\{1,3,5,11\}\). The weak ordered shores are \(A=(0,10)\) and \(B=(4,6)\): no listed cut gives pattern \(01\) on either shore; a zero coordinate may be given either sign. Both same-shore tangent double deletions are strictly positive. A site is called stable in the current table if its tangent deletion is positive definite; all eight sites outside \(U\) are stable throughout. The exact replay checks these assertions.

## 2. Trim and zero laws

Take a minimum-total genuine trim \(0\le F'\le F\) preserving copositivity of \(2I+F'-\lambda\mathbf1\mathbf1^\mathsf{T}\); the minimum exists and its simplex shift is still \(\lambda\). Use \(F,K\) for the trimmed matrices. In inverse-one scale a law is \(u\ge0\), \((2I+F)u\ge\mathbf1\), with equality on its positive support and total mass \(1/\lambda\). Its residual is \((2I+F)u-\mathbf1\). All masses are at most \(1/2\), and any omission requires all four neighboring masses and incident weights positive, since three capped contacts cannot total one. In particular omission sets are independent. Every retained positive edge has a law with zero residual at both endpoints by [Dickinson–Hildebrand, Corollary 25](https://doi.org/10.1016/j.jmaa.2016.01.063).

A law with residual supported only at stable sites gives comparison. For distinct normalized laws their difference has nonpositive tangent energy and therefore strict signs on all stable coordinates. Orient the nonpositive tangent cone using \(x_2>0\). Its section \(x_2=1\) is convex, since the quadratic part on the \(x_2=0\) tangent is positive definite. Hence the sign at each site stable in the current table is fixed on this section. Comparing the law with another one shows that these signs, up to reversal, agree on its residual support. No nonzero nonpositive tangent vector is then orthogonal to that residual. Centering along the law makes \(K\) positive semidefinite on the residual-orthogonal hyperplane, and [Zhou, Lemma 5.4](https://arxiv.org/html/2611.38525v3#S5.SS1) applies. A sole law has zero residual by the edge witness and the omitted-site condition; the zero-residual case follows by direct centering, since the tangent has at most one negative eigenvalue. A separate test: a law with at most one omission, or with two omissions and one exact omitted row, gives a PSD principal matrix of order eleven. Keep the positive support and at most one exact omitted site; orient a test vector nonnegative at that site and translate along the null law into the orthant. Then apply [Shaked–Monderer, Lemma 3.2](https://arxiv.org/abs/1604.02172).

The laws have a strict common order on stable coordinates, oriented by increasing \(P\). Every interior law fills the stable sites and, by the principal test, omits one entire weak shore with both residuals positive. The double-deletion test rules out two laws omitting the same shore. Opposite full omissions are also impossible. If \(u_A=0\) and \(v_B=0\), put \(p=u_4+u_6\) and \(q=v_0+v_{10}\). Omitted rows give \(p,q\ge1/a-1\). For the positive orientation of \(v-u\) compare rows 10 and 4: the exterior neighbors of 10 increase, those of 4 decrease, and the omitted-law incident weights are positive. Thus \(2v_{10}<ap\), \(2u_4<aq\). For the reverse orientation use rows 0 and 6. In either case \(q<(1+ap)/2\), \(p<(1+aq)/2\), a contradiction to \(1/a-1=1/(2-a)\). There is at most one interior law.

A weak-square edge of weight at most \(.2426<2-3a\) makes both endpoints active at every law. Its complementary weak-square edge either has a witness exact at its two ends, or is absent, making those two sites active as well. This closes the table by the stable-residual test. Otherwise each weak-square edge has a witness whose nonempty weak residual is a singleton: the two complementary sites are adjacent, so cannot both be omitted. Those singleton witnesses must be the low and high extremes. Their weak residual labels meet all edges and hence form one shore. The graph permits an orientation-preserving shore interchange; within either shore the forbidden pattern \(01\) fixes the order. We may take the low residual at 0 and the high one at 10. Their individual coordinate deletions must be unstable, or their residual would be stable-only.

## 3. Exhaustive contact cases

Set \(L=\{7,9\}\), \(H=\{3,11\}\), \(V=\{2,8\}\), \(D=\{1,5\}\). A pure extreme has no positive stable residual. If its weak companion is active, remove its residual site; the remaining law is null there. Any negative tangent direction can be oriented positive on the remaining omitted sites by the stable signs (compare with the other extreme). Center and translate into the orthant, a contradiction. The PSD-principal criterion of [Shaked–Monderer, Lemma 3.1](https://arxiv.org/abs/1604.02172) closes that case. If the companion is omitted, the low pure law omits \(A\) and at least one member of \(L\). No other stable site can be omitted at the low end and independent of \(A\). The two full-omission tests preclude an interior law. Reflection handles a high pure law.

Whenever the interior is absent or omits \(A\), a mixed low extreme has stable residuals only in \(L\), and a mixed high extreme only in \(H\). Otherwise an edge from a stable positive residual to the opposite extreme's weak residual could not have a simultaneous exact witness. These edges are retained by the omitted-site condition, and an interior omitting \(A\) cannot witness them either. With only two laws, the same edge-witness rule forbids edges between their stable residual supports. Here \(L\times H\) is a matching; the remaining nonedges are \((7,3),(9,11)\), exchanged by a graph automorphism fixing the weak labels. Thus in the mixed two-law case the residual supports reduce to \(\{0,7\}\), \(\{10,3\}\). The matching argument is not used when an interior law exists.

An interior law omitting either shore forces both extreme laws to fill their weak companions, by exclusion of two complete omissions. Deletion-cut masks for 0 reduce to 916 and 980; those for 10 reduce to 901 and 917, disregarding the deleted bit. If an interior omits \(A\), its successive difference masks reduce to these sets respectively. If it omits \(B\), the two successive mask sets are \(\{901,1925\}\) and \(\{980,981\}\). In either interior case the extreme-to-extreme masks are \(\{901,917,981\}\). These follow directly by imposing the weak bits in the seven cuts and allowing both sign choices for a coordinate tie. The replay enumerates each independent omission set consistent with the stable order and these sign relations, including additional exact omitted rows permitted by the case.

For two of the arithmetic cases we also use eight certified one-edge exclusions. An entry \(\le .195\) in \(D\times L\) restricts possible unstable sites to \(\{0,6\}\); in \(V\times H\) it restricts them to \(\{4,10\}\). For each bound the replay checks rational adverse-cut pencils on the other deletions, with every other crossing entry at cap. Either remaining pair is adjacent. Trim supplies a simultaneous exact witness for that edge, or both ends are active if its weight is zero. The stable-residual test closes. Thus in unresolved cases all eight entries are \(>.195\).

## 4. Exact replay

For each support/sign chart, the verifier builds necessary inequalities for active and omitted contact rows, equality of total masses and sign constraints for law differences. At cap \(b\) an omitted row forces incident weights at least \(2-3b\) and neighbor masses at least \(1/b-3/2\). Interval endpoints for real unknowns are rounded outward on a \(10^{-6}\) grid. For adverse sign cuts, exact positive-definiteness tests with individual adverse edges reduced supply linear deficit budgets. In detail, if single reductions \(D_e>0\) independently make the capped projected form positive, a nonpositive form requires \(\sum_e(b-w_e)/D_e<1\): otherwise the convex hull of those positive forms contains crossing entries no smaller than the actual ones, while same-sign entries use valid lower bounds. The rule also applies to the indicated coordinate deletions. The row relaxations use interval product bounds and, for the final mixed cases, the four affine product inequalities on a rectangle.

| Contact case | Charts | Final exact tests |
|:--|--:|--:|
| Opposite complete omissions | 32 | 32 interval exclusions |
| Pure extreme, companion omitted | 960 | 32 linear certificates |
| Opposite-shore interior | 2,700 | 93 linear certificates |
| Two mixed extremes, no interior | 1,280 | 212 linear and 7 product certificates |
| Same-shore interior | 1,728 | 548 linear certificates |

Every terminal linear row system is excluded by a stored nonnegative integer combination: its lower bound over the unit box is strictly above the combined right-hand side. The source checks the rational coefficients, including downward bounding of nonnegative budget coefficients in that sum. The default verifier does not run a solver. Its directed floor and ceiling computations use exact integer numerators on the stated grid; the products and scaled endpoints are below the integer precision limit and quotient rounding is outward. Approximate optimization only found candidate multipliers, which are not used until independently verified by integer arithmetic.

These cases exhaust adverse minimum trims. The resulting PSD comparison for a trim compares the original input too, because trim only lowered upper bounds and kept the same capacity. Compactness gives the physical endpoint as in Section 1.

**Scope.** This closes ordinary comparison for the single Type 1 graph. It does not prove a path-strengthened comparison, settle all order-twelve links, or determine the smallest ordinary failure order.

