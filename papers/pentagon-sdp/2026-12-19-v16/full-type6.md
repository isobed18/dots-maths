---
title: "Ordinary Gram comparison on the full Type 6 radial box"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
papersize: a4
geometry: margin=0.90in
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
colorlinks: false
fontsize: 10pt
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

**Abstract.** Every independent physical weighting of the twelve-site Type 6 radial link admits ordinary Gram comparison at the original capacity. Exact projected cut tests and a minimum trim reduce the problem to three contact cases. Small polytope-vertex checks and aggregate contact inequalities exclude each case without a feasibility solver.

## 1. Statement and reductions

Use Type 6 from [Release 13](https://github.com/isobed18/dots-maths/tree/a5c285c8dea545d39378beceea8d961736fc85f2/papers/pentagon-sdp/2026-12-19-v13), with adjacency masks
\[
(338,1541,2186,788,3081,1856,2209,1348,169,2090,178,596).
\]
Write \(M=2I+F\), where the symmetric weights \(F_{ij}\) on the edges independently lie in \([0,a]\), \(a=2-\sqrt2\), and the other entries vanish. Let \(\lambda=\min_{p\in\Delta}p^\top Mp\). Ordinary comparison is a PSD matrix with diagonal \(2-\lambda\) and off-diagonal entries at most the corresponding entries of \(K=M-\lambda\mathbf1\mathbf1^\top\). Equivalently \(K\) is a sum of a PSD and an entrywise nonnegative matrix.

**Theorem.** Ordinary comparison holds for every Type 6 table in the full physical box at its original \(\lambda\).

Minimize the sum of retained edge weights among \(0\le F'\le F\) with \(K'=2I+F'-\lambda\mathbf1\mathbf1^\top\) copositive, as in [Release 15](https://github.com/isobed18/dots-maths/tree/ff092bd9d07d89c2e7e20a90a157dcc876120dd1/papers/pentagon-sdp/2026-12-19-v15). We write \(F,K\) for the retained table below. A zero law, in inverse-one scale, is \(u\ge0\) with \((2I+F)u\ge\mathbf1\), equality on its support and \(\sum_i u_i=1/\lambda\). Each mass is at most \(1/2\). At an omitted site all four incident edges and all four neighboring masses must be positive since \(3a/2<1\); in particular omissions are independent. Every positive edge has a zero law with zero residual on both endpoints by [Dickinson–Hildebrand, Corollary 25](https://doi.org/10.1016/j.jmaa.2016.01.063).

A direction is tangent if its sum is zero. A site is stable if the tangent form is strictly positive away from zero on its deletion. At rational cap \(293/500>a\), the seven non-PD sign cuts, with the bit of vertex 11 anchored off, are
\[
852,\ 854,\ 1860,\ 1861,\ 1876,\ 1877,\ 1878 .
\]
Their respective unstable deletion sets are
\(\{1,10\},\{1,10\},\{0,4\},\{0,4\},\{0,1,4,10\},\{0,4\},\{1,10\}\).
All other sites are stable. This follows by taking the outer cap on edges across the sign cut and zero on same-side edges, then testing positive definiteness in a tangent basis. Therefore any nonzero nonpositive tangent direction has, up to overall sign, strict positive coordinates \(P=\{2,6,8,9\}\), negative coordinates \(Q=\{3,5,7,11\}\). The weak square is \(A=(10,0)\), \(B=(4,1)\). None of the seven cuts has pattern \(01\) within either ordered shore; ties can be assigned either sign. Both full-shore deletions are strictly positive.

A zero with residual only on stable sites gives ordinary comparison. If it is the only zero, trim forces its residual to vanish. Otherwise a difference from another zero is nonpositive tangent and has strictly positive coordinates at every site of its residual support. Fixed stable signs then imply no nonzero nonpositive tangent direction annihilates the residual. Centering along the law shows \(K\) is PSD on the residual-orthogonal hyperplane, so it has at most one negative eigenvalue, and [Zhou, Lemma 5.4](https://arxiv.org/html/2611.38525v3#S5.SS1) gives the claimed decomposition. The zero-residual case follows by centering directly on the tangent, where at most one negative eigenvalue is possible by any stable deletion. A second useful test is a zero with at most one omission, or exactly two omissions with one residual zero: retain its support plus at most one exact omitted coordinate and make the quadratic test vector nonnegative there by a sign choice. Translate along the null law to reach the orthant. This gives a PSD principal matrix of order eleven, and [Shaked-Monderer, Lemma 3.1](https://doi.org/10.1016/j.laa.2016.07.018) gives ordinary comparison.

## 2. Residual case split

Assume ordinary comparison has not yet been proved for the retained table. Distinct laws are strictly ordered on every stable coordinate, by the signs of their tangent difference. Use increasing coordinates on \(P\) for the order. There is a unique low and high extreme by compactness. Every interior law fills all stable sites; by the previous principal test it omits an entire weak shore, with both residuals positive. Two laws cannot omit the same shore by strict tangent positivity on that deletion.

Nor can one law omit all of \(A\) and another all of \(B\). Put \(p=\mu_1+\mu_4\) when \(\mu\) omits \(A\), and \(q=\nu_0+\nu_{10}\) when \(\nu\) omits \(B\). Omitted contacts give \(p,q\ge 1/a-1\). If \(\nu-\mu\) has the positive orientation, compare the omitted and active rows at 0 and 4: the exterior neighbors \(6,8\) strictly increase, and \(3,11\) strictly decrease, respectively. Their weights are positive. This gives \(2\nu_0<ap\), \(2\mu_4<aq\). For negative orientation use vertices 10 and 1, with exterior neighbors \(5,7\) and \(2,9\). Both cases give \(q<(1+ap)/2,\ p<(1+aq)/2\), contradicting \(1/a-1=1/(2-a)\). Thus there is at most one interior law.

All weak edges remain positive: if one is absent, both its endpoints are active at every zero, and trim clears the other two adjacent residual coordinates by their edge witness (or both are active if their edge is absent). Then only stable residual remains. The four weak edge witnesses now require the two extremes to have singleton weak residuals whose labels cover the weak square. These labels are one shore. Up to shore interchange and the forbidden \(01\) order, they are 10 for the low law and 0 for the high law. The automorphism \((1,0,6,5,10,3,2,11,9,8,4,7)\) interchanges the shores, preserving the stable orientation; \((10,4,3,2,1,6,5,8,7,11,0,9)\) reverses the orientation and exchanges the extreme labels.

Call an extreme pure if it has no stable positive residual. If its weak companion is active, delete its residual site, leaving the law null. Every negative tangent direction in that principal matrix can be oriented positive on all stable omissions (compare the other extreme and use the fixed stable signs). Translate along the law into the orthant, a contradiction. Thus the principal matrix is PSD and comparison follows. Otherwise a pure low law omits both \(A\) and at least one of \(L=\{2,9\}\): the first two omissions with only one residual would not suffice, and no other positive-side stable omission is independent of \(A\). A pure high is symmetric. There is no interior in this case, by the two full-shore omission tests.

If both extremes are mixed and there is no interior, their stable positive residuals lie in \(L\) for the low law and \(H=\{3,11\}\) for the high law. In fact trim rules out low stable residuals adjacent to 0 and high ones adjacent to 10. Every \(L\times H\) edge exists and would be retained if one of its endpoints were omitted, but neither law clears both endpoints of an edge between the two residual supports. This excludes the mixed two-law case.

## 3. Rational weight tests

Set \(b=586/1000>a\), \(\kappa=1/b-3/2\), \(\ell=1/b-1\), and \(V=\{6,8\}\), \(D=\{5,7\}\). Write \(w(C,E)\) for the sum of link edge weights between disjoint sets \(C,E\). For deletion of 10 with a nonpositive direction, the cut masks, ignoring the bit of the deleted vertex, are 852 and 854. The following strict lower bounds hold:
\[
 w(4,H)>.650,\quad w(V,D)>1.746,\quad w(V,H)>.764 .
\]
Reflection supplies the corresponding bounds on deletion of 0. If a full nonpositive direction has mask in \(\{852,854\}\) or \(\{1861,1877\}\), then \(w(L,H)>1.884\) and \(w(V,D)>1.648\). In the former mask pair \(w(4,H)>.641\), \(w(V,H)>.716\); in the latter \(w(1,L)>.641\), \(w(D,L)>.716\).

To certify a bound \(w(C,E)>c\), maximize other adverse-cut weights to \(b\), and check strict tangent positivity at all vertices of the box \(0\le w_i\le b,\ \sum w_i=c\) on the selected edges; all but at most one coordinate are 0 or \(b\). If the input sum is smaller, increase the selected weights up to \(c\) first. Sign-orthant monotonicity then gives the strict bound, with entries that do not cross the cut discarded. All checks use rational weights and integer Bareiss pivots on a tangent basis. The accompanying checker verifies each threshold, the cut census and both automorphisms.

## 4. Contact contradictions

**Pure low.** Delete vertex 10. The pure low law is null on that principal matrix, so it suffices that its tangent deletion is positive. Otherwise the Section 3 bounds apply. An omitted member of \(L\) gives each of the two \(H\) masses at least \(\kappa\). Using rows 1 and 4, \(u_1+u_4\le1-(.650/2)\kappa\). Omitted 0 and 10 each require a neighboring mass sum of at least \(1/b\); hence \(u_V,u_D\ge r=\ell+(.650/2)\kappa\), where subscripts on sets denote mass sums. The sum of the four active \(V,D\) rows is at least \(4r+1.700(2r-1)>4\), since each mass in either bank is at least \(r-1/2\). The exact excess is \(2881/117200\). Pure high follows by reflection.

**Same-shore interior.** Let the central law \(z\) omit \(A\). The low-to-central and central-to-high differences are in deletions 10 and 0, respectively. This gives \(w(4,H),w(1,L)>.650\) and both cross-bank sums \(w(V,H),w(D,L)>.764\), in addition to \(w(V,D)>1.746\). Put \(T=\sum_{i\in H}F_{4i}z_i+\sum_{i\in L}F_{1i}z_i\) and \(x=z_L+z_H\). From rows 1 and 4, \(z_1+z_4=1-T/2\); omitted contacts force \(z_V,z_D\ge\ell+T/2\). By the active rows, each mass in \(L\) is at least \(\kappa-.293 z_H\), and each mass in \(H\) is at least \(\kappa-.293 z_L\). Also \(T\ge.650(x-1)\) since every mass in a bank is at least its bank sum minus \(1/2\). Each edge in the two terms of \(T\) has weight at least \(.064\), and the weight remaining in each two-edge bank after subtraction is at least \(.522\). Therefore
\[
 T\ge2(.522)\kappa+(.064-.522\cdot.293)X(T),\qquad X(T)=1+T/.650 .
\]
When multiplying a possibly negative lower mass bound by a lower coefficient, first take its maximum with zero, then drop that maximum in the resulting lower bound. The right side decreases and exceeds \(.11\) at \(T=.11\). Thus \(T>.11\). The four active \(V,D\) rows give
\[
4\ge 2(2\ell+T)+1.746(2\ell+T-1)+.764(2\kappa-.293X(T)).
\]
The right side increases and exceeds 4 already at \(T=.11\). This excludes the case.

**Opposite-shore interior.** Before interchanging shores the successive cut masks are \(\{1860,1861\}\) and \(\{854,1878\}\): the two \(B\) sites strictly decrease into the interior and increase out, and weak residual sites fix the remaining admissible weak-bit choices. Apply the shore-interchange automorphism above. Then \(z\) omits \(A\), with successive mask sets \(\{852,854\}\) and \(\{1861,1877\}\). Use the same \(T,x\) as before. The equations \(z_1+z_4=1-T/2\) and \(z_V,z_D\ge\ell+T/2\) are unchanged. In particular each \(V,D\) mass is at least \(\kappa\); the \(V\times D\) weight bound makes each bank row sum at least \(1.648-2b=.476\). Hence each \(V,D\) mass is at most \(1/2-.238\kappa\). Improve the \(L,H\) lower bound above by replacing \(\kappa\) with \(K_0=\kappa(1+.293\cdot.238)\).

The lower weight bounds on individual edges in \(L\times H\), from \(B\) to the corresponding exterior bank, and in \(V\times H,D\times L\), are \(.126,.055,.130\), respectively, by subtracting cap bounds for the other edges in each weight sum. Each \(L,H\) mass is at most
\[
 \tfrac12-\tfrac12\big[.126 z_{\mathrm{opp}}+.055(\tfrac12-T/2)
                            +.130(\kappa+T/2)\big].
\]
This uses the active row, \(z_B\ge 1/2-T/2\) for each of the two individual weak masses, and the lower bound on each \(V,D\) mass from its bank sum. Summing the two bank-wise upper bounds and using each bank's pressure contribution to \(T\) (its masses are at least its sum minus its individual upper bound) yields
\[
 x\le X(T)=\frac{1-.055(1/2-T/2)-.130(\kappa+T/2)+T/.641}{1.063}.
\]
Subtracting \(.055\) from each exterior pressure weight now gives
\[
 T\ge2(.531)K_0+(.055-.531\cdot.293)X(T) .
\]
Its decreasing right side is greater than \(.129\) at \(T=.11\). The same active-row summation gives
\[
 4\ge 2(2\ell+T)+1.648(2\ell+T-1)+.716(2K_0-.293 X(T)).
\]
Its increasing right side exceeds \(4.004\) at \(T=.11\). This excludes the last case. All strict comparisons at \(.11\) and the indicated slopes are rational.

The retained matrix is therefore SPN in every case. Its PSD comparison is also valid for the input because trim only lowered off-diagonal bounds and did not change \(\lambda\).

**Scope.** This theorem settles ordinary comparison for this single twelve-site topology, not all order-twelve links, any path-strengthened comparison, or any least failing order.
