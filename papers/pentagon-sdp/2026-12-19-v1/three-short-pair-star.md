---
title: "Three short pairs sharing a nonsingleton source in pentagon graph cones"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
geometry: margin=1.04in
fontsize: 11pt
colorlinks: false
---

**Preprint, version 1.** Mathematical and computational assistance: Codex.

**Abstract.** In a fine pentagon cone with five nonempty clone classes and independently varying link angles, select three potential short pairs from one fine site to distinct sites of one other class. Assume both original classes are nonsingletons. Through thirteen sites, an ordinary SDP table at the original normalization matches all structural long pairs and dominates all three selected short pairs. The minimum order of separation for nonnegative objectives restricted to these supports is fourteen. This extends the two-mark comparison in one specific three-mark direction, not to arbitrary triples.

## 1. Capacity and quotient reduction

Index the original classes in long cyclic order, so all within-class pairs and pairs between successive classes are structural long pairs. Structural potential short pairs carry decrements \(B_{ij}\in[0,a]\), \(a=2-\sqrt2\); they count as potential short pairs even at zero decrement. With probability simplex \(\Delta\), the capacity is \(\mathcal C=4-2\lambda\), \(\lambda=\min_{x\in\Delta}x^T(2I+B)x\). Our goal is a PSD matrix \(H\) of diagonal \(2-\lambda\), long entries \(-\lambda\), and paid entries at most \(b-\lambda\) for each actual paid decrement \(b\). Dividing \(2H\) by \(\mathcal C\) gives the unit-diagonal ordinary Gram matrix. 

Write \(p,q\) for the original source and target class sizes. The three marked target sites are distinct, so \(q\ge3\). We may use a refined quotient of groups of size \(m_j\), in which \(2/m_j\) is the diagonal of the unshifted mass form. If \(t\) bounds the original shift above, it suffices to construct the PSD quotient matrix with diagonals \(2/m_j-t\), exact long entries \(-t\), and paid entries at most \(b-t\). Lifting and adding the blockwise zero-sum contrasts of variance two restores each fine diagonal and the within-class long entries. Adding \((t-\lambda)J\) restores the original shift.

## 2. Target class of size at least four

Inflate the unpaid coefficients to the physical cap \(a\) and average short rectangles to form an equitable quotient. Its minimum bounds \(\lambda\) above by uniform-on-class trials. The equitable comparison through thirteen supplies a coarse PSD matrix; write \(\beta\) for the average in the marked rectangle, giving a common unshifted upper bound on its lifted entries.

For marked target coordinates set \(y_j=\beta-b_j\), and give other coordinates the common value \(-\sum_{\rm marked}y_j/(q-3)\). The rank-one correction with source factor \(\Pi_pe_i/(1-1/p)\) and target factor \(y\) subtracts exactly \(y_j\) at every mark and is zero on class constants. For coefficients at a corner of \([0,a]^3\) with \(r\) zeros, set \(\bar\beta=1-r/(pq)\). Its squared norm divided by \(a^2\) is
\[
\frac{r\bar\beta^2+(3-r)(\bar\beta-1)^2+
[3\bar\beta-(3-r)]^2/(q-3)}{1-1/p}.
\]
This quantity is at most \(441/40\) for \(p\ge2,q\ge4,p+q\le10\). The rational check takes the sixty cases in this finite range. The correction is affine in the coefficients; by convexity its norm throughout the cube is less than two since \((441/40)(577/985)^2<4\) and \(a<577/985\). The corrected within-class contrast block remains PSD. No other coarse entries or long pairs change.

## 3. Three-site target class

Let the long-class order be \(I+S,K,J,Q,P\), with \(I\) the marked singleton split from its original source, \(S\) its nonempty remainder, and \(J\) the three-site target. The refined order is \(I,K,Q,P,S,J_1,J_2,J_3\). Use the rational upper cap \(A=577/985\) on unpaid coefficients **in trial energies only**, so each normalized nonnegative trial law gives a valid upper bound \(t\ge\lambda\). The paid variables are ordered by permuting the three target sites; their domain is the tetrahedron \(0\le b_1\le b_2\le b_3\le A\).

On each certificate tetrahedron, take one normalized nonnegative trial whose energy \(t(b)\) is affine for the entire tetrahedron. Its candidates come from exact support solves; only the given law and its valid energy are needed, not minimizer uniqueness. At each corner construct the PSD quotient as follows. Pivot the full target block \(2I_3-tJ_3\), tested positive definite. Its inverse pairing on two projection rows is
\[
 f(U,V)=\tfrac12 U\!\cdot\! V+
 \frac{t(\sum U)(\sum V)}{2(2-3t)} .
\]
Use projection \(L=-t\mathbf1\) for \(K,Q\), a row \(I_0\le b-t\mathbf1\) to pay the three marks, a free \(P_0\), and a one-variable free projection \(S_0=L+u\mathbf1\). After eliminating the target block, the required long pairs on the five unpivoted groups are covered by cliques \(I,S,K\), \(I,S,P\) and the edge \(Q,P\). The \(Q,P\) minor and the \(I,K\) principal are tested before completing the cliques. In each clique, eliminate the positive residual \(I\) diagonal. For the third role \(X=K\) or \(P\), with residual diagonal \(G\), the feasibility condition on \(u\) is the interval where the residual \(S\) variance \(c-2\beta u-\alpha u^2\) dominates the needed Schur cost. If \(G>0\), the cost is \((s_0+s_1u)^2/G\). If \(G=0\), first require \(s_0+s_1u=0\), then nonnegative \(S\) variance. All comparisons are exact, including singleton intervals. The \(K\) and \(P\) intervals have a common point. Identify the shared Gram vectors on \(I,S\), attach the edge \(Q,P\) on \(P\), and restore the target block. The free output projections need not obey the physical decrement cap; they are not entries of the input trial matrix.

Interpolate the four PSD corners of each tetrahedron. The same affine \(t(b)\) makes all long entries, diagonals, and paid upper bounds interpolate exactly. Midpoint splits partition the initial tetrahedra, and permutations recover every input triple. For orders eight through thirteen the 126 initial occupancies give terminal counts \(1,7,24,53,91,140\), 316 in all, with deepest split five. Exact arithmetic verifies each accepted simplex. This variant resolves the saturated three-site target not covered by the contrast argument.

## 4. Sharpness and limits

If there are only one or two paid pairs, use the prior sharp two-pair comparison. The new work here is all three paid pairs in a single star.

The earlier fourteen-site pentagon with class sizes \((2,3,3,3,3)\) and common short decrement \(7/12\) has a rational strictly separating objective supported entirely on structural long pairs. At its original unscaled weights the geometric score exceeds the ordinary upper bound by \(25309/4992>5\). Choose one fine source in the two-site class and all three target sites in a neighboring short class of size three. Add unit objective weight on each of these three marks. Each newly charged ordinary SDP pair has normalized score at most one, so the new ordinary upper bound increases by at most three. The geometric score does not decrease, yielding strict separation with exactly three positive marked weights. This establishes fourteen as the first order for the stated same-source support family.

This proof does not cover arbitrary three pairs, a three-site star whose original source class is a singleton, unrestricted ordinary SDP, or any path-strengthened claim. It uses the ordinary comparison framework of [Zhou](https://arxiv.org/html/2611.38525v3#S5), standard PSD completion ideas as in [Laurent](https://doi.org/10.1016/0024-3795(95)00741-5), and the earlier specific equitable and fourteen-site pentagon results. The new restricted threshold follows from the one-source three-pair comparison through thirteen, not from a new upper witness or a priority claim.
