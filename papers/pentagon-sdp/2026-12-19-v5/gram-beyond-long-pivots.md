---
title: "Gram comparison beyond dominant pentagon pivots"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
geometry: margin=0.92in
papersize: a4
fontsize: 11pt
colorlinks: false
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

**Abstract.** Consider a radial pentagon with three nonsingleton clone classes and two adjacent singleton classes in long cyclic order. We give an ordinary semidefinite comparison at the original input capacity when all short pairs from both singletons to the opposite class are prescribed, along with an arbitrary matching between the remaining two classes. Class sizes are unbounded and fine decrements can vary independently. A balanced subfamily admits this comparison even though every eligible long-pivot construction with zero exterior raw entries fails.

## 1. Setting and theorem

Let \(J,A,P,Q,B\) be the original classes in cyclic long order, with sizes \(m,k,1,1,\ell\), where \(m,k,\ell\ge2\). All within-class and consecutive-class pairs are long. On the other pairs the independent raw decrements \(F_{ij}\) lie in \([0,a]\), where \(a=2-\sqrt2\); all long and diagonal decrements are zero. Write \(\mathbf{J}=\mathbf1\mathbf1^\top\) for an all-ones matrix of the appropriate size and set
\[
 \lambda=\min_{x\ge0,\ \mathbf1^\top x=1}x^\top(2I+F)x .
\]
A positive semidefinite matrix with diagonal \(2-\lambda\), long entries \(-\lambda\), and marked entries at most \(F_{ij}-\lambda\) gives the desired ordinary comparison: divide it by \(2-\lambda\) to get a correlation matrix. There is no physical raw cap on free output entries.

**Theorem.** At the original input capacity there is an ordinary positive semidefinite comparison that matches all long pairs and dominates **every** pair in \(PJ\) and \(QJ\), together with any prescribed matching in \(AB\). There is no bound on any of the three nonsingleton class sizes.

The one-rectangle threshold and the [two-nonsingleton result](https://github.com/isobed18/dots-maths/tree/306ea1228034e4f4e558b3e5079c8d27ff3ba264/papers/pentagon-sdp/2026-12-19-v4) have different hypotheses. The [earlier common-target comparisons](https://github.com/isobed18/dots-maths/blob/48956fa5d99b5461c1d3126d7b8abfbb25b5dc7c/papers/pentagon-sdp/2026-12-19-v1/proofs/c5-two-short-pairs-singleton-sources.md) are finite-order. Here all stated orders follow analytically.

## 2. Supported trial and path completion

Keep every site of \(J\) as its own group, and aggregate \(A,B\) separately, in mass coordinates with diagonals \(2/k,2/\ell\). The singletons retain diagonal 2. For \(z=P,Q\) let \(v_z\) be the actual fine row of decrements from \(z\) into \(J\). If its sum is at most 2 put \(u_z=v_z\); otherwise scale the whole row to sum 2, setting \(u_z=2v_z/(\mathbf1^\top v_z)\). Thus \(0\le u_z\le v_z\) coordinatewise. Define \(R_z=1-\mathbf1^\top u_z/2\) and \(D_z=2-\|u_z\|^2/2\). Then \(0\le R_z\le1\) and \(D_z\ge2-a>1\), because \(0\le u_{z,i}\le a\) and \(\mathbf1^\top u_z\le2\). Abbreviate the two subscripts \(P,Q\) by \(x,y\) and set
\[
 S=\max\!\left\{\frac{k}{2}+\frac{R_x^2}{D_x},\ 
                     \frac{\ell}{2}+\frac{R_y^2}{D_y}\right\},
 \qquad t=\frac1{m/2+S},\qquad s=\frac1S .
\]

To check \(t\ge\lambda\), use the shore and singleton attaining the maximum. If the row was not scaled, the supported matrix on \(J\), the shore of size \(d\), and the singleton has exactly the original fine coefficients after uniform aggregation of the shore. Its inverse-one weights are \(d/2\) on the aggregated shore, \(R_z/D_z\) on the singleton, and \((1-u_{z,i}R_z/D_z)/2\) on \(J\). These weights are nonnegative and sum to \(m/2+d/2+R_z^2/D_z\). Normalization and uniform lift across the shore give an admissible trial of energy at most \(t\). If the row was scaled then \(R_z=0\), so the singleton has zero mass; the uniform trial on the entire long set consisting of \(J\) and the chosen shore gives exactly \(t\). No majorization claim is needed for a clipped entry with zero trial mass.

At shift \(t\), pivot \(2I-t\mathbf{J}\) on \(J\). It is positive definite since \(t m/2<1\). For any remaining raw row \(u_i\) into \(J\), put \(R_i=1-\mathbf1^\top u_i/2\). Its and another remaining raw row's Schur subtraction, including the initial shift, is
\[
 t+(u_i-t\mathbf1)^\top(2I-t\mathbf{J})^{-1}(u_j-t\mathbf1)
 =\frac{u_i^\top u_j}{2}+sR_iR_j .
\]
The rows from \(A,B\) into \(J\) have raw value zero. The remaining specified residual graph is the path \(A-P-Q-B\).

For an end of size \(d\) and adjacent singleton with mark \(z\), the residual end diagonal is \(g=2/d-s\), the cross entry is \(-sR_z\), and the singleton diagonal is \(D_z-sR_z^2\). If \(g=0\), the choice of \(S\) forces \(R_z=0\); the end is a zero diagonal with zero cross entry. Otherwise eliminating that end leaves
\[
 D_z-sR_z^2-\frac{s^2R_z^2}{g}=D_z-\frac{R_z^2}{S-d/2}\ge0 .
\]
For the middle \(P,Q\) edge the residual is \(2I_2-UU^\top/2-sRR^\top\), with the two \(u_z\) as rows of \(U\) and \(R=(R_x,R_y)^\top\). The removed matrix is positive semidefinite. Since \(s\le1\), its trace is bounded above by
\[
 \sum_{z=x,y}\{a(1-R_z)+R_z^2\}\le2 .
\]
Indeed the convex quadratic in braces has value \(a\) at 0 and 1 at 1. This shows positive semidefiniteness of the middle edge. The three residual edges agree on their shared vertex diagonals and glue along the path: identify the common one-vector span and put the new orthogonal component in an independent summand. Then restore the pivot. No other residual pair is required at this stage.

## 3. Fine lift and matching

Lift by group indicators and add the independent contrast covariance \(2(I-\mathbf{J}/d)\) on each aggregated group of size \(d\). This restores all within-group long pairs and the diagonal \(2-t\), while preserving all singleton-to-\(J\) inequalities and every cross long entry. Let \(w\) be the raw \(AB\) quotient entry at this shift. Its \(2\times2\) principal Gram and Cauchy–Schwarz give
\[
 w\le t+\sqrt{(2/k-t)(2/\ell-t)}\le2/\sqrt{k\ell}\le1.
\]
Write \(\Pi_d=I-\mathbf{J}/d\). If there is one mark \((i,j)\) in \(AB\), a centered outer product \((\Pi_k e_i)(\Pi_\ell e_j)^\top\), scaled to cancel the positive deficit \((w-F_{ij})_+\), has operator norm at most \(2/\sqrt{(k-1)(\ell-1)}\le2\).

If the matching has \(L\ge2\) entries, project its partial permutation matrix on both contrast spaces. Its norm is at most one and each marked response is \(1-1/k-1/\ell+L/(k\ell)\ge1/2\); the bound follows from \((k-2)(\ell-2)\ge0\). Scale by the largest positive deficit divided by this response. The scale is at most two. In either case subtract the correction in the cross block between the two contrast spaces. Their diagonal blocks are both \(2I\), so a correction of norm at most two preserves positive semidefiniteness. No marked \(J\) entry or long pair changes. Finally add \((t-\lambda)\mathbf{J}\), also positive semidefinite, to reach the required original normalization.

## 4. A limitation of the zero-exterior long pivot

Let \(m=2,\ k=\ell\), and let both singleton marks meet the same fine site \(v\in J\). For a pivot consisting of \(N\) entirely long fine sites, consider shift \(t_0=2/N\) with zero raw exterior off-diagonal entries. In this ansatz raw cross matrix \(V\) must satisfy \(V^\top\mathbf1=2\mathbf1\), by the pivot's null vector, and \(\|V\|\le2\), by its Schur complement against the exterior block. Indeed the inverse on pivot contrasts is \(I/2\), so that complement is \(2I-V^\top V/2\). This implies exterior size at most \(N\) by applying \(V^\top\) to \(\mathbf1\).

Every entirely long set lies within at most two consecutive original classes. For these sizes the only sets large enough to serve as a pivot are \(A\cup J\) and \(J\cup B\), both balanced against their exterior. Thus \(V\) is square, and its column sums and norm bound force \(V\mathbf1=2\mathbf1\) by equality in Cauchy–Schwarz. The row of \(v\) has only two possibly nonzero cells: its two marked contacts with \(P,Q\). Their sum is at most \(2a<2\), a contradiction. This rules out the specified ansatz even with signed cross coefficients and positive paid outputs below the input bound. It is **not** a counterexample to ordinary semidefinite comparison: the theorem supplies that comparison for every fine input in the family.

The proof is analytic. The reproducibility script supplies exact arithmetic examples including scaled trial rows, unequal flanks and multiple marks. Background: [Zhou, ordinary relaxation, §5](https://arxiv.org/html/2611.38525v3#S5); [Laurent, positive semidefinite completion](https://doi.org/10.1016/0024-3795(95)00741-5). We make no claim about the path-strengthened relaxation or arbitrary patterns of marked pairs.
