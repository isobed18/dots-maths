---
title: "Transport and full rows in a prescribed pentagon rectangle"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
geometry: margin=0.95in
papersize: a4
fontsize: 10pt
colorlinks: false
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

**Abstract.** In a radial pentagon with three nonsingleton classes, two complete short rectangles can be dominated simultaneously with a much denser selection in a third rectangle than the previously handled matchings. We give a transportation criterion for that selection. For instance, in a square third rectangle every pair except a permutation can be prescribed. We prove a second construction that pays an entire additional row at every class size even when the transport criterion fails. The contrast-only star cutoff is sharp for its fixed coarse construction, not for ordinary comparison.

## 1. Setup and the coarse entry

Take long cyclic order \(J,A,P,Q,B\) of sizes \(m,k,1,1,\ell\), with \(m,k,\ell\ge2\). Within-class and cyclic-neighbor pairs are structural long. The other pairs are potential short; their symmetric input decrements \(F_{ij}\) are independent in \([0,a]\), \(a=2-\sqrt2\). All long and diagonal decrements are zero. Write \(\mathbf{J}\) for an all-ones matrix of the indicated shape and \(\lambda=\min_{x\in\Delta}x^\top(2I+F)x\), with \(\Delta\) the probability simplex. At shift \(\lambda\) an ordinary comparison is a PSD table with diagonal \(2-\lambda\), long entries \(-\lambda\), and entries at most \(F_{ij}-\lambda\) on all paid pairs. Dividing the table by \(2-\lambda\) gives the feasible correlation matrix. Whenever we say “raw” output we mean its Gram coefficient before subtracting the current shift.

We use the [preceding path completion](https://github.com/isobed18/dots-maths/blob/fc6c43e2c0c16fe0182211c119b68d109862b8a0/papers/pentagon-sdp/2026-12-19-v5/gram-beyond-long-pivots.pdf) at its supported trial shift \(t\ge\lambda\), before correcting the \(AB\) rectangle. Each real source row from \(P,Q\) to \(J\) is left unchanged when its sum is at most two, or scaled down to sum two otherwise. For the resulting rows \(u_P,u_Q\), write \(R_i=1-\mathbf1^\top u_i/2\), \(D_i=2-\|u_i\|^2/2\), and
\[
 S=\max\left\{k/2+R_P^2/D_P,\ \ell/2+R_Q^2/D_Q\right\},
 \qquad t=(m/2+S)^{-1},\qquad s=S^{-1}.
\]
The shifted \(J\) pivot leaves only the prescribed residual path \(A-P-Q-B\), with edge entries \(e_{AP}=-sR_P\), \(e_{PQ}=-u_P^\top u_Q/2-sR_PR_Q\), and \(e_{QB}=-sR_Q\). The singleton diagonals \(v_i=D_i-sR_i^2\) are at least one: \(\|u_i\|^2/2+sR_i^2\le a(1-R_i)+R_i^2\le1\). Choose the residual completion by taking the \(A\) vector proportional to the \(P\) vector plus an orthogonal component, and the \(B\) vector proportional to \(Q\) plus a distinct orthogonal component. Thus the residual \(AB\) entry is \(e_{AP}e_{PQ}e_{QB}/(v_Pv_Q)\le0\). Restoring the pivot adds \(s\) to this residual on the raw scale, so the common raw \(AB\) entry \(w\) obeys
\[
 w\le s\le2/\max(k,\ell).
\]
This argument does not divide by a flank variance and is valid even when a flank variance is zero. Lift both flanks with independent contrast blocks \(2I\) on zero-sum vectors, retaining the given coarse means. Any centered correction of operator norm at most two between these contrast blocks preserves PSD. It changes no long pair and no pair in \(PJ,QJ\); those two rectangles are already fully dominated. The final addition of \((t-\lambda)\mathbf J\) restores the input normalization. If \(w\le0\) no further correction is needed.

## 2. A transportation theorem

**Theorem 1.** Assume \(w>0\), with \(w\) given by the completion above. Suppose there exists a nonnegative \(k\times\ell\) matrix \(Z\) with each row sum \(\ell\), each column sum \(k\), and \(Z_{ij}\le F_{ij}/w\) at every paid \(AB\) cell. Then one ordinary comparison dominates both entire singleton rectangles and all paid \(AB\) pairs, matching every long pair.

The raw \(AB\) block can be changed from \(w\mathbf{J}\) to \(wZ\) by the centered correction \(w(Z-\mathbf{J})\). The row and column equations make \(Z-\mathbf{J}=\Pi_k Z\Pi_\ell\), for \(\Pi_d=I-\mathbf{J}/d\). Weighted Cauchy–Schwarz gives
\[
 \|Zx\|^2\le\sum_i \ell\sum_j Z_{ij}x_j^2=k\ell\,\|x\|^2.
\]
Hence the correction has norm at most \(w\sqrt{k\ell}\le2\), and the paid entries have the desired caps.

**Support-only form.** It suffices for the unmarked complement to carry those margins, using zero on all marks. This is equivalent to \(\ell|S|\le k|N(S)|\) for every row subset \(S\) in the unmarked bipartite graph. Indeed duplicate each row \(\ell\) times and each column \(k\) times, with all corresponding copy edges, and apply [Hall's theorem](https://doi.org/10.1112/jlms/s1-10.37.26); every copy subset is no harder than the union of its whole original rows. A perfect matching in a square complement suffices. Any nonempty complement regular on each shore suffices by assigning equal weight to its edges. In particular the paid rectangle may contain every square cell except one permutation, at any order.

**Weighted form.** Give each marked cell capacity \(F_{ij}/w\) and all others unlimited capacity. The standard [flow-cut criterion](https://doi.org/10.4153/CJM-1956-045-5) is that, for every row subset \(S\) and column subset \(T\), the total capacity from \(S\) to columns outside \(T\) is at least \(\ell|S|-k|T|\). If one entire row is paid and every other row is free, the condition reduces to \(\sum_j\min(k,F_{ij}/w)\ge\ell\). To see sufficiency directly, allocate that row within the capped column demands, then distribute each remaining column demand uniformly across the other rows. These criteria characterize the stated nonnegative transport construction, not ordinary comparison itself.

## 3. Single row stars and exact centered cutoff

**Theorem 2.** If the only paid \(AB\) entries form a star with \(h<\ell\) cells in one row, they can be dominated whenever
\[
 h\le\max(k,\ell)^2(1-1/k)(1-h/\ell).
\]
In particular this holds for \(h\le\ell-2\), and for \(h=\ell-1\) exactly when \(k\ge\ell\) under this uniform bound. The analogous result holds for a column star by transposition. This is not subsumed by the support-only transportation theorem: for \(k=2,\ell=5,h=3\) the indicated row has just two unmarked neighbors, violating \(5\le2\cdot2\).

With marked row \(i\) and column subset \(T\), subtract the centered outer product \((\Pi_k e_i)(\Pi_\ell\mathbf1_T)^\top\) times the largest positive paid deficit divided by \((1-1/k)(1-h/\ell)\). Its squared norm is at most \(h s^2/[(1-1/k)(1-h/\ell)]\). The displayed inequality is precisely enough to make the bound at most four. To see the integer claims, if \(h\le\ell-2\) the right hand side is at least \(\ell\); for \(h=\ell-1\) it is \(\max(k,\ell)^2(1-1/k)/\ell\), giving the stated distinction.

For a particular proper star, the exact minimum norm of a centered subtraction that pays it is the square root of
\[
 \frac{\sum_{j\in T}\delta_j^2+(\sum_{j\in T}\delta_j)^2/(\ell-h)}{1-1/k},
 \qquad \delta_j=(w-F_{ij})_+,
\]
when all marked deficits are nonnegative before taking the positive part. More generally the displayed expression is a sufficient squared norm bound: choose the marked row response equal to \(\delta_j\) there and assign its compensating negative sum uniformly to the other columns. The centered rank-one lift of that row response realizes the bound. The lower-bound equality follows when all deficits were nonnegative by the zero row sum and the norm of \(\Pi_ke_i\).

The uniform bound cannot improve for this **fixed** coarse trial and lift with any purely centered repair. Set \(m=4\) and both input rows into \(J\) to \((1/2,1/2,1/2,1/2)\), so \(R_P=R_Q=0\), \(s=2/\max(k,\ell)\). At least one flank residual diagonal is zero, and in every PSD completion fixing those diagonals its residual \(AB\) entry is zero; the coarse raw entry is thus \(w=s>0\). Take every paid star cap equal to zero. A centered subtraction \(X\) must then have at least \(w\) in each of the \(h\) marked row coordinates and sum zero across the row. Cauchy–Schwarz on the two groups of coordinates forces its row norm squared to be at least \(h w^2/(1-h/\ell)\). Since \(e_i^\top X=(\Pi_k e_i)^\top X\), this row norm squared is at most \((1-1/k)\|X\|^2\). The cutoff follows from \(\|X\|\le2\); a full zero-cap row is impossible for this centered repair, regardless of its norm. This is **not** an ordinary separation certificate: another coarse trial or mean coupling is not constrained by this argument.

## 4. An arbitrary full row by joint supported trials

**Theorem 3.** One ordinary comparison can dominate every pair in \(PJ,QJ\) and an arbitrary full fine row \(iB\) of \(AB\), for any \(i\in A\). In addition it can dominate \(iQ\). No constraints are imposed on other \(AB\) rows.

Let \(x,y,z\) be the fine raw rows \(PJ,QJ,iB\), each clipped to sum at most two, and write
\[
 R_u=1-\mathbf1^\top u/2,\qquad D_u=2-\|u\|^2/2
 \quad (u=x,y,z).
\]
For this notation the physical cap remains \(2-\sqrt2\), denoted \(\alpha\) below. Write \(\delta=F_{iQ}\). If \(R_yR_z=0\) set \(w_0=0\); otherwise set
\[
 w_0=\min\{\delta,D_y R_z/R_y,D_z R_y/R_z\}.
\]
Use the raw joint block on \(J+B+i+Q\), with rows \(z,y\) into \(B,J\) respectively, and raw \(iQ=w_0\). All other structural long entries are raw zero. Its unshifted pivot on \(J+B\) is \(2I\); the two-source Schur block is \(K=\left(\begin{smallmatrix}D_z&w_0\\w_0&D_y\end{smallmatrix}\right)\). It is positive definite, since \(D_z,D_y\ge2-\alpha\) and \(w_0\le\alpha<1\).

Let \(\chi=K^{-1}(R_z,R_y)^\top\). The choice of \(w_0\) ensures \(\chi\ge0\). In the raw inverse-one law the other weights are respectively \((1-y_j\chi_Q)/2\) on \(J\) and \((1-z_j\chi_i)/2\) on \(B\). These are nonnegative: each source weight is at most \(1/(2-\alpha)\) by its Schur row equation. If either row was clipped its source weight is zero: its \(R\) vanishes and then \(w_0=0\). If \(w_0<\delta\), at least one of the two source weights vanishes, by the minimizer defining \(w_0\), or by the same zero-\(R\) case. Thus any raw input entry that has been lowered joins a zero-mass vertex. The normalized inverse-one law is a valid supported trial in the actual input. Its reciprocal energy is \(m/2+\ell/2+(R_z,R_y)\chi\).

Use \(t\) equal to the smaller of this joint trial energy and the earlier \(J+A+P\) trial energy. Thus \(t\ge\lambda\) and both shifted outer blocks are PSD. Pivot on \(J\) alone and put \(g=t/(1-mt/2)\); since the \(J+A+P\) trial was included, \(1/g\ge k/2+R_x^2/D_x\). The remaining specified graph can be covered by the residual outer cliques \(A+P\), \(B+i+Q\), and a middle clique \(\{i,P,Q\}\). On the middle clique the free entries have already been chosen so that its residual is
\[
 L-g vv^\top,\qquad
 L=\begin{pmatrix}2&0&w_0\\0&D_x&-d\\w_0&-d&D_y\end{pmatrix},
 \quad v=(1,R_x,R_y)^\top,\quad d=x^\top y/2 .
\]
To check PSD, eliminate the middle coordinate in \(L\). Put \(n=D_y-d^2/D_x\), \(c=R_y+dR_x/D_x\), and \(h=1-R_y\). Since \(d\le\alpha h\), \(D_x\ge2-\alpha\), and \(R_x/D_x\le1/2\), we have
\[
 n\ge2-\alpha h-\frac{\alpha^2h^2}{2-\alpha}\ge1,\qquad
 0\le c\le1-(1-\alpha/2)h,\qquad n\ge2c^2 .
\]
For the last bound the difference of the displayed lower bound for \(n\) and twice the squared upper bound for \(c\) is
\[
 h(4-3\alpha)-h^2\!\left[2(1-\alpha/2)^2+\frac{\alpha^2}{2-\alpha}\right]\ge0.
\]
Indeed \(h\le1\) and the difference of the coefficients is \(2-\alpha-\alpha^2/2-\alpha^2/(2-\alpha)>0\) for \(0\le\alpha\le2/3\). Write \(N=\left(\begin{smallmatrix}2&w_0\\w_0&n\end{smallmatrix}\right)\), which is positive definite. Then
\[
 (1,c)N^{-1}(1,c)^\top
  =\frac{n+2c^2-2w_0c}{2n-w_0^2}\le1.
\]
For the inequality, \(n-2c^2+2w_0c-w_0^2\ge0\) follows from \(n\ge2c^2\) when \(2c\ge w_0\); otherwise \(2c^2+w_0^2\le3\alpha^2/2<1\le n\). Consequently \(v^\top L^{-1}v\le R_x^2/D_x+1\le1/g\), proving that the rank-one shift preserves PSD. Glue the residual cliques along \(\{i,P\}\) and \(\{i,Q\}\) and restore \(J\). This preserves all long pairs, both singleton rectangles, the whole paid row, and \(iQ\). Add \((t-\lambda)\mathbf J\) to finish.

## 5. Scope

The results are analytic and uniform in the three original class sizes. They do not imply arbitrary paid supports in \(AB\), two arbitrary fully paid rows, or a path-strengthened comparison. The exact regression builds fine Gram tables for rectangular transport, weighted full rows, proper stars, and the joint supported trial. We use [Laurent's PSD completion framework](https://doi.org/10.1016/0024-3795(95)00741-5) and [Zhou's ordinary normalization](https://arxiv.org/html/2611.38525v3#S5) as background; the input-dependent comparison and its method-specific cutoff are separate.
