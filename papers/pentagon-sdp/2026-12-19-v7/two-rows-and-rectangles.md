---
title: "Two full rows and mixed rectangles in pentagon Gram comparisons"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
geometry: margin=0.91in
papersize: a4
fontsize: 10pt
colorlinks: false
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

**Abstract.** In a radial pentagon we preserve the input-capacity normalization, match all structural long pairs, and dominate both complete singleton-to-target short rectangles. We prove that two full fine rows of the third rectangle can also be dominated, for arbitrary input decrements and unbounded class sizes except one small flank combination. A separate construction zeros a subrectangle under a size condition (or if it is already zero in the input) and permits simultaneous transportation repairs in all three other quadrants.

## 1. Setting

The original classes are in long cyclic order \(J,A,P,Q,B\) of sizes \(m,k,1,1,\ell\), with \(m,k,\ell\ge2\). Within-class and cyclic-neighbor pairs are structural long. Every other pair is potential short with input raw decrement in \([0,a]\), \(a=2-\sqrt2<3/5\). Let \(F\) denote the decrement matrix, with zero diagonal and long entries, and \(\lambda=\min_{x\in\Delta}x^\top(2I+F)x\) with \(\Delta\) the probability simplex. A comparison at shift \(\lambda\) is a PSD matrix with diagonal \(2-\lambda\), long entries \(-\lambda\), and entries at most \(F_{ij}-\lambda\) at the specified short pairs. Dividing by \(2-\lambda\) gives an ordinary correlation matrix. We call a coefficient *raw* before subtracting its trial shift. At an upper trial shift \(t\ge\lambda\) a valid comparison returns to the input normalization by adding \((t-\lambda)\mathbf{J}\), where \(\mathbf{J}\) is the appropriate all-ones matrix.

The [single-full-row theorem](https://github.com/isobed18/dots-maths/blob/85e42fcc40ab72987cd738a65847ad5b4b26a0d7/papers/pentagon-sdp/2026-12-19-v6/transport-and-stars.pdf) does not imply either result below. We use [Zhou's ordinary normalization](https://arxiv.org/html/2611.38525v3#S5), [Laurent's PSD completion framework](https://doi.org/10.1016/0024-3795(95)00741-5), and classical flow and matching results as tools, not novelty claims.

## 2. Two full fine rows

**Theorem 1.** If \(k\ge3\), \(\ell\ge4\), or \(k=\ell=2\), there is an ordinary comparison dominating both entire rectangles \(PJ,QJ\) and all cells in two arbitrary distinct fine rows \(I\times B\), \(I=\{i_1,i_2\}\subset A\). It also dominates the two contacts \(I\times\{Q\}\). The fine inputs can vary independently. No general conclusion here is made for \(k=2,\ell=3\). The balanced \(2\times2\) case in fact dominates every short pair.

**Right supported trial.** On \(J+B+I+Q\), start with the *actual* unshifted matrix \(M\). The core \(J+B\) has raw block \(2I\); the two \(I\)-rows into \(B\) are \(Z\), the \(Q\)-row into \(J\) is \(y\), and \(w\) denotes the actual two entries \(I\)–\(Q\). All other off-diagonal entries are structural long. Minimize
\[
 \tfrac12 x^\top Mx-\mathbf1^\top x\quad\hbox{over }x\ge0 .
\]
The minimum exists since the entries of \(M\) are nonnegative and its diagonal is two. At a minimizer every positive coordinate satisfies \((Mx)_i=1\) and so is at most \(1/2\); a zero coordinate satisfies \((Mx)_i\ge1\). Every core coordinate is positive: if omitted, a \(J\)-site sees only the \(Q\) coordinate, and a \(B\)-site sees just the two \(I\) coordinates, giving contact at most \(a<1\).

If \(x_i=0\) for a site of \(I\), scale only its raw \(B\)-row so that its weighted \(B\)-contact becomes \(1-w_i x_Q>0\). The old weighted contact is at least this value. If \(x_Q=0\), scale only its \(J\)-row so that its contact becomes \(1-w^\top x_I>0\), again no larger than before. Keep the \(I\)–\(Q\) entries unchanged. These edits have no effect on any other law contact because their source mass is zero. The modified raw matrix \(M'\) satisfies \(M'x=\mathbf1\).

Write \(T=x_{i_1}+x_{i_2}\). Each \(B\) core weight is at least \((1-aT)/2\), and summing the two \(I\)-row equations gives
\[
 \sum Z_{ij}\le \frac{4(1-T)}{1-aT}\le4
\]
for the edited \(Z\). The \(Q\)-equation and the \(J\) core weights similarly give \(\sum y_j\le2(1-2x_Q)/(1-a x_Q)\le2\). After eliminating the raw core the two-row block is at least \((2-2a)I_2\) because \(\|Z\|_{\rm F}^2/2\le2a\). The \(Q\) diagonal is at least \(2-a\), with cross-vector squared norm at most \(2a^2\). Since \((2-2a)(2-a)-2a^2=4-6a>0\), the source Schur block \(H\), and hence \(M'\), is positive definite. The normalized \(x\) has energy \(t_B=1/(\mathbf1^\top x)\) in both \(M'\) and the actual input; thus \(t_B\ge\lambda\). Also
\[
 t_B^{-1}-m/2=\ell/2 + R^\top H^{-1}R\ \ge\ \ell/2 ,
\]
where \(R\) is the source load after eliminating the raw core. This last inequality does not assume the two components along \(I\) are nonnegative.

**Middle clique.** Keep the [left trial on \(J+A+P\)](https://github.com/isobed18/dots-maths/blob/85e42fcc40ab72987cd738a65847ad5b4b26a0d7/papers/pentagon-sdp/2026-12-19-v6/transport-and-stars.pdf), with the \(P\)-row \(u\) scaled down to sum two if necessary. Write \(R_u=1-\sum u/2\), \(D_u=2-\|u\|^2/2\), and take the smaller of the two supported energies as \(t\). With \(s=t/(1-mt/2)\), we have \(s^{-1}\ge k/2+R_u^2/D_u\) and \(s^{-1}\ge\ell/2\). After eliminating the shifted \(J\) pivot, glue the two outer cliques to the middle clique \(I+P+Q\). For this middle block before the rank-one shift, eliminating \(P\) gives
\[
 N=\begin{pmatrix}2I_2&w\\w^\top&n\end{pmatrix},\quad
 n=D_y-d^2/D_u,\quad c=R_y+dR_u/D_u,\quad d=u^\top y/2 ,
\]
with residual load \((1,1,c)\). Here \(R_y=1-\sum y/2\), \(D_y=2-\|y\|^2/2\). If \(h=1-R_y\), then \(d\le ah,\ R_u/D_u\le1/2\), and \(c\le1-(1-a/2)h\). As in the single-row calculation,
\[
 n\ge2-ah-a^2h^2/(2-a)\ge8/7>3a^2,\qquad n\ge2c^2.
\]
For the latter inequality subtract twice the squared upper bound for \(c\); the difference is at least \(h[2-a-a^2/2-a^2/(2-a)]\ge0\).

Now \((1,1,c)N^{-1}(1,1,c)^\top\le3/2\), since
\[
 2\left(c-\tfrac12(w_1+w_2)\right)^2+\tfrac12\|w\|^2\le n .
\]
The left side is convex in \(w\in[0,a]^2\); at the zero corner it is \(2c^2\). At a single nonzero corner it is at most \(\max(2c^2,a^2)\), splitting at \(c=a/2\). At the double nonzero corner it is at most \(\max(2c^2,3a^2)\), splitting at \(c=3a/4\). The denominator \(n-\|w\|^2/2\) is positive. Including \(P\)'s contribution, the inverse quadratic is at most \(3/2+R_u^2/D_u\). This is within the budget \(s^{-1}\) if \(k\ge3\) by the left trial, or if \(\ell\ge4\) by the right trial and \(R_u^2/D_u\le1/2\). Thus the rank-one shift of the middle block is PSD.

The common residual overlaps \(I+P\) and \(I+Q\) agree literally. Identify their Gram spans and use separate orthogonal complements; no inverse of a singular separator is required. Restoring \(J\) retains all required raw entries, including \(I\)–\(Q\). Shifting down to \(\lambda\) proves the claim.

**Balanced \(2\times2\) case.** For \(k=\ell=2\), minimize the same orthant objective on the entire actual input unshifted matrix. All \(J\) coordinates are positive, since their only potential short neighbors are \(P,Q\), each of mass at most \(1/2\). For an inactive coordinate set \(\sigma_i=1/(Mx)_i\le1\), otherwise set \(\sigma_i=1\). Scale the off-diagonal coefficient at \(ij\) by \(\sigma_i\sigma_j\); do not change the diagonal. This gives \(M'x=\mathbf1\), retains the actual-input trial energy because every lowered coefficient has a zero-mass endpoint, and pays every input pair. It remains to prove PSD of \(M'\).

The coordinated equations on \(J,P,Q\) show, as above, that the sum of both modified rows from \(P,Q\) into \(J\) is at most four. The extra terms in the two source equations are nonnegative and may be discarded for this upper bound. Hence eliminating the unshifted \(J\) costs operator norm at most \(2a\) on the \(P,Q\) block and changes no \(A\cup B\) entry. The raw \(A\cup B\) principal matrix has two diagonal blocks \(2I_2\), and cross block of norm at most \(2a\), so its smallest eigenvalue is at least \(2-2a\). The two rows from \(P,Q\) into this core have disjoint shore supports with at most two entries each; the squared norm of their combined operator is at most \(2a^2\). Eliminating that core therefore costs at most \(2a^2/(2-2a)\) on \(P,Q\). The sum of both costs is at most \(2a+a^2/(1-a)=2\), exactly for \(a=2-\sqrt2\), so the full edited raw matrix is PSD. This permits singular equality. Cauchy–Schwarz for a PSD form and \(M'x=\mathbf1\) gives \(M'-(\mathbf1^\top x)^{-1}\mathbf J\succeq0\), and the usual shift restores \(\lambda\).

## 3. Zeroing a rectangle and combining it with transports

**Theorem 2.** For any nonempty \(A_0\subseteq A,B_0\subseteq B\) of sizes \(r,h\), one can additionally make every raw \(A_0\times B_0\) entry zero if \(r+h\le\max(k,\ell)\), or if every input entry in that subrectangle is already zero. With either hypothesis, one may simultaneously impose any prescribed-margin transports from release 6 in **all three** remaining quadrants, when each such transport is feasible for the resulting coarse raw value. In particular the unmarked scaled-Hall condition suffices in each repaired quadrant.

Use the prior \(J+A+P,J+B+Q\) trials and their clipped actual rows \(u,v\). If the selected subrectangle is all zero in the input, also use the uniform law on the completely zero-decrement set \(J+A_0+B_0\). With these trials \(s=t/(1-mt/2)\le2/(r+h)\) in either case. After the \(J\) pivot keep the prior PSD cliques \(A+P,B+Q\), and write \(R=1-\sum u/2,\ T=1-\sum v/2,\ D=2-\|u\|^2/2,\ E=2-\|v\|^2/2\). The two subgroup means \(a_0,b_0\) have residual variances \(\alpha=2/r-s,\ \beta=2/h-s>0\). In the four-vector core \(a_0,b_0,P,Q\), use
\[
 a_0b_0=-s,\quad a_0P=-sR,\quad b_0Q=-sT,\quad PQ=-u^\top v/2-sRT,\quad
 b_0P=\beta R,\quad a_0Q=s^2T/\beta .
\]
The diagonals of \(P,Q\) are \(D-sR^2,E-sT^2\). Eliminating \(b_0\) leaves \(a_0\) isolated with variance \(\alpha-s^2/\beta\ge0\). The remaining two diagonals are \(D-2R^2/h,\ E-[2s/(2-hs)]T^2\) and their cross is \(-u^\top v/2\). Both scalar coefficients on the subtracted squares are at most two, because \(s\le2/(r+h)\). Thus each diagonal is at least half its raw row's squared norm: for example \(\|u\|^2+2R^2\le2a(1-R)+2R^2\le2\). Cauchy–Schwarz gives PSD of the pair. Glue the fine cliques on their overlaps \((a_0,P)\) and \((b_0,Q)\). All subgroup projection coefficients are constant within each subgroup, and each subgroup contrast is orthogonal to either overlap. Taking independent orthogonal remainders on the two sides makes every \(A_0B_0\) fine entry equal to the mean entry, hence raw zero after restoring \(J\).

To permit simultaneous transports, let \(A_1=A\setminus A_0,\ B_1=B\setminus B_0\), omitting empty groups. The restored raw cross table between any \(A_i,B_j\) is constant \(\beta_{ij}\) by the gluing. On orthonormal subgroup constants the raw \(A\cup B\) principal Gram has diagonal blocks \(2I\) and cross \(L_{ij}=\sqrt{|A_i||B_j|}\beta_{ij}\). Thus \(\|L\|\le2\). Since \(L_{00}=0\), its nonzero support is a forest on the two shores' group indices, so sign flips of rows and columns make every nonzero entry positive. Hence \(\||L|\|=\|L\|\). Each weighted transport correction acts only between its subgroup contrast spaces and has norm at most \((\beta_{ij})_+\sqrt{|A_i||B_j|}\), by weighted Cauchy–Schwarz; when \(\beta_{ij}\le0\), no correction is needed. The operator norm of the combined correction is bounded by the norm of the matrix of block norms, which is at most \(\||L|\|\le2\) by entrywise monotonicity for nonnegative matrices. This preserves PSD of the variance-two contrasts and all previously required entries. The argument does not claim that arbitrary signed coarse supports with cycles admit the same simultaneous bound.

These constructions are analytic and the (k=ell=2) comparison is stronger than the two-row claim. Exact rational replays check the supported laws, joins, all fine long and selected entries and singular cases at representative sizes; they are not used to extrapolate to all sizes. No general path-strengthened comparison or arbitrary rectangle support is claimed.
