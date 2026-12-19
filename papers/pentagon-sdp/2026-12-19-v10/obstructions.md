---
title: "Obstructions to simultaneous three-row comparison in radial pentagons"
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

**Abstract.** We give rational radial pentagon inputs for which no positive semidefinite comparison can match all structural long pairs while simultaneously dominating three complete fine rows, their three opposite-singleton contacts, and two full singleton-to-core rectangles at the actual input capacity. The obstructions hold for six flank occupancies \((3,3),(3,4),(3,5),(4,4),(4,5),(5,5)\), with arbitrary core width above an explicit minimum. The proof applies to arbitrary signed outputs and does not assume symmetry of the proposed comparison. For the 4-by-4 flank we separately give a rational nonnegative positive-definite certificate that still rules out comparison when every off-diagonal, including a structural long one, may decrease.

## 1. Setup and result

Take classes \(J,A,P,Q,B\) in cyclic long order of sizes \(m,k,1,1,\ell\). All within-class and cyclic-neighbor pairs are structural long; every other pair is potential short. Let the symmetric raw matrix be \(M=2I+F\), with zero decrement \(F\) on long pairs and on the diagonal, and short decrements in \([0,a]\) for \(a=2-\sqrt2\). Set \(\lambda=\min_{x\in\Delta}x^\top Mx\), where \(\Delta\) is the probability simplex. For a specified set of short pairs, a comparison means a PSD matrix \(G\) with diagonal \(2-\lambda\), long entries \(-\lambda\), and \(G_{ij}\le F_{ij}-\lambda\) on the specified pairs. The inequality permits negative raw outputs \(G_{ij}+\lambda\). This is the ordinary Gram comparison at the input capacity, in the normalization of the preceding [positive results](https://github.com/isobed18/dots-maths/tree/f75f36d4df9e888af6dae22d79562bc69c222c80/papers/pentagon-sdp/2026-12-19-v9), not a path-strengthened comparison.

**Theorem.** For \((k,\ell)=(3,3)\) and every \(m\ge2\), and for \((k,\ell)\in\{(3,4),(3,5),(4,4),(4,5),(5,5)\}\) and every \(m\ge4\), there is a rational input and \(I_0\subset A\) of size three for which there is no comparison paying \(I_0B,\ I_0Q,\ PJ,\ QJ\) simultaneously. No assertion is made about paying \(I_0B\) alone or allowing changes on structural long pairs.

## 2. Input parameters and exact capacity

Start with \(m_0=2\) when \(\ell=3\) and \(m_0=4\) otherwise, and write \(A'=A\setminus I_0\). Use \(b=29289/50000<a\). The only potentially nonzero short entries are the \(PJ\) and \(QJ\) rows \(x,y\), the constants \(z\) on \(I_0B\) and \(w\) on \(I_0Q\), and the constant \(b\) on \(A'B,A'Q,PB\). Put
\[
 H=2-\tfrac{3\ell}{2}z^2,\qquad r=1-\ell z/2,\qquad
 \alpha=3r/H,\qquad R=w\alpha,\qquad \delta=r\alpha .
\]
The rational choices are as follows; \(\mathbf1_4\) denotes a row of four ones.
\[
\begin{array}{c|c|c|c|c}
(k,\ell)&z&w&x&y\\ \hline
(3,3)&11/20&b&(1-R+1/500)\mathbf1_2&(1-R)\mathbf1_2\\
(3,4)&4767/10000&b&0&(1-R)\mathbf1_4/2\\
(4,4)&4767/10000&b&\mathbf1_4/2&(1-R)\mathbf1_4/2\\
(3,5),(4,5)&3999/10000&7/12&0&(u,u,u,\,2-3u-2R)\\
(5,5)&3999/10000&7/12&(u,u,u,\,2-3u)&(u,u,u,\,2-3u-2R)
\end{array}
\quad u=5857/10000 .
\]
All entries lie in \([0,b]\), as verified by the rational formulas. The base capacity is
\[
 \lambda_{m_0}=((m_0+\ell)/2+\delta)^{-1}=
 \begin{cases}
 73/193,&\ell=3,\\
 31827133/127634266,&\ell=4,\\
 32023997/144107994,&\ell=5 .
 \end{cases}
\]

Here are complete finite capacity certificates. Since decrements are constant between the indicated groups and zero within one group, averaging masses within a group preserves cross terms and decreases the diagonal contribution. The compressed quadratic has diagonal \(2/\text{group size}\) and the same cross coefficients. Use group order \(J,I_0,A',P,Q,B\), omitting \(A'\) when empty. For \(\ell=5\) split \(J\) into \(J_{123}\) and \(J_4\). On each nonempty support \(S\), solve
\[
 K_{SS}p=\xi\mathbf1,\qquad \mathbf1^\top p=1
\]
and keep positive \(p\) with every off-support contact at least \(\xi\). This includes a minimum-support global minimizer: if its augmented linear system were singular, a nonzero vector of zero sum in that support would have zero restricted quadratic and zero first variation. Moving along it until a coordinate vanishes would give a second minimizer with smaller support. Thus singular systems do not invalidate the exhaustive check. The included exact verification enumerates all 31, 63 or 127 nonempty supports as appropriate. The minimum in each case is attained exactly on \(J+I_0+B\); the checker reports all retained values.

For \(m>m_0\) append \(m-m_0\) sites to \(J\), with all new raw off-diagonals zero. The raw quadratic is the base matrix plus a disjoint \(2I\). Optimizing the split of probability mass between these blocks yields
\[
 \lambda_m^{-1}=\lambda_{m_0}^{-1}+(m-m_0)/2=m/2+\ell/2+\delta .
\]

## 3. Equality on the right forces the paid data

On \(J+I_0+B+Q\), let \(v\) have mass \(1/2\) on each \(J\)-site, \(\alpha/3\) on each \(I_0\)-site, \((1-z\alpha)/2\) on each \(B\)-site, and zero at \(Q\). These masses are positive off \(Q\). Direct substitution gives \(M_{\mathrm R}v=\mathbf1\), including the tight \(Q\) equation, and \(\mathbf1^\top v=1/\lambda_m\). Let \(K_{\mathrm R}=M_{\mathrm R}-\lambda_m\mathbf1\mathbf1^\top\). A proposed \(G_{\mathrm R}\) has every entry at most the corresponding \(K_{\mathrm R}\) entry since all right principal short pairs are paid, and all structural long pairs are matched. Thus \(0\le v^\top G_{\mathrm R}v\le v^\top K_{\mathrm R}v=0\). PSD implies \(G_{\mathrm R}v=0\), and \((K_{\mathrm R}-G_{\mathrm R})v=0\) with nonnegative difference. Every difference entry incident to a positive coordinate vanishes. In particular \(z,w,y\) must remain exactly as in the input. On \(J+I_0+P+Q\), therefore, only the paid \(PJ\) row can change: write it \(x'\le x\), in raw units. No property of the unpaid entries is used below.

## 4. A common negative minor

Eliminate the shifted \(J\)-block in the middle principal, with effective shift \(g=1/(\ell/2+\delta)\). Then eliminate the \(I_0\) block \(2I_3-g\mathbf1\mathbf1^\top\). Both pivots are positive definite (in the second, \(2-3g>0\)). Write
\[
 U=1-\sum_jx'_j/2,\quad d'=x'\cdot y/2,\quad D_x'=2-\|x'\|^2/2,\quad D_y=2-\|y\|^2/2.
\]
The remaining two-by-two Schur matrix has \(P\)-diagonal \(D_x'-2gU^2/(2-3g)\), \(Q\)-diagonal \(B_*=D_y-gR^2-3(w-gR)^2/(2-3g)>0\), and cross entry \(-d'+KU\) where \(K=g(3w-2R)/(2-3g)>0\). Only \(x'\) is unknown. We give an upper bound \(P_*\) on the first diagonal and a positive lower bound \(C_*\) on the absolute cross entry.

**Zero \(PJ\) input:** \((3,4),(3,5),(4,5)\). Because \(x'\le0\), we have \(U\ge1\) and \(d'\le0\), so \(P_*=2-2g/(2-3g)\) and \(C_*=K\).

**The \((3,3)\) input.** Use \(U_0=1-\sum x_j/2>0\) and \(d=x\cdot y/2\); \(U\ge U_0\) and \(d'\le d\). Set \(P_*=2-2gU_0^2/(2-3g)\) and \(C_*=KU_0-d\). The appended \(J\)-sites have \(y=0\), so these bounds do not depend on their count.

**The \((4,4)\) input.** Write \(U=\sum(x_j-x'_j)/2\ge0\). On the left principal \(J+A+P\), eliminating \(J\) and then \(A\) gives \(D_x'\ge U^2/\delta\). Hence \(U<3/20\) since \(D_x'\le2\) and \(2\delta<(3/20)^2\). The original four \(y\)-entries all equal \(y_1\), and every new one is zero. The sum of the original four \(x'_j\)'s is at least \(2-2U\), even for signed reductions. Thus \(d'\ge y_1(1-U)\) and we can take \(P_*=2\), \(C_*=y_1(1-3/20)-(3/20)K\) on the negative side of the cross entry.

**The \((5,5)\) input.** Put \(L=\sum(x_j-x'_j)\) and \(N=m+5\). The indicator of the all-long set \(J+A\) has quadratic form \(N\epsilon\) with \(\epsilon=2-N\lambda_m\), and its pairing with \(P\) is \(\epsilon-L\) because the input \(x\) sums to two. Thus PSD Cauchy–Schwarz gives \(L\le\epsilon+\sqrt{(2-\lambda_m)N\epsilon}<1/500\), using \(\delta=15/64047994,\ N\epsilon\le4\delta,\ \epsilon\le4\delta/9\). Each new entry counts in \(L\). With \(L_0=1/500\), we have \(U=L/2\), \(d'\ge x\cdot y/2-bL_0/2\), and \(D_x'\le2-\|x\|^2/2+bL_0\) by expanding the squared norm and discarding a negative squared-drop term. Thus \(P_*=2-\|x\|^2/2+bL_0,\ C_*=x\cdot y/2-(b+K)L_0/2\) bound the same negative cross case.

The exact arithmetic gives \(C_*>0\) and the following strict lower bounds on \(C_*^2-P_*B_*\):
\[
\begin{array}{c|rrrrrr}
(k,\ell)&(3,3)&(3,4)&(3,5)&(4,4)&(4,5)&(5,5)\\ \hline
\text{lower bound}&106/100&216/100&58/100&16/1000&58/100&3/100 .
\end{array}
\]
These inequalities contradict positive semidefiniteness and prove the theorem for the actual input normalization. No symmetry of the output is required. The argument uses only designated paid pairs and structural long equalities, rather than an ansatz for the unused short entries.

## 5. One all-pair obstruction without long equality

For the \((4,4)\) fixture we can allow **all** raw off-diagonals to be at most their input values, without requiring equality on long pairs. Average a proposed fine PSD matrix onto the six groups \((J,I_0,A',P,Q,B)\). It remains PSD and is at most the compressed input \(K-\lambda_4\mathbf1\mathbf1^\top\) entrywise, including diagonal (within-group long off-diagonals can now decrease). Consider the symmetric matrix
\[
 W=\begin{pmatrix}
5234927&375239&5489&0&80541&4941230\\
375239&51985&4297&0&0&320888\\
5489&4297&1431&232&0&0\\
0&0&232&70&232&0\\
80541&0&0&232&3386&83687\\
4941230&320888&0&0&83687&4708225
\end{pmatrix}.
\]
The checker verifies positive leading principal minors and
\[
 \langle W,K-\lambda_4\mathbf1\mathbf1^\top\rangle
 =-112376612462042476/17232322225704375<0 .
\]
Since \(W\) is entrywise nonnegative, its pairing with the proposed averaged matrix is also negative. This is impossible for two PSD matrices. Unlike the preceding minor argument, this assertion does not hold long entries fixed; it does however require the inequality on **every** other pair, not only the four designated paid parts.

For \(d=m-4>0\), keep the appended sites separate in the compression and set \(\rho=\lambda_4/2\), \(T=\left(\begin{smallmatrix}I_6\\\rho\mathbf1_d\mathbf1_6^\top\end{smallmatrix}\right)\). The matrix \(TWT^\top\) is still entrywise nonnegative and PSD. Its pairing with \((K\oplus2I_d)-\lambda_m\mathbf1\mathbf1^\top\) equals the original negative pairing, by \(2d\rho^2-\lambda_m(1+d\rho)^2=-\lambda_4\). This proves the all-pair assertion at every \(m\ge4\).

## Reproducibility and scope

The attached standard-library checker implements the rational support enumeration, the positive pivot and determinant bounds for all six certificates. It also checks the separate all-pair certificate. The analytic deductions extend each base computation to its full stated range of core widths. For background on the ordinary correlation-matrix setting and PSD completion, see [Zhou §5](https://arxiv.org/html/2611.38525v3#S5) and [Laurent](https://doi.org/10.1016/0024-3795(95)00741-5). This is not a classification of all small occupancies and does not assert a separation with only three paid \(AB\) rows.

