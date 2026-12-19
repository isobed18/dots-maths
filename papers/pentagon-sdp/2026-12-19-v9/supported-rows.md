---
title: "Many supported rows in pentagon Gram comparisons"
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

**Abstract.** At the original input capacity of a radial pentagon, one ordinary Gram table can match every long pair and dominate any \(r\ge3\) complete fine rows, their opposite-singleton contacts, and both singleton-to-core rectangles when all input decrements are at most \(2/(r+2)\). For sufficiently large flanks the cap rises to \(2/(r+1)\). With a bound only on the three opposite-singleton contacts, the three rows and both complete rectangles can instead use the full physical cap. A separate weighted column criterion gives all-short comparison at the full physical cap for arbitrarily large thin flanks.

## Setup and statements

Let \(J,A,P,Q,B\) have sizes \(m,k,1,1,\ell\) in cyclic long order, \(m,k,\ell\ge2\). All within-class and consecutive-class pairs are structural long, and all other pairs are potential short. The symmetric decrement matrix \(F\) has zero diagonal and long entries and arbitrary short entries in \([0,b]\), where \(b\le a=2-\sqrt2\). Write \(M=2I+F\) and \(\lambda=\min_{\Delta}x^\top Mx\) on the probability simplex. An ordinary comparison at the input capacity is a PSD matrix of diagonal \(2-\lambda\), long entries \(-\lambda\), and entries at most \(F_{ij}-\lambda\) on prescribed short pairs. If built at an upper trial shift \(t\ge\lambda\), add \((t-\lambda)\mathbf1\mathbf1^\top\).

**Theorem 1.** For \(r\ge3,\ k\ge r\), any \(r\) rows \(I_0\times B\) with \(I_0\subset A\), all of \(I_0\times\{Q\}\), and both \(PJ,QJ\) can be dominated simultaneously if \(b\le2/(r+2)\). The cap improves to \(2/(r+1)\) if \(k\ge r+2\) or \(\ell\ge r+3\). For \(r=3\) and \(k\ge4\) or \(\ell\ge5\) (with \(k\ge3\)), the full cap \(b=a\) is allowed provided the three actual \(I_0Q\) entries have squared norm at most \(a^2\). No further cap is imposed on the three complete rows or either entire singleton rectangle. If \(r=3,\ \ell=2\), the full-cap comparison also holds for every \(k\ge3\) with no star norm restriction.

**Theorem 2.** Take \(k=2\) and the full cap \(a\). Let \(\gamma_J,\gamma_B<2\) bound the sums of actual decrements from each respective core site to the four sites \(P,Q,A_1,A_2\), and let \(w=(F_{QA_1},F_{QA_2})\). Every short pair can be dominated at once if
\[
 \|w\|_2^2\le(2-\gamma_B)(2-\gamma_J).
\]
In particular it suffices for every \(B\)-column sum to be at most \(2a\) (not necessarily sparse), since \(\gamma_J\le2a\). Another regime allows every \(B\)-column sum up to \(3a\) if \(\gamma_J\le a\) and \(\|w\|_2\le a\).

## 1. A supported right trial

We use the orthant objective \(x^\top Mx/2-\mathbf1^\top x\), also on selected principal pieces. Nonnegative entries and diagonal two imply coercivity there. A minimizer satisfies \(Mx\ge\mathbf1\), with equality at positive coordinates; each coordinate is at most \(1/2\). Minimizing on each nonnegative ray shows that \(x/(\mathbf1^\top x)\) has simplex energy \(1/(\mathbf1^\top x)\). This requires no convexity of the original matrix.

Restrict to \(J+B+I_0+Q\). The core \(J+B\) is raw \(2I\); denote the potential short blocks \(I_0B,QJ,I_0Q\) by \(Z,v,w\), respectively. For either cap regime, \(rb/2<1\). Every core coordinate is positive: an omitted core coordinate sees at most \(rb/2<1\). For an inactive tail, keep its tail contacts and scale only its core incidences until the total weighted row contact equals one. This is possible because the tail contribution is at most \(rb/2<1\), and the old whole contact is at least one. The edit only lowers entries incident to a zero coordinate, so the modified matrix \(M'\) satisfies \(M'x=\mathbf1\) and the trial energy is unchanged in the actual input. In particular the \(I_0Q\) entries are kept exact.

With \(T=\sum_{i\in I_0}x_i\), each \(B\)-coordinate is at least \((1-bT)/2\). Summing the edited \(I_0\)-contacts gives \(\sum Z_{ij}\le(2r-4T)/(1-bT)\le2r\); summing the \(Q\) contact into \(J\) similarly gives \(\sum v_j\le2\). After eliminating the core, the \(I_0\) block of the Schur matrix \(H\) is at least \((2-rb)I\), the \(Q\) variance is at least \(2-b\), and \(\|w\|^2\le rb^2\). Thus \(H\succeq0\): for the uniform cap, \((2-rb)(2-b)-rb^2=4-2(r+1)b\ge0\); at full cap with \(r=3\), \((2-3a)(2-a)=a^2\) covers the assumed star norm. For \(\ell=2,r=3\) we instead have \(\|Z\|_{\rm F}^2/2\le3a^2\) and \(\|w\|^2\le3a^2\), and \((2-3a^2)(2-a)-3a^2>0\) (bound at \(a\le3/5\)). Cauchy–Schwarz for \(M'\) gives PSD at the actual trial shift \(t_R=1/(\mathbf1^\top x)\), including singular equality. If \(z=x|_{I_0+Q}\), core elimination in \(M'x=\mathbf1\) gives \(1/t_R=(m+\ell)/2+z^\top Hz\). So \(1/t_R-m/2\ge\ell/2\).

## 2. The middle clique and the small flanks

For the left trial on \(J+A+P\), let \(u\) be the \(PJ\) row, scaled down to sum two if it exceeds two. Set \(R_P=1-\sum u/2\), \(D_P=2-\|u\|^2/2\), and similarly \(R_Q,D_Q\) from the edited right row \(v\). The raw left matrix is PD by \(\|u\|^2/2\le b\), and its inverse-one law is nonnegative: \(x_P=R_P/D_P\le1/2\), each \(J\)-coordinate is \((1-u_j x_P)/2\), and each \(A\)-coordinate is \(1/2\). If clipped, \(x_P=0\), so the law still gives the same actual-input energy. Hence \(1/t_L=m/2+k/2+R_P^2/D_P\). Take \(t=\min(t_L,t_R)\), \(S=1/t-m/2\). The two outer tables are PSD at shift \(t\), with \(S\ge\max(k/2+R_P^2/D_P,\ell/2)\).

Pivot the positive \(J\)-block \(2I-t\mathbf1\mathbf1^\top\). On \(I_0+P+Q\) the residual middle block is \(L-\xi\xi^\top/S\), where
\[
 L=\begin{pmatrix}2I_r&0&w\\0&D_P&-d\\w^\top&-d&D_Q\end{pmatrix},
 \quad \xi=(\mathbf1_r,R_P,R_Q)^\top,\quad d=u^\top v/2 .
\]
This follows by the rank-one inverse identity on \(J\). With \(h=1-R_Q\), put \(n=D_Q-d^2/D_P,\ c=R_Q+dR_P/D_P\). We have \(d\le bh,\ R_P/D_P\le1/2\), whence
\[
 n\ge2-bh-b^2h^2/(2-b),\qquad 0\le c\le1-(1-b/2)h,\qquad n\ge2c^2 .
\]
For the last inequality subtract twice the squared upper bound for \(c\) from the lower bound for \(n\). The difference is \(h[(4-3b)-(2(1-b/2)^2+b^2/(2-b))h]\ge0\) for \(0\le h\le1\) and \(b\le3/5\) (subtract the quadratic coefficient from the linear one to obtain \(2-b-b^2/2-b^2/(2-b)>0\)). The denominator \(n-\|w\|^2/2\) is positive: for the uniform cap use \(n\ge2-2/r\) and \(\|w\|^2/2\le2r/(r+1)^2\); for the three-row full-cap regime use \(n\ge8/7\) and \(\|w\|^2/2\le3a^2/2\). Eliminating \(P\) and the \(I_0\) diagonal gives
\[
 \xi^\top L^{-1}\xi=R_P^2/D_P+r/2+E,\qquad
 E=\frac{(c-\sum_i w_i/2)^2}{\,n-\|w\|^2/2\,}.
\]
To bound \(E\le1\), test \((c-\sum w_i/2)^2+\|w\|^2/2\le n\) at the corners of \([0,1]\times[0,b]^r\) by convexity. With \(j\) nonzero coordinates of \(w\), the value at \(c=0\) is \(j(j+2)b^2/4\le r(r+2)/(r+1)^2<1\); at \(c=1\) it is \(1-jb+j(j+2)b^2/4\le1\). This gives the larger-cap flank claim, using \(R_P^2/D_P\le1/2\).

For \(b\le2/(r+2)\), test \(2(c-\sum w_i/2)^2+\|w\|^2/2\le n\) at the \(w\)-corners for fixed \(c\). At a \(j\)-cap corner the expression is at most \(\max(2c^2,j(j+1)b^2/2)\): split at \(c=(j+1)b/4\), using \(c\le jb\) below the split if \(j\ge1\). The second endpoint bound is at most \(2r(r+1)/(r+2)^2<2r/(r+1)\le n\). Thus \(E\le1/2\); this covers \(k\ge r+1\) or \(\ell\ge r+2\).

The three-row full-cap regime also gives \(E\le1/2\). Put \(\tau=\sum w_i/2\). If \(c\le2\tau\), then \(2(c-\tau)^2+\|w\|^2/2\le2\tau^2+\|w\|^2/2\le2\|w\|^2\). If \(c\ge2\tau\), the same expression is at most \(2c^2\) since \(\|w\|^2\le4\tau^2\). Both bounds are at most \(n\).

When \(r=3,\ell=2\) and the star is unrestricted, each \(I_0\) law coordinate is at least \((1-a-w_i x_Q)/2\), by the contact equation and the two \(B\)-masses at most \(1/2\) each. The \(Q\) equation after pivoting \(J\) gives \(R_Q=D_Qx_Q+\sum_i w_i x_i\ge(1-a)\tau\), since \(D_Q-\|w\|^2/2>0\). Thus \(c\ge(1-a)\tau\). For \(c\ge\tau\), \(2(c-\tau)^2+\|w\|^2/2\le2c^2\); for \(c\le\tau\) it is at most \((9a^4+3a^2)/2<8/7\le n\). This gives \(E\le1/2\) again and covers \(k\ge4\). The case \(k=3,\ell=2\) is the earlier all-short \(2\)-by-\(3\) result with the cycle reflected.

For all three bounds, the middle block is PSD because \(\xi^\top L^{-1}\xi\le S\). Glue the middle and each outer residual table on their identical overlaps \(I_0+P\) and \(I_0+Q\), identifying the common Gram spans and using orthogonal complements for the extra vectors. This is valid with singular overlaps. Restoring \(J\) and shifting to \(\lambda\) proves the prescribed comparisons.

It remains to cover \(k=r,\ \ell\le r+1\) at the smaller cap. Use the whole-input orthant minimizer. On inactive sites put \(\sigma_i=1/(Mx)_i\), and on active sites put \(\sigma_i=1\); scale only off-diagonals by \(\sigma_i\sigma_j\). Exact contacts and original energy again hold. All \(J\)-sites are active (they see only \(P,Q\)). Their coordinates are at least \((1-b(p+q))/2\), where \(p=x_P,q=x_Q\); sums of both edited rows into \(J\) are at most \(4(1-p-q)/(1-b(p+q))\le4\). Removing raw \(J\) therefore costs operator norm at most \(2b\) on \(P,Q\). The raw \(A+B\) cliques lose at most \((r+1/2)b\) in their minimum eigenvalue because the cross norm is at most \(b\sqrt{r(r+1)}\). The \(P,Q\) couplings into this core have disjoint supports and joint squared norm at most \((r+1)b^2\). The total Schur cost on \(P,Q\) is at most
\[
 2b+\frac{(r+1)b^2}{2-(r+1/2)b}
 \ \le\ \frac{4(r+4)}{3(r+2)}<2 .
\]
The trimmed raw matrix is PD, hence its shift by \(\lambda\) is PSD. This case in fact pays **all** short pairs and completes Theorem 1.

## 3. Thin flanks: a weighted column bound

Use the whole-input minimizer and symmetric inactive off-diagonal trim just described. For \(k=2\), all core coordinates on \(J+B\) are positive: any core site sees at most three tail masses, and \(3a/2<1\). Write \(p\) for the four tail masses, \(y\) for core masses, \(C\ge0\) for edited tail-to-core entries, and \(W\) for the raw \(Q\)–\(A\) star on the tails. Put \(z=\mathbf1/2-p\ge0\). The exact contacts give \(2y=\mathbf1-C^\top p\) and \(Cy=2z-Wp\le2z\).

Let \(\gamma_j\) be \(\gamma_J\) or \(\gamma_B\) for core column \(j\), and for tail \(i\) let \(\Gamma_i\) be the maximum \(\gamma_j\) over its allowed buckets. Then \(C^\top z\le(\gamma_j y_j)_j\), since each column sum is at most \(\gamma_j\le2\). Rows with \(z_i=0\) vanish because \(y>0\). For any real tail vector \(v\), weighted Cauchy–Schwarz on each column bounds
\[
 \|C^\top v\|^2\le
 \sum_{i:z_i>0}\frac{v_i^2}{z_i}\sum_j C_{ij}(C^\top z)_j
 \le 2\sum_i\Gamma_i v_i^2 .
\]
Therefore the core Schur matrix dominates \(\operatorname{diag}(2-\Gamma_i)+W\). On \(P\) this lower matrix is diagonal; on \(A_1,A_2,Q\) it is a star with leaf diagonal \(2-\gamma_B\), center diagonal \(2-\gamma_J\) and cross vector at most the original \(w\) entrywise. The hypothesis makes it PSD. This proves Theorem 2 at the whole-input normalization by Cauchy–Schwarz with the exact contact law. The two sample regimes follow from \(2-2a=\sqrt2\,a\) and \((2-3a)(2-a)=a^2\).

## Scope and references

The earlier [two-row paper](https://github.com/isobed18/dots-maths/tree/f0d6ebfc18367bfea9ef375ed7ed61c2aa230409/papers/pentagon-sdp/2026-12-19-v7) and [small-flank completion](https://github.com/isobed18/dots-maths/tree/3321e371dc75b7de6472432ac6bf0122f6748fc8/papers/pentagon-sdp/2026-12-19-v8) remain valid at the physical cap for two rows. Away from the \(\ell=2\) exception, the physical-cap part of Theorem 1 bounds the three \(I_0Q\) contacts and does not cover unrestricted \(r\ge3\). Theorem 2 requires a weighted contact bound, not a restriction on the number of \(B\)-sites. Neither result asserts path-strengthened comparison or that its sufficient bounds are sharp. The setting uses [Zhou's ordinary correlation formulation](https://arxiv.org/html/2611.38525v3#S5); [Laurent's PSD completion framework](https://doi.org/10.1016/0024-3795(95)00741-5) provides contextual background. Neither general ingredient gives these fixed-capacity comparisons on its own.

