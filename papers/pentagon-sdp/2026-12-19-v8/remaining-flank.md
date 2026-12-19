---
title: "The remaining 2-by-3 flank in pentagon Gram comparison"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
geometry: margin=1.04in
papersize: a4
fontsize: 11pt
colorlinks: false
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

**Abstract.** In a radial pentagon with class sizes \((m,2,1,1,3)\) in long cyclic order, an ordinary Gram comparison at the actual input capacity can match all long pairs and dominate **every** short pair, for every \(m\ge2\) and arbitrary fine decrements. This closes the sole remaining ordered flank for the two-full-row comparison from the preceding release.

## Statement and normalization

Let \(J,A,P,Q,B\) be the five classes in long cyclic order, with \(P,Q\) singletons and \(|J|=m, |A|=2, |B|=3\). Every within-class and consecutive-class pair is structural long. Let \(F\) be the symmetric matrix with zero long and diagonal entries and independent fine short decrements in \([0,2-\sqrt2]\). Write \(M=2I+F\) and \(\lambda=\min_{x\in\Delta}x^\top Mx\), where \(\Delta\) is the probability simplex.

**Theorem.** There is a PSD matrix with diagonal \(2-\lambda\), long entries \(-\lambda\), and entries at most \(F_{ij}-\lambda\) on all potential short pairs. Thus it gives ordinary comparison under the input-capacity normalization. Together with the [preceding two-row result](https://github.com/isobed18/dots-maths/blob/f0d6ebfc18367bfea9ef375ed7ed61c2aa230409/papers/pentagon-sdp/2026-12-19-v7/two-rows-and-rectangles.pdf), this proves that two full fine rows and the two complete singleton rectangles can be paid at all original class sizes \(m,k,\ell\ge2\). Whole-table domination is not claimed at other general occupancies.

## 1. Raw trim and contact bounds

Use the rational upper bound \(a=59/100>2-\sqrt2\). Minimize \(x^\top Mx/2-\mathbf1^\top x\) over \(x\ge0\). This function is coercive there because \(M\) has diagonal two and nonnegative off-diagonals. At a minimizer \(x\), \(Mx\ge\mathbf1\) with equality on every positive coordinate, and \(x_i\le1/2\). Set \(\sigma_i=1\) on positive coordinates and \(\sigma_i=1/(Mx)_i\) on the others. Keep the diagonal two and scale each off-diagonal \(M_{ij}\) by \(\sigma_i\sigma_j\). The repaired matrix \(M'\) satisfies \(M'x=\mathbf1\), with every altered coefficient incident to a zero coordinate. For \(\hat x=x/(\mathbf1^\top x)\), the actual input energy is \(\lambda=1/(\mathbf1^\top x)\): minimizing on each ray of the nonnegative orthant gives value \(-1/(2p^\top Mp)\) for \(p\in\Delta\). Therefore it suffices to prove \(M'\succeq0\). Cauchy–Schwarz then gives \(M'-\lambda\mathbf J\succeq0\), and every raw off-diagonal was only lowered.

Put \(p=x_P,\ q=x_Q,\ u=\sum_{i\in A}x_i\). In \(M'\), let \(x_0,y_0,v\) be the rows \(PJ,QJ,PB\), respectively, \(Z\) the block \(AB\), and \(w\) the row \(QA\) taken as a column. Let \(X,Y,U,B_0\) be the half-sums of \(x_0,y_0,v,Z\) respectively. In the law, every \(J\)-coordinate is at least \((1-a(p+q))/2\), and every \(B\)-coordinate is at least \((1-a(p+u))/2\). The \(P,Q\) contacts imply \(X+Y\le2\) and \(Y\le1/(1-ap)\), by
\[
 X+Y\le \frac{2-2(p+q)}{1-a(p+q)},\qquad
 Y\le \frac{1-2q}{1-a(p+q)}\le \frac1{1-ap}.
\]
The sum of the two \(A\) contacts gives \(B_0(1-a(p+u))\le2-2u\), which rearranges to
\[
 1-a(p+u)\ \ge\ \frac{2-2a-2ap}{2-aB_0}.
\]
Use this in the \(P\) contact, together with \(q\le1/2\). For \(\xi=aX,\ M_c=2aU/(2-aB_0)\) and \(N_c=2a^2/(2-aB_0)\) we obtain
\[
 (1-a/2-ap)\xi+(1-a-ap)M_c\le a(1-2p).
\]

## 2. Positive definiteness

Eliminate the raw \(J+B\) block \(2I\), then \(A\). The intermediate \(A\)-block is \(H=2I-ZZ^\top/2\), with smallest eigenvalue at least \(2-aB_0>0\) because \(B_0\le3a\). Its inverse is entrywise nonnegative by the Neumann expansion. The final \(P,Q\) off-diagonal is \(\eta-d\), where \(d=x_0^\top y_0/2\) and \(\eta=(Zv/2)^\top H^{-1}w\ge0\). The two losses other than those from \(J\) are
\[
 \mu=v^\top(2I-Z^\top Z/2)^{-1}v\le M_c,\qquad
 \nu=w^\top H^{-1}w\le N_c .
\]
Moreover, Cauchy–Schwarz gives \(\eta^2\le(\mu-\|v\|^2/2)\nu\). The upper bound \(\mu\le\|v\|^2/(2-aB_0)\) implies
\[
 \eta^2\le M_c N_c\,aB_0/2\le C_* .
\]
Here \(M_*=10443/9557\), \(N_*=6962/9557\), \(C_*=379624802769/913362490000\) bound \(M_c,N_c,\eta^2\), respectively, using \(B_0\le3a\) and \(U\le3a/2\). The marginal losses from \(J\) are at most \(\xi\) and \(aY\). The residual diagonals are therefore bounded below by
\[
 L(p,M_c)=2-\frac{a(1-2p)+a M_c/2}{1-a/2-ap},
 \qquad R(p)=2-\frac a{1-ap}-N_* .
\]
Direct differentiation shows \(L\) increases in \(p\) and decreases in \(M_c\), while \(R\) decreases in \(p\). Even \(L(0,M_*)\) and \(R(1/2)\) are positive.

If \(\eta\ge d\), then \((\eta-d)^2\le C_*\). On the three \(p\)-intervals \([0,1/5],[1/5,2/5],[2/5,1/2]\), bound the diagonal product by \(L(p_{\rm lo},M_*)R(p_{\rm hi})\). The margins over \(C_*\) are, respectively,
\[
 \frac{552617611890811}{56793792990690000},\qquad
 \frac{783078463923027}{102403462291330000},\qquad
 \frac{2752290915988799}{60399748101210000}.
\]
They are all positive. If \(\eta<d\), its magnitude is at most \(d\le\min(a,\xi)\) by \(X+Y\le2\) and the input cap. For \(M_c\le7/10\), the diagonal product is at least \(L(0,7/10)R(1/2)>a^2\). For \(M_c\ge7/10\), the contact bound on \(\xi\) decreases in \(p\) and \(M_c\), so \(\xi\le101/235\), its bound at \(p=0,M_c=7/10\). The product is then at least \(L(0,M_*)R(1/2)>(101/235)^2\). The exact margins in these last two tests are \(19087268041/633342390000\) and \(5542760064709/45396399159225\), respectively. The final \(2\times2\) Schur block is positive definite, so is \(M'\), and the required shifted comparison follows.

## Reproducibility and scope

The displayed margins are exact rational numbers; the included script checks them independently. A second standard-library checker reconstructs Gram tables in the exact fine model and verifies all prescribed entries. These examples corroborate the analytic result, not extrapolate it. The all-short claim is for the ordered occupancy stated in the theorem, not arbitrary pentagons or the path-strengthened relaxation. For classical background see [Zhou's ordinary correlation formulation](https://arxiv.org/html/2611.38525v3#S5) and [Laurent's PSD completion framework](https://doi.org/10.1016/0024-3795(95)00741-5). The first proof date and priority are not claimed.
