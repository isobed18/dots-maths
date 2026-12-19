---
title: "The three-row phase diagram for pentagon Gram comparisons"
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

**Abstract.** We classify the occupancies in which every radial pentagon input admits a positive semidefinite comparison at its original capacity, matching all structural long pairs and simultaneously dominating three supported short rows, their three singleton contacts, and both singleton-to-core rectangles. The inputs range independently over the full physical decrement interval. A signed repair of a bipartite principal piece permits an exact middle-load test. In three exceptional families the obstruction survives even with all three opposite-singleton contacts left free.

# 1. Statement

Let \(J,A,P,Q,B\) have sizes \(m,k,1,1,\ell\) in cyclic order, where \(m\ge2,\ k\ge3,\ \ell\ge2\). Within-class and consecutive-class pairs are called long. Let \(F\) be symmetric, with diagonal and long entries zero and all remaining entries independently in \([0,a]\), \(a=2-\sqrt2\). Set \(M=2I+F,\ \lambda=\min_{x\in\Delta}x^\top Mx\), where \(\Delta\) is the probability simplex. Fix \(I_0\subset A\) of size three. A comparison is a PSD matrix with diagonal \(2-\lambda\), all long entries \(-\lambda\), and entries at most \(F_{ij}-\lambda\) on \(I_0B,I_0Q,PJ,QJ\). All other entries are free; in particular a compared entry need not have nonnegative unshifted value. In squared-distance notation the input is \(2\mathbf1\mathbf1^\top-M\) and its maximum simplex mean is \(2-\lambda\). The compared squared-distance table is \((2-\lambda)\mathbf1\mathbf1^\top-G\).

**Theorem.** Each cell gives exactly the values of \(m\ge2\) for which a comparison exists for every input and every \(I_0\).
\[
\begin{array}{c|ccccc}
k\backslash\ell&2&3&4&5&\ge6\\\hline
3&\text{all}&\varnothing&\varnothing&\{2\}&\text{all}\\
4&\text{all}&\text{all}&\{2\}&\{2\}&\text{all}\\
5&\text{all}&\text{all}&\text{all}&\{2,3\}&\text{all}\\
\ge6&\text{all}&\text{all}&\text{all}&\text{all}&\text{all}
\end{array}
\]
For \(k=3\), all negative cells remain negative when \(AQ\) is unconstrained. Both \(AQ\) and \(PB\) are free in those witnesses. The statement is ordered and does not classify comparisons with variable long entries.

# 2. A right trial allowing signed repair

Restrict to \(J+B+I_0+Q\). Write \(Z=F_{I_0B}\), \(y=F_{QJ}\), \(w=F_{I_0Q}\) for retained entries, and \(t_R\) for the original restricted minimum. First minimize the sum of retained short entries over their nonnegative coordinate boxes, subject to copositivity of \(M_0-t_R\mathbf1\mathbf1^\top\), where \(M_0\) is the retained raw matrix. This compact problem is nonempty and the minimum energy remains \(t_R\). An orthant law minimizes \(x^\top M_0x/2-\mathbf1^\top x\) over \(x\ge0\). Minimization along rays gives \(\sum x=1/t_R\) at every law. Also \(M_0x\ge\mathbf1\), equality on the support, and \(x_i\le1/2\).

The retained graph is bipartite with shores \(J+I_0\) and \(B+Q\). After reversing the sign on the second shore, the quadratic has nonpositive mixed coefficients. Its values at the coordinatewise meet and join sum to at most its values at the two original points. Thus the compact law set has a maximum and minimum in this order: \(\mu\) is maximal on the first shore and minimal on the second, and \(\nu\) has the reverse property. Every \(J,B\) site is active; otherwise its incoming contact would be at most \(3a/2<1\).

Here is the required zero-contact argument. If an absent coordinate \(i\) has residual \((Kz)_i>0\) at every simplex zero of \(K=M_0-t_R\mathbf1\mathbf1^\top\), compactness gives a minimum residual \(\delta>0\) there. Near the zero set the deletion inequality \(x^\top K x\ge 2x_i(Kx)_i-K_{ii}x_i^2\) bounds the form below by \(\delta x_i/2\). Away from those zeros there is a positive compact gap. Decreasing any positive incident entry by a sufficiently small amount therefore preserves copositivity, contrary to the minimal retained sum. A positive incident entry exists whenever an omitted coordinate has positive residual. At \(\mu\), a slack first-shore site is absent in every law, and its neighbors' masses are minimized there. This proves that all first-shore contacts are exact at \(\mu\); all second-shore contacts are exact at \(\nu\).

If \(\mu_Q>0\), \(\mu\) has all contacts exact. If the raw matrix had a negative quadratic direction, orient it nonnegative on the first shore and nonpositive on the second by taking absolute values with those signs. This cannot raise its form. Subtract a multiple of \(\mu\) to make its coordinate sum zero; since \(M_0\mu=\mathbf1\), the form cannot increase. An arbitrarily small positive step from \(\mu\) in this direction is feasible, contradicting copositivity. No repair is needed.

For \(\mu_Q=0\), put \(T=\sum_{i\in I_0}\mu_i\). Each \(B\)-mass is at least \((1-aT)/2\); summing the three exact left contacts gives \(\sum Z\le (6-4T)/(1-aT)\le 6\). Therefore \(D_I=2I-ZZ^\top/2\) is PD, because \(\|Z\|_{\rm F}^2/2\le3a<2\). The raw \(Q\)-deletion is PD. If \(\nu_Q>0\), let \(g=M_0\nu-\mathbf1\) and replace \(w\) by \(w'=w-g_{I_0}/\nu_Q\). By equal law sums and symmetry,
\(\mu_{I_0}^{\top}g_{I_0}=\nu_Q(M_0\mu-\mathbf1)_Q\).
Consequently the repaired matrix has both laws as exact solutions of \(M'\mu=M'\nu=\mathbf1\). Their difference lies in its kernel and has nonzero \(Q\)-coordinate, so every direction can be shifted to the PD deletion without changing its form. Subtracting the two \(I_0\) Schur equations gives \(D_I^{-1}w'=(\mu_{I_0}-\nu_{I_0})/\nu_Q\ge0\).

If \(\nu_Q=0\), the PD deletion gives a unique law, and the deletion argument above makes its \(Q\)-contact exact. Write \(H\) for the active \(I_0\) indices. On the active set together with \(Q\), the shifted principal matrix is PSD: orient a direction with nonnegative \(Q\)-coordinate and translate it along the exact null law into the orthant. The raw principal matrix is therefore PSD too. Set \(\eta_H=(D_I)_{HH}^{-1}w_H\ge0\) and \(\eta_{H^c}=0\); the inverse is entrywise nonnegative by the Neumann series for the PD matrix \(2I-Z_HZ_H^\top/2\). Set \(w'=D_I\eta\). The active contacts stay unchanged and the inactive entries are nonpositive. Eliminating \(J,B,I_0\) shows positivity of the full repaired raw form, since its Schur cost \(w'^\top D_I^{-1}w'=w_H^\top(D_I)_{HH}^{-1}w_H\) equals the one from the already PSD principal piece. These conclusions include empty \(H\).

Use \(w\) for the final (possibly signed) star. In every branch \(\sum y\le2\): if an original law has positive \(Q\)-mass \(\beta\), use its nonnegative \(Q\)-contact and \(J\)-masses at least \((1-a\beta)/2\); otherwise use the exact \(Q\)-contact with \(J\)-masses \(1/2\). When a negative star entry occurs, we are in a repaired branch and \(R_y=1-\sum y/2=w^\top\mu_{I_0}\ge0\). Since \(D_I(1-2\mu_{I_0})=Z(1-Z^\top\mathbf1/2)\ge0\) and \(D_I^{-1}w\ge0\), we have \(\tau=\sum w/2\ge R_y\). There are at most two positive entries, each at most \(a\); their sum bounds the negative absolute sum. Thus \(0\le\tau\le a,\ \|w\|^2/2\le3a^2,\ \tau^2+\|w\|^2/2\le3a^2\). For the last estimate let \(p,v\) be the positive and negative absolute sums: the expression is at most \((p-v)^2/4+(ap+v^2)/2\), convex in \(v\in[0,p]\) and bounded as claimed at the endpoints.

The repaired raw matrix \(M'\) is PSD and has \(M'\mu=\mathbf1\), so Cauchy–Schwarz proves positivity after the shift \(t_R\) even when \(M'\) is singular. Eliminating the raw \(2I\) core \(J+B\) with Schur matrix \(H_R\succeq0\) gives \(1/t_R=(m+\ell)/2+\mu_{\rm tail}^\top H_R\mu_{\rm tail}\).

# 3. Middle load

On \(J+A+P\), clip the nonnegative \(PJ\) row \(x\) to sum two if needed. Set \(D_z=2-\|z\|^2/2,\ R_z=1-\sum z/2\) for \(z=x,y\), and \(L_x=R_x^2/D_x\). The left trial has inverse load \(1/t_L=m/2+k/2+L_x\): its inverse-one law has \(P\)-mass \(R_x/D_x\le1/2\), \(A\)-masses \(1/2\), and positive \(J\)-masses. Clipping does not change its input energy because then \(P\) has mass zero. Thus \(t=\min(t_L,t_R)\ge\lambda\). Both outer tables are PSD at \(t\), and the available middle load is \(S=1/t-m/2\ge\max(k/2+L_x,\ell/2)\).

Pivot the common \(J\)-block of the shifted middle piece \(J+I_0+P+Q\). The residual is \(L-\xi\xi^\top/S\), where
\[
L=\begin{pmatrix}2I_3&0&w\\0&D_x&-d\\w^\top&-d&D_y\end{pmatrix},
\quad \xi=(\mathbf1_3,R_x,R_y)^\top,\quad d=x^\top y/2.
\]
Set \(n=D_y-d^2/D_x,\ c=R_y+dR_x/D_x,\ q=\|w\|^2\). Eliminating the first two diagonal blocks gives the sufficient and exact middle test
\[
 3/2+L_x+E\le S,\qquad E=(c-\tau)^2/(n-q/2).
\]
The denominator is strictly positive by the bounds below. In fact, for \(h=1-R_y\), \(n\ge2-ah-a^2h^2/(2-a)\), and \(0\le c\le1-(1-a/2)h\); subtraction gives \(n\ge2c^2\), and the same lower bound on \(n\) gives \(n\ge8/7\). The residual middle table glues to each outer residual on its identical common Gram span \(I_0+P\) or \(I_0+Q\); extend each by orthogonal complements. This also works with dependent vectors. Restoring the \(J\) pivot and adding \((t-\lambda)\mathbf1\mathbf1^\top\) gives the desired table. Every long pair belongs to one of these three pieces.

**General cases.** In the signed case \(E\le1\): when \(c\le\tau\) use \(\tau^2+q/2\le3a^2\), and otherwise \(c-\tau\le dR_x/D_x\le a/2\), giving \(13a^2/4<8/7\). For nonnegative \(w\) and \(c\ge\tau\), \(q\le4\tau^2\) gives \(2(c-\tau)^2+q/2\le2c^2\), so \(E\le1/2\). For nonnegative \(w\) and \(c\le\tau\), let \(u=\sum x/2\) and use \(\tau^2\le9a^2/4\). If \(u\le1/2\), then \(d\le a/2,\ L_x\le1/2\); otherwise \(d\le a,\ L_x\le1/[4(2-a)]\). In each case the resulting lower bound on \((3/2-L_x)(n-3a^2/2)\) exceeds \(9a^2/4\). The total load is at most three, proving \(k\ge6\) or \(\ell\ge6\). The \(\ell=2\) case is the previously proved full-cap column in [Release 9](https://github.com/isobed18/dots-maths/tree/f75f36d4df9e888af6dae22d79562bc69c222c80/papers/pentagon-sdp/2026-12-19-v9).

**Small \(m\).** For \(m=2\), \(n\ge2-a^2-a^4/(2-a^2)\) and \(R_y\ge1-a\). In the signed case \(|c-\tau|\le\max(2a-1,a^2/2)\). In the nonnegative \(c\le\tau\) branch the difference is at most \(5a/2-1\). Both bounds give \(E\le1/2\), using respectively \(q/2\le3a^2,3a^2/2\). This suffices for \(k\ge4\) or \(\ell\ge5\). At \(m=3\) let \(R_*=1-3a/2\). Then \(n\ge2-3a^2/2-(3a^2/2)^2/(2-3a^2/2)\). In the signed \(c\le\tau\) branch \(q/2\le a^2+2(a-\tau)^2\): with two positives there is at most one negative, and its magnitude is at most \(2(a-\tau)\); with one positive the bound \(a^2\) suffices. The convex expression \(2(\tau-R_*)^2+2(a-\tau)^2\) is bounded by \(2(a-R_*)^2\) on \([R_*,a]\). In the signed \(c\ge\tau\) branch use \(2(c-\tau)^2+q/2\le7a^2/2\). Thus signed \(E\le1/2\). For nonnegative \(c\le\tau\), \((c-\tau)^2+q/2\le(3a-1)^2+3a^2/2<n\); hence \(E\le1\) in both signs, sufficient for \(k\ge5\).

**The \(\ell=3\) column with \(k\ge4\).** All repaired \(w\) are nonnegative: at \(\mu_Q=0\) each \(I_0\)-mass is positive since it sees only three \(B\)-masses; if the mixed branch changes an entry then the corresponding \(\nu_i=0\), and the new entry is \((1-Z_{i\cdot}\nu_B)/\nu_Q>0\). Use the rational upper cap \(b=59/100\), and put \(\gamma=1-3b/2,\ u_i=1-\sum_j Z_{ij}/2,\ \eta=D_I^{-1}w,\ H=\sum\eta,\ C=ZZ^\top/2,\ E_0=\eta^\top u\). Here \(D_I\) is PD by the same contact bound as before, now dropping the nonnegative \(Q\)-term if active; hence \(\eta\ge w/2\) entrywise. After eliminating \(J,B,I_0\) in the exact right law,
\(R_y=E_0+(D_y-w^\top D_I^{-1}w)\mu_Q\ge E_0\).
Packing a capped row of sum at most two gives \(\kappa=(3b^2+(2-3b)^2)/2,\ D_x,D_y\ge D=2-\kappa,\ d\le\kappa,\ n\ge n_0=D-\kappa^2/D\).
If \(E>1/2\), then \(c<p/2\) with \(p=\sum w\), and \((n_0-3b^2/2)/2>(3/5)^2\) forces \(p>6/5\) and \(E_0<p/2-3/5\). For \(M_*=p-2b>0\), each \(\eta_i\ge M_*/2\); therefore \(\sum u_i\le3\gamma+2(E_0-\gamma H)/M_*\). The box inequality \((b-Z_{ij})(b-Z_{hj})\ge0\) gives \(C_{ih}\ge b(1+\gamma-u_i-u_h)\). Sum \(D_I\eta=w\) and substitute these estimates to obtain
\[
p\le(2-3b+2bE_0/M_*)H-(2b\gamma/M_*)H^2+3bE_0
 \le \frac{(2-2b)^2(p-2b)}{8b\gamma}+\frac{3b}2(p-6/5).
\]
The final affine bound is strictly less than \(p\) at both endpoints of \([6/5,3b]\), a contradiction. Thus \(E\le1/2\).

**The \(\ell=4\) column with \(k\ge5\).** The signed case is done; assume \(w\ge0,\ c\le p/2,\ p=\sum w\). Use the same \(\kappa,D,n_0,b\). If \(p\le1.71\), then \((c-p/2)^2+q/2\le1.71^2/4+1.71b/2<n_0\). If \(D_y\ge1.52\), use \(n\ge1.52-\kappa^2/D>15b^2/4\). Otherwise positivity on the right after eliminating \(J,B,Q\), tested on \(\mathbf1_3\), implies \((\sum Z)^2/8\le6-p^2/D_y\), so \(\sum Z<5.73\). With \(B\)-masses at most \(1/2\), the exact \(I_0\)-contacts give \(\sum Z\ge6-4\alpha-2p\beta\), where \(\alpha=\sum\mu_{I_0},\ \beta=\mu_Q\). Also \(R_y\ge D_y\beta+(p-2b)\alpha\), and \(2p/D_y\le4/(p-2b)\). Thus \(c\ge R_y>0.035775\). Now \((c-p/2)^2+q/2\le(0.885-0.035775)^2+3b^2/2<n_0\). This proves \(E\le1\).

# 4. Negative cells

The following uniform inter-group data suffice. Each group has diagonal block \(2I\); the aggregate diagonal entry of a group of size \(s\) is \(2/s\) for mass coordinates. Averaging within each group keeps off-block terms and decreases the diagonal form. The capacity can therefore be computed on the tiny aggregate simplex. For a minimum of minimal support, the bordered stationarity matrix is nonsingular: a homogeneous solution yields a zero-sum tangent of zero quadratic form and constant objective, so moving to a boundary would reduce the support. Enumerating positive stationary solutions with the exterior gradient inequalities therefore covers all global minima.

**Three \(AQ\)-free families.** For \(k=3\) choose constant short entries \(PJ=x,QJ=y,AB=z,AQ=w,PB=v\) as follows:
\[
\begin{array}{cc|ccccc|c}
m&\ell&x&y&z&w&v&\lambda\\\hline
2&3&53/100&21/40&14/25&29/50&7/12&382/1005\\
2&4&0&7/12&5/12&7/12&7/12&1969/6120\\
3&5&0&7/12&3/8&7/12&7/12&4759/19096
\end{array}
\]
Let \(r\) be the inverse-one solution on \(J,A,Q,B\), extended by zero at \(P\), and \(e\) the inverse-one solution on \(J,A,P,Q\), extended by zero at \(B\). Set \(S=\sum r=1/\lambda,\ h=\sum e>S\). The PSD matrix \(W=ee^\top+\gamma rr^\top,\ \gamma=-e_Ae_Q/(r_A r_Q)>0\), has zero entries on \(AQ,PB\), strictly positive coefficients on \(AB,PJ,QJ\), and pairing \(h-h^2/S<0\) with the shifted input. Thus it obstructs any comparison, including signed ones. All signs and capacities are exact. To lift, append \(s\) independent \(J\)-sites with zero raw contacts. The new reciprocal capacity is \(S+s/2\). Append to the identity \(s\) rows \(\rho\mathbf1^\top,\ \rho=\lambda/2\), and apply this congruence to \(W\). The pairing is unchanged by \(2s\rho^2-(1+s\rho)^2/(S+s/2)=-1/S\). New paid coefficients remain positive because \(h e_P+\gamma S r_P>0,\ h e_Q+\gamma S r_Q>0\).

**Two \(m=3,k=4\) corners.** Split \(A=I_0+\{\widetilde A\}\), where \(I_0\) has size three. Set \(I_0Q=b_*=29289/50000\), as well as \(\widetilde A Q,\widetilde AB,PB=b_*\). For \(\ell=4\) use \(PJ=QJ=14/25,\ I_0B=448711/956000\); for \(\ell=5\) use \(PJ=0,QJ=4195531/7215900,\ I_0B=93/250\). The capacities are \(478/1681,\ 48106/193159\) respectively.

For \(\ell=4\), the attaining laws on \(J,A,P\) and \(J,Q,B\) are strictly positive there, and the latter has exact unshifted contact one at the omitted \(I_0\)-sites in the inverse-one convention. Since all pairs on the two supports are constrained, any PSD comparison must have both laws as null vectors (the form on each is already at most zero). The positive \(PJ,QJ\) pairs on the supports are thereby pinned. The rows \(I_0\) applied to the right null law then pin \(I_0Q,I_0B\): these entries can only decrease and their weights are positive. For \(\ell=5\), the law on \(J,I_0,B\) is positive there and has exact contact one at \(Q\). The same argument pins \(I_0B,I_0Q,QJ\); only \(PJ\) can decrease in the middle.

In the resulting middle block use \(g=(1/\lambda-m/2)^{-1}\), \(R=1-\sum y/2\), \(U=1-\sum x/2\), \(d=x^\top y/2\). After eliminating \(J,I_0\) from the shifted matrix the remaining \(Q\)-diagonal is \(B_Q=D_y-gR^2-3(b_*-gR)^2/(2-3g)\), the \(P\)-diagonal is \(D_x-2gU^2/(2-3g)\), and the cross entry is \(K U-d,\ K=g(3b_*-2R)/(2-3g)\). Exact substitution gives positive \(B_Q\) and negative determinant, with absolute deficits \(1866199515123/48242187500000,\ 24911692008262341308747/211926035237767500000000\) respectively. In the second case \(K>0,x\le0\) implies \(U\ge1,\ d\le0,\ D_x\le2\), which only worsens the determinant relative to zero \(x\). Both examples lift by independent \(J\)-sites: the reciprocal capacity grows by \(1/2\) per site, both support/null-law tests persist where used, \(QJ\) on appended sites is pinned at zero, and \(g\) is unchanged. The remaining negative cell \(k=\ell=5,\ m\ge4\) is the corresponding [Release 10 theorem](https://github.com/isobed18/dots-maths/tree/f378819955397b6eb155795555dd166b6ca0ade9/papers/pentagon-sdp/2026-12-19-v10). This finishes the table.

**A 13-site ordinary obstruction at \((m,k,\ell)=(3,4,4)\).** This single corner also allows all the long entries of \(G\) to be at most (rather than equal to) \(-\lambda\). Each of the two positive laws pins *every* compared pair inside its support by the same zero-energy test. The left law now pins \(JI_0\) and \(PI_0\) as well as \(PJ\); the right law pins \(QJ\). The omitted-\(I_0\) right contact still pins \(I_0Q,I_0B\), since \(I_0J\) was pinned on the left. The only remaining variable in the middle principal piece is \(PQ\), which may only decrease. Its Schur cross is already \(-19132787/77187500<0\), so that decrease can only worsen the strict determinant violation. The argument also lifts to \(m>3\). Consequently even ordinary domination on every pair fails for this family, starting at 13 sites. This gives no lower bound on the first ordinary failure.

**Context and reproducibility.** Laurent's [positive semidefinite completion framework](https://doi.org/10.1016/0024-3795(95)00741-5) and Zhou's [ordinary correlation comparison, §5.1](https://arxiv.org/html/2611.38525v3#S5.SS1) are background. The present requirements combine prescribed equalities, one-sided inequalities, and a shift fixed by the entire input. Exact arithmetic for the new fixtures and scalar checks accompanies this version. No path comparison is asserted; only the explicitly identified 13-site family is extended to variable long entries here.

