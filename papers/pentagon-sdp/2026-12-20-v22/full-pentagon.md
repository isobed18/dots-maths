---
title: "Ordinary Gram comparisons for six pentagon blow-ups"
author: "İshak Bedir Yorgancı"
date: "20 December 2026"
papersize: a4
geometry: margin=18mm
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
fontsize: 10pt
colorlinks: false
header-includes:
  - \AtBeginDocument{\setlength{\parskip}{3pt}\setlength{\abovedisplayskip}{6pt}\setlength{\belowdisplayskip}{6pt}}
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

# Statement

Let the sites be partitioned as $p,B,C,d,e$, with sizes $1,m,3,1,1$ for $5\le m\le10$. The link edges are the consecutive complete bipartite rectangles of this five-cycle. All sites have unit radius and the link angles vary independently in $[\pi/2,\pi]$. Equivalently, the cone distance table has $D_{ii}=0$, $D_{ij}=2-U_{ij}$ off the diagonal, with $U$ symmetric, zero on the diagonal and on nonlinks, and $0\le U_{ij}\le a=2-\sqrt2$ on links. Let $\lambda=2-\max_{x\in\Delta}x^{\mathsf T}Dx$, where $\Delta$ is the probability simplex.

**Theorem.** For every such table, $K=2I+U-\lambda J$ is a sum of a positive semidefinite matrix and an entrywise nonnegative matrix. In particular, one ordinary Gram comparison dominates $D$ at its original capacity: there is a zero-diagonal $\widehat D\ge D$ such that $(2-\lambda)J-\widehat D\succeq0$. No path constraints are asserted.

Indeed, the diagonal of a nonnegative summand can be transferred to the positive semidefinite summand $S$; then take $\widehat D=(2-\lambda)J-S$. The case $m=5$ recovers the eleven-site result; $m=6,7,8,9,10$ add five explicit full physical boxes on twelve through sixteen sites. The proof does not cover the entire set of parents at any of these orders. The previously published ordinary first-failure bracket $[11,13]$ is not changed.

# Exact cut and trim facts

Write $R=\{p\}\cup C$. For each sign cut form $A_\sigma$ with diagonal $2$ and link entry $A=293/500$ precisely when the cut separates its endpoints. For a vector of those signs, $z^{\mathsf T}(2I+U)z\ge z^{\mathsf T}A_\sigma z$: the crossing products are nonpositive and the others nonnegative. This uses $a<A$, since $(2-A)^2<2$ and $2-A>0$.

The exact cut checks below use the zero-sum tangent. A cut is called *adverse* if its tangent form is not positive definite. The checker uses integer leading principal minors and checks the following statements; it exploits permutations within $B$ and within $C$, and complements signs to fix the bit at $p$.

1. Every cut form is positive definite on a fixed tangent hyperplane $L(z)=0$. For $m\le9$ take $L(z)=\sum_B z_i$. For $m=10$ take $L(z)=\sum_B z_i+z_p/2+3z_d/4$.
2. On nonbalanced adverse cuts, orient the four $R$ signs with at most one positive. Then at least three $B$ signs are positive.
3. On balanced adverse cuts, orient to minimize the number of negative $B$ signs. This number is at most four, with one exception for $m=10$ up to permutations within classes and reversal. In that exception there are five of each $B$ sign; orient with $p,d$ positive, exactly one $C$ site positive, and $e$ negative.

| $m$ | Cut forms up to reversal | Adverse | Balanced adverse |
| ---: | ---: | ---: | ---: |
| 5 | 1,024 | 180 | 0 |
| 6 | 2,048 | 560 | 0 |
| 7 | 4,096 | 1,517 | 27 |
| 8 | 8,192 | 3,752 | 156 |
| 9 | 16,384 | 9,428 | 1,284 |
| 10 | 32,768 | 23,560 | 5,880 |

Overcounting equivalent color orbits is avoided by counting each representative with weight $\binom{3}{\# C^+}\binom{m}{\# B^+}$. None of the adverse counts alone gives a law difference or an obstruction.

We may reduce entries of $U$ on genuine links, keeping $K$ copositive, until their sum is minimal. The feasible box is compact. The numerical shift $\lambda$ remains fixed, and any positive semidefinite-plus-nonnegative decomposition after trimming gives one before trimming. We keep the trimmed notation. A *law* $x$ means a vector in $\Delta$ such that $x^{\mathsf T}Kx=0$, with residual $g_x=Kx\ge0$. Every active coordinate (one with $x_i>0$) has zero residual; on an active row $x_i\le\lambda/2$. Here $\lambda>0$ by the diagonal bound on the original simplex. Each omitted row must have at least four retained neighbors with positive mass; on a degree-four omitted row, each of its four coefficients is at least $2-3a>1/5$. Thus $e$ is always active, an omitted $B$ forces all $R$ active, and omitted $d$ forces all three $C$ labels active and all $d$-links positive.

Every retained link $ij$ has a law with $g_{x,i}=g_{x,j}=0$ and at least one endpoint active. This is the single-edge feasible-direction criterion of Dickinson--Hildebrand, Corollary 25, applied to the minimum trim. If there are no retained edges the shifted diagonal matrix is positive semidefinite by copositivity; otherwise this criterion also yields existence of a law. We use Shaked--Monderer, Lemmas 2.10--2.11 and 3.1--3.2: the active principal of a zero is positive semidefinite, a positive semidefinite codimension-one principal suffices, and a law omitting two sites with at most one positive residual suffices. A true kernel law allows centering into the zero-sum tangent. There, the strict slice $L(z)=0$ above implies at most one negative eigenvalue, so the entire copositive matrix is SPN by Zhou's Lemma 5.4.

# Two-law contraction

For two distinct laws, $z=y-x$ is tangent and $z^{\mathsf T}Kz=-2x^{\mathsf T}Ky\le0$. Every assignment of signs to its zero coordinates is therefore adverse. A positive coordinate of $z$ is active in the upper law $y$, so $(Kz)_i\le0$ there; at a negative coordinate it is active in the lower law and $(Kz)_i\ge0$. Thus for either strict sign,
\[
2|z_i|\le a\!\sum_{j\text{ a link neighbor with opposite sign}} |z_j|.
\]
We also use this bound on a weak sign assignment (it is automatic at $z_i=0$). Let $X,Y$ be the positive and negative mass on $R$, $P,Q$ the respective masses on $B$, and $H_+,H_-$ the respective combined masses at $d,e$. Then:
\[
H_-\le (30X+9Y)/91\le X/3+Y/10.
\]
When $d,e$ are both nonpositive, their decreasing-row estimates give $H_-\le 3X/10$. If just one is negative, write $H$ for its magnitude and $G$ for the other site's positive part. The two directional bounds give $H\le(3/10)(X+G)$ and $G\le(3/10)(Y+H)$. These prove the displayed estimate, including possible zero parts. Every negative $B$ site contributes at most $aX/2$ to $Q$.

**No balanced assignment for a true secant.** If there is a balanced assignment on $R$, apply the checked cut orientation. Summing the two incoming and two outgoing $R$ row bounds and using zero total mass gives
\[
X\le a(Q+H_-),\qquad
Y\le a(P+H_+)=a(Y+Q+H_--X).
\]
With at most four negative $B$ signs we have $Q\le2aX$. At $a\le3/5$ the first inequality implies $X\le3Y/4$, and the second then implies $(2/5)Y\le(3/10)Y$. Thus $X=Y=0$ forces all coordinates zero by $Q=H_-=0$ and zero total mass.

In the exceptional balanced orbit for $m=10$, only the incoming $p$ row can see the negative low-site mass $E_-=(-z_e)_+$; the positive $C$ row has only $d\ge0$ as its non-$B$ neighbor. Now $Q\le5AX/2$ and
\[
2X\le2AQ+AE_-,\quad E_-\le h(X+D_+),\quad D_+\le h(Y+E_-),\qquad h=A/2.
\]
Set $\alpha=h/(1-h^2)$, $\beta=h^2/(1-h^2)$. These yield $(2-5A^2-A\alpha)X\le A\beta Y$. At the exact rational $A$, the coefficient is positive and the resulting upper ratio is less than $3/5$. The outgoing estimate gives $(1-A)Y\le A[(5A/2+\alpha-1)X+\beta Y]$, with right side strictly less than $(1-A)Y$ when $Y>0$, by the last rational check in the replay. As before $Y=0$ forces the zero vector. This also excludes a balanced chart that used ties.

**Strict order.** If neither sign occurred strictly at least three times on $R$, a balanced assignment of its ties would be possible. Thus orient $z$ with at least three strict negative $R$ coordinates. Assign every $B$ tie negative; the nonbalanced cut rule gives at least three strict positive $B$ coordinates. Therefore $Q\le 7aX/2$ for every $m\le10$. As only one $R$ coordinate can increase, $2X\le a(Q+H_-)$. At $a\le3/5$, this implies $X\le Y/9$. Since $Y>0$, the orientation is intrinsically that of decreasing $R$ mass. For any $b$ ever omitted, all its link entries are at least $2-3a>1/5$, so $U_{bR}z_R\le(3/5)X-Y/5<0$. There can be no newly omitted $B$ site in the upper law: its negative displacement would require a nonnegative directional row, whereas both terms of that row are strictly negative. Thus $B$ omissions decrease by inclusion along the order, and at each common omitted $B$ site its residual strictly decreases.

# Completion in the presence of a B omission

We first eliminate the possibility that some law fills $d$ and omits only within $R$; the short preliminary case proof is below. Assume at least one $B$-omitting law and argue under failure of SPN. Any law not omitting $B$ must then omit exactly $p,d$: a $d$-active law without $B$ omissions is excluded by the preliminary case, and a $d$-omitting law without $B$ omissions either omits $p,d$ or just $d$. The latter is an immediate codimension-one case. The $p,d$ laws have positive $p$ residual by the two-omission rule.

Select a law $q$ of minimum $R$ mass in the nonempty compact family of $B$-omitting laws. By contraction its $B$ omissions are contained in all the others, and its residual at each such $b$ is least in that family. The retained edge $pb$ must have a witnessing law with zero residual at $b$. The $p,d$ laws cannot witness the edge, since they have positive $p$ residual. Thus $g_{q,b}=0$ for every omitted $b$. This law fills $R$ and $e$; the only possible positive residual left is at $d$.

If $d$ is active this is a true kernel law and finishes. If $d$ is absent, $q$ is a true shifted kernel on the $d$-deleted principal. The unshifted matrix there is bipartite off the diagonal, between $R$ and $B+e$. If it had a negative eigenvalue, its off-diagonal rectangular block would have a singular value greater than 2 with a pair of nonnegative singular vectors (take the top pair). Choose the corresponding negative direction nonnegative on $B+e$ and nonpositive on $R$. Adding a large multiple of $q$ makes it nonnegative everywhere, without changing its shifted quadratic energy, which is negative. This contradicts copositivity. The unshifted principal is therefore positive semidefinite. Centering any vector there by $q$ makes its shifted quadratic value equal to an unshifted tangent value; thus the shifted principal is positive semidefinite too. Apply the one-deletion rule.

# Preliminary cases

We give the complementary cases to make the theorem independent of any earlier checkpoint.

**Residual transport.** Suppose two laws $x,y$ have disjoint residual supports in $R$ and $B$, respectively, and each is active on the other's residual support. One can make both laws kernels by subtracting $(g_xg_y^{\mathsf T}+g_yg_x^{\mathsf T})/T$ where $T=x^{\mathsf T}Ky=y^{\mathsf T}Kx>0$. If $T=0$ both residuals are already zero. For an edited entry $ij$ with $i\in R$, $j\in B$, the $j$th residual of $y$ is at most $U_{ij}y_i$: the other three neighbors contribute at most $3a\lambda/2<\lambda$. Also $g_{x,i}y_i\le T$, so the edit is no larger than the genuine coefficient. The two normalized kernels and their nonzero difference center any vector into the strict slice. Indeed the difference is a tangent kernel of the edited matrix, so its $L$ value cannot be zero by strict slice positivity, valid throughout the box. Thus the edited matrix is positive semidefinite.

**Some law fills $d$ and omits only on $R$.** Under failure of SPN it omits at least two $R$ sites. There is at most one such law: a difference of two would have at most two strict signs of either kind in $R$, contrary to the strict law-difference rule. Call it $x$. If it is the only law, every positive residual would prevent it from witnessing any of the requisite retained links at its site. Thus the sole law is a true kernel. If there is a $d$-active $B$-omitting law, use residual transport. The same transport applies to a $d$-omitting $B$ law whose $d$ residual is zero. Otherwise all other laws omit $d$ with positive $d$ residual, since the non-$B$ alternatives omit $p,d$ with both residuals positive or already give SPN. Any positive residual of $x$ at a site of $C$ would then prevent every law from witnessing the retained link from that site to $d$. It follows that $x$ is a true kernel or has residual supported only at $p$. In the latter case it is a true kernel in the $p$-deleted principal. The unshifted $p$-deleted matrix has bipartite shores $C+e$ and $B+d$. The law $x$ fills the entire $B+d$ shore. A negative singular-vector direction can be oriented nonnegative on $C+e$ and then translated along $x$ to contradict copositivity, just as in the $d$-deleted argument. Hence the actual shifted principal is positive semidefinite, and the one-deletion rule concludes.

Finally, if there is no law omitting $B$ and no $d$-active law, every law omits $d$ and all $C,e$ stay active. Either some law omits only $d$ and closes by the one-deletion rule, or every law omits exactly $p,d$ with positive residual at $p$. In the latter case a retained link at $p$ (forced by an omitted $p$ row) has no witnessing law. This contradiction completes the proof.

# Sources

0. İ. B. Yorgancı, [*An ordinary Gram comparison for the eleven-site pentagon blow-up*](https://github.com/isobed18/dots-maths/blob/8875169116c6f9545305bd942dd2eeefa0579b25/papers/pentagon-sdp/2026-12-20-v21/full-e39.pdf), public preprint, 20 December 2026.

1. H. Zhou, *Asymptotic Spectral Geometry and the Complexity of Tensors*, arXiv:2611.38525v3, §5.1, Lemma 5.4 (only the matrix decomposition is used here).
2. N. Shaked--Monderer, *SPN graphs: When copositive = SPN*, Linear Algebra Appl. **509** (2016), 82--113, doi:10.1016/j.laa.2016.07.018, §§2--3; see also arXiv:1712.05115 for the unrelated correction to Theorem 6.4.
3. P. J. C. Dickinson and R. Hildebrand, *Considering copositivity locally*, J. Math. Anal. Appl. **437** (2016), 1184--1195, doi:10.1016/j.jmaa.2016.01.063, Corollary 25.
4. G. Brinkmann, J. Goedgebeur and J.-C. Schlage-Puchta, *Ramsey numbers (R(K_3,G)) for graphs of order 10*, arXiv:1208.0501; maximal triangle-free graph data, House of Graphs.
