---
title: "An ordinary Gram comparison for the eleven-site pentagon blow-up"
author: "İshak Bedir Yorgancı"
date: "20 December 2026"
papersize: a4
geometry: margin=22mm
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
fontsize: 10pt
colorlinks: false
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

# Statement

Let the sites be partitioned as $p,B,C,d,e$, with sizes $1,5,3,1,1$. The link edges are the consecutive complete bipartite rectangles of this five-cycle. All sites have unit radius and the link angles vary independently in $[\pi/2,\pi]$. Equivalently, the cone distance table has $D_{ii}=0$, $D_{ij}=2-U_{ij}$ off the diagonal, with $U$ symmetric, zero on the diagonal and on nonlinks, and $0\le U_{ij}\le a=2-\sqrt2$ on links. Let $\lambda=2-\max_{x\in\Delta}x^{\mathsf T}Dx$, where $\Delta$ is the probability simplex.

**Theorem.** For every such table, $K=2I+U-\lambda J$ is a sum of a positive semidefinite matrix and an entrywise nonnegative matrix. In particular, one ordinary Gram comparison dominates $D$ at its original capacity: there is a zero-diagonal $\widehat D\ge D$ such that $(2-\lambda)J-\widehat D\succeq0$. No path constraints are asserted.

Indeed, the diagonal of a nonnegative summand can be transferred to the positive semidefinite summand $S$; then take $\widehat D=(2-\lambda)J-S$. The theorem is a single eleven-site parent-box result, not a universal result for eleven sites. It adds the parent with class sizes $(1,5,3,1,1)$ to the existing full-box cover.

# Exact cut and trim facts

Write $R=\{p\}\cup C$. For each sign cut, form a raw quadratic matrix with diagonal $2$ and a link entry $293/500$ exactly when the cut separates its endpoints. On that orthant the raw matrix lower-bounds $2I+U$ as a quadratic form: opposite-sign products take the greatest allowed coefficient, same-sign products the least. On the zero-sum tangent, the following exact census applies, up to complementing the cut:

- All $1024$ cut forms are positive definite on the slice $\sum_B z_i=0$ of the tangent.
- For the full tangent, $180$ cut forms are not positive definite. If each is oriented with a majority of the five $B$ signs positive, at most one of the four $R$ signs is positive.

The standalone standard-library checker in the reproducibility package tests the cut forms by integer elimination after a factor of 500. In the second line the counts by $(\# B^+,\# R^+)$ are $(3,0):40$, $(3,1):20$, $(4,0):20$, $(4,1):80$, $(5,0):4$, $(5,1):16$. The overcap is valid since $(2-293/500)^2<2$ and $2-293/500>0$.

Consequently, every nonzero tangent vector with nonpositive quadratic value can be oriented to have at least three **strictly** positive $B$ coordinates and at least three **strictly** negative $R$ coordinates. Zero coordinates may be assigned either sign. If neither direction had three strict positive $B$ entries, the $B$ ties could be resolved to obtain both possible majorities while the $R$ signs stay fixed, which is impossible. With the $B$ orientation fixed, assign all $R$ ties positive to get the strict negative claim.

We may reduce entries of $U$ on genuine links, keeping $K$ copositive, until their sum is minimal. The feasible box is compact. The numerical shift $\lambda$ remains fixed, and any positive semidefinite-plus-nonnegative decomposition after trimming gives one before trimming. We keep the trimmed notation. A *law* $x$ means a vector in $\Delta$ such that $x^{\mathsf T}Kx=0$, with residual $g_x=Kx\ge0$. Every active coordinate (one with $x_i>0$) has zero residual; on an active row $x_i\le\lambda/2$. Here $\lambda>0$ by the diagonal bound on the original simplex. Each omitted row must have at least four retained neighbors with positive mass; on a degree-four omitted row, each of its four coefficients is at least $2-3a>1/5$. Thus $e$ is always active, an omitted $B$ forces all $R$ active, and omitted $d$ forces all three $C$ labels active and all $d$-links positive.

Every retained link $ij$ has a law with $g_{x,i}=g_{x,j}=0$ and at least one endpoint active. This is the single-edge feasible-direction criterion of Dickinson--Hildebrand, Corollary 25, applied to the minimum trim. If there are no retained edges the shifted diagonal matrix is positive semidefinite by copositivity; otherwise this criterion also yields existence of a law. We use Shaked--Monderer, Lemmas 2.10--2.11 and 3.1--3.2: the active principal of a zero is positive semidefinite, a positive semidefinite codimension-one principal suffices, and a law omitting two sites with at most one positive residual suffices. A true kernel law allows centering into the zero-sum tangent. There, the strict slice above implies at most one negative eigenvalue, so the entire copositive matrix is SPN by Zhou's Lemma 5.4.

# Two-law contraction

For distinct laws orient $z=y-x$ by the strict $B$ majority. It is eligible for the cut rule because $z^{\mathsf T}Kz=-2x^{\mathsf T}Ky\le0$. Let $X$ be the positive $R$ displacement (zero if none), $Y$ the sum of the magnitudes of negative $R$ displacements, and $Q=\sum_{b\in B}(-z_b)_+$. In this orientation $Y>0$, and there are at most two decreasing $B$ coordinates. At any coordinate with $z_i>0$, the upper law is active, so $(Kz)_i\le0$; at one with $z_i<0$, the lower law is active, so $(Kz)_i\ge0$. Because $z$ is tangent these are directional rows for $2I+U$. In particular each decreasing $B$ contributes at most $aX/2$, giving $Q\le aX$.

If $X>0$, the sole increasing $R$ coordinate has just one non-$B$ neighbor, $e$ if it is $p$, and $d$ if it is in $C$. Let $D_-$ be that neighbor's negative part and $E_+$ the other of $d,e$'s positive part. The increasing row and the two degree-link equations or directional rows give
\[
2X\le a(Q+D_-),\qquad
2D_-\le a(X+E_+),\qquad
2E_+\le a(Y+D_-).
\]
For example, with $p$ increasing, use the exact $e$ row for $D_-$ and the increasing $d$ row for $E_+$. With $c\in C$ increasing, use the decreasing $d$ row for $D_-$ (other $C$ changes can only help), and the exact $e$ row for $E_+$. When the relevant part is zero its bound is automatic. With $a\le3/5$ these yield $D_-\le(30X+9Y)/91$ and
\[
X\le (135/3281)Y .
\]
The latter holds also for $X=0$. Thus the orientation is intrinsically that of decreasing $R$ mass, and every $B$ row ever omitted has $U_{bR}z_R\le(3/5)X-Y/5<0$.

There can be no newly omitted $B$ site in the upper law: its displacement would be negative but its directional row strictly negative as well, contradicting the active lower law. The $B$ omissions therefore decrease by inclusion along this order. At a common omitted $B$ site the residual strictly decreases. This argument uses directional equations and works if a law changes whether $d$ is active.

# Completion in the presence of a B omission

We first eliminate the possibility that some law fills $d$ and omits only within $R$; the short preliminary case proof is below. Assume at least one $B$-omitting law and argue under failure of SPN. Any law not omitting $B$ must then omit exactly $p,d$: a $d$-active law without $B$ omissions is excluded by the preliminary case, and a $d$-omitting law without $B$ omissions either omits $p,d$ or just $d$. The latter is an immediate codimension-one case. The $p,d$ laws have positive $p$ residual by the two-omission rule.

Select a law $q$ of minimum $R$ mass in the nonempty compact family of $B$-omitting laws. By contraction its $B$ omissions are contained in all the others, and its residual at each such $b$ is least in that family. The retained edge $pb$ must have a witnessing law with zero residual at $b$. The $p,d$ laws cannot witness the edge, since they have positive $p$ residual. Thus $g_{q,b}=0$ for every omitted $b$. This law fills $R$ and $e$; the only possible positive residual left is at $d$.

If $d$ is active this is a true kernel law and finishes. If $d$ is absent, $q$ is a true shifted kernel on the $d$-deleted principal. The unshifted matrix there is bipartite off the diagonal, between $R$ and $B+e$. If it had a negative eigenvalue, its off-diagonal rectangular block would have a singular value greater than 2 with a pair of nonnegative singular vectors (take the top pair). Choose the corresponding negative direction nonnegative on $B+e$ and nonpositive on $R$. Adding a large multiple of $q$ makes it nonnegative everywhere, without changing its shifted quadratic energy, which is negative. This contradicts copositivity. The unshifted principal is therefore positive semidefinite. Centering any vector there by $q$ makes its shifted quadratic value equal to an unshifted tangent value; thus the shifted principal is positive semidefinite too. Apply the one-deletion rule.

# Preliminary cases

We give the complementary cases to make the theorem independent of any earlier checkpoint.

**Residual transport.** Suppose two laws $x,y$ have disjoint residual supports in $R$ and $B$, respectively, and each is active on the other's residual support. One can make both laws kernels by subtracting $(g_xg_y^{\mathsf T}+g_yg_x^{\mathsf T})/T$ where $T=x^{\mathsf T}Ky=y^{\mathsf T}Kx>0$. If $T=0$ both residuals are already zero. For an edited entry $ij$ with $i\in R$, $j\in B$, the $j$th residual of $y$ is at most $U_{ij}y_i$: the other three neighbors contribute at most $3a\lambda/2<\lambda$. Also $g_{x,i}y_i\le T$, so the edit is no larger than the genuine coefficient. The two normalized kernels and their nonzero difference center any vector into the strict slice. Indeed the difference is a tangent kernel of the edited matrix, so its $B$ sum cannot be zero by strict slice positivity, valid throughout the box. Thus the edited matrix is positive semidefinite.

**Some law fills $d$ and omits only on $R$.** Under failure of SPN it omits at least two $R$ sites. There is at most one such law: a difference of two would have at most two strict signs of either kind in $R$, contrary to the cut rule. Call it $x$. If it is the only law, every positive residual would prevent it from witnessing any of the requisite retained links at its site. Thus the sole law is a true kernel. If there is a $d$-active $B$-omitting law, use residual transport. The same transport applies to a $d$-omitting $B$ law whose $d$ residual is zero. Otherwise all other laws omit $d$ with positive $d$ residual, since the non-$B$ alternatives omit $p,d$ with both residuals positive or already give SPN. Any positive residual of $x$ at a site of $C$ would then prevent every law from witnessing the retained link from that site to $d$. It follows that $x$ is a true kernel or has residual supported only at $p$. In the latter case it is a true kernel in the $p$-deleted principal. A hypothetical negative direction there can be centered by $x$ into the tangent, and oriented to be strictly positive at all $C$: assign the $p=0$ tie the same cut sign as the $B$ majority before reversing. The cut rule then forces all $C$ strictly opposite that sign. The omitted sites of $x$ in this principal lie in $C$, so translate by $x$ to contradict copositivity. The principal is positive semidefinite.

Finally, if there is no law omitting $B$ and no $d$-active law, every law omits $d$ and all $C,e$ stay active. Either some law omits only $d$ and closes by the one-deletion rule, or every law omits exactly $p,d$ with positive residual at $p$. In the latter case a retained link at $p$ (forced by an omitted $p$ row) has no witnessing law. This contradiction completes the proof.

# Sources

1. H. Zhou, *Asymptotic Spectral Geometry and the Complexity of Tensors*, arXiv:2611.38525v3, §5.1, Lemma 5.4 (only the matrix decomposition is used here).
2. N. Shaked--Monderer, *SPN graphs: When copositive = SPN*, Linear Algebra Appl. **509** (2016), 82--113, doi:10.1016/j.laa.2016.07.018, §§2--3; see also arXiv:1712.05115 for the unrelated correction to Theorem 6.4.
3. P. J. C. Dickinson and R. Hildebrand, *Considering copositivity locally*, J. Math. Anal. Appl. **437** (2016), 1184--1195, doi:10.1016/j.jmaa.2016.01.063, Corollary 25.
4. G. Brinkmann, J. Goedgebeur and J.-C. Schlage-Puchta, *Ramsey numbers (R(K_3,G)) for graphs of order 10*, arXiv:1208.0501; maximal triangle-free graph data, House of Graphs.
