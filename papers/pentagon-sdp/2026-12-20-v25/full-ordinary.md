---
title: "Ordinary Gram comparison on the full seventeen-site pentagon box"
author: "İshak Bedir Yorgancı"
date: "20 December 2026"
papersize: a4
geometry: margin=18mm
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
fontsize: 10pt
colorlinks: false
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

# Statement

In the unit-radius short-link pentagon with consecutive class sizes $(1,11,3,1,1)$, independently vary every link-angle in $[\pi/2,\pi]$. Write its cone-distance table as $D_{ii}=0$, $D_{ij}=2-U_{ij}$ off-diagonal, where $U$ has diagonal zero, nonlink entries zero, and link entries in $[0,a]$, $a=2-\sqrt2$. Put $M=2I+U$. Let $\Delta$ denote the probability simplex, $J$ the all-ones matrix, and $\lambda=\min_{x\in\Delta}x^{\mathsf T}Mx$. Write $K=M-\lambda J$.

**Theorem.** For every physical table in this box, $K$ is positive semidefinite plus entrywise nonnegative (SPN). Equivalently, a zero-diagonal table $\widehat D\ge D$ satisfies $(2-\lambda)J-\widehat D\succeq0$ at the original capacity $2-\lambda$. No path-strengthened statement is made.

For the conclusion take the positive semidefinite summand $S$ after transferring the nonnegative summand's diagonal to it and set $\widehat D=(2-\lambda)J-S$. Its simplex maximum equals $2-\lambda$: the Gram inequality gives the upper bound and domination of $D$ gives the lower bound. This proof uses the full-box strict second tangent eigenvalue bound of [the preceding sign-wall preprint](https://github.com/isobed18/dots-maths/blob/06fe4d339778a55b6d2a84ffb361e48a0391c92d/papers/pentagon-sdp/2026-12-20-v24/tangent-inertia.pdf), not a single fixed hyperplane valid uniformly across the physical box, which is impossible at this order. It upgrades the [earlier bound of $0.5655$](https://github.com/isobed18/dots-maths/blob/cd188936a34c773c84fdd7b7466596bbbde97fc3/papers/pentagon-sdp/2026-12-20-v23/fixed-slice.pdf) to the entire physical interval $[0,2-\sqrt2]$.

# Trim and directional preliminaries

Let $p,B,C,d,e$ denote the cyclic classes; write $R=\{p\}\cup C$. Use $A=293/500>a$ as an exact outward cap when bounding cut forms.

We may reduce entries of $U$ on genuine links, keeping $K$ copositive, until their sum is minimal. The feasible box is compact. The numerical shift $\lambda$ remains fixed. The original minimizing law stays a zero: decreasing entries cannot increase its energy, and copositivity keeps the result nonnegative. Any SPN decomposition after trimming thus gives one before trimming. We keep the trimmed notation. A *law* $x$ means a vector in $\Delta$ such that $x^{\mathsf T}Kx=0$, with residual $g_x=Kx\ge0$. Every active coordinate (one with $x_i>0$) has zero residual; on an active row $x_i\le\lambda/2$. Here $\lambda>0$ by the diagonal bound on the original simplex. Each omitted row must have at least four retained neighbors with positive mass; on a degree-four omitted row, each of its four coefficients is at least $2-3a>1/5$. Thus $e$ is always active, an omitted $B$ forces all $R$ active, and omitted $d$ forces all three $C$ labels active and all $d$-links positive.

Every retained link $ij$ has a law with $g_{x,i}=g_{x,j}=0$ and at least one endpoint active. This is the single-edge feasible-direction criterion of Dickinson--Hildebrand, Corollary 25, applied to the minimum trim. If there are no retained edges the shifted diagonal matrix is positive semidefinite by copositivity; otherwise this criterion also yields existence of a law. We use Shaked--Monderer, Lemmas 2.10--2.11 and 3.1--3.2: the active principal of a zero is positive semidefinite, a positive semidefinite codimension-one principal suffices, and a law omitting two sites with at most one positive residual suffices. A true kernel law allows centering into the zero-sum tangent. The full physical tangent has at most one negative eigenvalue by the sign-wall result, so the entire copositive matrix is SPN by Zhou's Lemma 5.4.

For two distinct laws, $z=y-x$ is tangent and $z^{\mathsf T}Kz=-2x^{\mathsf T}Ky\le0$. Every assignment of signs to its zero coordinates is therefore adverse. A positive coordinate of $z$ is active in the upper law $y$, so $(Kz)_i\le0$ there; at a negative coordinate it is active in the lower law and $(Kz)_i\ge0$. Thus for either strict sign,
\[
2|z_i|\le a\!\sum_{j\text{ a link neighbor with opposite sign}} |z_j|.
\]
We also use this bound on a weak sign assignment (it is automatic at $z_i=0$). Let $X,Y$ be the positive and negative mass on $R$, $P,Q$ the respective masses on $B$, and $H_+,H_-$ the respective combined masses at $d,e$. Then:
\[
H_-\le (30X+9Y)/91\le X/3+Y/10.
\]
When $d,e$ are both nonpositive, their decreasing-row estimates give $H_-\le 3X/10$. If just one is negative, write $H$ for its magnitude and $G$ for the other site's positive part. The two directional bounds give $H\le(3/10)(X+G)$ and $G\le(3/10)(Y+H)$. These prove the displayed estimate, including possible zero parts. Every negative $B$ site contributes at most $aX/2$ to $Q$.


The full-outward exact cut census also gives two sign facts by considering every cut form whose full tangent is not positive definite. For any nonbalanced cut oriented with at most one positive $R$ sign, there are at least three positive $B$ signs. For a balanced cut orient first with at most four negative $B$ signs if possible. Otherwise, fixing $p$ negative gives precisely four profiles $(\#B^+,\#C^+,d^+,e^+)=(5,2,0,0),(5,2,0,1),(6,2,0,0),(6,2,0,1)$, where the final two entries are sign bits. Every secant with nonpositive tangent energy gives an adverse sign cut, even when zero coordinates have been assigned signs.

If a balanced assignment permits at most four negative $B$ signs, then $Q\le2aX$. The two incoming and two departing $R$ row sums give $X\le a(Q+H_-)$ and $(1-a)Y\le a(Q+H_--X)$ by zero sum. With $a\le3/5$ and $H_-\le X/3+Y/10$, this implies $X\le3Y/4$ and $(2/5)Y\le(3/10)Y$, forcing $z=0$. Thus only the four exceptional balanced profiles require separate work.

# When a law omits at least one B site

This condition concerns the existence of even one law, not necessarily either law in the secant under test. Divide that law by $\lambda$ to get a vector $u$. Its active raw rows satisfy $(Mu)_i=1$, every active $u_i\le1/2$, and every omitted raw row is at least $1$. Let $R_0=\sum_R u_i$ and $B_0=\sum_B u_i$. If a B site is omitted, $R_0\ge1/A$ and all of $R$ is active. For the trial simplex law supported on $B+d+e$, the raw principal is $2I_B$ plus the $d,e$ block with diagonal $2$ and offdiagonal $U_{de}$; its positive inverse-one vector has total at least $s_0=11/2+2/(2+A)$. The corresponding trial energy is at most $1/s_0$, so $\sum u_i=1/\lambda\ge s_0$. As $u_d+u_e\le1$, we have $B_0\ge s_0-R_0-1$.

In a balanced sign assignment each $b\in B$ has two potential crossing neighbors in $R$. Summing the active $R$ stationarity rows bounds the weighted sum of actual crossing $R$--$B$ links by $4-2R_0$. Consequently
\[
\sum_{(i,b)\,\mathrm{cross}}(A-U_{ib})u_b\ge2AB_0-4+2R_0.
\]
Because $u_b\le1/2$ even on omitted labels, the unweighted crossing sum is bounded by
\[
22A-4A(s_0-1)+8-4(1-A)/A
=270177257/47356125 <5706/1000.
\]
Drop noncrossing entries and raise crossing low entries to $A$; this can only decrease energy on the signed orthant. Raise crossing B entries up to total $5706/1000$ (there is enough headroom, since $22A$ is larger). The lower-bound cut forms in this slice are convex combinations of vertices with nine crossing coefficients $586/1000$, one $432/1000$, and all others zero. For each exceptional profile and location of the fractional edge relative to the sign banks, the exact checker enumerates the multiset of rows in each B bank, using only permutations within that bank. All 11,136 representatives are positive definite on the full tangent. Thus all the exceptional balanced assignments are impossible in this branch, including at ties.

The exact checks use a four-coordinate Schur form. Order $R$ first and write the other raw diagonal block as $H_0=2I_B\oplus\left(\begin{smallmatrix}2&U_{de}\\U_{de}&2\end{smallmatrix}\right)$, with cross block $V$ from $R$ to the other sites. The tangent condition on the remaining vector $s$ for a given $R$ vector $r$ is $\mathbf1^{\mathsf T}s=-\mathbf1^{\mathsf T}r$. Completing the positive square in $s$ gives
\[
2I_4-VH_0^{-1}V^{\mathsf T}+
\frac{(\mathbf1-VH_0^{-1}\mathbf1)(\mathbf1-VH_0^{-1}\mathbf1)^{\mathsf T}}
{\mathbf1^{\mathsf T}H_0^{-1}\mathbf1}.
\]
The eliminated directions are positive. Multiplying by positive denominators yields the exact integer tests in the replay.

**Strict order in this branch.** If neither sign occurs strictly at least three times on $R$, the $R$ ties can be completed to a balanced assignment. Orient every nonzero secant with at least three strictly negative $R$ coordinates. Assign $B$ ties negative, so the cut census gives at least three strictly positive $B$ coordinates. Hence $Q\le4aX$, and the only increasing $R$ row gives $2X\le a(Q+H_-)$. Using $H_-\le (30X+9Y)/91$ and $a\le3/5$ gives $X/Y\le135/824$ with $Y>0$. Thus $R$ mass strictly decreases in this orientation. At any $b$ ever omitted, $U_{bR}z_R\le(3/5)X-Y/5<0$. A newly omitted $B$ coordinate would have negative displacement and therefore strictly negative directional row, contrary to its required nonnegative row. At any common omitted $B$ coordinate the residual likewise strictly decreases.

# Uniqueness of the d-active R-only law

Under failure of SPN, a $d$-active law not omitting any $B$ site omits at least two $R$ sites; this follows from the one-omission rule since $e$ is always active. If a $B$-omitting law exists, the strict orientation result already forbids two $d$-active R-only laws, whose difference can have at most two strict signs of each kind on $R$. Suppose now there is no $B$-omitting law. A pair of such laws has such a balanced assignment. The minority-at-most-four cases were excluded above, so fix $p$ negative and consider the exceptional cases.

At $\#B^+=5$, use $X,Y$ as the positive/negative $R$ masses, $P=-z_p$, $D_0=-z_d$, $U_+=\sum_B(z_b)_+$, $Q=\sum_B(-z_b)_+$, and $q=5A/2$. Then $U_+\le qY$. If the $e$ sign is negative, its row is exact since both laws fill $e$, and both its neighbors are nonpositive, forcing $z_e=0$. The two departing $R$ rows give $Y\le A U_+\le AqY$, so $Y=U_+=0$. Then the tangent gives $Q+D_0=X$ while the two incoming $C$ rows give $X\le A(Q+D_0)$, so all coordinates vanish. If the $e$ sign is positive, put $E=z_e$. The outgoing rows and $U_+\le qY$ give $E\ge (2/A-2q)Y$. The $p,d,e$ rows give
\[
P\le A(U_++E)/2,\quad D_0\le A(X+E)/2,\quad E\le A(P+D_0)/2.
\]
Thus $E\le g(qY+X)$ for $g=A^2/(4-2A^2)$. From $Q+D_0\ge X/A$ and $U_++E=Y+Q+D_0-X$ get $(1/A-1)X\le(q-1)Y+E$. Exact rational arithmetic gives $(2/A-2q)/g-q>3$ and $(q-1+gq)/(1/A-1-g)<11/10$ with positive denominator. These bounds force $X=Y=0$, and then all the coordinates vanish by the same directional and tangent inequalities.

For the two cases $\#B^+=6$, each of the four possible $R$ deletions in the cut form is positive definite on its remaining tangent, by the exact checker. Hence no $R$ coordinate of a nonzero law difference can vanish. Both laws have at most two active $R$ coordinates, so the two positive and two negative $R$ coordinates are their complementary active supports. Both laws fill the other block $S=B+d+e$. For either normalized law $x$, stationarity on $S$ gives
\[
1=\lambda\,\mathbf1^{\mathsf T}H_0^{-1}\mathbf1+
(\mathbf1-VH_0^{-1}\mathbf1)^{\mathsf T}x_R .
\]
The $S$-only trial gives $\lambda\,\mathbf1^{\mathsf T}H_0^{-1}\mathbf1\le1$. In each of the two active $R$ supports, at least one coordinate thus has $(\mathbf1-VH_0^{-1}\mathbf1)_i\ge0$, which gives $\sum_{b\in B}U_{ib}\le2$ (the low coordinates of $H_0^{-1}\mathbf1$ are nonnegative). Mark one such row per sign. Their crossing $B$ columns are in opposite banks, so the row-sum constraints act independently. When minimizing cut energy with these upper bounds, each marked crossing row can be raised to total $2$; its extreme points consist of three entries $586/1000$, one $242/1000$, and other entries zero. In each bank all permutations of the marked entries are equivalent because the other crossing row there is at full cap. The four required paired-row representatives (two $e$ signs and two negative $R$ row types) are positive definite on the tangent. The checker also tests the four corresponding five-positive-$B$ cases. This excludes the remaining secants and gives the required uniqueness.

# Completion in the presence of a B omission

The preliminary cases below handle any law that fills $d$ and omits only within $R$; here assume there is none. Assume at least one $B$-omitting law and argue under failure of SPN. Any law not omitting $B$ must then omit exactly $p,d$: a $d$-active law without $B$ omissions is excluded by the preliminary case, and a $d$-omitting law without $B$ omissions either omits $p,d$ or just $d$. The latter is an immediate codimension-one case. The $p,d$ laws have positive $p$ residual by the two-omission rule.

Select a law $q$ of minimum $R$ mass in the nonempty compact family of $B$-omitting laws. By contraction its $B$ omissions are contained in all the others, and its residual at each such $b$ is least in that family. The retained edge $pb$ must have a witnessing law with zero residual at $b$. The $p,d$ laws cannot witness the edge, since they have positive $p$ residual. Thus $g_{q,b}=0$ for every omitted $b$. This law fills $R$ and $e$; the only possible positive residual left is at $d$.

If $d$ is active this is a true kernel law and finishes. If $d$ is absent, $q$ is a true shifted kernel on the $d$-deleted principal. The unshifted matrix there is bipartite off the diagonal, between $R$ and $B+e$. If it had a negative eigenvalue, its off-diagonal rectangular block would have a singular value greater than 2 with a pair of nonnegative singular vectors (take the top pair). Choose the corresponding negative direction nonnegative on $B+e$ and nonpositive on $R$. Adding a large multiple of $q$ makes it nonnegative everywhere, without changing its shifted quadratic energy, which is negative. This contradicts copositivity. The unshifted principal is therefore positive semidefinite. Centering any vector there by $q$ makes its shifted quadratic value equal to an unshifted tangent value; thus the shifted principal is positive semidefinite too. Apply the one-deletion rule.


\newpage

# Preliminary cases

We give the complementary cases to make the theorem independent of any earlier checkpoint.

**Residual transport.** Suppose two laws $x,y$ have disjoint residual supports in $R$ and $B$, respectively, and each is active on the other's residual support. One can make both laws kernels by subtracting $(g_xg_y^{\mathsf T}+g_yg_x^{\mathsf T})/T$ where $T=x^{\mathsf T}Ky=y^{\mathsf T}Kx>0$. If $T=0$ both residuals are already zero. For an edited entry $ij$ with $i\in R$, $j\in B$, the $j$th residual of $y$ is at most $U_{ij}y_i$: the other three neighbors contribute at most $3a\lambda/2<\lambda$. Also $g_{x,i}y_i\le T$, so the edit is no larger than the genuine coefficient. The repair is genuine, so the strict second tangent eigenvalue bound applies to the edited matrix. The nonzero difference of its normalized kernels is a tangent kernel. A negative tangent direction would force the second eigenvalue to be at most zero, a contradiction. Thus the edited form is nonnegative on the tangent, and centering by either normalized kernel proves it is positive semidefinite.

**Some law fills $d$ and omits only on $R$.** Under failure of SPN it omits at least two $R$ sites. The R-only uniqueness result above shows that there is at most one such law. Call it $x$. If it is the only law, every positive residual would prevent it from witnessing any of the requisite retained links at its site. Thus the sole law is a true kernel. If there is a $d$-active $B$-omitting law, use residual transport. The same transport applies to a $d$-omitting $B$ law whose $d$ residual is zero. Otherwise all other laws omit $d$ with positive $d$ residual, since the non-$B$ alternatives omit $p,d$ with both residuals positive or already give SPN. Any positive residual of $x$ at a site of $C$ would then prevent every law from witnessing the retained link from that site to $d$. It follows that $x$ is a true kernel or has residual supported only at $p$. In the latter case it is a true kernel in the $p$-deleted principal. The unshifted $p$-deleted matrix has bipartite shores $C+e$ and $B+d$. The law $x$ fills the entire $B+d$ shore. A negative singular-vector direction can be oriented nonnegative on $C+e$ and then translated along $x$ to contradict copositivity, just as in the $d$-deleted argument. Hence the actual shifted principal is positive semidefinite, and the one-deletion rule concludes.

Finally, if there is no law omitting $B$ and no $d$-active law, every law omits $d$ and all $C,e$ stay active. Either some law omits only $d$ and closes by the one-deletion rule, or every law omits exactly $p,d$ with positive residual at $p$. In the latter case a retained link at $p$ (forced by an omitted $p$ row) has no witnessing law. This contradiction completes the proof.


# Exact replay and sources

The two accompanying Python scripts use only standard-library exact arithmetic. They check the adverse sign census and the rational balanced-law inequalities, crossing-budget vertices, deletions, and marked-row vertices.

H. Zhou, [arXiv:2611.38525v3, §5.1](https://arxiv.org/html/2611.38525v3#S5.SS1), Lemma 5.4 (only the matrix decomposition); N. Shaked--Monderer, [*SPN graphs: When copositive = SPN*](https://arxiv.org/abs/1604.02172), §§2–3; P. J. C. Dickinson and R. Hildebrand, [*Considering copositivity locally*](https://optimization-online.org/wp-content/uploads/2014/04/4315.pdf), Corollary 25.
