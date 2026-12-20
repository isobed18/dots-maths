---
title: "A fixed-hyperplane boundary for pentagon Gram comparisons"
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

Partition the unit-radius sites on the short-link pentagon into consecutive classes $p,B,C,d,e$ of respective sizes $1,m,3,1,1$. For link angles in $[\pi/2,\pi]$, the cone distance is $D_{ii}=0$ and $D_{ij}=2-U_{ij}$ for distinct sites, where the symmetric decrement $U$ vanishes on the diagonal and nonlinks and has independently varying link entries in $[0,2-\sqrt2]$. Put $M=2I+U$, $\lambda=\min_{x\in\Delta}x^{\mathsf T}Mx$ on the probability simplex and $K=M-\lambda J$; $2-\lambda$ is the original capacity.

**Theorem.** At $m=11$, ordinary Gram comparison holds at original capacity for every $U$ with link entries in $[0,1131/2000]$: $K$ is positive semidefinite plus entrywise nonnegative (SPN). Over the *full physical* box, a fixed codimension-one subspace of the zero-sum tangent on which every $M$ is positive definite exists for $1\le m\le10$. For $m\ge11$, no fixed tangent hyperplane is even positive semidefinite for all physical tables.

For the comparison conclusion, transfer the nonnegative summand's diagonal to the positive semidefinite summand $S$ and take $\widehat D=(2-\lambda)J-S$. Then $\widehat D\ge D$ with zero diagonal, as required. The second conclusion is a limitation of a uniform proof device. It neither shows an ordinary comparison failure nor rules out an input-dependent hyperplane. No path-strengthened statement is made.

# Fixed-hyperplane boundary

Let $D_0$ have columns $e_i-e_{\mathrm{last}}$ and write $T=D_0^{\mathsf T}MD_0$. For $m\le10$, restrict the full-box strict slice at $m=10$ from [the preceding comparison preprint](https://github.com/isobed18/dots-maths/blob/2c1c214c6cc5287ad5107e49d03859eb5d0f1c08/papers/pentagon-sdp/2026-12-20-v22/full-pentagon.pdf) by adding zero $B$ coordinates. The restriction is a hyperplane, since $\sum_B z_i+z_p/2+3z_d/4$ is not the zero functional on the embedded tangent.

At $m=11$ use two physical tables: put $\eta=29289/50000<2-\sqrt2$ on crossing links and zero elsewhere. Represent their positive signs by $(p,\#C^+,d,e,\#B^+)$ equal to $(0,0,1,1,9)$ and $(0,2,0,1,6)$. Each $T$ is nonsingular with exactly one negative eigenvalue. If $T$ were nonnegative on $\ker k$ for a nonzero covector $k$, then $k^{\mathsf T}T^{-1}k\le0$: a positive value would give the $T$-orthogonal direct sum of $\ker k$ and the positive line spanned by $T^{-1}k$, contradicting negative inertia.

Average each inverse form over independent permutations of $B$ and $C$, and mix the two averages with weights $17/20$ and $3/20$. The result is positive definite, contradicting the required nonpositive values on the same nonzero covector for all permuted tables. For the exact verification, split covectors modulo constants into the invariant block with representatives $e_p,1_C,e_d,e_e$ and the independent zero-sum contrasts of $C$ and of $B$. Mixed pairings vanish by permutation symmetry; each contrast form is a scalar multiple of its Euclidean quadratic form, by constancy of its diagonal and off-diagonal in permutation coordinates. The four invariant elimination pivots exceed $1/8$. The average energies of coordinate differences exceed $2/5$ on $C$ and $4/5$ on $B$. All tests use rational arithmetic; the replay's decimals are diagnostics only. The same bounds hold if all genuine noncrossing links in both tables are raised to $10^{-6}$, so the obstruction holds with every genuine link strictly inside the physical box.

Embed these two families at larger $m$ by adding zero tangent coordinates and extending the physical tables with any allowed entries. If the proposed normal restricts nontrivially, its restriction gives a forbidden $m=11$ hyperplane; if it restricts to zero, the entire smaller tangent lies in the slice and contains a negative direction. This proves the full-box boundary.

# Cut certificate at the smaller cap

Write $R=\{p\}\cup C$ and $c=1131/2000$. For a weak sign assignment take the cut form with $2$ on the diagonal, $c$ on crossing links and zero elsewhere. Its value at a vector of those signs is a lower bound on that vector's true energy: the crossing products are nonpositive; the others are nonnegative. Its full tangent is called *adverse* when not strictly positive. The separate exact cut checker uses integer elimination with $p$ fixed negative, up to permutations of $B$ and of $C$. The 192 representatives include 130 adverse, of which 36 are balanced on the four $R$ sites (65,536, 44,825, and 10,815 respectively before permuting classes). Every form is strictly positive on the fixed tangent slice
\[
L(z)=100\sum_{b\in B}z_b+73z_p+40z_d+18z_e=0.
\]
The certified cap is sufficient; no optimality of the cap is claimed.

For nonbalanced adverse cuts oriented with at most one positive $R$ sign, at least three $B$ signs are positive. For balanced adverse cuts orient with at most four negative $B$ signs, except for two orbits (up to reversal) with five negative $B$ signs. In order $(p,\#B^+,\#C^+,d,e)$, their orientations with six positive $B$ signs are $(1,6,1,1,0)$ and $(0,6,2,0,1)$.

# Copositive trim and law differences

Use the physical upper bound $a=2-\sqrt2<3/5$ for the coarse estimates and $A=283/500>c$ for the two exceptional cases.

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

If a balanced assignment on $R$ has at most four negative $B$ signs, $Q\le2aX$. Summing the increasing and decreasing $R$ rows gives $X\le a(Q+H_-)$ and $(1-a)Y\le a(Q+H_--X)$ by zero sum. With $a\le3/5$ and $H_-\le X/3+Y/10$, these imply $X\le3Y/4$ and $(2/5)Y\le(3/10)Y$. Thus $X=Y=0$, which gives $Q=H_-=0$ and then $z=0$.

In both exceptional orbits $Q\le qX$ with $q=5A/2$. Put $h=A/2$, $\alpha=h/(1-h^2)$, $\beta=h^2/(1-h^2)$.

* In $(1,6,1,1,0)$ let $E=-z_e$, $F=z_d$. The low-site rows give $E\le h(X+F)$ and $F\le h(Y+E)$, so $E\le\alpha X+\beta Y$. The two positive $R$ rows give $2X\le A(2Q+E)$. The two negative $C$ rows give $Y\le A(P+F)=A(Y+Q+E-X)$. Thus $X\le rY$ for $r=A\beta/(2-5A^2-A\alpha)$, with positive denominator. Exact arithmetic gives $A[(q+\alpha-1)r+\beta]<1-A$ (the coefficient $q+\alpha-1$ is positive), contradicting the outgoing bound for $Y>0$.
* In $(0,6,2,0,1)$ let $G=-z_p$, $F=-z_d$, $E=z_e$. The incoming $C$ rows give $F\ge (1/A-q)X$. The low rows give $F\le h(X+E)$ and $E\le h(G+F)$, so $F\le\alpha X+\beta G$. The $p$ row and zero sum give $G\le h(P+E)=h(Y+Q+F-X)\le h[Y+(q-1)X+F]$. Combining gives $Y\ge(6574394026/6414247921) X$. The two negative $R$ rows give $Y\le A(P+E/2)$, so $(1-A)Y\le A(Q+F-X-E/2)\le A(3A-1)X$ from the bound on $F$. The resulting upper ratio is $98767/108500$; the lower ratio is above one and the upper below one.

Hence the exceptional cases force $X=Y=0$. In the first $Q=E=0$, then tangent balance forces all remaining positive masses zero. In the second $Q=0$ and $0\le F\le\beta G$ with $G=0$ ($G$ is part of $Y$), so tangent balance again forces the zero vector. All arguments use weak sign assignments, including ties.

**Strict order.** If neither sign occurred strictly at least three times in $R$, its ties would allow a balanced assignment. Orient a nonzero law difference with at least three strict negative $R$ entries. Treat $B$ ties as negative; the adverse census then guarantees at least three strictly positive $B$ entries, giving $Q\le4aX$. The single increasing $R$ row gives $2X\le a(Q+H_-)$ and hence $X\le(135/824)Y$ at $a\le3/5$. Thus the orientation strictly decreases $R$ mass. At any $b$ ever omitted, $U_{bR}z_R\le (3/5)X-Y/5<0$. If the upper law newly omitted this $b$, its displacement would be negative, and this row of $Kz$ would be strictly negative, contradicting the necessary directional inequality. Common omitted $B$ residuals strictly decrease.

# Completion in the presence of a B omission

We first eliminate the possibility that some law fills $d$ and omits only within $R$; the short preliminary case proof is below. Assume at least one $B$-omitting law and argue under failure of SPN. Any law not omitting $B$ must then omit exactly $p,d$: a $d$-active law without $B$ omissions is excluded by the preliminary case, and a $d$-omitting law without $B$ omissions either omits $p,d$ or just $d$. The latter is an immediate codimension-one case. The $p,d$ laws have positive $p$ residual by the two-omission rule.

Select a law $q$ of minimum $R$ mass in the nonempty compact family of $B$-omitting laws. By contraction its $B$ omissions are contained in all the others, and its residual at each such $b$ is least in that family. The retained edge $pb$ must have a witnessing law with zero residual at $b$. The $p,d$ laws cannot witness the edge, since they have positive $p$ residual. Thus $g_{q,b}=0$ for every omitted $b$. This law fills $R$ and $e$; the only possible positive residual left is at $d$.

If $d$ is active this is a true kernel law and finishes. If $d$ is absent, $q$ is a true shifted kernel on the $d$-deleted principal. The unshifted matrix there is bipartite off the diagonal, between $R$ and $B+e$. If it had a negative eigenvalue, its off-diagonal rectangular block would have a singular value greater than 2 with a pair of nonnegative singular vectors (take the top pair). Choose the corresponding negative direction nonnegative on $B+e$ and nonpositive on $R$. Adding a large multiple of $q$ makes it nonnegative everywhere, without changing its shifted quadratic energy, which is negative. This contradicts copositivity. The unshifted principal is therefore positive semidefinite. Centering any vector there by $q$ makes its shifted quadratic value equal to an unshifted tangent value; thus the shifted principal is positive semidefinite too. Apply the one-deletion rule.


\newpage

# Preliminary cases

We give the complementary cases to make the theorem independent of any earlier checkpoint.

**Residual transport.** Suppose two laws $x,y$ have disjoint residual supports in $R$ and $B$, respectively, and each is active on the other's residual support. One can make both laws kernels by subtracting $(g_xg_y^{\mathsf T}+g_yg_x^{\mathsf T})/T$ where $T=x^{\mathsf T}Ky=y^{\mathsf T}Kx>0$. If $T=0$ both residuals are already zero. For an edited entry $ij$ with $i\in R$, $j\in B$, the $j$th residual of $y$ is at most $U_{ij}y_i$: the other three neighbors contribute at most $3a\lambda/2<\lambda$. Also $g_{x,i}y_i\le T$, so the edit is no larger than the genuine coefficient. The two normalized kernels and their nonzero difference center any vector into the strict slice. Indeed the difference is a tangent kernel of the edited matrix, so its $L$ value cannot be zero by strict slice positivity, valid throughout the box. Thus the edited matrix is positive semidefinite.

**Some law fills $d$ and omits only on $R$.** Under failure of SPN it omits at least two $R$ sites. There is at most one such law: a difference of two would have at most two strict signs of either kind in $R$, contrary to the strict law-difference rule. Call it $x$. If it is the only law, every positive residual would prevent it from witnessing any of the requisite retained links at its site. Thus the sole law is a true kernel. If there is a $d$-active $B$-omitting law, use residual transport. The same transport applies to a $d$-omitting $B$ law whose $d$ residual is zero. Otherwise all other laws omit $d$ with positive $d$ residual, since the non-$B$ alternatives omit $p,d$ with both residuals positive or already give SPN. Any positive residual of $x$ at a site of $C$ would then prevent every law from witnessing the retained link from that site to $d$. It follows that $x$ is a true kernel or has residual supported only at $p$. In the latter case it is a true kernel in the $p$-deleted principal. The unshifted $p$-deleted matrix has bipartite shores $C+e$ and $B+d$. The law $x$ fills the entire $B+d$ shore. A negative singular-vector direction can be oriented nonnegative on $C+e$ and then translated along $x$ to contradict copositivity, just as in the $d$-deleted argument. Hence the actual shifted principal is positive semidefinite, and the one-deletion rule concludes.

Finally, if there is no law omitting $B$ and no $d$-active law, every law omits $d$ and all $C,e$ stay active. Either some law omits only $d$ and closes by the one-deletion rule, or every law omits exactly $p,d$ with positive residual at $p$. In the latter case a retained link at $p$ (forced by an omitted $p$ row) has no witnessing law. This contradiction completes the proof.

# Sources and verification

The two short source checkers accompanying this preprint use only standard-library exact arithmetic. The starting case and comparison closure are adapted from the preceding pentagon preprint linked above. The general ingredients are H. Zhou, [arXiv:2611.38525v3, §5.1](https://arxiv.org/html/2611.38525v3#S5.SS1), Lemma 5.4 (only the matrix decomposition); N. Shaked--Monderer, [*SPN graphs: When copositive = SPN*](https://arxiv.org/abs/1604.02172), §§2–3; and P. J. C. Dickinson and R. Hildebrand, [*Considering copositivity locally*](https://optimization-online.org/wp-content/uploads/2014/04/4315.pdf), Corollary 25.
