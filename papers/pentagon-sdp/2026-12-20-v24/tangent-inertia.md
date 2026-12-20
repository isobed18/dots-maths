---
title: "A sharp tangent-inertia threshold for radial pentagon blow-ups"
author: "İshak Bedir Yorgancı"
date: "20 December 2026"
papersize: a4
geometry: margin=19mm
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
fontsize: 10pt
colorlinks: false
header-includes:
  - \AtBeginDocument{\setlength{\parskip}{4pt}\setlength{\abovedisplayskip}{6pt}\setlength{\belowdisplayskip}{6pt}}
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

# Statement

Let $p,B,C,d,e$ be consecutive classes of sizes $(1,m,3,1,1)$ on a pentagon. Link every pair of sites in adjacent classes and no others. Give the sites unit radius and let the link angles vary independently in $[\pi/2,\pi]$. In the corresponding metric cone the distances are $D_{ii}=0$ and $D_{ij}=2-U_{ij}$ off the diagonal, with symmetric decrements $U_{ij}\in[0,2-\sqrt{2}]$ on links and $U=0$ on nonlinks and the diagonal. Put $M=2I+U$ and $H=\{z:\sum_i z_i=0\}$.

**Theorem.** For $1\le m\le11$ the restriction of $M$ to $H$ has at most one negative eigenvalue at every physical table. For every $m\ge12$, there is a physical table for which the restriction has at least two negative eigenvalues. In fact, for $m\le11$ the second tangent eigenvalue is at least $2(1-(2-\sqrt2)/(293/500))>0$. Equivalently, a positive definite tangent hyperplane, allowed to depend on the input, always exists up to $m=11$; from $m=12$ some input has no even positive semidefinite tangent hyperplane.

This is a statement about the zero-sum restriction. It does not establish failure of ordinary comparison at $m=12$, or prove ordinary comparison on the full physical box at $m=11$. The preceding preprint proved that a *fixed* hyperplane already fails at $m=11$. The conclusions are compatible: at $m=11$ the hyperplane in this theorem can depend on the table.

# A sign-wall criterion

One criterion applies to any finite graph with $M=2I+U$, independent nonnegative edge values bounded by $c$, and a fixed zero-sum tangent. For a sign pattern $\sigma$ take the *cut form* $A_\sigma$ with diagonal $2$, value $c$ on links across its sign cut and zero elsewhere. On its closed signed orthant,
\[
z^{\mathsf T}Mz\ \ge\ z^{\mathsf T}A_\sigma z.
\]
Across the cut the products are nonpositive, and on its complement the products are nonnegative; this gives the inequality even on a wall.

Make a graph with one vertex per sign pattern for which $A_\sigma|_H$ is not positive definite. For two such vertices differing in just the sign of site $i$, join them if the common cut form on $H\cap\{z_i=0\}$ is not positive definite. The forms on the wall are identical, as the change affects only incident entries of $i$. The graph can conservatively include zero-only failures of strict positivity.

**Criterion.** If no graph vertex is joined by a path to its full sign reversal, then $M|_H$ has at most one negative eigenvalue for all tables in the box.

To prove this, suppose some input has a negative definite two-plane in $H$. Perturb a generating pair in $H^2$ while keeping its two-dimensional form negative definite. We may arrange that no coordinate functional on this plane is zero and that no two restrict proportionally. Indeed each pairwise restriction determinant is a nonzero polynomial on $H^2$: distinct coordinate restrictions on $H$ are linearly independent for at least three sites. The simultaneous nonvanishing conditions therefore give a dense open set and preserve definiteness for a sufficiently small perturbation. On the perturbed plane, take a semicircle from a generic point to its antipode. It crosses distinct coordinate walls one at a time. On each open arc the cut form is strictly negative at a point of that arc, so the sign is a vertex. At each crossing the common wall form is strictly negative on the crossing vector, so the neighboring signs are joined. This gives the forbidden antipodal path.

For $m=11$ use the rational outward cap $c=293/500>2-\sqrt2$. The cut and wall tests can be quotiented by permutations within $B$ and $C$, but **not** by reversal. A signed class with $k$ labels contributes its mass coordinate $s$ with diagonal term $2s^2/k$; the separate zero-mass contrasts within that signed class have form $2I$. Crossing coefficients of the mass form are the corresponding cut entries, independent of multiplicities. To test a wall remove one member of the specified sign and class (discard a zero-size group). Anchor the zero sum on the last nonempty signed class, clear denominators, and test positivity by exact integer leading pivots. Every full labeled path maps to a path of profiles, and the projected endpoints are still complements. Thus it suffices to exclude antipodal paths even in this potentially larger quotient graph.

The exact census uses $384=2\cdot12\cdot4\cdot2\cdot2$ signed profiles, of which $292$ are vertices. There are $794$ undirected edges and exactly two connected components of $146$ vertices each, exchanged by complement. The criterion applies. For $m<11$ choose any physical extension of a given table to eleven $B$ sites and extend tangent vectors by zero. A negative two-plane would survive this embedding, so all the smaller cases follow as well. To obtain the quantitative gap, put $a=2-\sqrt2$. A physical $U$ can be scaled to $U'=cU/a$ in the outward box. Since $M=(a/c)(2I+U')+2(1-a/c)I$, the second tangent eigenvalue is at least $2(1-a/c)$. This uses the sign-wall result for the full outward box, not just for physical inputs.

# The first two-negative example

Set $b=29289/50000<2-\sqrt2$. At $m=12$, join seven $B$ sites to $\{p,C_1\}$, four to $\{C_2,C_3\}$, and the remaining one to $\{C_1,C_2,C_3\}$, with value $b$ on those links and zero on other $B$ links. The five links among $p,C_1,C_2,C_3,d,e$ (the three $C_i$--$d$ links, $d$--$e$, $p$--$e$) all take value $b$. For low coordinates $y=(p,C_1,C_2,C_3,d,e)$, extend to $B$ by $-\tfrac12 U_{B,\mathrm{low}}y$ plus a common constant making the total sum zero. On the two vectors extending $(3,2,-2,-2,1,-1)$ and $(2,3,1,1,-1,0)$, the exact tangent form is
\[
\begin{pmatrix}
-4904383667/60000000000 & 40438227/1000000000\\
40438227/1000000000 & -58061563/625000000
\end{pmatrix}.
\]
Its first diagonal entry is negative and its determinant is $446868597297618367/75000000000000000000>0$. The two vectors thus span a negative definite plane. Add zero coordinates at more $B$ sites to lift this witness to every $m>12$. Finally, a real form with at most one negative eigenvalue admits a nonnegative hyperplane (delete a negative eigenvector, if present); a form with two negative modes cannot admit one by intersection with its negative plane. This gives the equivalent formulation.

# Consequences and limitations

**A negative trace is not a negative two-plane.** At $m=11$ set all links to $b$. In class order $(p,C,d,e,B)$, with entries repeated on each class, take $(-8,-9,2,0,3)$ and $(-5,1,-6,8,0)$. Their Euclidean Gram entries are $(410,1,128)$, and the entries of the form are $(-14910401/25000,840803/25000,1647683/12500)$. The trace of the orthogonal compression is $-93185479/218662500$. It follows from the variational principle for sums of the lowest eigenvalues that their two-eigenvalue sum is negative on some inputs, even though the second eigenvalue is never negative at this order.

**A consequence for two-kernel repairs.** Fix $\lambda=\min_{x\in\Delta}x^{\mathsf T}Mx$ and $K=M-\lambda J$. A normalized nonnegative zero $x$ of $K$ satisfies $Kx\ge0$, and a true kernel zero lets one center along $x$ without changing quadratic energy. Thus, if $Kx=0$, tangent index at most one implies full index at most one and hence that $K$ is positive semidefinite plus entrywise nonnegative by the one-negative copositive decomposition.

More generally let $P=K-N$ be a repaired matrix at the same shift with $N$ entrywise nonnegative and with all repaired coefficients still in the genuine independent box. If $P$ has two distinct normalized kernels $x,y$, their difference provides a nonzero tangent kernel. The strict second-eigenvalue bound rules out a further negative tangent eigenvalue: that would make the second eigenvalue at most zero. Hence $P$ is nonnegative on $H$, and centering by either normalized kernel proves $P\succeq0$. Neither a common hyperplane nor copositivity of the repaired matrix is needed. This verifies a repair once such kernels and coefficients are constructed; it does not resolve their existence in the general case.

# Sources and replay

The three accompanying Python scripts use only standard-library exact arithmetic. Background decomposition: H. Zhou, [arXiv:2611.38525v3, §5.1](https://arxiv.org/html/2611.38525v3#S5.SS1), Lemma 5.4, and N. Shaked--Monderer, [*SPN graphs: When copositive = SPN*](https://arxiv.org/abs/1604.02172), §§2–3. The distinction between a common and an input-dependent hyperplane is relative to the [preceding preprint](https://github.com/isobed18/dots-maths/blob/cd188936a34c773c84fdd7b7466596bbbde97fc3/papers/pentagon-sdp/2026-12-20-v23/fixed-slice.pdf).
