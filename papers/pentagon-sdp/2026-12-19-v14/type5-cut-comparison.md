---
title: "Ordinary Gram comparison for bipartite-supported Type-5 radial tables"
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

**Abstract.** For the twelve-site four-regular link called Type 5, ordinary Gram comparison holds for every physical table whose positive short-edge support is bipartite. This covers all cut-supported boxes, even the seven sign-cut endpoints that fail negative type. We also certify full-dimensional neighborhoods of those seven endpoints, including independently activated edges outside the cuts, where negative type still fails and ordinary comparison still holds. The unrestricted Type-5 physical box is not settled.

## 1. Model and statements

Label the twelve vertices \(0,\dots,11\). The link graph \(L\) has adjacency masks
\[
(338,645,3082,788,3081,3392,673,1346,169,2122,180,564)
\]
as in [Release 13, Type 5](https://github.com/isobed18/dots-maths/tree/a5c285c8dea545d39378beceea8d961736fc85f2/papers/pentagon-sdp/2026-12-19-v13). A bit \(j\) in the \(i\)-th mask denotes the edge \(ij\). The raw table is \(M=2I+F\), with symmetric decrements \(0\le F_{ij}\le a=2-\sqrt2\) on the 24 link edges and zero on other pairs and the diagonal. Let \(\lambda=\min_{p\in\Delta}p^\top Mp\) and \(K=M-\lambda\mathbf1\mathbf1^\top\). By ordinary comparison we mean a PSD matrix with diagonal \(2-\lambda\) and all off-diagonal entries at most those of \(K\); in particular long entries need not match exactly. The centered distance table has negative type precisely when \(M\) is positive semidefinite on the zero-sum subspace.

**Theorem 1.** Ordinary comparison exists for every physical \(F\) whose positive support is bipartite. It also exists under any of the single-edge slabs below, or when two adjacent vertices of the weak square \(\{0,3\}\mid\{4,8\}\) each have total incident decrement at most two. In particular, it suffices that a single edge of that square has decrement at most \(2-3a\).

**Theorem 2.** For each row of the table let \(F^b\) equal \(b=585787/10^6\) on the edges crossing the given mask and zero elsewhere. Every physical \(F\) with \(\|F-F^b\|_\infty\le\epsilon\) (entrywise maximum norm) admits ordinary comparison and fails negative type. The center is rational and \(0<b-a<10^{-6}\); a ball of radius \(\epsilon-10^{-6}\) about the corresponding physical corner is therefore also certified, after intersection with the physical box.

| Masks | Radius \(\epsilon\) | Possible unstable vertices excluded from omissions in the certificate |
|:--|:--|:--|
| 677, 701 | \(9/1250\) | 3, 4 |
| 692, 949 | \(9/1250\) | 0, 8 |
| 685 | \(3/400\) | 3, 4 |
| 948 | \(3/400\) | 0, 8 |
| 693 | \(27/25000\) | 0, 3, 4, 8 |

## 2. A residual-sign criterion

Call vertex \(i\) stable for \(M\) if its zero-sum tangent form is strictly positive on the hyperplane \(x_i=0\), away from zero. If the full tangent form is PSD, then \(K\) has at most one strictly negative eigenvalue since the tangent has codimension one. Otherwise orient the nonpositive tangent directions by fixing any stable coordinate to a fixed nonzero value. The resulting affine section is convex: differences lie in a strictly positive deletion hyperplane. Thus every stable coordinate has constant nonzero sign on this section.

Let \(\mu\) be a minimizing probability law and \(g=K\mu\) its entrywise nonnegative residual; \(g\) is supported on omitted coordinates, with \(g^\top\mu=0\). If \(g=0\), centering along \(\mu\) shows that \(K\) has at most the tangent's one negative eigenvalue. If the support of \(g\) lies entirely in stable coordinates of one sign, \(g^\top x\ne0\) for every nonzero nonpositive tangent \(x\). For \(y\in g^\perp\), subtract \((\mathbf1^\top y)\mu\) to make \(y\) tangent without changing its \(K\)-energy or its orthogonality to \(g\). Thus \(K\) is PSD on \(g^\perp\), again with at most one negative eigenvalue. In each case the copositive one-negative-eigenvalue lemma [Zhou, Lemma 5.4](https://arxiv.org/html/2611.38525v3#S5.SS1) gives a PSD-plus-nonnegative decomposition. Moving any nonnegative diagonal remainder into the PSD part gives ordinary comparison.

A useful way to satisfy the sign condition is to find a minimizing law with residual zero at all unstable coordinates after a downward trim that preserves the original shift. If it is the unique law, all its omitted residuals can be made zero by the trimming argument below. If \(\nu\ne\mu\) is a second zero and \(g\ne0\) has only stable support, then \(d=\nu-\mu\) has nonpositive tangent energy. On the support of \(g\), \(d_i\ge0\) because \(\mu_i=0\), and stability makes each inequality strict. All the support is thus on the same oriented sign.

## 3. Entire bipartite-supported boxes

The adverse sign-cut test minimizes a fixed tangent quadratic over an independent edge box by setting opposite-sign edge weights at cap and same-sign ones to zero. At the outer rational cap \(293/500>a\), the full graph has exactly the seven non-PD sign-cut matrices in the table. A general nonnegative edge table supported on a fixed cut has a second adverse sign-cut reduction within that support. For each of the six noncentral cuts other than 693, there are 2,048 subcuts. At the same outer cap all potentially unstable coordinate deletions on those subcuts are contained in \(\{3,4\}\) for masks 677, 685, 701, and in \(\{0,8\}\) for 692, 948, 949. The checker verifies these exact integer LDL tests. Both candidate pairs are adjacent in the original link.

On any of those six 20-edge subboxes, retain a table of minimum total decrement among \(0\le F'\le F\) for which the shift \(K'=2I+F'-\lambda\mathbf1\mathbf1^\top\) at the **original** \(\lambda\) is copositive. This is compact, and the retained shift still has a zero because the retained table can only be smaller. If a law omits \(i\), then in the inverse-one scaling \(u=\mu/\lambda\) all entries obey \(u_j\le1/2\), and the omitted contact \(\sum_j F'_{ij}u_j\ge1\). Since \(3a/2<1\), all four original neighbors must be positive and carry positive retained edges. Thus adjacent vertices cannot both be omitted. If every zero had positive residual on one endpoint of the possible unstable pair, the shared edge would be retained and at each zero its endpoint with positive residual would be omitted. Lower that edge slightly: near a zero with \(i\) omitted and \((K'\mu)_i>0\), deletion of \(i\) gives
\[
 x^\top K'x\ge 2x_i(K'x)_i-K'_{ii}x_i^2\ge c x_i
\]
on a sufficiently small neighborhood, dominating the loss \(2\eta x_ix_j\) for a small edge decrease \(\eta\). Compactness of the zero set gives finitely many such neighborhoods, and away from them there is a positive energy gap. This contradicts minimality of the retained sum. Hence a zero clears both residual endpoints. The same one-coordinate argument clears all residuals at a unique zero if needed. Equivalently one may invoke the local trim criterion of [Dickinson and Hildebrand, Theorem 24 and Corollary 25](https://doi.org/10.1016/j.jmaa.2016.01.063). Section 2 gives the conclusion for the retained table and hence for the input.

For the central mask 693, the weak-square edges \(04\) and \(38\) are absent. More generally, if two adjacent weak vertices each have incident decrement sum strictly below two, they cannot be omitted: their contacts at omission would be below one. The other two weak vertices are adjacent in the square, and all stable deletions outside the square are strictly PD in the full physical Type-5 box. The adjacent-pair argument therefore applies to the remaining two vertices. Shrinking the table and taking a limit includes the non-strict incident sum bound, since \(\lambda\) is continuous and comparison matrices with bounded prescribed diagonal form a compact family. Any one weak-square edge at most \(2-3a\) gives the two incident-sum bounds. This proves the central 22-edge subbox and the incident-sum claim. All other cut boxes are negative type by the outer-cap test and have ordinary comparison by the same one-negative-eigenvalue lemma. Every bipartite positive support is contained in a cut, proving Theorem 1.


**Single-edge slabs.** The following alternatives give ordinary comparison for the entire physical range of every other edge:
\[
\begin{array}{c|l}
\text{upper bound on any one listed edge}&\text{edge pairs}\\\hline
27/1000 & (1,2),(5,11),(6,9),(7,10)\\
177/1000 & (1,7),(2,10),(5,6),(9,11)\\
213/1000 & (2,11),(6,7).
\end{array}
\]
For each designated edge, redo the stable-deletion tests at the sharper rational outer cap \(b=585787/10^6\) for the other edges, using the listed cap for this edge if it crosses the adverse cut. It suffices to retest cut/deletion pairs that were not strictly PD at the unrestricted outer cap \(293/500\): on a tangent vector in the cut's own sign orthant, lowering any crossing weight increases the quadratic form. The checker finds that in each slab the union of potential unstable vertices is contained in one adjacent pair or a singleton. The same residual clearance under downward trim applies, since the slab's upper bound is preserved by trimming.

## 4. Neighborhoods that fail negative type

For each rational center the checker computes the global simplex minimum and its minima on every face omitting either a listed unstable vertex or one stable vertex of each sign. Each of those faces has a strictly larger minimum than the original minimum by more than its listed \(\epsilon\). For the capacity calculation, the matrix multiplied by \(10^6\) is \(2\cdot10^6 I+585787 A_s\). Every principal submatrix is nonsingular modulo 23 (the off-diagonal coefficient is a multiple of 23 and the diagonal is not). Thus solving the inverse-one system on every nonempty support and retaining positive solutions enumerates valid stationary energies and contains every minimum of every indicated face.

For any probability vector \(p\), \(p^\top A_Lp\le1/2\) because \(L\) is triangle-free. Indeed a maximizer of smallest support cannot contain two nonadjacent positive coordinates: their mass can be moved to one of the two without decreasing the objective. A clique has at most two vertices. Therefore each simplex minimum (including on a deleted face) moves by at most \(\epsilon/2\) in the indicated neighborhood. The strict face gaps keep the listed vertices active and prevent mixed-sign stable omissions throughout the neighborhood. The stable deletion signs used here are those of the center's displayed negative witness. They persist because the checker verifies positivity of each stable tangent deletion at \(M^b-4\epsilon I\), and the operator norm of the perturbation is at most \(4\epsilon\) by the degree-four row-sum bound. The checker also verifies strict negative energy for that integer witness at \(M^b+4\epsilon I\), so each physical perturbation remains outside negative type. The minimizing law's residual is consequently supported on stable coordinates of only one sign. Section 2 proves ordinary comparison at the **perturbed input's own** capacity.

**Scope.** The seven masks are the non-CND *sign-cut* endpoints; they do not exhaust all binary edge tables of the full physical box. Theorems 1–2 do not assert ordinary thresholds, path comparison, or ordinary comparison for arbitrary Type-5 physical inputs.

