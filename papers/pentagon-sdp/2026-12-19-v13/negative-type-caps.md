---
title: "Sharp uniform negative-type caps for twelve-site four-regular links"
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

**Abstract.** For triangle-free four-regular links on twelve sites, we compute the largest uniform decrement for which every independent choice of short distances has negative type. Bipartite links have cap \(1/2\), the eight nonbipartite types have five distinct caps, and exactly two of those types reach the physical cap \(2-\sqrt2\). All thresholds, including equality at the endpoints and strict failure above them, are certified by integer or quadratic-field arithmetic. Failure of negative type does not imply failure of ordinary Gram domination. In particular, we prove ordinary comparison for a fourth nonbipartite type over its full physical box, beyond its sharp negative-type cap.

## 1. Model and answer

Let \(L\) be a simple triangle-free four-regular graph on twelve labeled sites. Let \(F\) be symmetric with zero diagonal, supported on the edges of \(L\), with each edge value independently in \([0,b]\). Define \(D=2\mathbf1\mathbf1^\top-2I-F\). Thus distances have diagonal zero, long off-diagonal entries two, and short values \(2-F_{ij}\). We say \(D\) is of negative type if \(z^\top Dz\le0\) whenever \(\sum_i z_i=0\). For unit radial site distances the physical range is \(0\le b\le a=2-\sqrt2\).

**Theorem.** For a fixed \(L\), *every* input in its box is of negative type exactly for \(b\le b_*(L)\), with \(b_*(L)=1/2\) for each bipartite \(L\). For nonbipartite \(L\) the values are below. Identify graph types by the lexicographically sorted exact representatives in Table 2. Open decimal intervals in Table 1 isolate the indicated single real root; decimals are exact rational endpoints.

| Type | \(b_*(L)\) | Critical sign-cut masks |
|:---|:---|:---|
| 1 | \(4-2\sqrt3\) | 917 |
| 2 | root of \(p_2\) in \((0.571884,0.571885)\) | 630, 884, 1813, 1925 |
| 3 | root of \(p_3\) in \((0.559972,0.559973)\) | 820, 1845 |
| 4 | root of \(p_4\) in \((0.571011,0.571012)\) | 854, 1876 |
| 5 | \(4-2\sqrt3\) | 693 |
| 6 | \(4-2\sqrt3\) | 1876 |
| 7 | \(2-\sqrt2\) | 250, 374, 1876 |
| 8 | \(2-\sqrt2\) | 629, 1940 |

\[
\begin{aligned}
p_2(t)&=t^4+6t^3-2t^2-8t+4,\\
p_3(t)&=t^6+34t^5-42t^4-208t^3+144t^2+160t-96,\\
p_4(t)&=t^5+4t^4-48t^3+40t^2+48t-32.
\end{aligned}
\]

## 2. Reduction and exact thresholds

For a tangent vector \(z\), minimize \(z^\top(2I+F)z\) over the box. Terms with \(z_i z_j<0\) take \(F_{ij}=b\); those with the same sign take zero. Choose either value when a product vanishes. Conversely every sign-cut matrix is an allowed corner (even when testing it on a vector in a different orthant). Therefore the box is negative type exactly when
\[
 H^\top(2I+b A_s)H\succeq0 \quad \text{for every }0\le s<2^{11},
\]
where \(A_s\) is the adjacency of the edges crossing the split with mask \(s\), and \(H=(e_0-e_{11},\dots,e_{10}-e_{11})\). The upper bit is fixed because complementary masks give the same cut. An entry of the projected matrix is
\(2(1+\delta_{ij})+b[(A_s)_{ij}-(A_s)_{i,11}-(A_s)_{11,j}]\).

For \(b\le1/2\), \(z^\top(2I+F)z\ge \sum_i(2-\sum_j F_{ij})z_i^2\ge0\). For a bipartite four-regular component the two shores have equal size; their signs \(+1,-1\), zero off the component, form a tangent eigenvector of the all-edge corner with eigenvalue \(2-4b\). This proves the bipartite threshold.

For types 1 through 6, take brackets from Table 1 and use \((0.535898,0.535899)\) for \(4-2\sqrt3\). At the upper bracket the checker proves every noncritical projected matrix is PD, and the critical matrices have ten positive leading pivots and negative determinant. At the lower bracket all critical ones are PD. The active determinant polynomials are verified by equality at twelve integer arguments, which suffices for degree at most eleven. Their indicated factors change sign in the bracket; the factors for 1, 5 and 6 are \(t^2-8t+4\). The left endpoint is strictly positive. The critical leading ten-dimensional block stays PD throughout the bracket by convexity. After congruence by the inverse square root of \(H^\top 2I H\), the eigenvalues of the whole pencil have the form \(1+b\mu_i\) for fixed real \(\mu_i\). This gives exactly one crossing, so at the isolated root the matrix is PSD, and for larger \(b\) the critical cut fails. For types 7 and 8 the checker uses the exact endpoint \(a\) in \(\mathbb Q(\sqrt2)\): every projected matrix is PD except the listed cuts, each with ten positive leading pivots and a zero last pivot. At a larger cap any corresponding endpoint null vector has strictly negative energy by affinity and strict positivity at zero. This last assertion is algebraic; caps above \(a\) are not in the physical radial-angle domain.

**Ordinary comparison consequence.** Below or at the cap, the negative-type \(D\) has a squared Euclidean realization by double centering. Its minimum enclosing ball has squared radius \(R^2=\max_{\pi\in\Delta}\pi^\top D\pi/2\): the variance formula gives one inequality and a convex combination of active sites whose centroid is the minimizing center gives equality. Add one private orthogonal coordinate per site to bring all norms about the center to \(R\), without decreasing any distance. Dividing these vectors by \(R\) gives the unit Gram matrix \(G\) with \((1-G_{ij})/2\ge D_{ij}/(2\max_\pi\pi^\top D\pi)\). In contrast, above the sharp CND cap, failure of that sufficient test does **not** prove ordinary comparison impossible.

## 3. Graph census and encoding

Any shortest odd cycle is induced. If it has length \(g\ge7\), an outsider can have at most two cycle neighbors. Indeed, between two neighbors the even arc must have length two (otherwise the odd arc and the two spokes give a shorter odd cycle); three labels with all pairwise cycle distances two are impossible for \(g\ge7\). The cycle vertices need \(2g\) outward incidences, exceeding \(2(12-g)\). Therefore every graph in the nonbipartite case has an induced five-cycle. Give the seven remaining labels sorted cycle-neighborhood masks (independent subsets of that cycle); each cycle vertex must occur twice. Complete the exterior graph with the remaining degrees while excluding triangles. The checker enumerates 36 marked profiles, 455 valid marked completions, and retains exactly eight representatives by exhaustive adjacency-preserving bijections. A row of Table 2 gives adjacency masks: bit \(j\) in the \(i\)-th integer means \(ij\) is a link.

```
1  114 645 3082 788 3081 897 1665 2146 3112 106 340 404
2  114 1541 2186 788 3081 1409 1409 612 2152 2186 114 788
3  114 1541 2186 788 3081 3201 1793 804 2248 202 114 308
4  338 645 3082 788 3081 1856 2209 1346 169 2090 180 596
5  338 645 3082 788 3081 3392 673 1346 169 2122 180 564
6  338 1541 2186 788 3081 1856 2209 1348 169 2090 178 596
7  338 1541 2186 788 3081 3840 2689 1348 169 106 178 116
8  402 1541 2186 788 3081 1920 3456 101 105 2090 114 596
```

## 4. Full ordinary comparison for type 4

**Theorem.** Type 4 has ordinary Gram comparison throughout the full physical interval \([0,2-\sqrt2]\) of independent edge decrements, even where its tables need not have negative type. This statement allows every pair inequality to be one-sided; it does not assert path comparison.

Call a vertex stable for an actual raw table if the tangent quadratic restricted to its coordinate-deletion hyperplane is strictly positive. The checker, now at the physical endpoint, tests every cut that is not already PD. It finds precisely four nonpositive proper-deletion tests: deletion 2 at masks 1874 and 1878, and deletion 7 at masks 852 and 980 (indices start at zero). All other deletions are strictly PD at all endpoints; hence the corresponding actual hyperplanes are PD by the same adverse-sign cut argument. In particular, coordinates 0 and 10 are stable at every actual table. If coordinates 2 and 7 were simultaneously unstable at one actual table, take nonpositive tangent witnesses for the respective deletions and normalize each to \(z_0=-1\). Their sign endpoints must be among the respective two masks. All four masks have bit 0 equal to zero (with the representative convention of bit 11 zero), but bit 10 is one for the first two and zero for the second two. Therefore the witnesses have opposite signs at coordinate 10. Their segment remains nonpositive, since the Hessian on the affine plane \(z_0=-1\) is positive on its difference space. Some point on the segment has coordinate 10 zero and coordinate 0 equal to \(-1\), contradicting stability of 10. Thus every actual table, including any downward-trimmed one, has at most one unstable vertex. This is stronger than the union of unstable vertices over the box.

Write \(\lambda=\min_\Delta p^\top(2I+F)p\) for the input and lower the nonnegative link entries to minimize their total subject to \(K=2I+F'-\lambda\mathbf1\mathbf1^\top\) copositive. The compact feasible set is nonempty and the minimum simplex energy remains \(\lambda\) in the retained raw matrix. At each simplex zero \(\mu\) of \(K\), its residual \(K\mu\) is entrywise nonnegative, with zero entries on the support. For any coordinate omitted by every zero, some zero has residual zero there: otherwise that residual has a strictly positive minimum over the compact zero set. Near it, deleting that coordinate gives \(x^\top Kx\ge 2x_i(Kx)_i-K_{ii}x_i^2\ge c x_i\) for some \(c>0\). Away from it there is a strictly positive compact gap. Thus lowering any positive retained incident entry a little would keep copositivity. Such an incident entry exists if the omitted coordinate has strictly positive residual, contradicting minimality.

Choose a zero \(\mu\) whose residual \(g=K\mu\) vanishes at the (possible) unstable coordinate. If this coordinate is present at any zero it has zero residual there; otherwise the preceding trim lemma applies. If the tangent is PSD, \(K\) has at most one negative eigenvalue, and the copositive one-negative-eigenvalue lemma gives a sum of a PSD and an entrywise nonnegative matrix (SPN). If \(g=0\), centering along \(\mu\) makes the full form congruent to a zero line and its tangent, which also has at most one negative eigenvalue by stability of coordinate 0. This is again SPN by [Zhou, Lemma 5.4](https://arxiv.org/html/2611.38525v3#S5.SS1).

In the remaining case \(g\ne0\), there must be another zero \(\nu\), because if \(\mu\) were unique every omitted coordinate would have zero residual by the trim lemma. Set \(h=K\nu\), \(s=\mu^\top K\nu\ge0\). The nonzero tangent vector \(\nu-\mu\) has energy \(-2s\). On the support of \(g\) it is nonnegative (there \(\mu_i=0\)) and in fact positive by stability, so \(s=g^\top(\nu-\mu)>0\). Every nonzero nonpositive tangent vector is, after sign and scaling, in the same convex section \(z_0=-1\). All stable coordinates have constant strict signs on this section, so on the support of \(g\) these signs agree with those of the oriented \(\nu-\mu\). In particular no nonzero nonpositive tangent vector is orthogonal to \(g\).

Now \(N=(gh^\top+hg^\top)/s\) is entrywise nonnegative and \(K-N\) annihilates both \(\mu,\nu\). Translate a test vector along \(\mu\) to the tangent, then along \(\nu-\mu\) to \(g^\perp\); both steps preserve its \((K-N)\)-energy. On that section \(N\) has zero quadratic form and the \(K\)-form is nonnegative. Thus \(K-N\succeq0\), giving SPN without requiring one negative eigenvalue on the full shifted matrix. In every SPN case move any nonnegative diagonal remainder to the PSD matrix. The resulting diagonal is \(2-\lambda>0\), and all off-diagonal entries are at most the original input shifted by \(\lambda\). Divide by \(2-\lambda\) for a unit Gram comparison. The result closes the entire type-4 physical box for ordinary comparison only.

**Context.** [Kitaev and Pyatkin](https://strathprints.strath.ac.uk/74710/) discuss the Chvátal graph (type 8). The projected cut pencil differs from ordinary adjacency-eigenvalue questions for triangle-free graphs, for example [The Spectrum of Triangle-Free Graphs](https://doi.org/10.1137/22M150767X). Negative type is a sufficient mechanism in ordinary correlation comparisons (see [Zhou, §5.1](https://arxiv.org/html/2611.38525v3#S5.SS1)); it is the sharp boundary of that mechanism, not of ordinary comparison, that is computed here.

