---
title: "Three marked short pairs in one pentagon clone rectangle"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
geometry: margin=1.04in
fontsize: 11pt
colorlinks: false
---

**Preprint, version 1.** Mathematical and computational assistance: Codex.

**Abstract.** In unit-radius pentagon graph cones with independently varying fine link angles, the first ordinary semidefinite separating order is fourteen for nonnegative objectives supported on structural long pairs and at most three potential short pairs in one original short rectangle. Through thirteen sites, one table at the original capacity matches all long pairs and dominates the selected short pairs. We classify the three-edge support and combine elementary contrasts with exact rational positive semidefinite completions on the remaining split classes. The statement does not extend to marks spread across rectangles or to the path-strengthened relaxation.

# 1. Statement and scope

Use long cyclic order on five nonempty original classes. Every within-class pair and every pair between consecutive classes is structural long. Each of the other five class pairs defines an original *potential short rectangle*. Assign its fine entries independent decrements in \([0,a]\), where \(a=2-\sqrt2\); a pair stays in its rectangle even if its decrement is zero. Let \(B\) denote this decrement matrix, zero on the diagonal and long entries. With \(J\) the all-ones matrix and \(\Delta\) the probability simplex, write
\[
 D=2J-(2I+B),\qquad
 \lambda=\min_{x\in\Delta}x^{\mathsf T}(2I+B)x,\qquad
 \mathcal C=4-2\lambda.
\]
At this normalization, \(H\succeq0\) with diagonal \(2-\lambda\) defines an ordinary feasible unit-diagonal Gram matrix \(2H/\mathcal C\). The associated comparison distances are \((1-2H_{uv}/\mathcal C)/2\). Thus \(H_{uv}=-\lambda\) matches \(D_{uv}/\mathcal C\) on long pairs, and \(H_{uv}\le B_{uv}-\lambda\) dominates it on a selected short pair.

**Theorem.** If the number of fine sites is at most thirteen, one such \(H\) can match every long pair and dominate any at most three distinct fine pairs in one original potential short rectangle. The first strict separating order for nonnegative objectives supported on these pairs is fourteen. Repeated descriptions of an unordered pair can be combined into one weight.

The [two-pair comparison](https://github.com/isobed18/dots-maths/blob/48956fa5d99b5461c1d3126d7b8abfbb25b5dc7c/papers/pentagon-sdp/2026-12-19-v1/two-short-pairs.md) handles zero, one or two selections. With three distinct selections the bipartite marked graph is one of a matching, a two-edge wedge with a disjoint edge, a three-edge path \(P_4\), or a star \(K_{1,3}\). This \(P_4\) describes only the marked incidence pattern; no path-SDP constraints are used. An original singleton shore can occur only in the star case.

# 2. Contrasts for matching, wedge and large-shore path

Fix the selected original rectangle, of shore sizes \(p,q\). Raise unselected input decrements to the *physical* cap \(a\), then replace each rectangle by its average. If \(\beta\) is the resulting average in the selected rectangle, each selected entry \(b\) satisfies \(\beta-b\le a(1-1/(pq))\). The averages remain in the physical domain \([0,a]\). The corresponding block-constant trial bounds \(\lambda\) from above by evaluating probability vectors uniform in each original class.

Use the [equitable quotient comparison through thirteen](https://github.com/isobed18/dots-maths/blob/48956fa5d99b5461c1d3126d7b8abfbb25b5dc7c/papers/pentagon-sdp/2026-12-19-v1/proofs/radial-c5-equitable-through13.md). It gives a PSD coarse block with the correct diagonal and all long entries at that trial shift, and with short entries at most their rectangle averages minus the shift. On lifting, the two fine contrast spaces have separate variance-two identity blocks. A matrix \(X\) with zero row and column sums can be subtracted between those spaces provided \(\|X\|\le2\): the diagonal contrast blocks are \(2I\), while the two new off-diagonal blocks are \(-X,-X^\mathsf T\). There is no change on coarse constants or on any long pair. The positive all-ones correction from the trial shift to \(\lambda\) restores the original capacity.

**Matching.** Project the partial permutation on the three matched entries onto the two contrast spaces. It has operator norm at most one before scaling, and its response at each mark is \(1-1/p-1/q+3/(pq)\ge2/3\) for \(p,q\ge3\). Multiplying by \(3a/2\) pays each deficit and has norm below two.

**Wedge and disjoint edge.** After a transpose if needed, the marks have the form \((i,j),(i,k),(h,\ell)\) with \(i\ne h\) and \(j,k,\ell\) distinct. Use
\[
 X=(24a/25)(e_i-e_h)(e_j+e_k-2e_\ell)^\mathsf T.
\]
The three drops are \(24a/25,24a/25,48a/25\). The other original classes are nonempty, so \(p+q\le10\) and \(pq\le25\); these drops suffice. The norm is \(\sqrt{12}\,24a/25<2\). The construction includes a two-site source.

**Path with both shores of size at least three.** Place the selected path in cells \((1,1),(1,2),(2,1)\). On three rows and columns, and zero elsewhere, use
\[
 X=a\begin{pmatrix}1&1&-2\\1&-2&1\\-2&1&1\end{pmatrix}.
\]
Its row and column sums are zero. Its squared norm is \(9a^2\), since the unscaled matrix times its transpose is nine times the orthogonal projector onto the three-coordinate contrast space. Its marked drops are \(a\), so it pays every marked deficit.

# 3. Remaining paths and stars

**Path with a shore of size two.** Orient that shore as the source and call its points \(I,S\). Split the other shore into the two marked target sites and, if nonempty, their remainder. All remaining original classes stay unsplit. Positive conditioning on the target reduces the comparison to two cliques with the same two-source overlap and an exterior edge. For degenerate contact trials, the relevant common-axis or null-vector identities are used before restoring the pivot. Appendix A of the accompanying supplement specifies the checks. The cover contains 50 reflection-reduced occupancies (72 boxes) for two-by-two, and 126 ordered occupancies (235 boxes) for a size-two shore opposite a larger shore. These two counts include all orders through thirteen.

**Star.** The [nonsingleton-source star comparison](https://github.com/isobed18/dots-maths/blob/48956fa5d99b5461c1d3126d7b8abfbb25b5dc7c/papers/pentagon-sdp/2026-12-19-v1/three-short-pair-star.md) handles both original shores nonsingleton. If the original source is a singleton, the remaining proof conditions on the opposing target block. With exactly three target sites the rational cover has 84 occupancies and 99 tetrahedra. For target size at least four, each of the 126 admissible occupancies is certified on a single sorted tetrahedron. Permutations recover the full three-variable cube. Affine cells use one probability trial law over the whole cell, so interpolating their corner Gram tables is valid. The contact cells instead use exact interval inequalities. Appendix B of the accompanying supplement gives both constructions, including lift back to the original shift.

# 4. Sharpness and limits

The earlier [fourteen-site rational witness](https://github.com/isobed18/dots-maths/blob/48956fa5d99b5461c1d3126d7b8abfbb25b5dc7c/papers/pentagon-sdp/2026-12-19-v1/proofs/fourteen-site-witness.md) has five class sizes \((2,3,3,3,3)\), with constant decrement \(7/12\) in the short rectangles. A positive semidefinite, entrywise nonnegative dual matrix supported off the diagonal only on long pairs separates its metric table from every feasible ordinary Gram. This witness belongs to the claimed objective family with zero short charges. The strict gap persists if three sufficiently small positive short weights in a single rectangle are added, since both the objective evaluated at the fixed metric and the ordinary optimum vary continuously with weights. Hence the same upper order applies when all three charges are required to be positive. It does not prove sharpness under any extra original-singleton requirement.

This is a support-restricted, fixed-input-capacity comparison. It neither changes the known unrestricted order bounds nor rules out a separator for three marks in multiple rectangles. It does not give path-strengthened domination or a tensor-rank consequence.

**Background.** The ordinary Gram formulation is as in [Zhou, §5](https://arxiv.org/html/2611.38525v3#S5). The PSD gluing argument is standard; see [Laurent](https://doi.org/10.1016/0024-3795(95)00741-5). The equitable comparison uses the five-dimensional doubly nonnegative framework of [Burer, Anstreicher and Dür](https://optimization-online.org/wp-content/uploads/2008/05/1990.pdf). These ingredients and the earlier upper witness are distinct from closing the one-rectangle support classification. This preprint's date records availability, not priority.

