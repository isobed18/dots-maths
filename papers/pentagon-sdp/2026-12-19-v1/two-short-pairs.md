---
title: "The sharp two-short-pair threshold in pentagon graph cones"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
geometry: margin=1.04in
fontsize: 11pt
colorlinks: false
---

**Preprint, version 1.** Mathematical and computational assistance: Codex.

**Abstract.** We consider the ordinary semidefinite relaxation for unit-radius metrics from pentagon graph cones with independently varying link angles. A nonnegative objective may charge every structurally long pair and at most two individual potential short pairs. We prove that the smallest separating order for such objectives is fourteen. The lower bound is stronger than objective exactness: through thirteen sites, one ordinary SDP table at the original normalization matches every long pair and dominates both specified short pairs. A prior all-long fourteen-site witness gives sharpness. The proof combines class contrasts, exact positive semidefinite completion, and explicit rational certificates for the exceptional split classes. It does not address all-pairs domination or the path-strengthened relaxation.

# 1. Statement and normalization

Let five nonempty classes be indexed in cyclic **long** order, with within-class pairs and pairs across consecutive classes always at unnormalized distance two. Pairs across classes at cyclic distance two are *potential short pairs*, whether their actual decrement is positive or zero. All their decrements \(B_{uv}\) vary independently in \([0,2-\sqrt2]\). With zero diagonal in \(B\), the distance table \(D\) and original shift and capacity are
\[
D=2J_{\rm all}-(2I+B),\qquad
\lambda=\min_{x\in\Delta}x^{\mathsf T}(2I+B)x,\qquad
\mathcal C=4-2\lambda .
\]
Here \(J_{\rm all}\) is the all-ones matrix and \(\Delta\) the probability simplex. For a PSD matrix \(K\) of diagonal \(2-\lambda\), \(2K/\mathcal C\) is a feasible unit-diagonal Gram matrix for the ordinary relaxation. Requiring \(K_{uv}=-\lambda\) on long pairs and \(K_{uv}\le B_{uv}-\lambda\) on paid short pairs is equivalent to matching and dominating, respectively, those entries of \(D/\mathcal C\).

**Theorem.** Through thirteen sites, for any two distinct marked potential short pairs such a matrix \(K\) exists. Consequently every nonnegative weighted objective supported on long pairs and at most two marked short pairs scores no higher on the normalized metric table than in the ordinary SDP. Its minimum separating order in this family is exactly fourteen.

Two repeated markings of the identical unordered pair aggregate into one weight and are covered by the one-paid result. A pair in a potential short rectangle still counts as a marked short pair if its decrement happens to be zero.

# 2. Reduction and elementary repairs

We use two established comparison ingredients for this metric family: the equitable quotient comparison through thirteen (including exact rational tests) and the split one-paid completion. The latter splits a marked nonsingleton endpoint into a singleton and a nonempty remainder, retaining every structurally long entry. In all quotient completions a class of size \(m\) has diagonal \(2/m-t\). A uniform-on-groups trial gives \(t\ge\lambda\) if the uncharged short coefficients in its trial table are inflated to an upper cap \(A\ge2-\sqrt2\). A quotient PSD completion at that shift lifts with within-group contrasts \(2(I-J/m)\); adding \((t-\lambda)J_{\rm all}\) then restores precisely the original normalization. The auxiliary \(A=577/985\) used in the finite checks is rational and safely exceeds the actual cap. Free output entries in a partial comparison are not subject to that cap; they are not used in the trial upper bound.

Call an original class singleton or nonsingleton according to its actual size, and mark the type of a short pair by SS, SN or NN. First suppose that neither marking is SN. If the marked NN pairs in each rectangle form a matching, the equitable quotient with contrasts gives the result, including any SS markings. For clarity, inflate unmarked decrements before averaging each rectangle. Its average exceeds a marked coefficient by at most \(A(1-1/pq)\) for class sizes \(p,q\). A single normalized outer product of projected coordinate vectors costs at most \(3A/2\) in operator norm to pay this deficit. Two different NN rectangles are disjoint or form a two-arm block star, so their aggregate correction norm is at most \((3A/2)\sqrt2<2\). If a rectangle contains two disjoint marked pairs, project the rank-two partial permutation into the two contrast spaces. Its norm is at most one and its response at both paid entries is \(1-1/p-1/q+2/pq\ge1/2\), so scaling by \(2A<2\) suffices. None of these edits changes a long entry. An SS mark is already exact at quotient scale.

An NN nonmatching pair of markings in a single rectangle forms a fine star from a marked site on one side to two different sites on the other. Write \(p,q\) for the sizes of source and target classes. When \(q\ge3\), use the outer product of
\(\Pi_p e_i\) and \(\Pi_q(e_j+e_k)\), where \(\Pi\) denotes projection onto the zero-sum space. Both target entries receive the same positive response before subtraction. To subtract at least \(A(1-1/pq)\) at both entries, the required norm is at most
\[
 A(1-1/pq)\sqrt{\frac{2}{(1-1/p)(1-2/q)}}\le \frac{5\sqrt3}{3}A<2.
\]
For the first inequality on the right, the squared factor is increasing in \(1/p\in[0,1/2]\), \(1/q\in[0,1/3]\): the two logarithmic numerator signs are \(1-2/q+1/(pq)>0\), \(1-1/p+1/(pq)>0\). Thus \(p=2,q=3\) bounds every case. The contrast remains PSD with its diagonal blocks \(2I\). When \(q=2\) that projected response is zero; this is the first exceptional case in Section 3.

Now suppose both markings involve an original singleton. The two marks either share a singleton endpoint, have two original singleton sources with two nonsingleton targets, or are one SN and one SS with no shared singleton. The first two cases are the previously proved singleton-source comparisons (the all-SS case also follows directly from the quotient). In the last case, long-cycle dihedral symmetry fixes the SN pair at \(0\)--\(v\) with \(v\) in class 2. The disjoint SS pair can only be \(1\)--\(3\) or \(1\)--\(4\); \(3\)--\(4\) is long. The independent 36+36 mixed disjoint checks cover both.

It remains to pair an SN mark with an NN mark. Start with the constructed split one-paid comparison for the SN mark: the quotient Gram block and the orthogonal blocks of variance 2 on the within-group contrasts. If the NN pair now joins two refined groups of sizes \(p,q\ge2\), its unshifted lifted quotient entry is at most
\[
 \lambda+\sqrt{(2/p-\lambda)(2/q-\lambda)}\le 1
\]
by PSD Cauchy--Schwarz and arithmetic-geometric mean. Use the two available contrast spaces to lower this single entry by at most one: the required norm is at most \(1/\sqrt{(1-1/p)(1-1/q)}\le2\). This does not affect the marked SN pair, whose endpoints are isolated singleton groups, or any long pair. The only possibilities left are that the NN mark uses the same distinguished fine target \(v\), or uses the other fine site in the SN target class when it originally has size two. Both NN rectangles must involve class 2 but cannot meet the original singleton class 0. Their other class is therefore class 4 in long cyclic order. Section 3 checks exactly these two cases.

# 3. Exact completion of the exceptional split classes

The two certificate groups are recorded in the accompanying replay manifest. Throughout, a Schur interval is the exact feasible set for one free entry with a fixed Gram pivot. Overlaps are checked by rational squares with outward enclosure. PSD Gram blocks with the same principal Gram matrix can be glued by identifying the span of that principal, even if it is singular. This uses standard PSD completion machinery; it does not rely on a general rank or path theorem.

**NN star, two-site target class.** In long order, split off the marked source \(I\) from class 0 with remainder \(S\), and write \(K,Q,P\) for classes \(1,3,4\). The entire target class 2 consists of \(v,w\). Pivot the two long-linked target sites \(v,w\), whose block is positive definite at every accepted trial shift. On the remaining sites one needs the cliques \(I,S,K\) and \(I,S,P\), and the edge \(Q\)--\(P\); the pivot links from \(K,Q\) are long, those from \(I\) paid, and those from \(P,S\) free. For \(P\) the verifier evaluates explicit rational choices satisfying the residual \(Q,P\) minor. It chooses one common free unshifted projection parameter for both \(S\)-to-target entries. In each of the two triangles sharing \(I,S\), its feasible set is an interval given by a downward quadratic after eliminating \(I\) then \(K\) or \(P\). A zero intermediate pivot uses the exact linear equality and residual variance. The two real intervals meet. Glue on \(I,S\) and attach \(Q,P\) on \(P\), then restore the target pivot. Each box takes one affine trial energy and interpolates the four certified corner matrices. There are 210 multiplicity charts, 211 final boxes; only a single chart needs a split.

**Mixed SN--NN, target side split.** Write \(I,K,J,Q,P\) for the long order and split \(v\) from \(J\), \(w\) from \(P\). The selected pairs are \(I\)--\(v\) and either \(v\)--\(w\) or \(J'\)--\(w\) when \(J'\) is a singleton remainder. The seven-group completion has four branches. Two pure contact branches use the fully long support \(Q+J\) or \(Q+P\). For a pivot side with group weights \(w_j=m_j/2\), the prescribed contacts restore the null \(Q\) row by \(\sum_j w_j e_j=1\) for its long neighbor's projection \(e\), and \(Q\) has no required contact outside its actual long neighbors. The code checks two Schur intervals for the remaining free projection column before gluing. The variable branch selects the explicit optimum on \(I+K+J\), with the coarse upper-cap coefficients on the unpaid \(I,J\) projection and the actual marked coefficient \(b\). The unshifted principal is PD and its normalized inverse law is nonnegative by the exact interval guards. It gives
\[
t=\left(\frac{m_K+|J|}{2}
 +\frac{(1-\sum_jw_j e_j)^2}{2-\sum_j w_j e_j^2}\right)^{-1}.
\]
It is nondecreasing in \(b\) by its nonnegative minimizing law; hence endpoint evaluation encloses \(t\). Its pure fallback instead uses only \(K+J\) as the trial support, with \(t=2/(m_K+|J|)\), and enforces the long \(I,K\) contact by \(\sum_j w_j e_j=1\). In both branches \(K\) is restored by its principal null relation. After eliminating \(J\), the checker tests the clique on the two \(P\) pieces and attaches \(I,Q\) independently; \(I,Q\) is unpaid. The remaining affine branch pivots the marked \(v,w\) sites, then glues the residual five-cycle via exact triangle intervals, using one admissible trial energy on every whole box. The two patterns cover 210 and 84 multiplicity charts, yielding 215 and 84 exact boxes, respectively.

# 4. Sharpness and limits

Use the earlier fourteen-site rational pentagon with class sizes \((2,3,3,3,3)\) and common decrement \(7/12\) in the **short** cyclic order. Its coarse simplex minimum is \(10/31\). Let \(A_5\) be the adjacency matrix in that order and \(r=(9,20,16,16,20)\). The matrix \(\operatorname{diag}(r)(5I/8+J-A_5)\operatorname{diag}(r)\) is PSD, entrywise nonnegative, and vanishes on all potential short offdiagonals. Lift it to the fine matrix \(Z\) by scaling each group pair by \(1/(m_i m_j)\). At this metric
\[
\frac{\langle Z,2I+B\rangle}{\langle Z,J\rangle}
=\frac{37271}{118071}<\frac{10}{31}.
\]
Hence \(\langle Z,J-2D/\mathcal C\rangle<0\), whereas an ordinary feasible Gram matrix is nonnegative against \(Z\). Since the diagonal is fixed, its offdiagonal weights give a strict objective separator supported on long pairs only. This is already an objective with at most two short charges. It also supplies a separating objective with two strictly positive short charges by adding sufficiently small positive weights on any two distinct potential short pairs and using the existing strict gap. Thus fourteen is sharp for this restricted support class. It is not the unrestricted ordinary threshold for this pentagon family or all radial cones, and no path claim follows.

# Primary background

The ordinary comparison formulation is given in [Zhou, §5](https://arxiv.org/html/2611.38525v3#S5). The matrix completion steps use standard arguments from [Laurent](https://doi.org/10.1016/0024-3795(95)00741-5). The five-class equitable ingredient uses the known [five-dimensional completely positive and doubly nonnegative analysis of Burer, Anstreicher and Dür](https://optimization-online.org/wp-content/uploads/2008/05/1990.pdf). The pentagon upper certificate uses the familiar cycle witness framework of [Lovász](https://doi.org/10.1109/TIT.1979.1055985), with a rational weighting and clone normalization. These ingredients and the fourteen-site witness are distinct from the new support comparison assembled here. No priority claim is made.
