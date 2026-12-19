---
title: "Transversal short-pair comparisons in pentagon graph cones"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
geometry: margin=1.04in
fontsize: 11pt
colorlinks: false
---

**Preprint, version 1.** Mathematical assistance: Codex.

**Abstract.** Choose one representative in each of the five nonempty classes of a unit-radius pentagon graph cone. We give a positive semidefinite comparison at the original capacity, matching every long pair and dominating every potential short pair between representatives. There is no bound on the number of fine sites. The result applies when at most two classes are nonsingletons including when the two are consecutive in long cyclic order. A separate donor criterion also covers configurations with all five classes nonsingletons and supports that need not be transversal. The proof combines clique completion with a rank-two Schur complement. Nonselected short pairs are not controlled.

# 1. Statement

Index five nonempty classes cyclically in *long* order. Write \(u,v\) for fine sites. Off-diagonal pairs within a class or between consecutive classes are long. Every other pair is potentially short, with decrement \(b_{uv}\in[0,a]\), \(a=2-\sqrt2\). A long pair has decrement zero. Set \(B=(b_{uv})\), with diagonal zero, and
\[
 D=2J-(2I+B),\qquad \lambda=\min_{x\in\Delta}x^{\mathsf T}(2I+B)x,\qquad
 \mathcal C=4-2\lambda ,
\]
where \(J\) is the all-ones matrix and \(\Delta\) is the probability simplex. The comparison is an ordinary PSD Gram table normalized by the **input** capacity, in the sense of [Zhou, §5](https://arxiv.org/html/2611.38525v3#S5).

**Theorem.** Choose any site \(v_i\) in each class \(i\). Suppose at most two original classes are nonsingletons. Then a PSD matrix \(H\) exists with diagonal \(2-\lambda\), long entries \(-\lambda\), and \(H_{v_iv_j}\le B_{v_iv_j}-\lambda\) for every potential short pair on the representatives. Thus the feasible unit-diagonal Gram matrix \(2H/\mathcal C\) matches its normalized long distances and dominates its normalized representative distances. In particular there is no separating nonnegative objective supported on those pairs in this class, at any order.

# 2. A local comparison

Suppose \(M=2I+B_0\), where \(B_0\) is symmetric, nonnegative, has zero diagonal and has row sums at most \(r<2\). Strict diagonal dominance gives \(M\succ0\). Also \(z=M^{-1}\mathbf 1\) is entrywise positive. Indeed, if \(m=\min_i z_i\le0\), then \(T=\max_i z_i>0\), and the minimizing and maximizing rows give \(2m\ge 1-rT\) and \(2T\le 1-rm\). They imply \(m\ge 1/(2+r)>0\), a contradiction. An isolated coordinate with any positive diagonal may be adjoined, with the same conclusions.

Consequently \(z/(\mathbf 1^\mathsf Tz)\) is a probability vector. Cauchy–Schwarz in the \(M\) inner product gives its energy \(s=1/(\mathbf 1^\mathsf Tz)\) as the simplex minimum, and \(M-\lambda J\succeq0\) whenever \(\lambda\le s\).

We use this observation on blocks of a refined quotient: each representative is a singleton, and each nonempty class remainder \(R_i\) is one group. The unshifted diagonal at a group of size \(h\) is \(2/h\). Specified off-diagonals are zero for long group pairs and actual decrements for short representative pairs. Where a clique requires an additional free short entry involving a remainder, insert the upper cap \(a\). Any probability test vector on that clique lifts by placing its group mass uniformly in the group. Its fine energy is at most the clique energy, because the inserted entries majorize the actual intergroup averages. Hence \(\lambda\le s\) in each local block. The local PSD comparison uses a common shift \(\lambda\), not a different normalization for each block.

# 3. Gluing the blocks

Start with the fully specified clique on \(v_0,\ldots,v_4\). Short degree there is at most two, so the preceding lemma applies. We glue Gram blocks with identical principal overlap by identifying the common Gram span and placing the orthogonal complements in orthogonal summands; this works also for singular overlaps. This is the standard chordal completion argument, see [Laurent](https://doi.org/10.1016/0024-3795(95)00741-5).

If the nonsingleton classes are pairwise nonconsecutive in long order, attach each \(\{R_i,v_{i-1},v_i,v_{i+1}\}\) along its representative triple. Within this block \(R_i\) is unshifted isolated; every other diagonal is two, and the singleton triple inherits its specified entries. The blocks account for all fixed long entries, because the two remainders, if present, do not have a long contact.

For the consecutive case with a class of size two, label it class \(0\) and the other class \(1\). The first added block is \(\{R_0,v_4,v_0,v_1,v_2\}\), attached to the representative block along \(\{v_4,v_0,v_1,v_2\}\). All five diagonals are two. The additional short contact \(R_0v_2\) is free and takes the cap \(a\); the other three contacts of \(R_0\) are long. The maximum short degree is at most three, so the row sums are at most \(3a<2\). Next attach \(\{R_1,R_0,v_0,v_1,v_2\}\) along the already specified \(\{R_0,v_0,v_1,v_2\}\). The repeated \(R_0v_2\) entry retains the cap. The new group \(R_1\) is unshifted isolated and all remaining diagonals are two, so the same lemma applies. Its four contacts cover all required long edges of \(R_1\).

Finally replace every group coordinate by a common Gram vector for its members, and add the PSD within-group block \(2(I-J/h)\) on a group of size \(h\). This changes diagonal \(2/h-\lambda\) to \(2-\lambda\) and off-diagonal within that group \(2/h-\lambda\) to \(-\lambda\). It leaves the prescribed intergroup entries unchanged. The constructed matrix is \(H\).

# 4. A donor criterion for adjacent pivot classes

The remaining transversal case follows from a more general result. Let \(C_0,C_1\) be any consecutive classes in long order, and write \(r=|C_2|,\ s=|C_3|,\ w=|C_4|\). Prescribe an arbitrary set of paid short pairs. Choose subsets \(P\subset C_0,\ Q\subset C_1\) containing no endpoints of the paid pairs, with sizes \(p_0,q_0>0\). Suppose
\[
 a_0=p_0-r\ge0,\qquad b_0=q_0-w\ge0,\qquad a_0+b_0\ge s.
\]
**Proposition.** Under these conditions the same ordinary comparison matches all long pairs and dominates all paid short pairs, without a restriction on the number of nonsingleton classes.

To prove it, let \(V=C_0\cup C_1\) and \(t=2/|V|\). Uniform mass on this fully long clique gives \(t\ge\lambda\). Use the shifted pivot \(2I_V-tJ_V\), which acts by \(2I\) on \(\mathbf1^\perp\) and vanishes on \(\mathbf1\). Define \(u_P\) to be \(2/p_0\) on \(P\) and zero elsewhere, and define \(u_Q\) symmetrically. For each fine site in \(C_2,C_3,C_4\), respectively, assign the raw column into \(V\)
\[
 u_P,\qquad \alpha u_P+(1-\alpha)u_Q,\qquad u_Q,\qquad
 \alpha=\frac{a_0}{a_0+b_0}.
\]
The denominator is positive since \(s\ge1\). Every nonzero raw entry is on an unpaid potential short pair. Use the raw block \(2I\) on the exterior sites. All prescribed long entries are exact after shifting by \(tJ\), and every paid unshifted entry is zero and hence at most its actual decrement.

Writing \(U\) for the matrix of raw columns, each column of \(U-tJ\) lies in the pivot range because it sums to zero. The shifted Schur complement on the exterior is \(2I-U^\mathsf T U/2\). Indeed, evaluating the pivot inverse \(I/2\) on the zero-sum range cancels the exterior shift, since each column of \(U\) sums to two. This Schur complement is PSD if and only if \(I-UU^\mathsf T/4\succeq0\). On the span of the unit indicator vectors of \(P,Q\), this last inequality, by congruence with \(\operatorname{diag}(\sqrt{p_0},\sqrt{q_0})\), is
\[
 \operatorname{diag}(a_0,b_0)-
 s\begin{pmatrix}\alpha\\1-\alpha\end{pmatrix}
   \begin{pmatrix}\alpha&1-\alpha\end{pmatrix}\succeq0.
\]
It holds by weighted Cauchy–Schwarz: \((a_0 x+b_0 y)^2\le(a_0+b_0)(a_0 x^2+b_0 y^2)\) and \(s\le a_0+b_0\). This also handles a zero slack. On the orthogonal complement the inequality is the identity. Add \((t-\lambda)J\) to restore the original capacity.

In the remaining transversal case \(r=s=w=1\) and both pivot classes have size at least three. Take all nonrepresentatives as donors. Then both slacks are at least one, so the proposition applies. The output's positive raw entries on unmarked short pairs are not subject to the input cap; they were not used for a trial energy.

# 5. Scope

For example, class sizes \((2,12,1,1,1)\) in long order are covered without restricting the unmarked fine decrements. All five potentially short representative pairs can be marked. The result is also valid for sizes \((8,8,1,1,1)\), where the proof guarantees domination rather than exact representative entries. For a nontransversal example, take sizes \((6,6,2,3,2)\) and allow paid short pairs to use up to two sites of each of the first two classes and any exterior sites. Each donor set has size four, so the two slacks sum to four, above the required three. The results do not give arbitrary short-pair supports, an unrestricted order threshold, or path-strengthened domination. The local matrix-completion and simplex ingredients are standard; the assertion is the specified capacity comparison for these pentagon clone patterns. There is no priority or tensor-rank claim.

