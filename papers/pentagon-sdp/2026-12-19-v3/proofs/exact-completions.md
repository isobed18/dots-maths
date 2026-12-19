---
title: "Exact completion supplement: three marked short pairs"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
geometry: margin=1.04in
fontsize: 11pt
colorlinks: false
---

**Supplement to the preprint *Three marked short pairs in one pentagon clone rectangle*.** Mathematical and computational assistance: Codex.

# Common rules

At a quotient group of size \(m\), use unshifted diagonal \(2/m\). Inflate *unpaid trial coefficients* to \(A=577/985>2-\sqrt2\), holding the paid variables unchanged. For a nonnegative normalized group mass vector, uniform fine lifting makes the inflated energy an upper bound on the true simplex minimum \(\lambda\). Each certified trial shift \(t\) is such an upper bound. A support inverse is only a way to propose an admissible trial vector: the verifier checks nonnegativity and normalization. Free *output* entries play no role in that bound and may exceed \(A\). Paid coefficients in the computation range over the enlarged closed rational cube \([0,A]^3\).

For a target pivot with group half-sizes \(w_j=m_j/2\) and \(W=\sum_jw_j\), the test \(1-tW>0\) gives an invertible PSD pivot. Its inverse pairing is
\[
 f(X,Y)=\sum_j w_j X_jY_j+
  \frac{t}{1-tW}\left(\sum_j w_jX_j\right)\left(\sum_j w_jY_j\right).
\]
A PSD completion after conditioning is restored by adding this Schur block back. Whenever two cliques share the same given principal Gram matrix, they can be glued by identifying their common Gram span, including if that span is singular. Zero scalar pivots require the corresponding residual cross entry to vanish. The completed quotient at shift \(t\) is lifted with independent within-group blocks \(2(I-J/m)\), then \((t-\lambda)J\) restores the input shift. No computation uses an unproved strict feasibility promise for a zero pivot.

An affine cell uses **one** normalized nonnegative trial vector on the whole box or tetrahedron. The diagonal and fixed constraints are affine at its induced shift \(t(b)\). Completion at all vertices, with possibly different free entries, therefore proves the whole cell by convex combination. When the trial shift is independent of a mark, a completion at the lower cap satisfies that mark's inequality at every larger cap without changing any equality.

# Appendix A. Three-edge path with a size-two shore

Orient the size-two shore as the source \(I,S\), and use long order \((I+S,K,J,Q,P)\). Split the two distinguished sites \(v,w\) out of \(J\), retaining a nonempty remainder as one group. The paid entries are \(Iv,Iw,Sv\) with three independent decrements. In an affine box the conditioned cliques \((I,S,K)\), \((I,S,P)\) share the two-source Gram block; the \(Q,P\) edge attaches at \(P\). A common free component of the \(S\)-projection to \(J\) must be feasible in both cliques. Its Schur bounds are interval inequalities from two residual triangles; membership and overlap use exact rational squares. Each of the eight vertices uses the same affine trial law for that box.

Contact branches use either a trial supported with \(K+J\) and selected sources, or an exterior support not involving paid pairs. For \(K\)-contact, the support's inverse probabilities define the shift, and restore \(K\) from the corresponding null relation. Uncharged coefficients used for a trial are bounded only on its support; a cap omitted from the trial can be tested at the lower endpoint in the output. For the exterior contact, restore \(P\) from the null law on \(P+I+S+Q\) or the pure \(I,S\) contact as appropriate.

Here is the recovered common-axis case in the exterior contact. For the support \(P+I+S+Q\), \(P\) is isolated in the unshifted trial; the unpaid \(I,Q\) and \(S,Q\) entries are set to \(A\). The masses on \(I,S\) have unshifted diagonal two; the scalar Schur term for \(Q\) is \(2/m_Q-A^2\). The checker verifies positivity of this denominator and of the inverse weights before normalization. The resulting \(t\) is independent of the paid rectangle. Let \(D_0=1-tW\) for the \(J\)-pivot, and let \(k,q>0\) be the residual variances of \(K,Q\). At a rational choice \(\ell\), give both source rows the same weighted unshifted target projection sum \(1+D_0\ell/t\). The conditioned long contacts to \(K\) then equal \(\ell\); the free contacts to \(Q\), fixed using the restoring law for \(P\), equal \(\ell+A\). Set
\[
 G=\max\{\ell^2/k,(\ell+A)^2/q\}.
\]
Give both sources component \(\sqrt G\) on a common axis and give \(K,Q\) components \(\ell/\sqrt G,(\ell+A)/\sqrt G\). The excess \(K,Q\) variances can be placed on independent orthogonal axes: their mutual entry is unrestricted. The remaining test is just a two-by-two PSD block for the sources after removing their common-axis contribution. The final \(P\) row is determined by the support null relation with positive mass on \(P\), agreeing with all its required long contacts. Lower paid corners suffice for this fixed shift.

Both original marked shores of size two give 50 occupancies after reflection (swapping the exterior \(Q,P\) positions and transposing the paid \(2\times2\) corner). They give 72 exact leaves, maximum depth seven. The orientation with a strictly larger target has 126 ordered occupancies and 235 leaves, depth at most twelve. The verifier partitions the closed three-dimensional cube by bisection. The companion coverage check independently verifies containment, interior disjointness, and exact volume for each occupancy.

# Appendix B. Stars from an original singleton

Use long order \((I,K,J,Q,P)\), with \(I\) the original singleton. Split the three target sites in \(J\), retaining the unmarked target remainder when there is one. As the three selected sites are exchangeable, sort the three paid coefficients into one initial tetrahedron. The rows from \(K,Q\) to \(J\) are fixed at \(-t\mathbf1\) by their long relations. The projected row from \(I\) obeys all three caps and the \(P\) projection is free. After conditioning, the only constrained residual edges form the path \(K-I-P-Q\). Its three rational two-by-two Schur blocks glue on scalar overlaps. This covers all 126 occupancies with target size at least four by the affine-corner rule, without subdivision.

For a target of size exactly three, use the same conditioned path. In addition to affine cells there are nonlinear contact cells. Write \(k=|K|,q=|Q|,p=|P|\), let \(b\) be the vector of three caps, and set \(u=2-\sum b_i,\ V=4-\sum b_i^2\). The inverse weights on support \(I+K+J\) are
\[
 (u/V,\ k/2,\ (1-b_1u/V)/2,\ (1-b_2u/V)/2,\ (1-b_3u/V)/2).
\]
They are positive for \(0\le b_i\le A\): \(u,V>0\) and \(u/V\le 1/2\) follow from \(3A<2\) and \(\sum b_i^2\le2\sum b_i\). Thus \(t_0=2/(k+3+u^2/V)\) is a valid trial. At \((k,q,p)=(3,3,3)\) there is an independent constant trial on \(Q+P+J\), \(t_1=(3/2+2/(2/3+A))^{-1}\); one can use \(\min(t_0,t_1)\). In every contact branch put \(c=t/(2-3t)\). If \(w\) is the vector of unshifted \(P\)-to-target entries and \(e=2-\sum w_i\), the remaining conditions use
\[
 I_{\rm var}=(V-cu^2)/2,\quad Q_{\rm var}=2/q-2c,\quad
 P_{\rm var}=2/p-\|w\|^2/2-ce^2/2,
\]
with residual contacts \(IP=-(b^\mathsf T w+cue)/2\) and \(QP=-ce\). The \(KI\) edge is feasible by the support trial. Thus nonnegative residual variances and the two exact squared contact bounds suffice. A uniform branch uses \(w=(2/3,2/3,2/3)\) if \(q\le k\) and \(p\le2\). Here \(e=0\), \(Q_{\rm var}\ge0,\ P_{\rm var}\ge1/3\), and \(I_{\rm var}\ge(\sum b_i)^2/3\) from \(V\ge4-A\sum b_i\) and \(c\le1/k\le1\).

In all other contact cells, vertex maxima, coordinate lower bounds, and \(\sum b_i^2\ge(\sum b_i)^2/3\) enclose the expressions above. The minimum of the two trial shifts in the balanced cell uses a joint bound in \(\sum b_i\). Each candidate \(w\) has entries in \([0,2/3]\); its test uses \(e\ge0\), so a uniform upper bound on \(c\) and the maximum of an affine expression at the vertices bound the absolute contact. The lower bound \(I_{\rm var}\ge kVc_0/2\), \(c_0=t_0/(2-3t_0)\), follows from the identity at \(t_0\) and remains valid if the balanced trial reduces \(t\). The remaining cases use affine probability laws and four exact endpoint completions; subdivision is by longest-edge bisection of the tetrahedron. The occupancies by order seven through thirteen are \(1,3,6,10,15,21,28\); the accepted tetrahedra counts are \(1,3,6,10,19,21,39\), including 49 contact and 50 affine leaves. The greatest subdivision depth is five.

# Appendix C. Replaying the checks

The release includes exact Python standard-library programs for the three finite cases and for the elementary support census. These programs verify sufficient Gram conditions, not floating point solver optima. The earlier equitable and sharpness dependencies are separately listed in the release manifest. The manifest distinguishes verified occupancy counts from the number of boxes or tetrahedra; neither count means an unrestricted comparison or uniqueness result.

