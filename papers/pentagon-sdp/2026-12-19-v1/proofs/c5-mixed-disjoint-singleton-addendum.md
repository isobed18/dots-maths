# A mixed disjoint charged-pair comparison in pentagon cones

19 December 2026. Addendum to [Two charged short pairs with singleton sources](c5-two-short-pairs-singleton-sources.md).

**Theorem C.** Consider a pentagon of five nonempty clone classes at unit radius with independent fine decrements in \([0,2-\sqrt2]\). Suppose one selected potential short pair joins an original singleton to a nonsingleton class, and the other selected potential short pair joins two other original singleton classes. Through thirteen sites a single ordinary SDP table matches every long pair and dominates both selected short pairs at the original normalization. Other short pairs are unconstrained. No path statement is made.

Use long cyclic order and reflect to make the first paid pair \(I\)–\(v\), where \((I,K,J,Q,P)=(0,1,2,3,4)\) and \(v\in J\). The second pair is \(K\)–\(Q\) or \(K\)–\(P\): it must avoid \(I,J\), and \(Q\)–\(P\) is long. Split \(v\) from the nonempty remainder \(J'\), of size \(|J|-1\). Keep \(v\)–\(J'\) long, as well as \(v\)–\(K\) and \(v\)–\(Q\). Label the paid decrements \(b,c\), and inflate all uncharged potential short coefficients when selecting the trial law to \(A=577/985>2-\sqrt2\), as in the main note. A feasible trial gives \(t\ge\lambda\), where \(\lambda\) is the shift of the actual fine matrix. A PSD quotient completion with diagonals \(2/m_i-t\), exact long entries \(-t\), and paid entries at most \(b-t,c-t\) suffices: lift the quotient, add the within-class contrasts, and add \((t-\lambda)J_{\mathrm{all}}\), with \(J_{\mathrm{all}}\) the all-ones matrix. This preserves the required long entries at exactly \(-\lambda\).

## The two completion patterns

**\(K\)–\(Q\), contact branch.** The trial on \(K,Q,J\) with equal \(K,Q\) masses has
\[
t(c)=\left(|J|/2 +(1+c/2)^{-1}\right)^{-1}.
\]
The corresponding shifted principal, before splitting \(J\), is PSD: the \(K-Q\) contrast has eigenvalue \(2-c\), and the complementary two-mass quadratic has Schur determinant zero. Splitting \(J\) adds the PSD mass contrast \(\operatorname{diag}(2/m_\ell)-(2/|J|)\mathbf1\mathbf1^\mathsf T\) on the pieces. After eliminating \(v\), the resulting triangle \(K,J',Q\) is therefore PSD. An extension to \(I,K,Q\) constrains the same missing original entry \(I\)–\(Q\) as the original clique \(I,P,Q\) (the eliminated \(v\) shift is restored in that entry). Their two exact Schur intervals need only intersect. Glue via the common PSD principal, then restore \(v\). The interval checker evaluates this over the whole parameter square, not only its corners.

**Affine branches.** In every remaining occupancy box the verifier finds one nonnegative normalized trial law and uses its affine energy \(t(b,c)\). It keeps this same function over the entire box. For \(K\)–\(Q\) it uses the \(K,J',Q\) Schur triangle to choose a \(K\)–\(Q\) entry at most \(c-t\), checks the two intersecting \(I\)–\(Q\) intervals, and glues as above. For \(K\)–\(P\), choose the \(K\)–\(Q\) entry common to its allowed interval in the residual \(K,J',Q\) triangle and in the original \(K,P,Q\) triangle. The original remaining four-clique on \(I,K,P,Q\) now restricts \(I\)–\(Q\); this interval is calculated by eliminating the two-pivot principal \(K,P\). Intersect it with the residual \(I,K,Q\) interval, and glue along \(I,K,Q\). The four-clique condition is needed, not merely the cycle conditions. At a corner the verifier is allowed to take stricter decrements on either paid pair, but does not change \(t\). Affine interpolation of the four corner matrices preserves PSD, all long equalities, the prescribed affine diagonal, and both paid inequalities.

Gram gluing uses an isometry on the span of the shared principal vectors, so does not require the common matrix to be invertible. The only pivots inverted in the formulas are tested positive. This is a specialized comparison at prescribed normalization, using the prior PSD completion machinery of [Laurent](https://doi.org/10.1016/0024-3795(95)00741-5); it is not a new generic completion theorem.

## Exact coverage

There are 36 compositions in each chart: one through eight for total order six through thirteen. The \(K\)–\(Q\) case has 24 contact and 12 affine certificates; the \(K\)–\(P\) case has 36 affine certificates. In the independent replay a different grid of rational trial entries and an explicit two-pivot inverse gave all the same box counts. The [canonical verifier](../repro/c5-mixed-disjoint-singleton-through13.py) uses exact rational interval/square tests and the [replay helper](../repro/c5-common-singleton-mixed-through13.py). The square cap above safely contains the physical fine domain. See the [replay manifest](../REPRODUCIBILITY.md) for both digests.

This complements the shared-singleton and distinct singleton-to-nonsingleton statements. It does not claim all arbitrary pairs, any all-pairs domination, or a change to the eleven-to-thirteen ordinary first-failure bracket.
