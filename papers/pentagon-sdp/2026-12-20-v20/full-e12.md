---
title: "Ordinary Gram comparison throughout the physical E12 box"
author: "İshak Bedir Yorgancı"
date: "20 December 2026"
papersize: a4
geometry: margin=0.82in
fontsize: 10pt
colorlinks: false
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
header-includes:
  - \AtBeginDocument{\setlength{\parskip}{3pt}}
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

**Abstract.** We prove ordinary Gram comparison at the original capacity for the eleven-site E12 radial link with all its physical edge weights varying independently. A full-cap ordering of minimizing laws restricts the highest law's omissions. Contact and tangent-cut tests reduce the remaining cases to exact rational linear or Schur-ratio certificates. The result has no path-strengthened or least-order implication.

## 1. Statement and prior range

Use the E12 adjacency masks
\[
(242,773,1162,788,1033,1793,1793,773,234,234,116)
\]
with sites numbered from zero. Let \(F\) be a symmetric edge decrement table, zero on its diagonal and its nonedges, with edge entries in \([0,a]\), \(a=2-\sqrt2\). Let \(M=2I+F\), \(\lambda=\min_{p\in\Delta}p^{\mathsf T}Mp\) on the probability simplex, and \(K=M-\lambda\mathbf1\mathbf1^{\mathsf T}\).

**Theorem.** Every physical E12 table has a PSD comparison with the diagonal of \(K\) and off-diagonal entries at most those of \(K\), at its original \(\lambda\).

The comparison is equivalent to \(K\) being SPN, a sum of PSD and entrywise nonnegative matrices. A minimum-total genuine trim decreases only original edge weights, preserves copositivity at the original \(\lambda\), and exists by compactness. The comparator of such a trim compares the original. Work with the trim from now on. The previous [low-bridge comparison](https://github.com/isobed18/dots-maths/blob/6a599139c00dc7a7498723c9fd7808c615760eb2/papers/pentagon-sdp/2026-12-20-v19/full-low-bridge.pdf) handles \(F_{27}\le 1/4\); our exact strip proof includes the lower endpoint as well.

For an inverse-one law \(u\), the common mass is \(1/\lambda\) and the residual is \(g_u=Mu-\mathbf1\ge0\), zero wherever \(u_i>0\). Each mass is at most \(1/2\). An omitted degree-four vertex forces all four neighbors active and each incident decrement at least \(k=2-3a\). The degree-three vertex 4 always fills. A genuine positive edge in a minimum trim has a law exact at both endpoints, with at least one endpoint active ([Dickinson and Hildebrand, Corollary 25](https://doi.org/10.1016/j.jmaa.2016.01.063)). We use the PSD-principal and omission criteria of [Shaked–Monderer, Lemmas 3.1–3.2](https://arxiv.org/abs/1604.02172), and the one-negative-eigenvalue criterion of [Zhou, Lemma 5.4](https://arxiv.org/html/2611.38525v3#S5.SS1), in their stated copositive settings.

## 2. Full-cap order and the fill-2 census

For a tangent vector (one of coordinate sum zero), its sign cut has an optimistic lower form: take cap on crossing edges and zero on same-sign edges. The integer full-cap census at \(293/500>a\) gives 39 possibly adverse sign cuts up to reversal. Deletions 8 and 9 are strictly positive on the tangent, and their signs agree on every nonpositive tangent direction. Distinct laws differ in such a direction and therefore give a strict law order by increasing coordinate 8.

**Order lemma.** If any law omits \(j\in\{1,5,6,7\}\), the active masses at \(j\) strictly decrease in this order and all precede the omitted laws. The residuals at \(j\) strictly increase among those omitted laws.

Here is the contact argument. For a law difference \(d=v-u\) in the positive-8 orientation put \(X=d_0+d_8+d_9\). For \(j=7\), if \(d_7=y\ge0\), the exact signs give \(X>0\). If \(d_2\ge0\), row 7 increases by at least \(2y+kX\). Otherwise \(r=-d_2>0\), put \(s=(d_3)_++d_{10}\). The allowed sign masks force \(d_1,d_5,d_6\le0\) and \(d_{10}\ge0\). Subtracting the exact or one-sided contact rows 2, 3, 4, 5, 6, and 10 gives
\[
2r\le a(s+y),\qquad (1-a^2)s\le ar+a^2X.
\]
For \(j=5\), the masks with positive bit 5 force \(d_0,d_2,d_8,d_9\ge0\), \(d_1,d_3,d_6,d_7\le0\). Use \(r=-d_{10}\) when positive and \(s=d_2+(d_4)_+\); rows 1, 2, 3, 4, 7, and 10 give the same two bounds. At a departing site the earlier law is active, and at an entering site the later is active, so row 2 need not be exact for both laws. If \(y>0\), the active later row at \(j\) requires \(2y+kX\le ar\). Using \(a<3/5\), \(k>1/5\), the two displayed bounds then give \(2r\le(351/200)r\), impossible. If \(y=0\), they give \(r\le27X/115\), so the residual increases by at least \((34/575)X>0\). Zero coordinates may be assigned positive sign for this argument. The graph symmetries \(1\leftrightarrow7\) and \(5\leftrightarrow6\) finish the proof. The companion gives the detailed row sums and checks the integer signs.

It follows that the omission masks restricted to these four sites are nested. Moreover, no two distinct laws can share two of the four omissions: each such double tangent deletion is positive in all 39 exact cuts. These restrictions hold at the full physical cap, not only in the new strip.

In a non-SPN trim, each signature consists of an omission set and a nonempty positive residual set, with at least two omissions. Any repeat-eligible omission mask has two sites and hence both omitted residuals positive by the principal test. A single representative per realized signature suffices for the finite census. Two laws with zero cross energy have a midpoint law with omission intersection and residual union. Distinct signatures must also admit a compatible sign cut of the tangent difference. An admissible family has enough possible retained edge witnesses at each omitted site.

## 3. Strip with an omitted-2 law

Fix a law omitting 2 and write \(v=u_4\), \(f=F_{43}\), \(g=F_{4,10}\), \(S=f+g\), \(D=vS\). Row 4 and \(u_i\le(1-F_{4i}v)/2\) on its three neighbors give
\[
D\ge H(S)=\frac{S(2-a-S)}{4-a^2-S^2/2}.
\]
Indeed \(x-x^2v\) increases up to \(a\), so replace \(F_{40}\) by \(a\), and use \(f^2+g^2\ge S^2/2\). For any candidate lower bound \(d<1\), the numerator of \(H(S)-d\) is concave. Thus an interval lower bound follows by testing its endpoints.

If either 3 or 10 is omitted in any law, \(S\ge k\). Since 3 and 10 are neighbors of 2, its omitted contact gives \(F_{27}\ge k+aD\). The endpoints \(k,2a\) yield \(F_{27}>.2885\).

If both 3 and 10 are omitted somewhere, all their incident weights are at least \(k\). Put \(X=u_8+u_9\), \(Y=u_5+u_6\), \(T=X+Y\), \(p=ak\), \(c=1-p/2\), and \(h=4-3a^2\). Keeping their other neighbors in the active rows at 3 and 10 gives \(u_3\le(1-fv-kX)/2\) and \(u_{10}\le(1-gv-kY)/2\). Upper-bounding the three contributions to row 4 at edge cap uses the increasing function \(x-x^2v-xkX\) (or with \(Y\)); this yields \(v\ge(k+pT)/h\). The two rows 5,6 give \(cY\ge1-a-aX+pv/2\). Since \(c>a\), it follows that \(cT\ge1-a+pv/2\). Hence the rational interval check gives \(T>.453\).

Retain the two actual weights \(f,g\) in row 4 and only cap the edge to 0. Then
\[
v\ge\frac{2-a-f-g+k(fX+gY)}{4-a^2-f^2-g^2}.
\]
To bound \(D=(f+g)v\) below by \(.121\), clear the denominator. The resulting quadratic is concave separately in \(f\) and \(g\): its coefficients on their squares are \(-1+kX+.121\) and \(-1+kY+.121\), both negative. At the four corners of \([k,a]^2\), use \(fX+gY\ge.453\min(f,g)\). The companion checks these positive corner differences exactly. The omitted-2 contact now yields \(F_{27}\ge k+a(D+kT)>.3779\). Thus only one of the two companion omission types can occur in the strip.

There is also a useful full-cap principal closure: a law with omission set \(\{2,5,6\}\) and only positive residual 2 makes the principal deletion of 2 PSD. In the exact deletion-2 cut census, neither remaining omitted coordinate can be opposite in sign to the other along a negative tangent vector. Centering along the law, reversing the vector if necessary, and translating into the orthant would contradict copositivity. The PSD-principal criterion applies.

## 4. Exact strip verification

At the upper bridge cap \(3/8\) and lower bridge cap \(1/4\), the omitted-2 branch has 69,905 necessary families after the edge-witness test. The principal rule removes 170 of them; outward contact bounds leave 531. Oriented pair differences leave 15, and half-box cut refinement leaves 11, all excluded by exact linear certificates.

For the all-fill-2 branch the ordering and support tests give 29,568 witness-feasible families and 6,524 survive the first contact contraction. The signed difference and cut refinements give 1,056 and 347 respectively. Of these, 343 are excluded by exact nonnegative integer row combinations, and one by the principal test. Directed bound refinements and exact row exclusions leave two pair families. The verifier regenerates every necessary interval box. Directed ratio arithmetic is outward, pessimistic contacts are bounded by interval products, and an exact positive optimistic cut excludes the corresponding half-box. Convex combinations of single-edge positive cut pencils justify the linear deficit budgets, as in the low-bridge proof. Stored integer multipliers are checked against the regenerated rows; no optimizer is invoked during replay.

**Last two pairs.** Normalize the positive and negative halves of a nonzero tangent difference to sum to one. For a surviving sign and omission chart the optimistic tangent quadratic form, with coordinate 8 as scale, has positive definite unanchored block \(A\). In those coordinates write it as \(x^{\mathsf T}Ax+2s b^{\mathsf T}x+s^2c\), where \(s=d_8>0\). Completing the square bounds each linear coordinate of \(x/s\) by the center \(-A^{-1}b\) and the corresponding support radius of the ellipsoid with squared radius \(b^{\mathsf T}A^{-1}b-c\). The verifier calculates rational outer intervals for these bounds and applies them as homogeneous ratio inequalities, together with the signed contact rows and deficit budgets. All 12 remaining sign systems have strict exact Farkas certificates.

The union of this strip and the earlier low-bridge range proves the uniform part of the theorem.

## 5. Full-cap highest-law restriction

In a non-SPN trim, only the highest law in the order by vertex 8 can omit a member of \(\{1,5,6,7\}\). By nesting and graph symmetry, it suffices to exclude repeated omission of 7 and of 5.

Suppose two distinct laws omit 7. The lower one fills its four neighbors and site 4. The deletion-7 cut census forces the difference toward the higher law to be strictly negative at 1, 5 and 6; ties are precluded by their double deletions with 7. Thus the lower law fills these three sites. If it also omits 3, the higher fills 3 by the strict double-deletion test. The cuts allowing that increase reduce to one pencil on deletion 7. Its optimistic lower form is strictly positive, since the two same-sign edges \(3,8\) and \(3,9\) each have weight at least \(k\). Hence in a non-SPN trim the lower law omits precisely \(\{7,10\}\), with both residuals positive, and the higher fills 10. For repeat omission of 5, the deletion-5 cuts force the lower law to fill 1, 3, 6 and 7 in addition to its neighbors and 4. Thus it omits precisely \(\{2,5\}\), with both residuals positive, and the higher fills 2 by the strict double-deletion test.

For each of these two ordered-pair problems, the higher law has 137 possible omission/residual signatures. Directed intervals, half-box tests and cuts leave one and four distinct terminal boxes, respectively; each has an exact rational infeasibility certificate. If a lower law omitted one of the four ordered sites, nesting would make the highest omit it again. This proves the restriction throughout the physical box.

## 6. Full high-strip closure

Apply the restriction to the strip from \(.35\) to the physical cap. It overlaps the interval already settled in Section 4. Initial contact contraction yields 29,753 boxes, then signed differences and half-box tests leave 3,190 and 1,285. None of the latter contains an omitted-2 law. Exact linear combinations remove another 1,159 boxes, and principal tests leave 108. We give the remaining mathematical reductions explicitly.

**Paired negative directions.** In a non-SPN trim the copositive matrix \(K\) has at least two strictly negative eigenvalues, by the one-negative criterion. For two positively coupled simplex laws \(L<H\), let \(\alpha=L^{\mathsf T}KH>0\). Their two-dimensional span has one negative and one positive direction. Its \(K\)-orthogonal complement therefore contains an \(x\) with strictly negative energy. Its coordinate sum \(t\) is nonzero: otherwise it would be tangent and orthogonal to the strictly negative tangent \(H-L\), which is impossible on an index-one tangent space. Orient so \(t>0\). Then
\[
y=x-tL,\qquad w=tH-x
\]
are negative tangent vectors with the same energy as \(x\). They are on the same positive-8 sheet: \(y^{\mathsf T}K(-w)=x^{\mathsf T}Kx+t^2\alpha\), so \(y,-w\) cannot lie on the same sheet by the reverse Lorentz inequality, and \(y+w=t(H-L)\) gives the orientation. Moreover \(y\) is orthogonal to \(KL\) and has negative product with \(KH\), while \(w\) is orthogonal to \(KH\) and has positive product with \(KL\). Each must have mixed signs on the omissions of its orthogonal law: otherwise a sign reversal and translation along that law contradict copositivity. These are necessary conditions on the sign masks, with zero coordinates free to receive either bit.

**Three ordered laws.** For simplex laws \(L<Z<H\) with all three cross energies positive, write \(\beta=L^{\mathsf T}KZ\), \(\gamma=H^{\mathsf T}KZ\), and \(\alpha=L^{\mathsf T}KH\). Put \(d=Z-L,e=H-Z\). These are on the same Lorentz sheet and \(d^{\mathsf T}Ke<0\), so \(\alpha>\beta+\gamma\). The vector \(x=(\alpha/\gamma-1)e-d\) is on the positive-8 sheet, has energy \(-2\alpha\beta/\gamma\), is orthogonal to \(KH\), and has positive product with \(KL\). It is positive on sites omitted by \(Z\) but not by both outer laws, negative on sites omitted by both outer laws but not by \(Z\), and zero at all common omissions. The vector \(y=(\alpha/\beta-1)d-e\) gives the reversed forced signs, is orthogonal to \(KL\), and has negative product with \(KH\). Both statements follow by direct expansion; testing these necessary signs leaves 95 families.

**Repeated-support endpoint.** A zero cross between distinct normalized laws makes their entire segment consist of laws. In particular, when the omission intersection is \(\{3,10\}\), the open segment has those omissions. Extend its affine line of laws backward in the increasing-8 order until the first extra zero coordinate or vanishing omitted residual. Such a boundary is reached because the simplex is bounded and the direction is nonzero. A vanishing omitted residual while the omission set is still \(\{3,10\}\) would prove SPN by the two-omission criterion. The exact deletion-\(\{3,10\}\) signs force strictly positive direction at 0, 8 and 9, strictly negative at 1, 5, 6 and 7. No extra omission at 2, 4, 8 or 9 can accompany the omitted degree-four sites, by their incident contacts. The only possible extra omission at the backward boundary is therefore 0. The family must contain the signature with omission set \(\{0,3,10\}\). This removes nine of the 95 families.

**Final arithmetic.** Three successive rounds of directed rational bounds and exclusions leave 36, 30, and 29 families, respectively. If a law has one positive residual at site \(i\), a hypothetical non-SPN table must have a negative vector on the deletion of \(i\). Centering at that law forces mixed signs on the other omissions by copositivity, so its optimistic pencil adds a necessary half-box and deficit-budget test. This leaves six exact linear exclusions and three families without a singleton residual. The latter have twenty compatible signed Schur-ratio systems; all have exact rational infeasibility certificates, using the method of Section 4.

This completes ordinary Gram comparison for the E12 parent throughout its independent physical box. It does not give path-strengthened comparison, cover every eleven-site link, or settle the least order of ordinary failure.
