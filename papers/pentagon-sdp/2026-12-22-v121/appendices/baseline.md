# Baseline: five bipartite and 34 nonbipartite parents

Let \(M=2I+U\), with triangle-free support and \(0\le U_{ij}\le a=2-\sqrt2\), and put \(\lambda=\min_{z\in\Delta}z^TMz\), \(K=M-\lambda J\). A probability zero \(\mu\) of \(K\) has residual \(K\mu\ge0\), exact on its positive support; active rows give \(\mu_i\le\lambda/2\). A minimum genuine trim decreases only positive link coefficients, preserves \(\lambda\), and is irreducible at every retained edge. [Dickinson–Hildebrand, Corollary 25](https://doi.org/10.1016/j.jmaa.2016.01.063) gives an exact-at-both-endpoints zero for such an edge, with an endpoint active. Thus an edge cannot survive the trim if every zero has strictly positive residual at one endpoint or the other.

## Parent census and smaller orders

The [Brinkmann–Goedgebeur–Schlage-Puchta census, Table 1](https://arxiv.org/pdf/1208.0501#page=12) gives 61 maximal triangle-free graphs at order eleven. Every maximal bipartite graph is complete bipartite: the five shores are \(1+10,\ldots,5+6\). A shortest odd cycle of a nonbipartite maximal parent has length five: otherwise positions zero and three on that chordless cycle need a common neighbor, producing a five-cycle. Mark its cycle, order the outsiders by their independent cycle neighborhoods, and enumerate outside edges subject to triangle-freeness and maximality. Complete adjacency-preserving isomorphism testing, using degree, neighboring-degree, and common-neighbor invariants only for pruning, gives 3,346 marked candidates and 56 representatives. The edge histogram is \(17{:}4,18{:}2,19{:}2,20{:}10,21{:}12,22{:}10,23{:}6,24{:}3,25{:}5,26{:}2\). E1–E56 are the ordered masks in the replay. A triangle-free support extends on the same labels to a maximal parent with zero coefficients on the added links.

Padding a smaller table by \(k\) isolated labels gives \(M^+=M\oplus2I_k\) and \(\lambda^+=\lambda/(1+k\lambda/2)\) by minimizing over the total padded mass. For the entrywise nonnegative map \(L=[I;(\lambda/2)\mathbf1_k\mathbf1_n^T]\) we have
\[
L^T(M^+-\lambda^+J)L=M-\lambda J.
\]
The difference from \(M\) is the scalar coefficient \(k\lambda^2/2-\lambda^+(1+k\lambda/2)^2=-\lambda\) times \(J\). Nonnegative congruence preserves SPN, so the eleven-site conclusion includes smaller orders at their own capacities.

## Bipartite parents

Write \(M=\left(\begin{smallmatrix}2I&U\\U^T&2I\end{smallmatrix}\right)\). Work in a minimum genuine trim, with cross matrix \(C\). A strictly positive zero is a null vector and makes \(K\) PSD by translation into the nonnegative orthant. Zeros are a lattice for the order in which first-shore coordinates decrease and second-shore coordinates increase. For two zeros take minima on one shore and maxima on the other, paired with the complementary choices. The diagonal-energy sum is unchanged and the cross-energy sum does not increase by rearrangement. The new masses \(m_1,m_2\) sum to two; the sum of raw energies is at least \(\lambda(m_1^2+m_2^2)\ge2\lambda\). Thus both masses are one and both new vectors are zeros. Compactness and finitely many lattice operations give simultaneous coordinate extrema, within each pure family or within a common-full-shore set.

If every zero covers the first shore, choose the extremum minimizing there and maximizing on the second shore. Each omission of this law is universal and its residual is minimal there. If positive, it would rule out an exact witness at every retained incident edge, a contradiction. Thus this is a null law. If the raw block were indefinite, a nonnegative top singular pair with opposing signs on its shores would give a negative raw direction. Orient the negative coordinates on the full shore, add a large multiple of the null law, and contradict copositivity of the centered form. Hence the raw block is PSD; centering by its null law proves \(K\succeq0\).

### Smaller shore of size at most four

No zero can omit both one smaller-shore and one larger-shore vertex: the latter would have at most three live contacts, contributing at most \(3a\lambda/2<\lambda\). If both pure families occur, choose their separate extrema \(\mu,\nu\), respectively full on the smaller and larger shores, minimizing on the full shore and maximizing on the opposite shore. These families are compact when there is no full-support zero: each is characterized by at least one omission on its opposite shore. Write \(b=(K\nu)_{\rm small}\) and \(c=(K\mu)_{\rm large}\). Positive residuals \(b_i,c_j\) force \(C_{ij}=0\), since every family member in the respective pure family omits and pays that endpoint. The missing link then leaves \(j\) with at most three possible contacts, contradicting \(c_j>0\). By reciprocity \(\mu^TK\nu=\nu^TK\mu\) and positivity on each other's residual coordinates, both residuals vanish. Their sum is a strictly positive null vector. Together with the common-full-shore argument, this proves the four bipartite parents with smaller shore at most four.

### Shores five and six

With no mixed zero, again use the common-full-shore argument if applicable. If both pure families occur and the reciprocal cross totals are nonzero, then the positive rectangle \(\operatorname{supp}b\times\operatorname{supp}c\) is zero in \(C\). A positive column residual cannot have two such zero contacts among five, so \(\operatorname{supp}b=\{i\}\). Decrease \(C_{ij}\) by \(c_j/\mu_i\) for every \(c_j>0\), allowing signed entries on this row. Both pure laws become kernels, by equality of their cross totals. Deleting \(i\) leaves the original unchanged principal block and the restricted null law \(\nu\), full on the larger shore. The singular-pair translation above makes that block PSD. Shift any test vector by a multiple of the other repaired kernel \(\mu\) to set coordinate \(i\) to zero; this proves the whole repair PSD. Zero reciprocal totals instead give a positive null law directly.

If a mixed zero occurs, omitted pressure and the mass cap force four active smaller-shore sites and \(N=4\) or 5 active larger-shore sites. Scale active masses \(x,y\) by \(1/\lambda\), and call their cross matrix \(U_0\). Both sums are at least \(1/a\); the active equations bound row sums by \(Na-4x_i\) and column sums by \(4a-4y_j\). Set \(A=293/500>a,\ k_0=207/1000<1/a-3/2,\ z_0=1707/1000<1/a\) and \(S=A(4NA-4z_0)\). Then \(\|U_0\|^2\le S<4\). The squared row and column bounds are at most \(Q_R,Q_C\), given by their values on \((k_0,1/2,1/2,1/2)\), prefixing zero for the \(N=5\) column list. Convexity and coordinatewise decrease on the relaxed mass polytope justify these extremal lists. The same-shore active inverse blocks are nonnegative with entry sums at most
\[
L=2+\frac{Q_C}{2(4-S)},\qquad R=N/2+\frac{Q_R}{2(4-S)} .
\]
For instance the left inverse block is \(I/2+U_0(4I-U_0^TU_0)^{-1}U_0^T/2\); the opposite block is entrywise nonpositive by its geometric series. The exterior raw Schur form has nonnegative cross block and positive same-shore blocks. The exact lower bounds checked are
\[
\begin{array}{c|cc}
N&2-A^2R&2-(6-N)A^2L\\ \hline
4&88640132597/78339750000&10300382597/39169875000\\
5&5595228393/70830500000&2791132597/35415250000 .
\end{array}
\]
Thus it is strictly copositive on the exterior orthant. A difference from the mixed law to a second zero has nonnegative exterior coordinates and would have strictly positive completed raw energy, contrary to the secant of normalized zeros. The mixed law is unique and by irreducibility null. Lowering only the cross block between opposite omitted labels zeros the Schur cross block without disturbing the null law. The new raw form is PSD, and centering at the law gives the shifted PSD comparison. There is no path assertion for this asymmetric repair.

## Thirty-four generic nonbipartite parents

For any fixed tangent vector with \(\mathbf1^T z=0\), its least raw quadratic value over the box uses cap on opposite signs and zero on same signs. This also applies on a coordinate deletion. Use the 1,024 complementary sign cuts over \(\mathbb Q(\sqrt2)\). A site is *stable* when all its deletion tangents are strictly positive; only degree-four-or-higher labels can be omitted.

**Residual-supported criterion.** Suppose one stable site exists and one zero \(\mu\) has residual \(g\) supported on stable sites. If the tangent is PSD, \(K-g\mathbf1^T-\mathbf1g^T\) is PSD by centering along \(\mu\). Otherwise a strict deletion implies exactly one negative direction and no tangent kernel. In coordinates \((z,t)\) the negative set of the tangent form \(\|z\|^2-t^2\) has two Lorentz sheets; each stable coordinate has fixed nonzero sign on each sheet. If the supported signs on one sheet are mixed, centering a nonnegative vector along \(\mu\) leaves the residual-support coordinates nonnegative, so it cannot enter either sheet. The centered matrix is therefore copositive, with at most one negative eigenvalue, and is SPN by [Zhou, Lemma 5.4](https://arxiv.org/html/2611.38525v3#S5.SS1). Otherwise orient the sheet so \(g^Ty\ge0\), including the empty residual. Write \(g^Ty=b^Tz+\eta t\); then \(\eta\ge\|b\|\). With \(x=s\mu+y\),
\[
x^TKx=\|z+sb\|^2-(t-s\eta)^2+s^2(\eta^2-\|b\|^2).
\]
Thus \(K\) itself is copositive with at most one negative eigenvalue. Restoring the subtracted nonnegative term in the first and mixed cases proves the criterion.

Apply this directly when every eligible deletion is stable. With one eligible exception \(p\), if no zero has stable-supported residual then every zero pays \(p\); any retained incident edge (one exists by its pressure) contradicts irreducibility. For E48 the exceptions are labels 2 and 3, adjacent, with label 3 of degree four. They cannot both be omitted. If one is universally omitted, the single-paid-site argument applies in the absence of a stable-supported residual. Otherwise in that absence some law omits 3 and forces retention of all its four links, including 2–3; every zero pays one of these two endpoints, again a contradiction.

The exact partition is:
- Full strict tangent: E1, E17–E20, E23–E24, E41, E46–E47, E53–E56.
- All eligible deletions stable: E2, E5, E6, E21, E27, E29, E40, E43–E45, E52.
- Single unstable site: E8 (3), E22 (8), E28 (0), E31 (2), E42 (10), E49 (3), E50 (2), E51 (3).
- E48 by its adjacent exceptional pair.

Run replay/check-baseline.py. It regenerates the pinned census and full ordered-field outputs, independently tests adjacent-difference tangents and the unstable eligible deletion unions, and runs replay/check-bipartite-five-six-mixed.py for the four mixed-law Schur margins. The 34 nonbipartite and five bipartite parents are disjoint from the 22 bespoke nonbipartite parents.
