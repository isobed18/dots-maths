---
title: "Original-capacity Gram comparison on the eleven-site E25 radial link"
author: "İshak Bedir Yorgancı"
date: "20 December 2026"
papersize: a4
geometry: margin=19mm
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
fontsize: 10pt
colorlinks: false
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

**Abstract.** We prove ordinary Gram comparison for one eleven-vertex maximal triangle-free link with independently varying physical angles. The comparison dominates every input distance at the original simplex capacity. Two twin vertices order the optimizing mass laws even though the adverse sign regions are disconnected. A finite certificate based on retained-edge witnesses and signed principal forms settles the terminal supports.

# Statement

Let \(G\) have labels \(0,\ldots,10\) and adjacency masks
\[
(466,1541,202,276,1545,1408,1541,549,553,466,114).
\]
Bit \(j\) of mask \(i\) denotes the edge \(ij\). Put \(a=2-\sqrt2\) and assign independent genuine coefficients \(U_{ij}\in[0,a]\), with zero diagonal and zero nonlink coefficients. Set \(J=\mathbf1\mathbf1^{\mathsf T}\), \(M=2I+U\), \(D=2J-M\), and
\[
\lambda=\min_{p\in\Delta}p^{\mathsf T}Mp,\qquad
C=\max_{p\in\Delta}p^{\mathsf T}Dp=2-\lambda,
\]
where \(\Delta\) is the probability simplex.

**Theorem.** There exists \(R\succeq0\) with \(R_{ii}=1\) and \(C(1-R_{ij})\ge D_{ij}\) for every pair \(i,j\).

Equivalently, \(K=M-\lambda J\) is SPN, a sum of a positive semidefinite matrix and an entrywise nonnegative matrix. In an SPN decomposition move the diagonal of the nonnegative term to the PSD term, then divide the PSD term by \(C>0\). The converse uses \(K-CR\ge0\) entrywise. The enlarged distance table has simplex maximum exactly \(C\) by domination and the Gram inequality.

The entries of \(D\) are distances between unit-radius cone sites with independent link angles in \([\pi/2,\pi]\): two or more link edges have angular length at least \(\pi\) and give the truncated nonlink distance 2. The link is triangle-free. We do not impose triangle inequalities on the output table or exact equality on its structural long pairs.

# Minimal trim and twin order

Hold \(\lambda\) fixed and minimize the sum of genuine coefficients among coordinatewise decreases that preserve copositivity of \(K\). Compactness gives a minimizer; restoring the original coefficients only adds nonnegative slack. A normalized zero law \(u\) satisfies \(u\ge0\), \(\mathbf1^{\mathsf T}u=1/\lambda\), and \(u^{\mathsf T}Ku=0\). Its residual \(g_u=Ku=Mu-\mathbf1\) is nonnegative and vanishes on its support, so \(u_i\le1/2\). Every retained edge has a zero law exact at both endpoints and active at one or both, by Dickinson and Hildebrand, Corollary 25. Consequently a sole law has zero residual: a positive residual at an omitted vertex would require a retained incident edge with a different exact witness.

Use the outward cap \(A=293/500>a\). An omission requires at least four active genuine neighbors, since three contacts contribute at most \(3A/2<1\). Sites 3 and 5 necessarily occur in every law. An omitted degree-four site forces all four genuine coefficients to be at least \(2-3A=121/500\). Twins 0 and 9 have common neighborhood \(H=\{1,4,6,7,8\}\).

For a sign assignment of a zero-sum vector put \(A\) on genuine crossing pairs and zero on same-sign pairs, with diagonal 2. This lower-bounds the energy in the indicated orthant. The exact sign-wall census has 56 adverse masks, 84 walls, two 26-mask components and four isolates. The twins agree in sign in every adverse mask; there are 28 masks with both twins negative, including the isolated masks 374 and 1482. A nonzero nonpositive physical tangent has a genuine crossing with nonzero product, and hence strictly negative outward energy under every assignment of its ties. Both twin signs must therefore be strict and concordant. In particular there is no nonzero nonpositive vector with either twin coordinate zero, so the tangent cannot have a two-dimensional nonpositive subspace.

Distinct laws have nonpositive secant energy, since \((x-q)^{\mathsf T}K(x-q)=-2x^{\mathsf T}Kq\le0\). Either twin mass orders the laws strictly in the same order. A unique terminal law exists by compactness, and any law omitting either twin is terminal. A true kernel law translates any vector onto the tangent without changing energy, giving at most one negative eigenvalue. More generally, for a law with nonzero residual supported only on twins, translate vectors in \(g_q^\perp\) along \(q\). They remain in \(g_q^\perp\) with the same energy. Strict concordance excludes nonzero nonpositive tangent directions in this hyperplane, again giving at most one negative eigenvalue. Apply the SPN criterion of Zhou, Lemma 5.4, for the copositive matrix.

# Terminal cover

By Shaked-Monderer, Lemmas 3.1–3.2, a law in a non-SPN matrix must omit at least two labels, and two omissions require two positive residuals. The structural degree screen gives 44 labeled possible omission sets in 24 graph orbits. Testing common-zero tangent sections and degree-four floors across the 28 oriented signs leaves 28 labels with no possible predecessor and 16 labels in nine remaining orbits. The former give a sole law if terminal. The latter are listed below; these are omission masks, not sign masks or residual supports.

| Omitted twins | Terminal representatives | Main closing mechanism |
|:--|:--|:--|
| None | 20, 260, 1028, 1284 | Retained-edge witnesses, actual principal translation, or empty contact cover |
| One | 5, 1029 | Signed repair and singleton principal checks |
| Both | 513, 517, 1541 | Twin-residual hyperplane or signed repair |

For 513 the residual is supported on the twins. For 20 and 260 a required retained-edge witness cannot precede the terminal law: the exact relevant covers at sites 2 and 8 are empty. The interval cover for 1284 contracts all 1,805 canonical charts away. These are exclusions of necessary conditions, not claims that any surviving outer chart is realized.

For 1028, the omitted sites 2 and 10 both have positive residual and each of their incident edges needs a witness. Seven paired comparisons connect all eight edges. In each comparison, all 26 distinct-witness cases are excluded by exact integer certificates. Thus all witnesses coincide. Their common law fills both twins and is exact on the incident-edge endpoints, so its only possible positive residual is at 8. The actual 8-deleted principal therefore has the restricted law as kernel. A negative vector can be centered along it onto the tangent; unless the remaining omissions have mixed signs, orient it and translate further to obtain a nonnegative vector of negative energy, contrary to copositivity. Among 41 labeled predecessor cases, the exact mixed-sign tests leave two reflected exceptions, excluded by a single canonical contact certificate. The actual principal is PSD and Lemma 3.1 applies.

# Signed repairs

For the remaining mixed cases, the contact cover supplies an earlier witness \(x\) whose positive residual is supported in \(H\), all filled by \(q\). Put \(T=g_x^{\mathsf T}q=g_q^{\mathsf T}x>0\) and
\[
N=(g_xg_q^{\mathsf T}+g_qg_x^{\mathsf T})/T .
\]
Then \(K-N\) kills both laws. Its genuine coefficients never increase, and its exact rows at both laws restore the \(121/500\) genuine floors at degree-four omissions: each of the other three genuine terms contributes at most \(A/2\), and synthetic terms are nonpositive.

On the zero-sum slice \(z_0=0\), the synthetic correction is a convex combination of one-source corrections. At source \(i\) the simultaneous magnitudes are \(g_{q,j}/q_i\), weighted by \(\theta_i=g_{x,i}q_i/T\) with \(\sum_i\theta_i=1\). Cap polygons constrain the individual magnitudes and their sum where two occur. For each vertex of a polygon the verifier checks positive definiteness of the corresponding signed tangent lower envelope, ignoring opposite-sign synthetic decreases, which only help the form. The actual revised genuine coefficients stay within every applicable genuine box. Convexity gives positivity on the whole slice. The two kernels \(q\) and \(x-q\) center arbitrary vectors onto the slice, since \(x_0>q_0=0\). Hence \(K-N\succeq0\), proving SPN.

- **5 and 1029.** Exact base exclusions reduce 629 charts to 433 and 1,426 to 1,120. The mixed branches use 255 and 738 exact ratio certificates respectively. In 1029 a singleton residual at 0 is covered by the twin hyperplane. For singleton 2 or 10, an actual-principal translation leaves one antipodal pair of mixed cuts; two contact-dependent cap banks with 5 and 19 vertices complete the check.
- **517 and 1541.** Retained links from the positive special residual to its degree-three neighbor require an earlier exact witness there. Nine contact exclusions leave \(H\) as the possible residual source set. The signed repair uses individual caps .689 and a coupled cap 1.1 for the two special destinations, with 28,160 exact signed forms.

The supplement gives the cap inequalities and certificate identities. Every integer certificate is checked against regenerated directed outward bounds and exact contact rows, without a numerical optimization solver. All terminal cases are now excluded for a hypothetical non-SPN trim. Restoring the original coefficients proves the theorem.

# References and replay

- P. J. C. Dickinson and R. Hildebrand, [Considering copositivity locally](https://optimization-online.org/2014/04/4315/), Corollary 25.
- N. Shaked-Monderer, [SPN graphs: when copositive = SPN](https://arxiv.org/abs/1604.02172), Lemmas 3.1–3.2.
- H. Zhou, [Asymptotic spectral geometry and the complexity of tensors](https://arxiv.org/html/2611.38525v3#S5.SS1), Lemma 5.4 for the copositive criterion only.
- [House of Graphs maximal triangle-free census](https://houseofgraphs.org/MTF), for the graph family.

The companion archive replays the exact computations using Node.js, Python and standard shell utilities. This result raises the verified eleven-site ordinary cover to 55 of 61. The first ordinary failure remains bracketed between orders 11 and 13, and the path-strengthened threshold is unchanged. No arbitrary eleven-site metric comparison is asserted.
