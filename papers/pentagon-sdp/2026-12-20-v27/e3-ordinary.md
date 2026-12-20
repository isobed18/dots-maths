---
title: "Ordinary Gram comparison on the eleven-site E3 radial link"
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

**Abstract.** For one eleven-vertex maximal triangle-free link, we prove ordinary Gram comparison throughout its independent physical angle box. The comparison dominates all input distances at the original simplex capacity. A strict sign-wall order supplied by two twin vertices reduces the proof to terminal supports. Their finite contact certificates use rational intervals and exact integer verification.

# Statement

Let \(G\) have labels \(0,\ldots,10\) and adjacency masks
\[
(114,389,1546,404,1545,1793,1793,1546,106,244,244).
\]
Bit \(j\) of mask \(i\) denotes the edge \(ij\). Put \(a=2-\sqrt2\); assign independent genuine coefficients \(U_{ij}\in[0,a]\), with zero diagonal and zero nonlink coefficients. Set \(J=\mathbf1\mathbf1^{\mathsf T}\), \(M=2I+U\), \(D=2J-M\), and
\[
\lambda=\min_{p\in\Delta}p^{\mathsf T}Mp,\qquad
C=\max_{p\in\Delta}p^{\mathsf T}Dp=2-\lambda ,
\]
where \(\Delta\) is the probability simplex.

**Theorem.** There exists \(R\succeq0\) with \(R_{ii}=1\) and \(C(1-R_{ij})\ge D_{ij}\) for every pair \(i,j\).

Equivalently, \(K=M-\lambda J\) is SPN, a sum of a positive semidefinite matrix and an entrywise nonnegative matrix. In an SPN decomposition move the diagonal of the nonnegative term to the PSD term, then divide the PSD term by \(C>0\). The converse uses \(K-CR\ge0\) entrywise. The enlarged distance table has simplex maximum exactly \(C\) by domination and the Gram inequality.

The entries of \(D\) are unit-radius cone distances with independent link angles in \([\pi/2,\pi]\). A path of two or more link edges has angular length at least \(\pi\) and gives the truncated nonlink distance 2; triangle-freeness gives the link cycle condition. No triangle constraints are imposed on the output table, and no exact matching of structural long pairs is required. This is ordinary comparison for one graph, not a classification of all eleven-site metrics or a path-strengthened result.

# Trim and terminal order

Hold \(\lambda\) fixed and minimize the sum of the genuine coefficients among coordinatewise decreases that preserve copositivity of \(K\). Compactness gives a minimizer, and restoring the genuine coefficients adds entrywise nonnegative slack. A normalized zero law \(u\) satisfies \(\mathbf1^{\mathsf T}u=1/\lambda\), \(u\ge0\), \(u^{\mathsf T}Ku=0\). Thus \(g_u=Ku=Mu-\mathbf1\ge0\), vanishing on the support, and \(u_i\le1/2\). Every retained edge has a zero law exact at both endpoints and active at one or both, by Dickinson and Hildebrand, Corollary 25. Consequently a sole law is a true kernel: a positive residual would force an omitted site to have a retained incident edge that needs another witness.

Use the outward coefficient \(A=293/500>a\). The degree-five twins \(9,10\) have common neighborhood \(H=\{2,4,5,6,7\}\). The other nine vertices have degree four. An omission requires at least four active retained neighbors; a degree-four omission forces every incident coefficient to be at least \(2-3A=121/500\). This follows by bounding the other three contributions by \(3A/2<1\). We use the principal and two-omission criteria of Shaked-Monderer, Lemmas 3.1–3.2, and the one-negative-eigenvalue SPN criterion of Zhou, Lemma 5.4.

For a sign assignment of a zero-sum vector, put \(A\) on genuine crossing pairs and zero on same-sign pairs, with diagonal 2. This lower-bounds the tangent energy. A cut is adverse when its outward form is not positive definite, and two adjacent adverse cuts are joined only when their common coordinate-zero wall is also adverse. The exact wall census has 70 adverse cuts and 114 walls, with two 35-cut components exchanged by reversal. In the component of cut 116 both twins are negative. A nonzero nonpositive physical tangent vector necessarily has a genuine crossing with nonzero product, so it tests strictly negative at the outward cap. This holds under every tied sign assignment and all tie flips stay in one component. The twins therefore have nonzero, concordant signs. The tangent cannot have a two-dimensional nonpositive subspace: a semicircle in such a subspace would connect opposite orientations. In particular its second eigenvalue is positive.

A secant of distinct laws has nonpositive tangent energy, since \((x-q)^{\mathsf T}K(x-q)=-2x^{\mathsf T}Kq\le0\). Thus the laws are ordered by either twin mass and agree strictly in the order; compactness supplies the unique terminal law. Any law omitting a twin is terminal. A true kernel law allows centering onto the tangent and hence gives SPN by the one-negative criterion.

# Terminal support cover

For a residual supported on the twins, centering along its law sends the hyperplane orthogonal to that residual into the zero-sum tangent section. The twin-sign property precludes a nonzero nonpositive vector there. This again proves SPN by the one-negative criterion. A weighted version used below is
\[
\sum_{w\in\{0,1,8,3\}}g_{u,w}/c_w\le g_{u,9}+g_{u,10},
\qquad (c_0,c_1,c_8,c_3)=(3/4,2/5,2/5,3/4).
\]
It applies when the residual is supported on the path and twins. On each relevant adverse orthant oriented with twins negative, the cap with the omitted path row floors proves \(z_t+c_wz_w<0\) if \(z_w>0\) and \(t\in\{9,10\}\). Indeed for a prohibited ratio write \(z_t=-s z_w\), \(0\le s\le c_w\), eliminate the mean and use a quadratic Bernstein matrix: both endpoints and the mixed coefficient are positive definite, by 80 exact section checks. Orthogonality to the weighted residual is then impossible for a nonpositive direction.

Under non-SPN every law omits at least two labels and both residuals are positive when exactly two are omitted. Using degree conditions, actual automorphisms, the oriented signs and common deleted-coordinate walls, the support screen has 77 labeled omission sets in 29 orbits. Among these, 38 labeled sets have no possible predecessor and, if terminal, are settled by the sole-law argument. The remaining canonical omission representatives are:

| Omitted twins | Representatives | Certificate groups |
|:--|:--|:--|
| None | 5, 9, 10, 18, 34, 42 | Retained witnesses, signed repairs, and paired-witness contact boxes |
| One | 513, 514, 521, 522 | Deleted-twin signed repairs and the end-pair witness exclusion |
| Both | 1536, 1537, 1538, 1545, 1546 | Twin-only separation, deleted-twin signed repairs, and the end-pair witness exclusion |

These are omission bitmasks, not residual supports or sign cuts. All remaining outer charts are necessary conditions only. The census and every terminal case are independently reproducible; relevant scopes and counts are given below and in the supplementary proofs.

# Certificates

A common repair takes two laws \(x,q\) with \(T=x^{\mathsf T}Kq>0\) and subtracts
\[
N=(g_xg_q^{\mathsf T}+g_qg_x^{\mathsf T})/T .
\]
The nonnegative subtraction kills both laws. Genuine edits charged to an earlier degree-four omitted source never cross zero: each omitted row has at most \(3A/2\) normalized mass contribution from its other genuine contacts. Synthetic edits are explicitly bounded, not assumed to lie in the physical box. For a deleted-twin slice, a synthetic entry from a terminal row \(w\) to an earlier source \(i\) has amplitude \((g_{q,w}/q_i)\theta_i\), where \(\theta_i=g_{x,i}q_i/T\) and the weights sum to one. Thus one-source signed corner certificates control the full repair. A corrected omitted path row remains exact at \(q\), so its genuine floor remains \(2-3A\) even after edits, since all synthetic terms have nonpositive coefficients. The same contact argument applies to each edited earlier omitted degree-four row because the repaired matrix also kills the earlier law. The zero-sum vector \(x-q\) shifts any tangent vector into the checked slice; centering along \(q\) then proves full PSD. When a residual at a common omission is routed separately through the deleted twin, the same proof checks its two kernel equations directly.

For interval certificates, lift each directed product, impose outward rational row and secant bounds, and use closed-interval splitting where needed. For \(Lz\le b\), \(0\le z_i\le1\), a nonnegative integer multiplier \(y\) gives a contradiction when \(\sum_i\min(0,(y^{\mathsf T}L)_i)-y^{\mathsf T}b>0\). The verifier reconstructs the rows before checking this integer gap; discovery solvers are not used in verification. Signed Gram tests use fraction-free elimination. The following counts distinguish initial covers from surviving outer charts:
 
- **5, 18, 34, 42.** Mandatory retained edges give interval exclusions, except two orientations for 34, which are excluded by exact homogeneous directional contact inequalities.
- **9.** Of 45 canonical contact charts, 38 are excluded by integer duals. The remaining seven signed full-tangent envelopes have no antipodal wall component after the two-law repair, so the tangent kernel forces PSD.
- **10.** The exact paired-witness cover reduces 288 charts to 135, then 91 integer exclusions leave 44. Conditioned signed repairs, normalized contact proofs, and the extra retained-witness exclusion for three shared-omission cases leave four. Their correlated genuine cut-sum bounds are verified on 17,105 integer cap-polytope vertices; the four exact contact covers have 19, 1, 7, and 7 contradiction leaves.
- **513, 514, 522.** One-twin signed repairs use 10,240, 16,896, and 23,040 signed determinants respectively. For 522 a common omitted path residual, when present, is routed solely to the deleted twin. Two synthetic entries in the same earlier source are bounded together, not treated as incompatible independent contributions.
- **521, 1545.** The two end omissions force a compatible retained-witness cover. After 448 and 429 rational exclusions, the remaining configurations are eliminated by incompatible mandatory witnesses and the actual-principal translation test.
- **1536, 1537, 1538, 1546.** The first is twin-only. For 1537 the earlier residual supported in \(H\) is handled by 298 cap inequalities; the ten chart exceptions containing site 8 need two extra synthetic entries and 40 exact directed ratio bounds. For 1538 and 1546 the inner-path and joint-star signed repair certificates use 1,536 and 7,680 signed slice determinants. The one-path residual possibilities in these cases and 522 are divided between the actual-principal translation and the stated sign/contact certificates, not assumed covered by the two-path case.

All terminal orbits of a hypothetical non-SPN trim are now excluded. Therefore the original matrix is SPN, proving the theorem.

# References and exact replay

- P. J. C. Dickinson and R. Hildebrand, [Considering copositivity locally](https://optimization-online.org/2014/04/4315/), Corollary 25.
- N. Shaked-Monderer, [SPN graphs: when copositive = SPN](https://arxiv.org/abs/1604.02172), Lemmas 3.1–3.2.
- H. Zhou, [Asymptotic spectral geometry and the complexity of tensors](https://arxiv.org/html/2611.38525v3#S5.SS1), Lemmas 5.4–5.5 for the copositive criterion only.
- G. Brinkmann, J. Goedgebeur, and J.-C. Schlage-Puchta, [Ramsey numbers R(K3,G) for graphs of order 10](https://arxiv.org/abs/1208.0501), and the [House of Graphs maximal triangle-free census](https://houseofgraphs.org/MTF), for the parent graph census.

The companion replay archive contains the support census, terminal proof supplements, and exact certificates. It requires Python and Node.js standard libraries but no numerical optimization solver. The scope is a single parent of the eleven-site census; it raises the known ordinary cover to 54 of 61, with the first-failure interval still 11–13, and leaves the path-strengthened threshold unchanged.
