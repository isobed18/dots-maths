---
title: "Ordinary Gram comparison on the full Type 3 radial box"
author: "İshak Bedir Yorgancı"
date: "20 December 2026"
papersize: a4
geometry: margin=0.80in
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
colorlinks: false
fontsize: 10pt
header-includes:
  - \AtBeginDocument{\setlength{\parskip}{3pt}}
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

**Abstract.** We prove ordinary Gram comparison at the original capacity for the twelve-site Type 3 radial link, with independently varying physical edge weights. Exact cut incompatibilities confine all potentially unstable coordinate deletions to four small vertex sets. The remaining zero-law configurations are excluded by a tangent-cone argument and exact certificates for finitely many contact charts.

## 1. Statement

Use Type 3 of [the twelve-site cut census](https://github.com/isobed18/dots-maths/tree/a5c285c8dea545d39378beceea8d961736fc85f2/papers/pentagon-sdp/2026-12-19-v13), with adjacency masks
\[
(114,1541,2186,788,3081,3201,1793,804,2248,202,114,308).
\]
Put \(a=2-\sqrt2\). Let \(F\) be symmetric with zero diagonal, zero on nonedges, and independent entries in \([0,a]\) on the edges. Set \(M=2I+F\), \(\lambda=\min_{p\in\Delta}p^\mathsf{T}Mp\), and \(K=M-\lambda\mathbf 1\mathbf 1^\mathsf{T}\). Here \(\Delta\) is the probability simplex. An ordinary comparison is a PSD matrix with the diagonal of \(K\) and with off-diagonal entries at most the corresponding entries of \(K\). Equivalently, \(K\) is a sum of a PSD matrix and an entrywise nonnegative matrix (SPN), since any nonnegative diagonal remainder can be moved into the PSD summand.

**Theorem.** Every Type 3 input in its full physical box admits ordinary comparison at its original \(\lambda\).

The sharp negative-type cap of Type 3 is unchanged. Combined with the earlier full-box results, this closes all eight nonbipartite four-regular triangle-free link types on twelve sites for ordinary comparison. It does not assert path-strengthened comparison, a classification of all twelve-site links, or an ordinary first-failure order.

## 2. Cut reduction and minimum trim

A tangent vector has sum zero. A coordinate is *stable* at an actual table if the tangent form is strictly positive on the coordinate deletion, away from zero. On any sign orthant the least possible quadratic form over a box is obtained by choosing upper weights on crossing edges and lower weights on same-side edges. With the last bit anchored off, the full cut census at \(b=293/500>a\) yields 12 adverse sign masks. Orient them so the bit of vertex 2 is on. An adverse mask and either no deletion or an unstable deletion is a *chart*. For the resulting 40 charts the exact replay proves 386 pairwise incompatibilities (44 after box propagation). In a box containing a witness for a chart, a half-box can be excluded whenever its optimistic corner is positive definite on the relevant tangent space. Repeated half-box exclusion and intersection give the incompatible pairs, without requiring positive definiteness itself to be entrywise monotone.

Every actual unstable set is contained in one of
\[
\{1,6,9\},\quad \{4,5,11\},\quad \{0,1,6,10\},\quad \{0,4,5,10\}.
\]
Indeed, a witness chart must be available for every unstable vertex and can never belong to an incompatible pair with another actual witness chart. Enumerating the compatible choices gives these four maximal candidate sets. They are upper bounds, not assertions of attainability. Coordinates \(2,3,7,8\) are always stable.

Take a genuine edge trim of minimum total weight among all \(0\le F'\le F\) that preserve copositivity of \(2I+F'-\lambda\mathbf1\mathbf1^\mathsf{T}\). Compactness gives a minimizer and its simplex minimum is still \(\lambda\). Use \(F,K\) for the trimmed matrices. A zero law in inverse-one scale is \(u\ge0\), of total mass \(1/\lambda\), with residual \(g_u=Ku=(2I+F)u-\mathbf1\ge0\) and \((g_u)_i=0\) wherever \(u_i>0\). Every mass is at most \(1/2\). At an omitted site all four neighbors and all four incident weights are positive, since \(3a/2<1\); omission sets are independent. A retained positive edge has a zero law exact at its two endpoints by [Dickinson and Hildebrand, Corollary 25](https://doi.org/10.1016/j.jmaa.2016.01.063).

Orient nonzero nonpositive tangent vectors by \(x_2>0\). Their section \(x_2=1\) is convex because the direction space \(x_2=0\) is positive definite. Thus their sign at each actual stable coordinate is fixed. Differences of distinct laws are nonpositive tangent vectors and strictly order the laws by coordinate 2. They also strictly order each stable coordinate, with the appropriate orientation.

A law whose residual is supported only at stable sites suffices for comparison. If another law exists, its difference from the first shows that the stable signs agree on the first law's residual support, up to common reversal. No nonzero nonpositive tangent vector annihilates that residual. Centering along the first law then makes \(K\) PSD on the residual-orthogonal hyperplane. If the law is unique, any nonzero residual contradicts an incident edge witness; if the residual is zero, center directly on the tangent. In either case \(K\) has at most one negative eigenvalue, so the copositive one-negative-eigenvalue criterion [of Zhou](https://arxiv.org/html/2611.38525v3#S5.SS1) gives SPN. We also use the [order-eleven principal test of Shaked-Monderer](https://arxiv.org/abs/1604.02172): one omission, or two omissions with at least one exact, suffices. In the retained principal matrix, translate any oriented vector along the law into the orthant to prove PSD, then apply Lemma 3.1 (or apply Lemma 3.2 directly).

## 3. Stars and squares

If 9 is unstable, the compatible deletion charts are 374 and 886. On both, edges \(1,2\) and \(6,8\) are same-side. In each chart, putting either designated edge at \(.111\), all other same-side edges at zero and crossing edges at \(b\) gives a strictly positive tangent deletion. Thus both designated weights are below \(.111\). The four contacts at either leaf 1 or 6 could then give at most \((3a+.111)/2<1\) if that leaf were omitted. Both leaves are active in every law. Only 9 can have unstable residual, by the chart compatibility bound. A retained edge \(9,1\) supplies a law exact at 9; if the edge is absent, 9 is itself always active. Reflection handles 11. With neither tail unstable, the remaining candidates are contained in the two squares.

By symmetry it remains to consider the square with shores \(A=\{0,10\}\) and \(C=\{1,6\}\). If an edge of this square has weight at most \(.2426<2-3a\), both of its endpoints are active at every law. The complementary edge gives a witness exact at both of its ends, or both of those sites are active if that edge is absent. This closes by the stable-residual test. Otherwise each square-edge witness has a singleton unstable residual, since the two remaining square sites are adjacent and cannot both be omitted. An interior law fills every stable site. If it had a singleton unstable residual, it would close by the principal test. Thus all four edge witnesses lie at the two extremes. Their singleton residual labels meet every square edge, so lie in a common shore, with both labels used.

If either leaf site is unstable, its deletion charts force the outside-stable sign bits \((4,5,9,11)=(1,1,1,0)\). If only central sites are unstable, choose any unstable central deletion. Its chart gives these signs or is carried to them by the automorphism exchanging the squares, reorienting by vertex 2. In either case the fixed stable signs on the entire section leave the seven full masks
\[
820,821,822,884,886,1844,1845.
\]
Positive stable sites are \(\{2,4,5,8,9\}\); negative ones are \(\{3,7,11\}\). In particular, whenever one whole square shore has strictly positive coordinates, the other has strictly negative coordinates. Swapping labels within a shore lets the low and high residual labels be the canonical ones used in the replay.

## 4. Interior laws

Any remaining interior law omits one whole square shore and has positive residual on both of those sites. The leaf-shore double deletion is positive definite by the cut test. For the central shore, the exact central gate shows that no law omitting both \(0,10\) coexists with a nonpositive nonzero tangent vector on their common deletion. Indeed, at the physical cap only masks \(820,821,1844,1845\) survive the double-deletion census, and they all give the same cut on the complement, up to sign. For this cut and every independent omission set containing the central twins, the omitted contact inequalities together with the tangent witness are infeasible: 13 sets are excluded by outward interval propagation, three by exact nonnegative multiplier combinations. The contact system uses two identical copies of the same law as a necessary input; a second distinct law is not assumed. Thus in either shore there is at most one law omitting it.

Opposite whole-shore omissions are impossible. Let \(u\) omit \(A\) and \(v\) omit \(C\); write \(p=u_1+u_6\) and \(q=v_0+v_{10}\). The omitted contacts give \(p,q\ge1/a-1>a\). If \(v-u\) has the positive orientation, the exterior neighbors \(4,5\) of both central sites strictly increase. Comparing their active and omitted rows gives \(2v_i<a p\) for both \(i\in A\), hence \(q<a p\le a\), impossible. In the reverse orientation the exterior neighbors of both leaf sites strictly decrease from \(u\) to \(v\). The symmetric row comparison gives \(p<a q\le a\).

There is therefore at most one interior law. It cannot omit the shore opposite to the two extreme residuals, even when neither extreme omits that entire shore. To see this, normalize the extremes \(L,H\) and the interior \(Z\) to simplex laws, and put
\[
d=Z-L,\qquad e=H-Z,\qquad
\beta=L^\mathsf{T}KZ,\quad \gamma=H^\mathsf{T}KZ,\quad \alpha=L^\mathsf{T}KH.
\]
Here \(\beta\ge0\) and \(\gamma>0\), since \(Z\)'s two positive residuals are at sites where \(H\) is active. Since deletion 2 is positive definite and the tangent has a negative vector, the tangent has one negative eigenvalue and no radical. Indeed, a radical vector with nonzero coordinate 2 could be added to a negative vector to put it in the positive deletion, while a radical vector with coordinate 2 zero is impossible there. The two Lorentz sheets agree with the signs of coordinate 2. As \(d,e\) are on the same sheet and \(e^\mathsf{T}Ke=-2\gamma<0\), their Lorentz product is strictly negative. Consequently \(\alpha=\beta+\gamma-d^\mathsf{T}Ke>\gamma\). Set \(z=(\alpha/\gamma-1)e-d\). Direct expansion gives
\[
z^\mathsf{T}Kz=-2(\alpha/\gamma)\beta\le0,\qquad
z^\mathsf{T}Ke=-\alpha-\beta+\gamma<0,\qquad
(KH)^\mathsf{T}z=0.
\]
The second identity puts \(z\) on the positive sheet. Both its coordinates on the shore omitted by \(Z\) are strictly positive. The mask list forces both coordinates on \(H\)'s residual shore strictly negative; all stable coordinates where \(H\) can have residual are also strictly negative, since \(H\) is the high extreme. Hence \((KH)^\mathsf{T}z<0\), a contradiction.

## 5. Remaining contact charts

If the extremes' residual labels are the leaf shore, the two extreme laws alone give infeasible necessary interval conditions. For central labels fix residual 0 at the low extreme and 10 at the high. Call an extreme pure if it has no stable positive residual. For a pure extreme with its companion active, delete its residual site. The law is in the kernel of the retained principal matrix and every remaining omission is stable. Center any hypothetical negative vector by subtracting a multiple of the law. Comparing the pure extreme with the other extreme fixes the omitted sites to one common sign on the oriented sheet. Hence the centered vector can be oriented positive at all omitted sites. Translating far enough along the law gives a nonnegative vector of the same negative energy, contradicting copositivity. The PSD-principal criterion then applies. If its companion is omitted, the law also omits at least one stable site, by the principal test. The other extreme is mixed; there is no interior because of the whole-omission tests above. This gives the pure-low and pure-high charts.

Suppose both central extremes are mixed. If there is no interior, the low's stable positive residuals cannot be adjacent to site 10 by the trim witness; in particular they avoid 4 and 5. Its positive stable residuals lie among \(\{2,8,9\}\), while the high's lie among \(\{3,7,11\}\). An edge between these two nonempty residual supports is also forbidden by the trim witness. The induced crossing graph has just one missing pair, \((9,11)\), forcing precisely those two support sites. If there is an interior it omits the central twins. Both companions at the extremes are then active, by the central gate. The successive differences low-to-interior, interior-to-high, and low-to-high can be labeled with masks \(820,821,821\): in the first direction choose the tied 0 label positive first to force both leaf bits off, then reset the tie to zero; in the other directions site 0 is strictly positive and site 10 is nonpositive. This gives the same-shore interior charts.

| Terminal branch | Chart candidates before propagation | Exact terminal combinations |
|:--|--:|--:|
| Central double-deletion gate | 16 | 3 |
| Leaf-shore extremes | 756 | 0 |
| Central pure low | 392 | 92 |
| Central pure high | 392 | 100 |
| Central mixed, no interior | 320 | 94 |
| Central same-shore interior | 49 | 9 |

A chart imposes law masses in \([0,1/2]\), omitted and active contact rows, equal total masses when there are several laws, and the sign constraints on their differences. For nonpositive tangent directions the replay also uses deficit budgets: if lowering one crossing weight by \(D_e>0\) at a time gives strictly positive projected forms, then \(\sum_e(b-w_e)/D_e\ge1\) would give a convex combination of those forms whose crossing weights dominate the actual ones. Same-side weights remain bounded below. Thus a witness requires the strict reverse inequality, and its closed relaxation is safe. The terminal certificates give nonnegative integer combinations of rational rows whose lower bound on the unit box exceeds the combined right-hand side. The proof uses no approximation premise.

Every possible retained table now gives ordinary comparison. Since the trim only lowered upper bounds and preserved \(\lambda\), the same comparison is valid for the original input.

**Reproducibility.** The companion archive supplies the source, a sign-chart checker, the exact replay and its frozen multipliers. Run the replay with Node.js; it checks the entire enumeration and all 298 integer combinations without an optimizer or network access.
