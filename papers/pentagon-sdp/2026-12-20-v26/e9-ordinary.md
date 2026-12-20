---
title: "Ordinary Gram comparison on the eleven-site E9 radial link"
author: "İshak Bedir Yorgancı"
date: "20 December 2026"
papersize: a4
geometry: margin=18mm
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
fontsize: 10pt
colorlinks: false
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

# Statement

Let \(G\) be the simple graph on \(0,\ldots,10\) with adjacency bitmasks
\[
(242,773,1034,788,1033,1793,1793,1793,234,234,244).
\]
A bit \(j\) in the \(i\)-th mask is the link \(ij\). Write \(R=\{0,8,9,10\}\), \(B=\{5,6,7\}\), and \(L=\{1,2,3,4\}\). Assign independent decrements \(U_{ij}\in[0,2-\sqrt2]\) on the links, with zero diagonal and zero nonlink decrements. Set \(M=2I+U\), \(D=2J-M\), and \(\lambda=\min_{x\in\Delta}x^{\mathsf T} Mx\), where \(\Delta\) is the probability simplex.

**Theorem.** \(M-\lambda J\) is SPN: it is a sum of a positive semidefinite matrix and an entrywise nonnegative matrix. Consequently there is a zero-diagonal table \(\widehat D\ge D\) such that \((2-\lambda)J-\widehat D\succeq0\) at the original capacity \(2-\lambda\).

Indeed, move the nonnegative summand's diagonal into the positive semidefinite summand \(P\) and set \(\widehat D=(2-\lambda)J-P\). Its simplex maximum is exactly \(2-\lambda\) by domination and the Gram inequality. The unit-radius radial cone with independent link angles in \([\pi/2,\pi]\) has exactly this ordinary distance-table box (the entries are distances, not squared distances). This graph is triangle-free, so the stated angular link lengths satisfy the cycle condition for a CAT(0) Euclidean cone. This is one named eleven-site ordinary comparison, not a general CAT(0) embedding theorem, a path comparison, or a least-order result. The earlier E9 unshifted-PSD sufficient bound concerns a different condition. The 17-site pentagon blow-up in the preceding preprint is a different graph.

# Trim, laws and signed tangent forms

Write \(K=M-\lambda J\). Trim genuine links monotonically to minimize their total while retaining copositivity of \(K\) at the original \(\lambda\). Compactness gives a minimizer; an original minimizing law remains a zero, and any SPN decomposition of the trimmed \(K\) lifts. In what follows \(U,K\) are trimmed. A law \(x\) is a simplex zero; \(g_x=Kx\ge0\) vanishes on its active support. An active row has \(x_i/\lambda\le1/2\). At an omitted site the normalized raw row is at least 1; hence there are at least four active retained neighbors, and a degree-four omission forces all its incident entries to be at least \(2-3a\), where \(a=2-\sqrt2\). In particular 2 and 4 always fill, and omission of any \(B\) site forces all \(R\) to fill.

Each retained link has a law exact at both endpoints and active at at least one, by Dickinson–Hildebrand, Corollary 25. A unique law therefore has zero residual: a positive residual forces omission and at least one retained neighbor, hence another law. A positive semidefinite active principal, the codimension-one SPN criterion, and the two-omission criterion are used in their standard form (Shaked–Monderer, Lemmas 2.10–2.11 and 3.1–3.2). In particular a non-SPN matrix has no law with fewer than two omissions or with two omissions and at most one positive residual.

We use the following exact inertia device. Put \(A=.586>a\). For each sign orthant on the zero-sum tangent, replace crossing genuine entries by \(A\) and noncrossing entries by zero. The resulting form is a lower bound in that orthant. A profile is adverse if its tangent form is not positive definite; join adjacent adverse profiles if the corresponding deletion-wall form is not positive definite. The exact census is 102 adverse vertices and 186 walls, in two antipodal components of size 51. A negative two-plane would yield an antipodal path by traversing a semicircle and following sign changes; simultaneous zeros may be flipped in any order because the same point lies on each corresponding wall. This argument also applies to checked intervals of signed entries using the orthant lower envelopes. The physical interval lies strictly inside the outward cap, so scaling off-diagonals down from a slightly enlarged physical table gives strictly positive second tangent eigenvalue. With a true kernel law the full matrix has at most one negative eigenvalue by centering, hence is SPN (Zhou, Lemma 5.4). For a repair with two distinct normalized true kernels, their difference is a tangent null vector; strict second tangent positivity then forces the tangent to be PSD, and centering yields full PSD.

For distinct laws \(x,y\), let \(z=y-x\); then \(z^{\mathsf T}Kz=-2x^{\mathsf T}Ky\le0\). All assignments of its tied signs belong to the same adverse component: the vector itself tests every tie wall after outward expansion. Orient toward the component of mask 106. It has at most one positive \(R\) label and at least two positive \(B\) labels. Choosing signs at ties implies at least three *strictly* negative \(R\) coordinates and two strictly positive \(B\) coordinates. If \(X,Y\) are positive and negative \(R\) masses, \(Q\) is negative \(B\) mass, and \(H_\pm\) are positive and negative low masses, the active rows give
\[
H_-\le a(X+H_+),\qquad H_+\le a(Y+H_-),\qquad
Q\le aX/2,\qquad 2X\le a(Q+H_-).
\]
These inequalities follow by \(2|z_i|\le a\sum_{\text{opposite neighbors}}|z_j|\) on an active endpoint, counting at most two low neighbors in the low and \(R\) sums, one strictly positive \(R\) row and at most one negative \(B\). Substituting \(a\le3/5\) gives \(X/Y\le135/503<1/3\). Thus the orientation is strict decreasing \(R\)-mass and orders all laws. On a row \(b\in B\) omitted by either endpoint, \((Kz)_b\le(3/5)X-Y/5<0\). Hence \(B\) omissions nest, and if both omit \(b\) its residual strictly decreases. All \(B\)-omitting laws precede the laws filling \(B\). Let \(q\) be the unique law minimizing \(R\)-mass. An earlier law fills at least three \(R\) sites.

# Terminal laws with a B or low omission

If \(q\) omits a \(B\) site, its residual there vanishes by nesting and a retained-edge witness. It fills \(R\). In the component of 106, at a deletion wall 1 or 3 every compatible adverse profile has all \(B\) positive. With 1 and 3 both weakly negative the only profiles are 224, 228, 240 and 244; all \(R\) are negative and all \(B\) are positive, including the strict signs obtained by assigning ties. Thus \(q\) cannot omit both lows if there is another law: a common omitted \(B\) sign can be assigned negative. If exactly one low has positive residual, delete it. The actual principal has kernel \(q\); a negative vector can be centered to tangent, oriented nonnegative on omitted \(B\), then translated by a large multiple of \(q\) to contradict copositivity. This proves actual PSD and closes the case.

If \(q\) fills \(B\) but omits at least one low, the degree constraints leave precisely the following alternatives under non-SPN:

- **\(\{1,3\}\).** If another law exists, the four-profile gate makes all \(R\) displacements negative and all \(B\) displacements positive. Both active low-row displacements at 2,4 are nonnegative. The exact quadratic gate in Appendix A forces the residual at 1 to decrease strictly toward \(q\) from every other law. A retained link at 1 supplies a zero residual witness, so \(q\) clears 1. Apply Lemma 3.2.
- **\(\{1,10\}\) or \(\{1,3,10\}\).** Every earlier secant can assign 1 and 10 negative. For any such upper law the nine \(R'\times B\) entries, \(R'=\{0,8,9\}\), sum to less than 4 (Appendix A). All cross in the eight compatible profiles. Each of the 2,016 budget vertices is tangent PD, so this law has no predecessor. This assertion is useful even when it is not terminal.
- **\(\{0,3,10\}\).** On six remaining conditioned profiles the two simultaneous budgets in Appendix A give 5,166 tangent-PD tests. So \(q\) has no predecessor.
- **\(\{0,3\}\) or \(\{3,10\}\).** Under non-SPN both omitted residuals are positive. Retained edge 3–4 supplies an earlier law exact at 3. The solver-free interval and integer certificates of Appendix B exclude every such witness.

In the predecessor-free cases uniqueness gives a true kernel.

# Terminal laws filling B and all lows

Now \(q\) can omit only \(R\) sites. If it has one positive residual, delete that \(R\) site. Every adverse wall profile in the chosen component assigns all other \(R\) negative. A hypothetical negative principal direction can be centered by the actual principal kernel \(q\), reversed and translated to a nonnegative vector. Thus the actual principal is PSD. Zero residuals were already dealt with.

A law omitting at least two \(R\) sites is terminal, since every law earlier than another fills at least three \(R\) sites. An earlier law therefore either fills \(R\), or omits just one \(R\) and fills \(B\). In the latter case it must also omit a low, with omission set \(\{0,3\},\{1,10\},\{3,10\},\{1,3,10\}\). The first cannot precede an \(R\)-only \(q\): a 3.040 budget on six entries gives 36 positive cuts, including the zero wall at 0. The two containing \(\{1,10\}\) can have no predecessor.

## If some law omits B

Every such law fills \(R\). If there is one exact at 3, its residual pairs with those of \(q\) on genuine links except possibly 10–1, and the one-edge signed cap immediately gives an SPN repair as detailed below. Otherwise all \(B\)-omitting laws have positive residual at 3. If \(q\) has positive residual at 8 or 9, the retained link from that site to 3 must have an earlier witness exact at 3. A witness filling \(R\) is either a \(B\)-omitter (the repair applies), or fills \(B\) and omits both lows, giving Lemma 3.2. For an \(R\)-omitting witness the support list applies: \(\{0,3\}\) is excluded by the paired gate, sets containing \(\{1,10\}\) cannot follow a \(B\)-omitter, and exact 3 at \(\{3,10\}\) gives Lemma 3.2. The only possible positive residual support of \(q\) is now \(\{0,10\}\). If no \(B\)-omitter is exact at 1, a retained 0–1 link forces an earlier witness exact at 1. The same support checks apply, except that a \(\{3,10\}\) witness is excluded by the 107-chart \(B\)-predecessor certificate. Therefore a \(B\)-omitter exact at 1 exists.

For either repair, let \(x\) be the selected \(B\)-omitter, \(T=x^{\mathsf T}Kq>0\), and subtract
\[
N=(g_xg_q^{\mathsf T}+g_qg_x^{\mathsf T})/T.
\]
The supports of the residuals are disjoint and cross-active, so both laws become true kernels. On a genuine edited pair \(ij\) (with \(i\in R\) and \(j\) having positive \(x\)-residual), \(U_{ij}x_i\ge(g_x)_j\) by the degree-four bound on the other three terms, and \((g_q)_ix_i\le T\). Thus genuine decrements remain nonnegative. Set \(c_0=1/A-3/2\). Omission of a \(B\) site gives \(x_i/\lambda\ge c_0\) for all \(R\). A positive low residual is at most \(\lambda(2A-1)\).

For exact 3 at \(x\), only signed edge 10–1 remains, with magnitude \(<.833\), and the outward .840 wall test gives 144 adverse masks, two components of 72. For exact 1 at \(x\) and residuals \(\{0,10\}\) at \(q\), write \(s,t\) for the unsigned subtractions on 0–3 and 10–3. In normalized coordinates \(u=x/\lambda\), \(u_0+u_{10}\ge1/A-1=.5+c_0\). If \(s\ge t\) this gives \(s+t/(2c_0)\le(2A-1)/c_0\), inside the certified triangle with intercepts .840 and .700. If \(t\ge s\), the active low rows 2 and 4 bound \(g_{x,3}/\lambda\) by \(2A-1-u_{10}(U_{32}U_{2,10}+U_{34}U_{4,10})/2\). Hence
\[
t+s/(2c_0)+(U_{32}U_{2,10}+U_{34}U_{4,10})/2\le(2A-1)/c_0 .
\]
Replace each product by \(\max(0,A(U+V)-A^2)\). The four edges in these products are unedited. With \(\eta=t+2.42s\), the outward checks use \(\eta\le.833\), \(\eta+(A/2)(U+V)\le.833+A^2/2\) on each pair, and the sum inequality \(\eta+(A/2)\sum U\le.833+A^2\). The exact signed census gives two antipodal components of 62. The constraints have strict margin at physical inputs. Both repairs are PSD by the signed tangent criterion and two kernels.

## If every law fills B

Call the earlier support types \(H=\{1,3\}\), \(Y=\{3,10\}\), and \(E=\{1,10\}\) or \(\{1,3,10\}\), named by omissions. Only \(H\) fills \(R\). \(E\) must be first and cannot coexist with \(H\): \(E\to H\) puts both lows weakly negative, forces all \(R\) strictly decreasing, but increases 10. Nor can \(E\) precede \(Y\): with shared 10 and low 3 weakly negative, the nine-entry cap on the deletion-10 wall only leaves mask 234, which has 3 positive. \(Y\) is unique by the conditioned \(\{3,10\}\) gate: it requires all \(R\) strictly decreasing, incompatible with a shared omission at 10. \(H\) is unique: two such laws have zero cross energy, so their affine line remains zero until a simplex boundary. In the direction increasing all \(R\), every \(B\) decreases strictly by the both-low wall. No \(R\) hits zero and 2,4 cannot disappear; reaching a boundary in that direction therefore gives a \(B\) omission, impossible. Finally \(H\) must precede \(Y\), since the reverse has both lows weakly negative but increases 10.

With only one earlier \(H\) or \(\{1,10\}\), its positive residual at 1 and the retained degree-four links to \(R'\) force \(q\) exact on \(R'\), leaving at most one positive residual. With only \(Y\), analogous low-3 witnesses clear 8,9 and the retained links of 10 force the common omitted residual at 10 to clear at \(q\) (otherwise there is no witness). For an earlier \(E=\{1,3,10\}\), a positive earlier residual at 1 again clears \(R'\) at \(q\). If earlier residuals at both 3 and 10 are positive, they clear 8,9,10 at \(q\). Every other nonzero configuration has only one earlier positive residual; the actual deletion lemma below closes it. A zero residual law at any point also closes.

**Actual deletion lemma.** If \(x\) omits \(\{1,3,10\}\) and has just one positive residual \(j\), delete \(j\) in the *original shifted* matrix. Let \(u=x/\lambda\), \(f=U_{04}\), \(r=\sum_{R'}u_i\), \(b=\sum_B u_i\). Then \(u_2=1/2,\ u_4=(1-fu_0)/2,\ r\ge1/A-1/2,\ b\ge1/A-1+fu_0/2\). The active \(R'\) row sum bounds the weighted nine entries by \(3-2r-fu_4\); converting the deficits by \(u_b\le1/2\) gives
\[
\sum_{R',B}U_{ib}+[1+(3A-f)u_0]f
\ \le\ 15A+2-4/A\ <4.
\]
The deleted principal has kernel \(x\). A negative direction, centered to the tangent, would have strictly opposite signs on the two remaining omitted sites: otherwise reverse if needed and translate along \(x\) to violate copositivity. Use mandatory same-sign floors .242 on genuine edges incident to 1 or 3, and mark the crossing subset of the nine links together with 0–4 when crossing. The exact tests on all opposite-sign profiles yield 4,368, 4,396 and 4,368 positive cut vertices for \(j=1,3,10\) respectively (the 4,396 include 28 extra full-labeled tests). Hence the actual principal is PSD, as required by Lemma 3.1.

The only remaining configuration is \(H\prec Y\prec q\). If \(q\) has a positive residual at 8 or 9, a retained low-3 link needs a witness; both earlier laws have positive residual at 3, impossible. Thus \(g_q\) is supported at exactly 0 and 10. Write the earlier laws \(x,y\), and define
\[
n_0=g_{y,3}/y_0=g_{q,0}/q_3,\qquad
n_1=g_{x,1}/x_{10}=g_{y,10}/y_1,\qquad
d=(g_{x,3}-n_0x_0)/x_{10}=(g_{q,10}-n_1q_1)/q_3 .
\]
The equalities are cross symmetry and the supported rows above. Appendix B excludes \(d<0\) on the exact three-law charts. Subtract \(n_0,n_1,d\) at 0–3, 1–10, 3–10 respectively; all three become kernels. On deletion 10, the deletion-3 subprincipal is the unchanged PSD active principal of \(y\), so center using \(q_3>0\) to obtain PSD. In the full repaired matrix, center using \(x_{10}>0\) to obtain PSD. This completes all cases.

# Appendix A. Exact quadratic and budget gates

All determinant tests use integer-scaled tangent forms and fraction-free elimination. The outward cap \(A=293/500\) is rational and greater than \(2-\sqrt2\).

- For the terminal pair \(\{1,3\}\), put \(k=2-3A\) and group the absolute secant masses as \((r_0,r_{89},r_{10},s,t,u,v,P)\), with the two low negatives \(s,t\), positive lows \(u,v\), and positive \(B\) mass \(P\). Normalize \(r_0+r_{89}+r_{10}=1\), \(P+u+v=1+s+t\). Lower the diagonal to \((2,1,2,2,2,2,2,2/3)\), use \(-A\) on \(P\times\{r_0,r_{89},r_{10}\}\), \(u\times\{s,t,r_{10}\}\), \(v\times\{t,r_0,r_{10}\}\), and \(k\) on \(s\times\{r_0,r_{89}\}\), \(t\times\{r_{89}\}\). If residual 1 is nondecreasing, the necessary inequalities are \(2s+k(r_0+r_{89})-Au\le0,\ u-(A/2)(s+t+r_{10})\le0,\ 2r_{10}-A(P+u+v)\le0,\ -s\le0\). The exact positive-definiteness and KKT check gives minimum \(4682120479569907356833587/30792883144696890514799250>3/20\), a contradiction.
- If 1 and 10 are omitted, write \(u=x/\lambda\), \(r=\sum_{R'}u_i\), \(b=\sum_B u_i\). Then \(r\ge1/A-.5,\ b\ge1/A-1\), and the active \(R'\) rows bound the weighted nine links by \(3-2r\). Twice the weighted deficits is a lower bound on their unweighted deficits, yielding the cap \(15A+2-4/A<4\). The eight cut profiles with 1 and 10 negative are 224,228,232,236,240,244,248,252. Outward budget vertices use six .586, one .484 and two zeros. Shared deletion 10 with this budget can retain only mask 234 in the chosen component.
- If 3 and either 0 or 10 are omitted, the six \(89\times B\) links have sum \(S\le10A+4-4/A<3.035\): the corresponding omitted rows force \(u_8+u_9,\sum_Bu_b\ge1/A-1\), and use the two active rows 8 and 9. For omissions 3 and 10, the floor .242 on all links of 3 and this cap reduce the fifteen profiles to 226,230,240,242,244,246, all strictly \(R\)-negative and \(B\)-positive (apply the complete tie rule). The same cap, rounded to 3.040, is used for the 36 paired cuts excluding an earlier \(\{0,3\}\) against an \(R\)-only terminal.
- If 0,3,10 are omitted, put \(T=U_{18}+U_{19}\), \(r=u_8+u_9\ge1/A-1\). One has \(u_b\ge(1-Ar)/2,\ u_1\ge(1-A(.5+r))/2\). The sum of active rows 8,9 bounds \(S\le4(1-r)/(1-Ar)\) and \(S+T/2\le[4(1-r)+A^2]/(1-Ar)-A\). Both bounds are decreasing for \(r\in[1/A-1,1]\) and begin below 2.005. Use \(S\le2.005,\ 2S+T\le4.01\) simultaneously. The row omitted at 3 requires its four coefficients to total at least 2; after raising crossing entries, the same-sign floors form a simplex, all but one equal to \(A\), one equal to .242 at its vertices. Exact checking gives 5,166 joint vertices in the six remaining profiles.

# Appendix B. Solver-free witness and repair certificates

The accompanying replay includes the labeled sign walls, grouped quadratic, budget, auxiliary and signed tests. In the contact lifts, variables are normalized law masses, genuine links, and their products. Equal total mass, exact active and stipulated zero-residual rows, lower omitted rows, cap bounds, directed interval propagation and fracture of an interval at a certified PD half-box give necessary outer charts. McCormick products in the remaining charts are outward rational linear inequalities. When the sum of normalized crossing deficits reaches one, a convex combination of one-edge positive forms bounds the same orthant and rules it out; any rounding of this budget is outward.

For each contradiction in \(Az\le b,\ 0\le z\le1\), replay checks a nonnegative integer row combination \(w\) with \(\sum_i\min(0,(wA)_i)>wb\). The 55 and 67 canonical charts for the two terminal pairs and the 107 charts for the \(B\)-predecessor support are all excluded in this way. The latter does not assume the law omitting \(\{3,10\}\) is terminal. For the terminal-pair proof the required retained-edge witness is exact at 3. The early-law support and residual lists use only necessary conditions and the proved sign-wall orientation.

For the three-law repair write \(r=x_0-y_0>0\), \(W=r q_1-x_0y_1\). If \(d<0\), the vector \((y_0/x_0)x-y+(y_1/q_1)q\) has negative energy by the cross identities, zero coordinates 0,1 and positive coordinates 3,10. If its coefficient sum were nonnegative, subtracting that multiple of \(y\) would retain negative energy and the sign conditions on the tangent. The 128 exact raw cuts exclude this, so \(W>0\). For the tangent \(x-(x_0/y_0)y+(r/y_0)q\), the first coordinate is zero, its sites 1,3,10 are positive, and the exact 2,4 rows are nonpositive. Its half-energy is \((x_{10}/y_0)(g_{q,10}r-g_{y,10}x_0)\). On these 32 sign profiles the checked synthetic lower bounds on the bracket are \(\delta_3r q_3+\delta_1W\) for \((\delta_3,\delta_1)=(.724,0),(0,.843),(.650,.130),(.600,.206),(.500,.343)\), plus the documented norm margin. The mandatory side floors are those for the two degree-four omissions of \(x\), and for the same-sign \(B\)-bank at omitted 10 the total is at least \(\max(0,2-A(5-\#B^+_{\mathrm{same}}))\). These constraints are verified exactly and imposed only in the unsafe branch. The initial 104 charts reduce to 36; all 133 leaves (129 integer certificates and four interval contradictions) exclude the unsafe branch. Replay needs only Python and Node standard libraries. Numerical solvers are optional generators, not trusted evidence.

# References and scope checks

- P. Dickinson and R. Hildebrand, [Considering Copositivity Locally](https://optimization-online.org/wp-content/uploads/2014/04/4315.pdf), Corollary 25.
- N. Shaked–Monderer, [SPN graphs: when copositive = SPN](https://arxiv.org/html/1604.02172v3), §§2–3. The codimension and zero-support tests, not a general SPN-graph classification, are used.
- H. Zhou, [Asymptotic Spectral Geometry and the Complexity of Tensors](https://arxiv.org/html/2611.38525v3#S5.SS1), §5.1, Lemma 5.4, only the generic copositive inertia statement.
- M. Grenfell, [Long edges in CAT(0) spaces](https://hexagonmath.org/2612.03417v1), a different edge-ratio problem; [Odd cycle complements in Ptolemaic spaces](https://hexagonmath.org/pdf/2612.03153v1), a different cyclic metric comparison.
- [Previous seventeen-site ordinary comparison](https://github.com/isobed18/dots-maths/tree/fed74546f22d9984dbe6ff27cd376ab45e9bde10/papers/pentagon-sdp/2026-12-20-v25), and [sign-wall inertia preprint](https://github.com/isobed18/dots-maths/tree/06fe4d339778a55b6d2a84ffb361e48a0391c92d/papers/pentagon-sdp/2026-12-20-v24).
