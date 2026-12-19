---
title: "The unique comparison obstruction core of a thirteen-site pentagon"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
geometry: margin=0.94in
papersize: a4
fontsize: 10pt
colorlinks: false
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

**Abstract.** For a fixed thirteen-site pentagon at its original capacity, ordinary positive semidefinite comparison is impossible precisely when the comparison bounds include a particular set of sixty fine pairs: forty-five long and fifteen short. A nonnegative rank-three rational certificate separates the system on those pairs alone. Exact rational comparison matrices for twelve single-deletion symmetry types prove that each of the sixty bounds is individually necessary. For the two short-pair types, the repair even preserves all long equalities and every other short bound. This is a classification of all subsets of the pair bounds for one concrete input.

## 1. Input and statements

The long cyclic classes are \(J,A,P,Q,B\) of sizes \(3,4,1,1,4\). Split \(A=I\cup\{E\}\) with \(|I|=3\). Long pairs are within or between consecutive cyclic classes. The raw matrix \(M\) has diagonal two, zero long entries, and the following uniform short entries (write \(x=14/25,\ w=29289/50000,\ z=448711/956000\)):
\[
 PJ=QJ=x,\quad IQ=EQ=EB=PB=w,\quad IB=z .
\]
Every short entry is below the physical cap \(2-\sqrt2\). On the simplex the minimum of \(p^\top Mp\) is \(\lambda=478/1681\), the same input normalization as in [release 11](https://github.com/isobed18/dots-maths/tree/ba19964cb36a91492302dc32aa04304053713abb/papers/pentagon-sdp/2026-12-19-v11). Put \(K=M-\lambda\mathbf1\mathbf1^\top\). A comparison is a PSD matrix \(G\) with \(G_{ii}=K_{ii}\) and \(G_{ij}\le K_{ij}\) on the charged pairs. The ordinary comparison does not require equality on long pairs and does not impose a lower bound on changed raw entries.

**Theorem.** Let \(C\) consist of all structural long pairs except \(IP\), together with \(IB\cup QJ\). For an arbitrary set \(S\) of charged pairs, a comparison exists if and only if \(C\not\subset S\). Thus \(C\) is the unique inclusion-minimal obstruction, with \(|C|=45+15=60\) of the \(78\) available pairs. For any of its 15 short-pair bounds, deletion admits a comparison preserving all 48 long equalities and all the other short bounds.

## 2. The rank-three certificate

Aggregate the six groups in order \(J,I,E,P,Q,B\), in mass coordinates, so that the matrix \(\widehat M\) has diagonal \(2/n_i\) for group size \(n_i\), and the original off-diagonals. The simplex minimum is unchanged because uniform masses within each group minimize its raw diagonal cost at fixed group mass totals. The exact checker also verifies \(\lambda\) by enumerating the bordered stationarity systems for nonempty supports. A minimizer of minimal support cannot have a singular bordered matrix: a null tangent would preserve the objective up to the boundary of that support, contradicting minimality.

Let \(\widehat K=\widehat M-\lambda\mathbf1\mathbf1^\top\), \(j=675/478\) and \(\beta=25/239\). The inverse-one laws
\[
 u=(j,3/2,1/2,\beta,0,0),\qquad r=(j,0,0,0,\beta,2)
\]
have zero \(\widehat K\)-energy, and \((\widehat K r)_I=0\) since \(2z+w\beta=1\). With \(v=(-3,-3,0,1/6,1,0)\), \(s=e_I+(300/\beta)r\), take
\[
 W=vv^\top+\frac{uu^\top}{2j\beta}+\frac{ss^\top}{100}.
\]
The two negative entries from \(J,P\) and \(I,Q\) cancel exactly; \(W_{IP}=7/225>0\) and \(W_{JQ}=12147>0\), and the support is all 48 long pairs together with the 15 short pairs in \(IB\cup QJ\). Coefficients outside this 63-pair set vanish. This preliminary rank-at-most-three PSD matrix satisfies
\[
 \langle W,\widehat K\rangle
 =v^\top\widehat K v+\frac{2/3-\lambda}{100}
 =-\frac{6860843}{378225000}<0 .
\]
Average any proposed fine-site \(G\) on each pair of groups using uniform group mass. The resulting PSD matrix is bounded by \(\widehat K\) on the charged group pairs. For a group diagonal the bound uses its exact fine diagonals and its long internal pair bounds, not assumed equality of aggregate diagonals. Because \(W\) is entrywise nonnegative on this entire support, the pairing with the aggregate comparison is negative, a contradiction.

**Three long bounds can also be omitted.** With \(\widetilde v=(-2j,-3,0,1/8,1,0)\) and \(\widetilde s=e_I+(3000/\beta)r\), use
\[
 \widetilde W=\widetilde v\widetilde v^\top+\frac{uu^\top}{4\beta}
       +\frac{\widetilde s\widetilde s^\top}{1000}.
\]
It cancels the \(IP\) block in addition to \(JP,IQ\). Its fine off-diagonal support has 60 pairs: 45 long and 15 short. It is nonnegative and its pairing is \(-48986274227/14403060150000<0\). The exact deletion repairs below certify that every bound in this 60-pair support is individually required. Both duals have rank three. A nonnegative PSD matrix of rank at most two has a Gram representation in one quadrant: orient any nonzero vector along an axis, and the pairwise nonnegative inner products force the total angular span to be at most a right angle. Rotating that span into the nonnegative quadrant gives a sum of nonnegative rank-one matrices. Such a matrix cannot pair negatively with the copositive input \(K\), so rank three is optimal among nonnegative PSD certificates.

## 3. Repair after a single deletion

By symmetry there are only two deletions to check. Below, first take the \(J\) Schur complement, then restore \(J\) by the inverse Schur operation. The raw \(J\)-to-\(A,B\) rows are zero, and the five remaining class blocks have the shifts dictated by \(\lambda\). Put
\[
 g=\frac{\lambda}{1-3\lambda/2}=\frac{239}{482},\quad
 H=2I_4-g\mathbf1\mathbf1^\top,\quad
 V=\frac12-g=\frac1{241},\quad \theta_0=z-g .
\]
Both residual \(A\) and \(B\) blocks are \(H\); the mean vector in either has squared norm \(V\).

**Delete one \(IB\) bound.** Keep the original \(PJ=QJ=x\), set \(U=1-3x/2=4/25\), \(c=gU/V\), \(d=3x^2/2\) and \(h=-(d+gU^2)/c^2\). Choose the mean contacts of the four \(A\)-vectors with \(B\) as \(\theta=(t,\theta_0,\theta_0,t)\) where \(t=2h-\theta_0\). Add just to the first \(A\)-row the \(B\)-contrast \(\delta(3,-1,-1,-1)\), \(\delta=t-\theta_0\). The affected free entry is the first \(I\)-site against the first \(B\)-site; all other \(IB\) residual entries equal \(\theta_0\). The block is PSD because
\[
 H-\theta\theta^\top/V-6\delta^2e_1e_1^\top\succ0
\]
by exact LDL, whose four pivots are greater than \(1.35,1.24,0.79,0.043\), respectively. Take residual \(P=-c\,\overline A,\ Q=-c\,\overline B\). Their cross contact is \(c^2h=-d-gU^2\), exactly the value needed for the raw long \(PQ\) to remain zero. Their diagonal and required consecutive-class contacts are restored exactly. The fine reconstruction preserves all long equalities and meets every other short bound, even those outside the fifteen of the theorem. The freed raw entry becomes \(153242497/228484000\).

**Delete one \(QJ\) bound.** Keep \(PJ=(x,x,x)\) and set \(QJ=(22/25,x,x)\), freeing only the first cap. In the residual \(AB\) rectangle make row \(i\) constant \(\theta_i\), where
\[
 \theta=(\theta_0,\theta_0,\theta_0,4h_0-3\theta_0),\qquad
 h_0=\frac{6V\theta_0}{1+6V}.
\]
This \(A,B\) block is PD: the mean/contrast decomposition gives \(\theta^\top H^{-1}\theta=h_0^2/V+6(h_0-\theta_0)^2=6\theta_0^2/(1+6V)<V\). Take residual \(P=-c\,\overline A\) as in the first repair. Set \(Q\)'s residual contacts with \(B\) to zero, with every \(A\)-site to \(t_Q=7/239=x/c\), and set its diagonal to \(D_y=812/625\). The required Schur cost for \(Q\) after eliminating \(B,A\) is \(t_Q^2\mathbf1^\top(H-\theta\theta^\top/V)^{-1}\mathbf1\), strictly below \(D_y\) by \(25203706463981989223/41862763590763236875\). Then \(P\cdot Q=-ct_Q=-x\), which cancels the \(J\)-restore cross contribution \(x\); the raw \(PQ\) remains zero. The resulting table preserves all long equalities and satisfies every other short bound, including \(PJ\). Both constructions extend to any single deletion in the same orbit by relabeling. Removing further bounds cannot harm feasibility, so this decides every short support for the fixed input.

## 4. Completing the finite classification

For completeness, the twelve indispensable deletion orbits, with \(EE,PP,QQ\) absent because the groups are singletons, are
\[
 JI,\ JE,\ JQ,\ JB,\ IE,\ IB,\ EP,\ PQ,\ QB,\ JJ,\ II,\ BB.
\]
The six dispensable orbits are \(JP,IP,IQ,EQ,EB,PB\), exactly the off-diagonal zeros of the fine dual after expansion. Sections 2–3 give the dual and the two short-orbit repairs; the rational data in the companion checker give repairs with **every other bound kept** in all twelve orbits.

Here is the reproducible encoding of those data. For a deleted pair, split its endpoints into separate singleton groups, keeping each old group remainder intact. In mass coordinates on these lumps set the diagonal \(2/n_i-\lambda\) and impose \(G r_f=0\) or \(G u_f=0\) for each of the two original support laws whose positive support does not contain both deleted endpoints (redistribute the law uniformly before reaggregating). Prescribe the listed tight entries at their raw input minus \(\lambda\). In lexicographic off-diagonal order, solve this rational affine system with leftmost RREF pivots; substitute the supplied integers divided by \(10^8\) into the free variables. For \(PQ\), use the direct completion obtained by changing only the raw \(EQ,EB,PQ,PB\) entries to
\((-17176213/12350000,565867/988000,19132787/77187500,565867/6175000)\).
Lift the other certificates by using their constant cross-lump entries on the fine sites, setting within-lump off-diagonals to \(-\lambda\), with exact fine diagonal \(2-\lambda\). Rational LDL on the full 13-by-13 matrices verifies PSD, including zero-pivot rows, and direct rational inequalities verify every bound except the one deleted. Symmetry then covers every individual pair in the corresponding orbit.

If \(S\) contains \(C\), the rank-three dual still obstructs. Otherwise omit a particular member of \(C\setminus S\); the appropriate repair for the full system with just that bound missing already compares all pairs in \(S\). This proves the claimed equivalence without enumerating the \(2^{78}\) possible supports.

**The smaller obstruction does not extend by adding independent \(J\)-sites.** If at least one \(J\)-site with zero raw contacts is appended, the input reciprocal capacity grows by \(1/2\) per new site. The unchanged right principal raw table on \(J+I+Q+B\), with those added sites, is PSD at the new shift: its base shifted form is PSD, the inverse-one law is exact there and extends with mass \(1/2\) per new site. The long clique on \(J+A\) is also PSD at the new shift, since the reciprocal capacity is at least \((|J|+4)/2\). These two tables glue on \(J+I\). Use the Gram vector of one appended \(J\)-site for \(P\). This preserves \(PA,PQ\) as exact long matches; all \(PJ,PB\) entries are free. It preserves every charged \(IB,QJ\) pair. This distinction from the all-pair extension is specific to the smaller paid support.

**Scope and reproducibility.** The proof uses standard PSD comparison and completion ideas ([Zhou, §5.1](https://arxiv.org/html/2611.38525v3#S5.SS1); [Laurent](https://pure.uvt.nl/ws/files/1216905/Real.pdf)). The exact support classification is specific to this input. No minimum site count or unrestricted along-path conclusion is asserted. The companion Python checker uses only exact rational arithmetic.

