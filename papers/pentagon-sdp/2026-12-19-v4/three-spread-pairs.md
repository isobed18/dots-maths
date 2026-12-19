---
title: "Three short pairs across pentagon rectangles"
author: "İshak Bedir Yorgancı"
date: "19 December 2026"
geometry: margin=0.88in
fontsize: 10pt
papersize: a4
colorlinks: false
mainfont: Latin Modern Roman
mathfont: Latin Modern Math
---

**Preprint.** Mathematical and computational assistance: OpenAI Codex.

**Abstract.** In a pentagon of five clone classes with at most two nonsingleton classes, an ordinary semidefinite comparison at the original input capacity can match all structural long pairs and dominate any three selected short pairs meeting at least two original rectangles. The number of fine sites is unrestricted. The proof uses matching and positive semidefinite gluing, with a separate analytic Gram construction for the equal-size fan.

## 1. Statement

Take five nonempty classes in cyclic long order. Within-class and cyclic-neighbor pairs are structural long. Each other class pair is a potential short rectangle, even if an individual decrement is zero. Set \(a=2-\sqrt2\). Let \(B\) be symmetric, zero on the diagonal and long pairs, with independently selected entries in \([0,a]\) on potential short pairs. Put
\[
 \lambda=\min_{x\ge0,\ \mathbf1^\top x=1}x^\top(2I+B)x,\quad
 D=2J-2I-B,\qquad {\cal C}=4-2\lambda.
\]
There are at least five fine sites, so \({\cal C}>0\), for example by the uniform trial. We seek \(H\succeq0\) with \(H_{ii}=2-\lambda\), \(H_{ij}=-\lambda\) on long pairs and \(H_{ij}\le B_{ij}-\lambda\) on marked pairs. Indeed \(2H/{\cal C}\) is a unit-diagonal Gram matrix, so its implied distance \((1-2H_{ij}/{\cal C})/2\) matches \(D_{ij}/{\cal C}\) on long pairs and dominates on the marks. Unmarked short entries have no further constraint.

**Theorem.** If at most two classes are originally nonsingleton, such a matrix exists for every choice of three distinct potential short pairs in two or three original rectangles, for every choice of their fine endpoints and of all input decrements. Consequently no nonnegative objective supported on the long pairs and these marks separates the input from the ordinary semidefinite relaxation. The theorem imposes no bound on the total number of sites.

This is different from the [single-rectangle result through thirteen sites](https://github.com/isobed18/dots-maths/blob/0f87d0170f034b64fb3fa7f805172e83623ea964/papers/pentagon-sdp/2026-12-19-v3/one-rectangle-three-pairs.pdf) and from the [representative-transversal construction](https://github.com/isobed18/dots-maths/tree/4da766758ebc303a2251596f3fb43290a450a1f0/papers/pentagon-sdp/2026-12-19-v2). No path-strengthened or general CAT(0) conclusion is asserted.

## 2. Two completion tools

**Long pivot.** Let all pairs inside a pivot of size \(N\) be long. The uniform pivot trial gives \(t=2/N\ge\lambda\). At shift \(t\) take the pivot block \(2I-tJ\) and outside block \(2I-tJ\) of their respective sizes. Match each outside site to a distinct pivot site by an unmarked short pair and let \(U\) have a raw entry \(2\) on the matching and zero elsewhere. The cross block is \(L=U-tJ\) of the corresponding rectangular shape. Its columns are zero sum. The pivot is zero on constants and twice the identity on contrasts, so the generalized Schur complement is
\[
 (2I-tJ)-\tfrac12 L^\top L=2I-\tfrac12 U^\top U=0 .
\]
Every required raw off-diagonal entry is zero: pivot and exterior raw blocks are zero off the diagonal, and the cross entries that are nonzero were unmarked and short. Add \((t-\lambda)J\).

**Clique gluing.** On any chosen clique take the actual restricted matrix \(M=2I+B\). If its off-diagonal row sum maximum is \(s<2\), then \(M\) is positive definite. Its inverse on \(\mathbf1\) has positive entries: if \(m=\min(M^{-1}\mathbf1)\le0\) and \(L=\max(M^{-1}\mathbf1)>0\), then \(1\le2m+sL\) and \(1\ge2L+sm\), so \(2-s\le(4-s^2)m\), an impossibility. Normalizing that inverse gives a supported probability trial, so \(\lambda\le1/(\mathbf1^\top M^{-1}\mathbf1)\). Thus \(M-\lambda J\succeq0\) by Cauchy–Schwarz. The row bound holds wherever short degree is at most three because \(3a<2\). If such cliques agree on the master overlap, their Gram representations glue: identify the spans of identical overlap vectors by an isometry and use a new orthogonal complement for the added vectors. All remainder sites of a class are attached together so their mutual long pairs are preserved.

## 3. Combinatorial cases

**Two long-adjacent nonsingletons.** Write the long order \(A,B,X,Y,Z\) with the last three singletons, and pivot on \(A\cup B\). Donors of \(X\) lie in \(A\), donors of \(Z\) lie in \(B\), and \(Y\) can use either. Remove the marked incidences. If neither outer neighborhood is empty, Hall holds: their disjoint union has at least two; for each pair involving \(Y\), use its at least two donors unless \(N=4\) and all three marks hit \(Y\). In that case both outers retain their full neighborhoods of size two. The full triple sees at least \(N-1\) donors, since removing a donor from the union costs two deletions. If an outer neighborhood, say \(X\)'s, is empty, the two marks are exactly the two edges to the size-two class \(A\); three marks within a single rectangle are excluded. Use both sites of \(A\), the three singletons and one site of \(B\) (the possible marked \(B\)-endpoint) as master. Its short degree is at most three. Attach the entire remainder of \(B\) along its representative and the two long-neighbor classes \(A,X\), using the same entries. The remainder has only long pairs within the attachment. Reflect if \(Z\) is empty.

**Two long-nonadjacent nonsingletons, or fewer, with at most two marked endpoints per class.** Write the order \(A,K,B,Q,P\), allowing dummy singleton \(A,B\). The master contains all marked endpoints and one arbitrary site from each untouched class. The only short rectangles are \(AB,AQ,BP,PK,KQ\); the degree is at most three. The remainder of \(A\) attaches on its representatives and \(K,P\), that of \(B\) on its representatives and \(K,Q\). No required long pair joins these two remainders, and no remainder contains a marked site. Glue each to the master.

**A fan with three distinct fine endpoints in \(A\).** The short targets are \(B,Q\); all three marks cross out of \(A\), using both rectangles and at most one deletion per site of \(A\). If \(A\) is the only nonsingleton, use the pivot \(A\cup\{K\}\). The two target singletons have nonempty donor sets in \(A\) whose union is \(A\), and the third outside singleton \(P\) uses \(K\). For two unequal nonsingleton shore sizes, use the larger shore and \(K\). If \(A\) is larger, \(B\) and \(Q\) compete for \(A\): a singleton outside subset loses at most two donors, while any subset of size at least two sees every donor, and \(|B|+1\le|A|\). The remaining singleton \(P\) uses \(K\). If \(B\) is larger, \(A\) and \(P\) compete for \(B\). Each \(A\)-site loses at most one donor, \(P\) loses none, and \(|A|+1\le|B|\); \(Q\) uses \(K\). Relabel if the fan is from \(B\).

## 4. Equal fan

In long order \(A,K,B,Q,P\), set \(|A|=|B|=p\ge3\); let \(m=1\) or \(2\) count the \(AQ\) marks and \(k=3-m\) the \(AB\) marks. Set
\[
a_*=\frac{577}{985}>a,\quad u=\frac{1}{2+a_*},\quad r=4u-1,\quad D_*=8u^2,\quad t=\frac{1}{p/2+2u}.
\]
On \(A,K,P\) take probability weights proportional to \(1/2\) on each \(A\)-site and \(u\) on each singleton. Since \((2-a_*)^2=2-1/985^2\), the rational cap is an upper bound on the actual \(KP\) decrement. With raw \(KP\) capped at \(a_*\), these weights give energy \(t\), so \(t\ge\lambda\).

At this shift, construct the Gram of \(A,B,K\) using diagonal \(2-t\), long entries \(-t\), and \(AB\) raw block \(X\) (subtract \(tJ\) to get the Gram entries). Give \(X\) rows of sum \(2\) on the \(m\) rows marked to \(Q\) and \(R=2-D_*/(p-m)\) elsewhere, and give every column sum \(2-D_*/p\). Begin with row-constant \(R_i/p\). To cancel marks in a common column, subtract
\[
 \frac{Rp}{(p-1)(p-k)}(\Pi\mathbf1_S)(\Pi e_j)^\top,\qquad \Pi=I-J/p ,
\]
where \(S\) is the set of the \(k\) marked rows and \(j\) their column. To cancel two marks in distinct columns, subtract the projected partial permutation of the two marked positions, scaled by \((R/p)/(1-2/p+2/p^2)\). Both corrections have zero row and column sums and cancel all the marked entries.

Eliminating \(K\) gives both diagonal blocks \(A_0=2I-2J/(p+r)\) and cross block \(X-2J/(p+r)\). In an orthonormal mean/contrast decomposition \(A_0\) has eigenvalues \(2r/(p+r)\) and 2, respectively. The norm of the cross block normalized by \(A_0^{-1/2}\) on both sides is bounded by the norm of
\[
 \begin{pmatrix}|\rho|&0\\\eta&\kappa\end{pmatrix},\qquad
 \rho=1-\frac{D_*(p+r)}{2pr},\qquad
 \eta^2=\frac{D_*^2m(p+r)}{4p^2r(p-m)} .
\]
Indeed, the column sums leave only the mean-to-contrast mixing in the \(A\)-rows, and the norm of the row-sum contrast vector is \(D_*\sqrt{m/[p(p-m)]}\). The common-column correction gives \(\kappa^2=R^2k/[4(p-1)(p-k)]\). For distinct columns the projected partial permutation has norm at most one, hence \(\kappa\le1/(p-2+2/p)\).

Direct substitution gives \(3867/10000<u<3868/10000\), \(r>1367/2500\) and \(19/16<D_*<6/5\). These imply the following uniform bounds: \(|\rho|<3/10\), \(\eta^2<2/15\) for \(m=1\) and \(<8/15\) for \(m=2\). For \(\rho\), use \(D_*/(2r)-1=(2u-1)^2/r\), and check the magnitude at \(p=3\); \((1+r/p)/[p(p-m)]\) decreases with \(p\), so the two \(\eta\) bounds also reduce to \(p=3\). In the common column with \(k=2\), use \(R\le45/32\) at \(p=3\) and \(2/[(p-1)(p-2)]\le1/3\) for \(p\ge4\) to get \(\kappa^2<1/2\). In the common column with \(k=1\), \(\kappa^2\le1/4\). In distinct columns \(\kappa\le3/5\). In all cases \((1-\rho^2)(1-\kappa^2)>\eta^2\), proving contraction and hence positivity of the Gram on \(A,B,K\).

In that Gram space take \(P=-K-c\sum A_i,\ Q=-K-c\sum B_i\), where \(c=1/(2u)\). The identities \(2-pt=4ut\), \(2t+cpt=2c\), \(4uc^2=2c\), and \(D_*c^2=2\) give the new diagonals \(2-t\) and long entries \(PA_i,QB_i,PQ\) equal to \(-t\). In particular
\[
 P\cdot Q=(2-t)-2cpt+c^2[p(2-pt)-D_*]=-t .
\]
The raw \(QA_i\) is \(c(2-R_i)\), zero at every \(AQ\) mark. The \(AB\) marks were canceled. Free output entries such as \(KP,KQ\) need not obey the physical input cap. Adding \((t-\lambda)J\) finishes the proof.

## 5. A three-class corollary

The same gluing method also applies when exactly three classes are nonsingleton, one has size two, the other two are long-nonadjacent, and each of those two contains at most one marked endpoint. Use both fine sites of the size-two class and exactly one from each other class as the master. The master's short degree is at most three, as only one class contributes a second representative. Attach each remainder along its representative and the representatives of its long neighbors; those attachments have short degree at most two, and the two omitted groups require no mutual long entries. The marks are all in the master. This does not cover arbitrary fine endpoints in three nonsingleton classes.

## 6. Scope and references

The proof is analytic at all class sizes. The accompanying exact rational replay checks the scalar constants and representative equal-fan Grams; those finite samples are not used as exhaustive evidence for the theorem.

- H. Zhou, [*Asymptotic Spectral Geometry and the Complexity of Tensors*, v3, §5](https://arxiv.org/html/2611.38525v3#S5), for the ordinary relaxation, not the marked comparison.
- M. Laurent, [*The Real Positive Semidefinite Completion Problem for Series-Parallel Graphs*](https://doi.org/10.1016/0024-3795(95)00741-5), for the PSD-completion context.
- P. Hall, [*On representatives of subsets*](https://doi.org/10.1112/jlms/s1-10.37.26), for matching.
