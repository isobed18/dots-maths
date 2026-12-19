# Marked chord inequalities for odd polygons and sharp CAT(0) bounds for cycle complements

> **Priority and scope correction, 19 December 2026:** This is the historical Version 6 text. Grenfell’s earlier proof covers the unweighted results. [Read the correction](CORRECTION.md) before relying on statements about what was open.

**İshak Bedir Yorgancı and Codex**

## Abstract

We prove Tomar's marked chord inequality for every convex Euclidean polygon with an odd number of labels at least seventeen. Together with the known smaller cases, this gives the sharp CAT(0) inequality for every odd cycle complement. The matching graph-tensor exponent uses Tomar's spectral hypotheses. Separately, we prove the high-chord balanced-split assertion for odd sizes five through thirteen and for every odd size at least fifty-five. For fifteen labels under closed high chord, we prove it on at most six support sites and on six specified seven-site occupations, with one block working for every legal tie assignment. The unrestricted balanced-split problem remains open here for odd sizes fifteen through fifty-three.

## 1. Statements

Let $x_0,\ldots,x_{n-1}$ be Euclidean labels in convex cyclic boundary order, with $n=2m+1$ and $m\ge2$. The order follows one traversal of the boundary; repeated labels and order-preserving convex degenerations are allowed. Write $S$ for the perimeter, $D=\sum_{i<j}|x_ix_j|$ for the chord sum, and $R_k=\sum_j|x_kx_j|$. Define
$$
F_k=m^2S-D-(m-1)R_k,\qquad H=(4m-1)D-nm^2S.
$$
Since $\sum_kR_k=2D$, we have $\sum_kF_k=-H$. Thus $H>0$ is necessary for a strict counterexample to the marked inequality.

**Theorem 1 (marked chord inequality).** For every $m\ge8$, some mark satisfies $F_k\ge0$.

**Corollary 2 (odd cycle complements).** Let $G=\overline C_{2m+1}$ and let $d$ be any distance table realized by its labels in a CAT(0) space. For $m\ge2$,
$$
\sum_{ij\in E(G)}d(i,j)\le L_m C(d),\qquad
L_m=\frac{(m-1)(2m+3)^2}{4(m+1)},\qquad
C(d)=4\max_{p\in\Delta}\sum_{i<j}p_ip_jd(i,j),
$$
where $\Delta$ is the probability simplex on the labels. The constant is sharp. Under hypotheses H1, H3, H5, H6 and H13 of Tomar's Theorem C [1], the graph-tensor exponent equals $L_m$ over every field. The metric inequality does not require those hypotheses.

For a consecutive far block $f_1,\ldots,f_m$ with preceding cap $L$ and following cap $R$, put $\delta_i=|Lf_i|-|Rf_i|$ and let $\ell$ be the internal far-chain length. Assign each $f_i$ to its closer cap, with either assignment legal at a tie. Let $A$ and $B$ be the index sets assigned to $L$ and $R$. Tomar's balanced score is
$$
\begin{aligned}
J&=m^2\bigl(|Lf_1|+\ell+|f_mR|\bigr)-\sum_{i<j}|f_if_j|
       -m\sum_i(|Lf_i|+|Rf_i|),\\
E_{\rm bal}&=J-\frac{m-1}{m}\sum_{i\in A,\,j\in B}(\delta_j-\delta_i).
\end{aligned}
$$
Here $J=I/2$ in [1, §10.2]; on a legal assignment the difference in each mixed pair is the sum of two absolute radial gaps.

**Theorem 3 (balanced splits).** If $H>0$, a split with $E_{\rm bal}\ge0$ exists for $m=2,3,4,5,6$ and every $m\ge27$. For $m=3,4,5,6$, the conclusion holds under $H\ge0$ with one block working for every legal tie assignment. In the heptagon proof the chosen block has score at least $2s_{\rm mid}+\ell/20$, where $s_{\rm mid}$ is the middle singleton Crofton weight. For $m=4,5$ the score is strictly positive when all positions are distinct; for $m=6$ the lower bound is $\ell/4000$.

**Proposition 4 (fifteen labels).** Assume $m=7$ and $H=27D-735S\ge0$. If the labels occupy at most six sites, one block has $E_{\rm bal}\ge0$ for all legal tie assignments. If they occupy seven distinct sites in proper convex cyclic order, the following cyclic run multiplicities, up to rotation and reversal, each admit one block with $E_{\rm bal}>0$ for all legal tie assignments:
$$
2223222,\quad 2223132,\quad 1222323,\quad 1222332,\quad 1223322,\quad 1223232.
$$
The seven-site cases require no extra short-edge, thickness or prescribed-count premise. Proposition 4 does not treat unrestricted $m=7$.

## 2. Proof of the marked inequality

**The six finite sizes.** For each cyclic interval $I$ of size at most $m$, let $w_I\ge0$ be its half-Crofton cut mass. A generic line cuts a convex boundary in two places, so the cuts are circular and
$$
d(u,v)=\sum_{I\mid u,v}w_I,\qquad S=2\sum_Iw_I,\qquad D=\sum_I |I|(n-|I|)w_I.
$$
The first sum ranges over cuts separating $u$ and $v$. The identities extend to convex-order limits. In a strict counterexample $H>0$; choose a largest cut among widths with positive $H$-coefficient. These widths are $m$ alone for $m=8$ and $m-1,m$ for $9\le m\le13$. Rotating its start to zero leaves one or two sectors per size, with weak comparisons retaining ties.

For each sector, lift the linear constraints to the moment variables $w_Iw_J$ and add the Ptolemy, Euclidean four-point and squared Gram rows. Average with the reflection fixing the chosen interval. This preserves nonnegativity and all sector constraints. An exact positive integer combination of valid rows has strictly negative value on each nonzero averaged table: every folded coefficient is negative. This is impossible. [Appendix A](appendix-a-finite.md) gives all eleven certificates; its [sector lemmas](appendix-a-lemmas.md) justify the additional rows. No rank-one claim is made about the averaged table.

**All $m\ge14$.** Exclude the coincident case and normalize the diameter to one. The signed strip argument, keeping the difference of the two radial gradients on each far leg, forces a strict counterexample to have $S>10857/5000$. Put $\varepsilon=S/4-2D/n^2$ and $a_m=(2m-1)/(n(4m-1))$. The arclength-circle comparison and $H>0$ give
$$
\frac{(S-2)^2}{4S}\le\varepsilon<\frac{a_mS}{4}.
$$
Thus $S<23/10$ for $m\ge14$, and $2D/(n^2S)>2m^2/(n(4m-1))\ge392/1595$.

A diametral pair divides the boundary into chains of lengths $Sp$ and $S(1-p)$, with $1/S\le p\le1/2$. Within a chain, arclength bounds a chord. Across chains at fractional arclengths $t,u$, take the minimum of the two routes through the anchors and the Ptolemy bound $Sp(1-p)(t+u-2tu)$ for the chord divided by $S$, together with $1/S$. Round to an arclength grid, retaining the rounding error. A rational anchored Gram residual on the zero-mass subspace bounds the energy of every rounded probability distribution. The exact 202-rectangle parameter cover bounds the mean normalized chord, including rounding, strictly below $392/1595$, a contradiction. See [Appendix B.6–B.7](appendix-b-analytic.md).

**Transfer to CAT(0).** In Tomar's majorization argument, adjacent distances are preserved and other distances can only decrease from the Euclidean comparison to the original CAT(0) polygon. The nonadjacent coefficients of $F_k$ are nonpositive, so a valid planar mark transfers. Apply [1, Proposition 10.4] for $m\ge8$ and [1, Theorems 8.6 and 8.12] for $2\le m\le7$. The attaining tripod is given by [1, Lemma 8.5 and Proposition 8.10]. The spectral reduction is separate. Unmarked distance-perimeter inequalities [3] do not select the radial term $R_k$.

## 3. Proof of the balanced results

**Five through thirteen labels.** For pentagons, the maximal adjacent-pair cut selects the block and a Ptolemy inequality pays its mixed correction. For heptagons and nonagons, cut inequalities yield the all-ties block; the nonagon proof uses a finite quadratic cover. The hendecagon and tridecagon proofs exclude the failure region by exact Euclidean quadratic certificates. The tridecagon argument retains the $\ell/4000$ margin. See [Appendix B.11 and B.14–B.15](appendix-b-analytic.md), [Appendix B.20](appendix-b20-hendecagons.md), and [Appendix B.23](appendix-b23-tridecagons.md).

**All $m\ge27$.** A diameter-median split in a certified thin strip has nonnegative balanced score. Keeping both the coupled angular gradients and separate chain heights avoids charging both near-leg losses against the same transverse span. Outside that strip, high chord constrains the rounded masses in the lens energy bound; the exact cover rules out the remaining perimeter band for $m\ge38$. Finite-label interpolation and sharper strips cover $27\le m\le37$. See [Appendix B.8–B.10 and B.12–B.13](appendix-b-analytic.md). This uses high chord, not the failure of ordinary MAX.

**Fifteen labels.** [Appendix C](appendix-c-fifteen-labels.md) gives the bounded-support proof and the six complete occupations. In each seven-site case an exact Ptolemy certificate forces an admissible adjacent contraction. A Euclidean cover then certifies a common positive block on the original labels. It transfers each potentially legal original count separately and never assumes it stays legal after contraction. The routing polynomial alone proves neither positivity nor planar realizability.

## 4. Scope and reproducibility

The metric part of [1, Conjecture 10.3] is proved. The stronger [1, Conjecture 10.6] remains open here for unrestricted $7\le m\le26$. The fifteen-label results narrow one of these cases without changing its previously known conditional tensor exponent.

The [reproducibility guide](../../repro/README.md) and appendices link the exact inputs and checkers. Floating-point searches found candidates; the proofs use directed bounds and exact arithmetic.

**Contribution disclosure.** Codex is the OpenAI AI research assistant used for proof development, certificate search and checking, and manuscript preparation. This preprint has not been peer reviewed.

## References

1. Tejasvi S. Tomar, *Euclidean prices for tensors and graphs*, 2026, version 5. [Author version](https://hexagonmath.org/2612.00226v5). [DOI 10.5281/zenodo.25166201](https://doi.org/10.5281/zenodo.25166201).
2. Zhengyang Wang, Yichuan Cao, Hongbo Li and Xiao-Shan Gao, *Three-Block Bounds for the Asymptotic Rank of Weighted Graph Tensors*, 2026. [arXiv:2611.37796](https://arxiv.org/abs/2611.37796).
3. Adrian Dumitrescu, *Metric inequalities for polygons*, *Journal of Computational Geometry* 4(1), 79–93 (2013). [DOI 10.20382/jocg.v4i1a4](https://doi.org/10.20382/jocg.v4i1a4).
4. Antonios D. Melas, *The best constant for the centered Hardy–Littlewood maximal inequality*, *Annals of Mathematics* 157 (2003), 647–688. [Journal article](https://annals.math.princeton.edu/2003/157-2/p08).
