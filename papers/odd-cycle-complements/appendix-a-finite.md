# Appendix A: Exact finite proofs

Numbered theorem cases, full sector conditions, integer certificate digests and exact replay statements.

## A.1 Finite certificate for MAX(8)

### 1. Necessary constraints on a counterexample

Write $F_k=64S-D-7R_k$. The case $S=0$ is immediate. Otherwise a counterexample has all $F_k<0$, so $H=31D-1088S>0$, since $\sum_kF_k=1088S-31D$.

A split consists of an eight-label far path $f_1,\ldots,f_8$ and the cap $p_0=b,p_1,\ldots,p_8=c$ that follows it cyclically. Put
$$
J=64(P_F+|f_8 b|+|f_1 c|)-D_F
       -8\sum_{i=1}^8 (|f_i b|+|f_i c|),
$$
where $P_F$ is far path length and $D_F$ its unordered pair sum. If $U$ is the Crofton mass of cuts whose smaller side has fewer than eight labels, a counterexample satisfies the following weak constraints **for all splits**:
$$
U\ge S/19,\qquad J\le -S/80000,\qquad
140J+\sum_{j=0}^7 w_j |p_j p_{j+1}|\le0,
\quad w=(0,60,196,329,329,196,60,0).
$$
The proof of these three reductions is given in Sections 4–6. The weak inequalities only enlarge the bad region.

### 2. Largest anchor and moment rows

For every cut $K$ that is a cyclic interval of length 1 through 8, let $x_K$ be half its Crofton mass. There are 136 such cuts, indexed by length, then by start label. Then
$$
d(u,v)=\sum_K x_K\mathbf 1_{\{K\text{ separates }u,v\}},\quad
S=2\sum_K x_K,\quad D=\sum_K |K|(17-|K|)x_K.
$$
Convexity guarantees that the smaller set cut off by a line is a cyclic interval. The case of a degenerate polygon follows by taking limits. The $H$-row has coefficient 56 on length-eight cuts, and strictly negative coefficients on shorter cuts, so $H>0$ forces a positive length-eight mass.

Rotate so a largest length-eight cut is $K_0=[0,7]$, cut index 119 using zero-based indices. Keep $x_{K_0}-x_K\ge0$ for every other length-eight cut. Include $H\ge0$, all $-F_k\ge0$, and the three conditions of Section 1. The latter include $19\sum_{|K|<8}x_K-\sum_Kx_K\ge0$ and $-40000J-\sum_Kx_K\ge0$. Multiplying any of these linear rows by any $x_j\ge0$ gives a valid quadratic row in $M_{ij}=x_i x_j$.

For a cyclic quadruple with adjacent sides $a,b,c,d$ and diagonals $e,f$, also include the Euclidean rows
$$
ac+bd-ef\ge0,\quad
(a+c)^2+(b+d)^2-(e+f)^2\ge0,\quad
a^2+b^2+c^2+d^2-e^2-f^2\ge0.
$$
These are Ptolemy, the squared opposite-side-sum bound, and Euler's inequality. For the middle row, write the oriented sides as $u+w,v-w,-u+w,-v-w$. Then $a+c\ge2|u|$, $b+d\ge2|v|$, and the diagonals are $|u+v|$, $|u-v|$. Cauchy–Schwarz and the parallelogram law prove the row. Euler's left side is four times the squared distance between the diagonal midpoints.

Reflection $i\mapsto7-i\bmod17$ preserves the privileged cut and permutes valid rows. Average the hypothetical moment table with its reflection. It stays nonnegative, nonzero, and feasible for every valid row. There are **4,708** reflection orbits of unordered cut pairs. In these orbit coordinates use $z_{ij}=M_{ij}$ off the diagonal and $z_{ii}=M_{ii}/2$ on the diagonal. Therefore the contribution of $(u\cdot x)(v\cdot x)$ is $u_i v_j+u_j v_i$ on the unordered pair $(i,j)$, also when $i=j$. Fold contributions into their orbits. This does not require the averaged table to be rank one.

### 3. Exact finite certificate

The compact data give **612 positive integer weights**: 553 linear rows multiplied by cut coordinates, and 59 quadrilateral rows (49 Ptolemy, five diagonal-sum, five Euler). Each row is reduced by the positive gcd of its coefficients. The weighted combination is strictly negative in **every** orbit coordinate; its maximum coefficient is **−999959727954**. That is impossible for a nonzero nonnegative feasible moment vector.

The pure-Python verifier reconstructs the rows and checks the result without floating point, a solver or third-party packages. An independent vectorized reconstruction supplies a second integer-only check. To replay:




The compact certificate SHA-256 is **83c3af0e073708daab29f941647c34900851ed038853ec35c5487692c6926ea9**. The optional discovery program used numerical LP, but no numerical output is trusted by either checker.

### 4. Signed collapse and cap margins

For a fixed endpoint mark, collapse all eight far labels to one $f_i$ and average over $i$. This recovers the original distances from the far labels to the cap, loses the within-far distances, and replaces the far path by two bridges. The original score minus this average is precisely $J$.

In the collapse to a single $f$, project $p_j$ onto $q_j=b+t_j(c-b)$ on the chord, set $\phi(x)=\operatorname{dist}(x,[b,c])$, and put $g=|fb|-|fc|$. Convexity of distance on the chord gives
$$
|fp_j|-|fc|\le\phi(p_j)+(1-t_j)g.
$$
For the $b$-mark, remove the signed radial term and telescope the remaining cap distances. Writing $u_j=j(8-j)/64$, the leftover is at least
$$
\Gamma_b=\sum_{j=1}^7 64(1-u_j-\sqrt{1-2u_j})|p_jp_{j+1}|.
$$
Indeed the cap pair sum plus seven times the radial sum from $b$ equals $8\sum_{r=1}^8|p_rb|$ plus the pair sum on $p_1,\ldots,p_8$. Bound the latter by path lengths, charging $j(8-j)$ per unit of edge $j$. The first cap edge cancels in the telescope; the remaining directional vector is $8[j\nabla\phi-(8-j)\nabla d_b]$. The two gradients have nonnegative inner product and norms at most one, by the clamped chord projection formula. This gives the stated norm bound. Reversal gives $\Gamma_c$ with reversed weights.

After average collapse, $F_b\ge J+\Gamma_b-k_bG$, $F_c\ge J+\Gamma_c+k_cG$, where $G=\sum_{f\in F}(|fb|-|fc|)$, $k_b=\sum_j(1-t_j)$, and $k_c=\sum_jt_j$, taking only interior cap labels in these two sums. Select $b$ if $G\le0$, $c$ otherwise. Then $F^*\ge J+\min(\Gamma_b,\Gamma_c)$. Every nonomitted edge in the selected margin has coefficient at least $3/7$. Comparing squares gives the common lower coefficients $w/140$ in Section 1. Zero edges and coincident endpoints follow by continuity; the bound can also be derived with a constant chord projection when $b=c$. See the signed-collapse derivation (Appendix A.7) for another derivation using averaged convex distance.

### 5. A slightly negative split suffices

On far edge $j$, put $p=j(8-j)/64$ and $s(x)=\sin(\angle bxc/2)$. The same path bound and the far radial telescope give
$$
J\ge64\sum_j\int_{\text{edge }j}(1-p-\sqrt{1-4p+4ps(x)^2})\,dx.
$$
The squared relative norm of the directional vector is $1-4p+4ps^2$, by the angle between the two unit distance gradients. In particular $J\ge-16P_F$, and $s^2\le135/256$ everywhere suffices for $J\ge0$.

Normalize $S=1$ and let a split have $J\ge-e$, $e=1/80000$. Assume $F^*\le0$. The selected cap margin gives a path of eight consecutive cap labels of length at most $e/(3/7)$. Make it the next far path; $J\ge-16P_F$ and a second cap-margin step give a disjoint eight-label path. Their lengths are both at most $d_0=16e/(3/7)^2<1/900$. Collapse them to anchors $a,c$, with singleton $b$, in order $a^8,b,c^8$. Each displacement is at most $d_0$. Put $A=|ab|,B=|bc|,L=|ac|$. Perimeter gives $A+B+L\ge1-34d_0$. Every mark varies by at most $2672d_0$ (perimeter term 2176, total distances 272, radial term 224, all times $d_0$). The two outer template marks are $56(A+B-L)-7A$ and $56(A+B-L)-7B$, so
$$
A+B-L\le \min(A,B)/8+(2672/56)d_0 .
$$
When all three separations are at least $65d_0$, project onto $ac$. The half-angle sine at either outer anchor is at most $21/32$, because $1-1/8-(2672/56)/65>1-2(21/32)^2$. Passing to the actual far path adds at most $4/65$ to its half-angle sine: each ray vector moves by at most $2d_0$ and normalization has error at most twice perturbation over original length. The sum squared is below $135/256$. The case $L<65d_0$ is impossible, since the displayed bound gives $L\ge(15/16)(A+B)-(2672/56)d_0$ and then $A+B\ge1-99d_0$. If $A$ or $B$ is below $65d_0$, merge the singleton with that block. The displacement is at most $66d_0$; the center separation is at least $(1-164d_0)/2$ by the perimeter inequality. The other eight-label path starts from zero angle in the template and has actual half-angle sine at most $4\cdot66d_0/[(1-164d_0)/2]\le33/46$, again with square below $135/256$. Thus some actual split has $J\ge0$. This proves the required approximate-score row. The full repair notes (Appendix A.7) record the same estimates.

### 6. The small-unbalanced-mass reduction

The proved Ptolemy charge lemma (Appendix A.8) is included here in reduction form. Write Crofton masses as $\lambda=2x$, normalize $S=1$, and take the largest balanced cut $F=[0,7]$ of mass $a$. Let $W$ be the sum of the other balanced cuts crossing it. For each far edge $j$, form the quadruple $j-1,j,8,16$ with opposite adjacent-pair masses $X_j,Y_j$, where $X_j\ge a$ groups the far pair and $Y_j$ splits the far edge and cap. The singleton masses $\mu_p,\mu_q,\mu_b,\mu_c$ satisfy $aY_j\le X_jY_j\le\mu_p\mu_b+\mu_q\mu_c$. The first two singleton classes arise only from internal far intervals. A proper far interval omitting $l,r$ labels on its two ends receives $R(8+R)\lambda$ in $2J$, where $R=l+r$, and the negative charges are $j(8-j)Y_j$. This is the same cut formula used in the checker. Charge each Ptolemy product to its neighboring internal far interval. At an omission of just one label, the relevant cap singleton is at most $a+U$: its only balanced contributor is the adjacent disjoint interval. In general it is at most $a+U+W$. If $U\le2a/7$ and $U+W\le2a/3$, this pays every charge: for $l,r\le1$, use $7R(1+U/a)\le R(8+R)$; otherwise use $10(8R-l^2-r^2)\le6R(8+R)$. Thus $J\ge0$.

To bound $W$, cover its two oriented families using the quadrilaterals $(0,7,8,15)$ and its reflection $(7,0,16,9)$. In the first family the two charged singleton classes isolate 7 or 8; in the reflected family they isolate 0 or 16. Their smaller sides have at most seven labels and the selected vertex must be inside the short side. The two budgets are disjoint since such a short cyclic interval cannot contain a label from both pairs. If $M_+,M_-$ are the maxima within these two singleton pairs, $M_++M_-\le U$. Ptolemy in either quad yields $W_\pm\le M_\pm/(a+M_\pm)-M_\pm$: its $X$ covers $a$, its $Y$ covers $W_\pm$, and the two remaining singleton masses sum to at most $1-a-W_\pm-M_\pm$. Concavity gives $W\le v/(a+v/2)-v$ with $v=M_++M_-$.

Set $u=1/19$, $a_0=27/100$, $a_{\min}=(1-u)/17$. If $U\le u$ and $a\le a_0$, the last function is increasing up to $u$: $a-(a+u/2)^2$ is concave and positive at both endpoints of $[a_{\min},a_0]$. Also $1-U\le3a+W$, since only two balanced cuts are disjoint from the anchor, each at most $a$. It follows that $1\le3a+u/(a+u/2)$, impossible by convexity since the two endpoint values are $13844/17119$ and $55603/56300$. Thus $a>a_0$. Now upper-bound $W$ using $a_0$, obtaining $U+W\le u/(a_0+u/2)=100/563<2a_0/3$, while $U<2a_0/7$. This proves $J\ge0$ in the small-unbalanced-mass region and establishes the last necessary row.


## A.2 Finite certificate for MAX(9)

### 1. Bad region and the two genuinely necessary anchor sectors

Put $F_k=81S-D-8R_k$ and $H=35D-1539S$. If $S=0$ the claim is immediate. Otherwise a counterexample has $H>0$ since $\sum F_k=-H$. Every relevant line cut has a smaller side a contiguous interval of length at most nine; letting $x_K$ be half its Crofton mass, one has
$$
d(u,v)=\sum_K x_K \mathbf{1}_{K\text{ separates }u,v},\quad
S=2\sum_K x_K,\quad D=\sum_K |K|(19-|K|)x_K.
$$
The 171 cut coordinates are ordered by length, then cyclic start, both with zero-based labels. In the $H$-row the coefficients at lengths nine and eight are respectively 72 and 2, while all others are strictly negative. Thus some width-eight or width-nine mass is positive. Choose a largest among these two widths, rotate it to start at 0, and call its width $a\in\{8,9\}$. Ties cause no problem. In either sector the chosen coordinate is no smaller than **every** width-eight or width-nine coordinate.

The width-eight sector cannot be dropped. The exact transfer obstruction gives a Euclidean high-chord triangle with multiplicities $8,8,3$ and no width-nine mass. An independent geometric argument (Appendix A.13) also settles MAX(9) when the width-nine mass fraction is at most $1/25$. Neither certificate below uses that extra analytic reduction.

For every cyclic split into a nine-label far path $f_1,\ldots,f_9$ and the subsequent cap $p_0=b,\ldots,p_9=c$, put
$$
J=81(P_F+|f_9b|+|f_1c|)-D_F-9\sum_{f\in F}(|fb|+|fc|).
$$
A counterexample satisfies $U/S\ge1/27$, $J\le-S/100000$, and
$$
16J+\sum_{j=0}^8 w_j|p_jp_{j+1}|\le0,\qquad
w=(0,7,23,41,53,41,23,7,0),
$$
where $U$ is the mass of cuts of width below nine. The cap-margin and approximate-repair constants are derived and independently rational-checked in the transfer note; the signed-collapse and path arguments are the same as the MAX(8) proof (Appendix A.1) with those 19-label constants. Here is the dependence of the three rows:

- An average collapse of all far labels to a single far point changes each fixed cap mark by $J$. With the signed radial sum retained, one endpoint's collapsed margin pays its nonomitted cap-edge sums; the exact edge coefficient is $81-j(9-j)-9\sqrt{81-2j(9-j)}$. Its lower bound $7/16$ and the two-sided common lower coefficients $w/16$ follow by squaring.
- The far norm estimate gives $J\ge-20P_F$ and $J\ge0$ when the half-angle sine squared is at most $85/162$ along the far path. Under $F^*\le0$, a split with $J\ge-S/100000$ yields two disjoint nine-label paths of normalized length at most $d=20/(100000(7/16)^2)<1/950$. Collapsing to $a^9,b,c^9$ changes every mark by at most $3708d$. The separated-anchor and near-anchor cases in the transfer note give half-angle sine at most $33/50+4/68$ and $69/97$, respectively; their squares are below $85/162$. Hence some split has $J\ge0$, proving the tolerance reduction.
- The general small-unbalanced-mass charge theorem (Appendix A.8) gives $J\ge0$ for $U/S\le1/(3m)$ when $m\ge8$. In particular, for $m=9$ this is $1/27$; this small-$U$ regime has positive width-nine mass and uses a largest width-nine cut independently of the two-sector normalization.

The enlarging weak rows used in the certificate are therefore $H\ge0$, $F_k\le0$, $27\sum_{|K|<9}x_K-\sum x_K\ge0$, $50000J+\sum x_K\le0$, the cap rows, and the corresponding largest-anchor comparisons.

### 2. The lifted exact contradiction

Multiply the valid linear rows by nonnegative cut coordinates. Also use Ptolemy, the opposite-side-sum bound, and Euler's four-point inequality for the cyclic side lengths $b_0,b_1,b_2,b_3$ and diagonals $e,f$:
$$
b_0b_2+b_1b_3-ef\ge0,\quad
(b_0+b_2)^2+(b_1+b_3)^2-(e+f)^2\ge0,\quad
\textstyle\sum_i b_i^2-e^2-f^2\ge0.
$$
Their direct Euclidean proofs are given in the MAX(8) lift (Appendix A.1). A cut-mass Gram row $(\sum_i v_i x_i)^2\ge0$ and a Euclidean site Gram row $-\sum_{i,j}v_i v_j d(i,j)^2\ge0$ for $\sum_i v_i=0$ are valid as well; the latter equals $2|\sum_i v_i p_i|^2$. All of these rows continue to hold for degeneracies.

In the sector of anchor width $a$, reflection $i\mapsto a-1-i\bmod19$ fixes the chosen anchor. Take the reflection average of the actual $M_{ij}=x_i x_j$. It remains nonnegative, nonzero, and feasible for every valid reflected row because both summands come from the same bad-region conditions. There are **7,416** reflection orbits of unordered cut pairs in each sector. As in the preceding proof, use the entry itself off the diagonal and half of it on the diagonal, so the coefficient of $(u\cdot x)(v\cdot x)$ is $u_i v_j+u_j v_i$, including $i=j$.

In each sector the supplied positive integer weights combine the legitimate rows into a coefficient vector that is **strictly negative in every orbit coordinate**:

| Anchor width | Nonzero weighted rows | Largest coefficient | Compact SHA-256 |
|---|---:|---:|---|
| 8 | 1,858 | −999982388036 | fc5a889b315d56054ea0bee73051e6c256532a62e5afb9bfd82edfa4d0646d6e |
| 9 | 980 | −999991192659 | 588f2549bf0d7a37e52587d9c8c63ca1412cc1a15119929c61dfefa10962d0ae |

This contradicts the nonzero nonnegative moment table. Rotation and the two anchor choices cover every hypothetical counterexample, completing the proof.

### 3. Independent exact replay

The dependency-free checker reconstructs the 96 linear rows, the quadrilateral and Gram forms, the reflection action, and each weighted coefficient in Python integers. A separate NumPy integer reconstruction gives the same two strict maxima. No floating-point feasibility or numerical dual output is a premise of the theorem. Neither certificate uses the optional analytic width-eight-dominated $B$-row.




An early width-nine LP returned an unrecognized/infeasible numerical status, not a proof. The final weight list came from a separate bounded homogeneous cone optimization and was checked by both exact implementations. The checks do not require the numeric discovery logs.


## A.3 Finite certificate for MAX(10)

### The two branches

A strict counterexample has $H=39D-2100S=-\sum_k F_k>0$. For a Crofton interval cut of width $k$ its coefficient is $39k(21-k)-4200$: 90 at width ten, 12 at width nine, and at most −144 otherwise. Thus some width-nine or width-ten cut has positive mass. Normalize by a largest cut among these widths, align its start at zero, and take the reflection about that anchor. In either branch include comparisons to both widths, including ties. Reflection gives 11,155 unordered moment orbits in each branch.

### Signed rows and approximate tolerance

Use the signed split identity (Appendix A.2) with ten far labels:
$$
J=100(P_F+|f_{10}b|+|f_1c|)-D_F-10\sum_{f\in F}(|fb|+|fc|).
$$
The signed cap estimate pays the nonomitted edges at least $7/16$, by the edge coefficient $100-j(10-j)-10\sqrt{100-2j(10-j)}$. Taking the pointwise minimum of the two endpoint bounds and rounding down after multiplying by 16 gives $w=(0,7,24,45,62,62,45,24,7,0)$. Hence $16J+\sum_j w_j |p_jp_{j+1}|\le0$ in a counterexample. The general low-$U$ theorem (Appendix A.8) adds $30U-\sum x_K\ge0$ with $U$ the mass at widths below ten.

The far norm estimate gives $J\ge-25P_F$ and $J\ge0$ if the squared half-angle sine is at most $209/400$ throughout the far path. A sharper tolerance than the uniform estimate (Appendix A.9) follows at this size. Normalize $S=1$ and suppose some $J\ge-e$ with $e=1/135000$ in a strict counterexample. The same two applications of the cap estimate give two disjoint ten-label paths of length at most $d=25e/(7/16)^2<1/1000$. Collapse to $a^{10},b,c^{10}$, moving labels at most $d$, and write $A=|ab|,B=|bc|,L=|ac|$. For each mark the score changes by at most $4980d$; perimeter drops by at most $42d$. The anchor marks of the template are $90(A+B-L)-9A$ and its reflection. Thus
$$
A+B+L\ge1-42d,\qquad A+B-L\le \min(A,B)/10+(166/3)d.
$$
If all distances are at least $72d$, cosine at each template outer anchor is at least $1-1/10-(166/3)/72>1-2(33/50)^2$, using projection onto $ac$. Returning to the original points increases the half-angle sine by at most $4/72$; $(33/50+4/72)^2<209/400$. The case $L<72d$ contradicts $L\ge(19/20)(A+B)-(166/3)d>72d$, since $A+B\ge1-114d$. If $A$ or $B$ is smaller than $72d$, merge the singleton with its nearer cluster. The displacement is at most $73d$, so the two resulting sites are separated by at least $(1-186d)/2$. The original opposite far path has half-angle sine at most $584/814$, whose square is below $209/400$. This again gives $J\ge0$ and rules out the counterexample by signed collapse. Therefore the necessary linear tolerance row is $-67500J-\sum x_K\ge0$.


### Sharpened low-mass and large-anchor rows (width ten)

Use normalized Crofton masses $\lambda=2x$ with $S=1$; write $a$ for the largest width-ten cut, $U$ for total mass of widths below ten, and $W$ for crossing width-ten cuts. The edge-local Ptolemy charge (Appendix A.8) gives $J\ge0$ if both $U\le 2a/9$ and $U+W\le a/2$. Thus a hypothetical counterexample obeys $9U+4W\ge2a$: violation of the first sufficient inequality gives $9U>2a$, and violation of the second gives $4(U+W)>2a$. Here $W$ includes exactly the width-ten starts other than 0, 10 and 11 if the anchor starts at 0. Also $a\le9/11$, since $a\ge9/11$ would make both inequalities hold even with $U+W\le1-a$.

For $m=10$, one can strengthen the general low-$U$ theorem to $U\le1/23$. Set $u=1/23$, $a_0=57/200$, $a_{\min}=(1-u)/21=22/483$, and $f(a,u)=3a+u/(a+u/2)$. Using the same disjoint-budget bound for $W$, $g_a$ increases up to $u$ on $[a_{\min},a_0]$ because $a-(a+u/2)^2$ is concave with positive endpoint values. The convex function $f$ is below 1 at both endpoints (respectively $8192/10465$ and $281281/282200$); hence $1-U\le3a+W$ forces $a>a_0$. Then $U+W\le u/(a_0+u/2)=200/1411<a_0/2$ and $U\le u<2a_0/9$. The two sufficient inequalities apply. Thus $23\sum_{|K|<10}x_K-\sum x_K\ge0$ is another necessary row. Multiplying any of these by a nonnegative cut mass gives a valid row in the lifted system. These analytic rows are used only for the width-ten certificate.


### Exact lift and independent replay

For a largest eligible cut at start zero, reflection $i\mapsto a-1-i\bmod21$, with $a$ now its **width**, preserves the branch. Average the real moment table $M_{ij}=x_ix_j$ with its reflection; it remains nonnegative, nonzero, and valid for every row because both terms arise from counterexamples in the same branch. The 11,155 reflection orbits of unordered pairs are represented by their entries off the diagonal and half their entries on the diagonal.

Multiply valid linear rows by nonnegative cut coordinates. Add the Ptolemy, opposite-side-sum, Euler and Euclidean Gram forms (Appendix A.2). The Euclidean site row for integers $v_i$ summing to zero is $-\sum_{i,j}v_iv_jd(i,j)^2=2|\sum_i v_i p_i|^2\ge0$, and each cut-mass Gram row is a square. The pure-Python and separate NumPy integer checkers both rebuild the rows and reflection action. A positive integer combination that has negative coefficient in every moment coordinate contradicts the nonzero nonnegative moment table. Here both branches have such combinations:

| Largest cut width | Positive rows | Largest summed coefficient | Compact SHA-256 |
|---|---:|---:|---|
| 9 | 2230 | −999970597097 | 6bc89939c7bc08dc312dbdb6ed623fc1a1372c8c6a3a092e08f53e32feec734e |
| 10 | 1206 | −999981644037 | d4b55db4150b42a21eee8c566c27127fc84a21d58e53e12fc22bcbf268d9f53c |






The width-nine proof uses only the 106 base linear rows and the geometric lift. The width-ten proof additionally uses 44 lifted largest-anchor-charge and 10 lifted sharpened low-$U$ rows. It does not require the later global crossing budget (Appendix A.11), quadratic-scale signed tolerance (Appendix A.10), or the optional anchor-cap row. Initial width-ten LP attempts either found invalid relaxed pseudomoments or timed out. The final strict integer contradiction was obtained only after separating the pseudomoment by additional site/mass Gram and quadrilateral rows. No floating-point status is used in the theorem. The two possible widths cover every strict counterexample, proving MAX(10).


## A.4 Finite certificate for MAX(11)

### Counterexample regions and base rows

When $S=0$ the target is immediate; otherwise a strict counterexample has $H=43D-2783S=-\sum_kF_k>0$. Use Crofton half-masses $x_I$ on the 253 cyclic interval cuts, with $S=2\sum_I x_I$, $D=\sum_I |I|(23-|I|)x_I$, and each distance equal to the sum of masses separating its labels. The $H$ coefficients for widths 11 and 10 are 110 and 24; every smaller width has negative coefficient. Some eligible cut is therefore positive. Choose a largest among widths 10 and 11; rotate it to start at zero, compare it to all other cuts at both widths and keep either sector in case of ties. Both sectors are geometrically possible, as the exact triangles in the regional incidence audit show.

For any 11-label far path let $J$ be the signed split score (Appendix A.2), with the cap of 12 labels and the dimension changed to 11. The uniform quadratic-scale signed tolerance (Appendix A.10) requires $-12705J-\sum x_I\ge0$. The exact common cap weights at denominator 64 are $(0,28,101,193,276,325,276,193,101,28,0)$, computed using the integer-root cap formula (Appendix A.9). A counterexample requires $-64J-\sum_iw_i|p_ip_{i+1}|\ge0$ for each split. The low-unbalanced regime at this size gives $25\sum_{|I|<11}x_I-\sum x_I\ge0$; it follows either from its rational endpoint calculation or the stronger uniform threshold $36/899$ in the sharpened charge note (Appendix A.12). These, the strict-counterexample $H$ and mark inequalities weakened to non-strict rows, and the anchored comparisons give the 116 canonical base rows.

### Exact moment lift

A reflection fixing the anchor preserves its sector. Average the genuine cut moment table $M_{ij}=x_i x_j$ with its reflected table; this is nonzero, nonnegative, and feasible for every legitimate row in that sector. The reflection fixes 11 cuts and swaps 121 cut pairs. The unordered table has 16,159 orbits after reflection; each diagonal term is represented by half its usual entry, as in the MAX(10) lift (Appendix A.3). Multiply each used legitimate linear row by one nonnegative cut coordinate and include Ptolemy, the opposite-side sum, Euler and Gram (Appendix A.2). In a Euclidean metric the site Gram row with $\sum_i v_i=0$ is $-\sum_{ij}v_iv_jd(i,j)^2=2|\sum_i v_i p_i|^2\ge0$. A cut Gram row is an ordinary square. Each recomputed row is valid before and after the average. An exact positive integer combination with strictly negative coefficient in every orbit contradicts the nonzero nonnegative table.


### Extra rows that close the width-eleven sector

No extra rows are needed for the width-ten sector. In the width-eleven sector the chosen anchor is a largest balanced cut. Use full Crofton masses and denote its weight by $a$, total narrower mass by $U$, and crossing balanced mass by $W$. The edge-local charge conditions (Appendix A.8) suffice for a nonnegative $J$ when $10U\le2a$ and $9(U+W)\le4a$. A strict counterexample therefore obeys $20U+9W-4a\ge0$. It also obeys $10S-12a\ge0$: if $a\ge5S/6$, both sufficient inequalities follow from $U+W\le S-a$. Finally, the sharp uniform low-$U$ charge bound (Appendix A.12) gives $899U-36S\ge0$.

The remaining optional rows used by the exact certificate are:
- **Direct width-ten region.** The all-support geometric proof (Appendix A.14) gives $200B+520L-13S\ge0$, for $B$ the width-eleven mass and $L$ the mass below width ten. Both anchor branches would obey it, although only the width-eleven replay uses it.
- **All-width crossing budget.** The Ptolemy split budget (Appendix A.11) gives $2S U_w-(2a_w+U_w)(U_w+W_w)\ge0$ for any width-$w$ anchor, with $U_w$ the total mass below width $w$ and $W_w$ the same-width crossing mass. The three used instances are widths 4, 8, and 10. All three are homogeneous quadratic rows, invariant in validity under reflection even when their individual anchors reflect to a different start.
- **Deletion transfer.** The exact two-label lemma uses the already proved unrestricted MAX(10) (Appendix A.3) on every 21-gon obtained by deleting two of the 23 labels. For each deletion pair, sum the per-cut minimum increase of the 23-gon mark over the corresponding 21-gon mark, taking the minimum over every eligible retained mark. A nonnegative sum would certify a good original mark. Thus its negative is a necessary linear row. The exact certificate uses the single pair (13, 14) in zero-based indexing, multiplied by one cut mass, **not** a guess about which surviving mark is good.

All rows can be expressed in the half-mass convention simply by replacing $S$ with $\sum x_I$ and each full-mass sum by its half-mass counterpart in these homogeneous inequalities. Both verifiers implement this convention. No conditional high/low-anchor row or fixed-mark deletion disjunction is used.

### Certificate data and replay

| Largest eligible width | Positive integer rows | Largest coefficient over 16,159 orbits | Compact SHA-256 |
|---|---:|---:|---|
| 10 | 2849 | −999986653213 | ff4a47504cbb5c23db6d21fa2a1d7b4ee04098a2fc2d4eee1bda6815beadc526 |
| 11 | 1478 | −999990445420 | b667b6e522ff8b825704564c3c1411dcfd204ba0c39532c7acafdc172f5bfe24 |






The dependency-free pure Python verifier and independently implemented NumPy verifier agree on both strict coefficient maxima, and an additional checker cross-checks 261 row reconstructions. Only the final integer rows and their exact replays are used in the proof. In particular auxiliary solver statuses are neither counterexamples nor proofs.

The two anchored sectors exhaust all strict counterexamples. This proves unrestricted planar MAX(11).


## A.5 Finite certificate for MAX(12)

### 1. The two counterexample sectors

Set $F_k=144S-D-11R_k$. If $S=0$ the claim is immediate. A strict counterexample has $H=47D-3600S=-\sum F_k>0$. Use Crofton half-masses $x_I$ indexed by the 300 contiguous cyclic cuts of smaller-side width at most 12. Then $S=2\sum_Ix_I$, $D=\sum_I|I|(25-|I|)x_I$, and all pairwise distances are separating cut sums. The coefficients of $H$ are $132$ at width 12, $38$ at width 11, and at most $-150$ otherwise. Therefore some cut in the first two widths is positive. Choose a largest cut among these two widths, rotate it to start at zero, and compare it to **all** cuts of the two eligible widths. Both anchor widths are included, including ties.

The 126 canonical base linear rows include the non-strict versions of $H>0$ and $F_k<0$, the anchor comparisons, and the following. The uniform charge theorem (Appendix A.12) excludes $U/S\le5/136$ in a counterexample, for $U$ the narrower full mass, giving $136\sum_{|I|<12}x_I-5\sum_I x_I\ge0$. The signed cap estimate (Appendix A.3) with twelve far labels gives $-64J-\sum_iw_i |p_i p_{i+1}|\ge0$, where the common lower weights are $(0,29,103,202,298,369,369,298,202,103,29,0)$ by the exact square-root formula (Appendix A.9).

The applicable approximate signed score is $J\le-S/20000$, hence $-10000J-\sum_I x_I\ge0$. Indeed the quadratic-scale signed repair (Appendix A.10) with $e=1/20000$, $d=288/30625$, two-cluster constant $C=166/11$ and separation cutoff $K=23$ applies: the separated half-angle sine is at most $31/50+9/92$, whose square is below $299/576$. The too-short intercluster case is impossible by $(23/24)(1-29d)-(166/11)d>23d$. In the merged case $48d/(1-52d)<9/10$ and $((6/5)26d/(1-52d))^2<299/576$, also sufficient. The exact transfer audit checks these arithmetic constants and the cut incidences for the regional argument below. The analytic far/cap proof, not the audit, supplies validity.

### 2. Additional rows used by the certificate

When the anchor has width 12, it is a largest balanced cut. In full mass units let $a$ be its weight, $U$ the mass of narrower cuts and $W$ the crossing width-twelve mass. The edge-local sufficient conditions (Appendix A.8) are $11U\le2a$ and $5(U+W)\le2a$. Their failure in a strict counterexample implies $11U+5W-2a\ge0$. Also any $a\ge11S/13$ satisfies both sufficient bounds by $U+W\le S-a$, hence $11S-13a\ge0$ is valid. This extra cap and charge are only used in the balanced sector.

The direct width-eleven-dominated region (Appendix A.15) supplies a valid linear row $200B+520L-13S\ge0$, where $B$ is the total width-twelve mass and $L$ is the mass at width at most ten. Its proof finds two heavy disjoint width-eleven cuts when their layer accounts for at least $187/200$ of the perimeter and the narrower layer accounts for at most $1/40$; the mark outside them has strictly positive score. The width-twelve certificate uses 19 products of this row by individual cut masses.

The all-width Ptolemy crossing budget (Appendix A.11) gives the homogeneous row $2SU_w-(2a_w+U_w)(U_w+W_w)\ge0$ for any anchor of width $w$. Here $a_w$ is its mass, $U_w$ the strictly narrower mass and $W_w$ its crossing same-width mass. The width-eleven sector uses one such row at a width-twelve start; the width-twelve sector uses one width-twelve start and two narrower starts of widths 9 and 11. The use of a different start is legitimate because this crossing budget does not require a largest cut.

The homogeneous rows above may be expressed entirely in half-masses (e.g. use $\sum x_I$ for full $S$ when also halving every mass). No deletion row, four-mark disjunction row, or optional anchor-envelope row is needed in the archived proof.

### 3. Exact contradiction and independent replay

Fix an eligible anchor width $w$. Along with the linear rows times nonnegative cuts, use the valid quadrilateral inequalities and Gram rows (Appendix A.2). The site Gram expression with $\sum_i v_i=0$ is $-\sum_{ij}v_iv_jd_{ij}^2=2|\sum_i v_i p_i|^2\ge0$, and cut Gram rows are squares.

Reflection $i\mapsto w-1-i\pmod {25}$ fixes the anchor. Average the actual moment table $M_{ij}=x_ix_j$ with its reflection. This table is nonzero, nonnegative and satisfies every valid row (both terms come from the same counterexample sector). There are 22,686 reflected orbits of unordered cut pairs, including repeats. The coordinate convention keeps the off-diagonal value and halves the diagonal value, giving the symmetric row coefficient $u_i v_j+u_j v_i$ for a product $(u\cdot x)(v\cdot x)$. A positive integer combination of legitimate rows that is strictly negative on every orbit contradicts the nonzero nonnegative table.

| Largest eligible width | Positive weighted rows | Largest coefficient over 22,686 orbits | Compact SHA-256 |
|---|---:|---:|---|
| 11 | 3188 | −999992091984 | a41ae93497347148eadff631e30255bc3e2422fe874150b5fd86aeb1f5971061 |
| 12 | 1812 | −999996759331 | 974bf6236ba66b73f2d3d060e45b5646a9e878c32c92c9ece983f053cf8f4373 |






The pure Python checker and independently implemented NumPy checker both reconstruct the rows and certify both strict maxima. Only the final exact integers and independently replayed inequalities are premises of this proof. Both sectors are excluded, so MAX(12) holds.


## A.6 Finite certificate for MAX(13)

### 1. Two exhaustive anchor choices

If all marked scores are negative, $H=51D-4563S=-\sum_k F_k>0$. Use Crofton half-masses $x_I\ge0$ for all 351 contiguous cuts of widths 1 through 13. Each pair distance is the sum of separating cut masses. Then $S=2\sum_I x_I$, $D=\sum_I |I|(27-|I|)x_I$. The H coefficients of widths 13 and 12 are 156 and 54, and every other coefficient is at most −150. Thus some width-12 or width-13 cut has positive mass; take a largest cut among those two widths and rotate its start to zero. Keep both sectors and all eligible comparisons, including ties. The 136 canonical linear rows for a strict counterexample include:

- $H\ge0$, all $-F_k\ge0$, and that anchor's comparison against every other eligible cut.
- $1295\sum_{|I|<13}x_I-44\sum_I x_I\ge0$, by the sharp low-unbalanced charge threshold (Appendix A.12).
- For all splits of 13 far labels, $-64J-\sum_j w_j \ell_j\ge0$ by the signed collapse cap margin (Appendix A.7), with common rounded-down weights $(0,29,105,209,317,406,457,406,317,209,105,29,0)$ on the cap edges of lengths $\ell_j$. The exact signed-repair row is $-11750J-\sum_I x_I\ge0$ by the quadratic signed repair (Appendix A.10) with $e=1/23500$, $\gamma=7/16$, $d=2704/287875$, $C=15$, $K=23$. The transfer audit checks the integer rounding and the exact comparisons: separated final half-angle sine $\le61/100+9/92$, small-separation exclusion $(25/26)(1-29d)-15d>23d$, merged perturbation $48d/(1-52d)<9/10$ and squared half-angle cutoff $175/338$. Here J is computed from far chain length and the two cap-endpoint radial sums, as in the signed collapse; both checkers reconstruct the linear form independently.

In the width-thirteen sector the anchor is a largest balanced cut. With full masses $a$ for this cut, U for narrower cuts, and W for other width-thirteen cuts crossing the anchor, the two edge-local sufficient tests (Appendix A.8) are $12U\le2a$ and $11(U+W)/2\le2a$. Failure of at least one implies $24U+11W-4a\ge0$. This is used only in that sector, multiplied by individual nonnegative cut masses.

The width-twelve certificate uses 30 products of the row $200B+520L-13S\ge0$, where B is full mass at width 13 and L is the mass below 12; see the direct regional proof and exact parameters (Appendix A.16). It also uses the universal Ptolemy crossing budgets (Appendix A.11) once at width thirteen and once at a smaller width. The narrower-width budget does not require a largest anchor at that width. Neither certificate uses the deletion transfer, the four-mark disjunction, or the optional anchor envelope.

### 2. Lift and exact contradiction

Products of these linear forms by nonnegative cut masses remain valid. Other allowed inequalities are Euclidean Ptolemy, the diagonal-sum bound, Euler's squared-side-minus-diagonal identity, cut Gram squares, and site Gram inequalities. For four points cyclically listed with side lengths $a,b,c,d$ and diagonal lengths $e,f$, the diagonal-sum bound is $(a+c)^2+(b+d)^2\ge(e+f)^2$: opposite side sums bound the lengths of the sum and difference of the two diagonal vectors, and the parallelogram identity yields at least $2(e^2+f^2)$. Euler's bound equals four times the squared distance between the diagonal midpoints. For site Gram use $-\sum_{ij}v_iv_jd(i,j)^2=2|\sum_i v_ip_i|^2\ge0$ when $\sum_i v_i=0$. All remain valid under degeneration.

Average the actual products $x_Ix_J$ with their reflection about the anchor; the anchor remains fixed and the reflected counterexample meets the same conditions. The resulting nonnegative nonzero moment table uses 31,018 reflection orbits of unordered cut pairs. The coordinate convention stores the ordinary off-diagonal product and one-half the diagonal product, so a product of two linear forms has symmetric coefficients $u_i v_j+u_j v_i$. A positive integer combination whose coefficient is strictly negative on every orbit contradicts the nonzero nonnegative table.

| Anchor width | Positive rows | Largest coefficient over all orbits | SHA-256 |
|---|---:|---:|---|
| 12 | 2203 | −999994963633 | 1b40ef23647841eca23abd66b4389d671be11f335d4f9a6f4ddebc171d67d4c2 |
| 13 | 977 | −249995970324 | 7e799ee233c6cde2c4dd86810b860e961ae9e1aca2d5a5a3e6603bc7b04e0c00 |

Run both pure Python checker and independent NumPy checker:






Both independent checkers reconstruct all rows and verify a strictly negative coefficient on every orbit.
