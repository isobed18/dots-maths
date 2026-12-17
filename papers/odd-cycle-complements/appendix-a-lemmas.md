# Appendix A (continued): Signed and regional comparisons

These lemmas justify the extra linear rows in the counterexample sectors.

## A.7 Signed collapse and approximate repair

### 1. Keep the signed radial difference before averaging

Use n=2m+1, S=perimeter, D=all-pair distance sum, R_k=distance sum from mark k, and F_k=m²S−D−(m−1)R_k. Split the labels into a far path of m vertices F and a cap p_0=b,p_1,…,p_m=c. Let P_B be the cap path length. On the chord bc take q_i=b+t_i(c−b) closest to p_i, with 0≤t_i≤1, and put r_i=|p_i−q_i|. Define
```
g_f = |fb|−|fc|,        G = Σ_f g_f,
k_b = Σ_{i=1}^{m−1}(1−t_i),    k_c = Σ_{i=1}^{m−1}t_i .
```
Let J=I/2 be the fixed-mark collapse correction in the balanced identity. For either fixed endpoint, the uncollapsed score is J plus the mean of that endpoint's collapsed scores. We prove
```
F_b ≥ J + Γ_b − k_b G,    F_c ≥ J + Γ_c + k_c G ,
```
where
```
γ_j = m²[1−u_j−√(1−2u_j)],  u_j=j(m−j)/m²,  γ_0=γ_m=0,
Γ_b = Σ_{j=0}^{m−1} γ_j |p_j p_{j+1}|,
Γ_c = Σ_{j=0}^{m−1} γ_{j+1} |p_j p_{j+1}|.
```

**Proof.** For *every* f, convexity of distance on the chord and triangle inequality give
```
|fp_i|−|fc| ≤ r_i + (1−t_i)g_f .
```
When g_f is negative, its contribution really is negative, not zero. In the exact collapsed b-score the sum over i of these differences carries coefficient −m. The untilted transport estimate (A) in the proof of (27) (Appendix B.1) leaves the edge term Γ_b. Thus the collapsed score is at least Γ_b−m k_b g_f. Average over f and add J. Reverse b and c for the second inequality. For a zero chord take q_i=b=c, t_i=0, and g_f=0; the same untilted estimate holds, or take limits in the inequality for max(F_b,F_c).

Independently, one can first average f↦|f−x| to get the convex, 1-Lipschitz function h(x)=mean_f|f−x|. If h(b)≤h(c), interpolation on the chord has κ=h(b)−h(c)≤0 in the tilted-cap proof and directly bounds the averaged b-score by J+Γ_b. If h(c)≤h(b), reverse. This checks the order of averaging and mark selection without a per-label nearer-endpoint choice. In particular,
```
max(F_b,F_c) ≥ J + min(Γ_b,Γ_c) ≥ J .
```
This dominates both earlier split lower bounds for MAX(m), since their penalties subtracted from J are nonnegative. It neither proves their nonnegativity nor establishes Conjecture 10.6.

### 2. A much wider angular and approximate gate

On far edge j, put p=j(m−j)/m² and s(x)=sin(angle bxc/2). Telescoping the fixed-mark distance expression for J and bounding the within-far pair distances by their paths gives the exact Euclidean norm estimate
```
J ≥ m² Σ_j ∫_{far edge j} [1−p−√(1−4p+4p s(x)²)] dx .
```
The signed vector in the radial telescope is j times one unit distance gradient minus m−j times the other. Its squared norm divided by m² is 1−4p+4p s², so the estimate does not use a weaker componentwise norm. At m=8 and any nonzero edge, the integrand is nonnegative whenever s²≤(2+7/64)/4=135/256. Thus the direct MAX(8) half-angle-sine cutoff rises from 17/32 for the harmonic proof to √135/16, allowing a subtended angle slightly above a right angle. Zero-length edges contribute zero; isolated endpoint coincidences do not affect the integral. The same estimate gives J≥−16 P_F. The secant bound for the square-root norm between s=0 and s=1 also gives a sufficient weighted-mean s cutoff of 9/16, with weight 1−√(1−4p) per unit length.

**The old all-m diameter-disk obstruction no longer obstructs this angle test.** Use the previous acute triangle family: a=(0,0), b=(1,0), c=(ε²/2,ε), with counts (m−1,m−1,3), m≥9. Take the split whose far path is the final a label followed by all b labels; the cap endpoints are a,c. At x=(t,0), 0<t≤1, the least cosine occurs as t tends to zero and is −ε/√(4+ε²)>−ε/2. The signed angular cutoff at general m is cos(angle)≥−(m−1)/(2m²). In fact high-chord membership itself implies ε<(m−1)/m² in this family. To see this, put q=|ac|+|bc| and T=(2m+1)m²/(4m−1). Then D=(m−1)²+3(m−1)q and S=1+q, so
```
ε ≤ q−1 < [(m−1)(m+2)−2T]/[T−3(m−1)] < (m−1)/m².
```
The denominator is positive for m≥9. Clearing the positive denominators in the last inequality leaves m⁴−4m³+24m²−18m+3>0, whose coefficients after m=z+9 are all positive. Thus the chosen actual far segment passes the signed angular cutoff for every member in H_m, even when every split meets the open diameter disk. This is not a general selection theorem for larger m.

**Approximate selection.** If some split has J≥−S/80000, then MAX(8) holds. Normalize S=1 and assume F*≤0; choose the endpoint indicated by the sign of G. Every nonomitted cap edge has γ_j≥3/7. The signed estimate forces the path of its eight cap vertices remaining after omitting that endpoint's adjacent edge to have length at most e/(3/7), with e=1/80000. Use this path as the far path of a second split. From J≥−16 P_F, the second signed estimate forces a disjoint eight-label path of length at most
```
d_0 = 16 e/(3/7)² < 1/900 .
```
As in the independently proved two-template repair, collapse the two paths to their anchors a,c; the remaining singleton is b. Let A=|ab|, B=|bc|, L=|ac|. The explicit mark formula of the template and the 2672 d_0 Lipschitz bound give A+B+L≥1−34d_0 and
```
A+B−L ≤ min(A,B)/8 + (2672/56) d_0 .
```
If all separations are at least 65d_0, projection gives half-angle sine at either outer anchor at most 21/32, since 1−1/8−(2672/56)/65 > 1−2(21/32)². Passing from the template to actual rays along either far path adds at most 4/65 to the half-angle sine, and (21/32+4/65)²<135/256. The ray estimate uses the distance at most d_0 to a block anchor, the distance at most d_0 from an endpoint to its anchor, and the Lipschitz estimate for unit vectors. The case L<65d_0 is impossible: the inequality implies L≥(15/16)(A+B)−(2672/56)d_0, and A+B≥1−99d_0 in that case. If A or B is below 65d_0, merge the singleton into that block. The displacement is at most 66d_0 and the two-site anchor separation is at least (1−164d_0)/2. The opposite eight-label path now has angle bound 4·66d_0/[(1−164d_0)/2]≤33/46, again with square below 135/256. Each route gives a J≥0 split, hence MAX. When F*>0 the conclusion already held. This is a sufficient tolerance, not a blanket existence claim.



## A.8 Ptolemy charge and crossing budgets

### 1. Charge a crossing cut to one of its internal far-cut neighbors

Use n=2m+1 and Crofton masses λ with d=(1/2)Σλδ and S=Σλ. Rotate a balanced far block F to the labels 0,…,m−1. Its two cap endpoints are b=m,c=2m, and write a=λ_F>0. Write W for the total mass of other balanced cuts crossing F and U for the mass of all unbalanced cuts. Put q_j=j(m−j), j=1,…,m−1.

At far edge j take the induced cyclic quadrilateral (p,q,b,c) with p=j−1,q=j. Let X_j,Y_j be its adjacent-pair classes pq|bc, qb|cp. Let μ_p,μ_q,μ_b,μ_c be its singleton class masses (they depend on j). Then X_j≥a. The class Y_j is precisely the mass of the cuts that split the far chain at edge j **and** split the cap. A circular cut cannot realize the alternating split on the four chosen vertices. Ptolemy in split coordinates gives
```
a Y_j ≤ X_j Y_j ≤ μ_p μ_b + μ_q μ_c.
```
For example the diagonal distance product minus the sum of opposite-side distance products, in the doubled-distance convention, is 2(X_jY_j−μ_pμ_b−μ_qμ_c); this follows by expanding the six distances. In Euclidean space it is nonpositive.

A cut counted in μ_p or μ_q has the whole cap on one side. Indeed it keeps b,c together and changes side between p,q, which uses one boundary crossing on the far chain. A cut with the cap split but both its endpoints on the same side would require two further boundary crossings. Thus the proper interval K on the side away from the cap lies wholly in F. Each K contributes to μ_p or μ_q only at the boundary edges of K, and at a right boundary it contributes to μ_p, while at a left boundary it contributes to μ_q.

Let K omit `l` vertices of F on the left and `r` on the right, so R=l+r and |K|=m−R. The fixed-mark Crofton expression gives exactly
```
2J = Σ_{proper K⊂F} R(m+R) λ_K − Σ_{j=1}^{m−1} q_j Y_j .
```
Insert Ptolemy's estimate for each Y_j. At K's left boundary its negative charge per unit λ_K is at most q_l μ_c(l)/a, with the left term omitted if l=0. At the right boundary it is at most q_r μ_b(m−r)/a, with the right term omitted if r=0. One can use X_j instead of a for the sharper adaptive check.

#### What the two cap singleton terms can contain

A balanced cut inducing singleton b in (j−1,j,b,c) either contains b and has start j+1,…,m, or excludes b and has start m+j+2,…,2m. To verify the first case, the smaller connected side avoiding q and c lies in the arc from q+1 to c−1 and must contain b. For the complementary case the smaller side must contain c as well as p,q, and avoid b; its start is forced into the displayed wraparound range. Reflection fixes F, switches b,c, and sends edge j to m−j. Therefore at the right boundary with r=1, the only balanced cut in μ_b is the disjoint block starting at m; similarly for μ_c when l=1. This is the important endpoint saving. In general either cap singleton contains at most one disjoint balanced block, some crossing balanced cuts, and some unbalanced cuts.

Suppose a is the **largest** balanced cut. Thus each endpoint term (omitted distance count 1) is at most a+U, and every interior cap singleton is at most a+U+W. For m≥4 the following simple pair of sufficient inequalities now implies J≥0:
```
U ≤ 2a/(m−1),          U+W ≤ 4a/(m−2).
```
Proof: if l,r≤1, the total q charge coefficient is (m−1)R; multiply by 1+U/a and use R(m+R)≥(m+1)R. If at least one of l,r is at least two, put both singleton ratios under 1+(U+W)/a. The sum of q coefficients is mR−l²−r², and
```
(m+2)(mR−l²−r²) ≤ (m−2)R(m+R).
```
For R=2 equality holds at (2,0) or (0,2). For R=3, use l²+r²≥5; the right-minus-left difference is at least 2m−8. For R≥4 use l²+r²≥R²/2. These cases exhaust the proper far intervals in question. Summing Ptolemy's redistributed charges proves the score. This part of the result only requires a Ptolemaic circular split metric with the indicated largest anchor, not Euclidean angles.

### 2. The two whole crossing families use disjoint unbalanced budgets

Normalize S=1. Use the earlier mark-local quadrilaterals at the two end marks m and 2m:
```
Q_+ = (0, m−1, m, 2m−1),
Q_- = (m−1, 0, 2m, m+1)         (reflected order).
```
Let W_+,W_- be the complete right and reflected crossing masses, so W_++W_-=W. In Q_+ the two locally charged singleton classes isolate m−1 or m. In Q_- they isolate 0 or 2m. Each singleton here can only be isolated by having that vertex **inside** the smaller cyclic interval: the three other vertices, while avoiding the isolated one, span at least m+2 consecutive positions. In either orientation the indicated small-side singleton interval has length at most m−1 (its two neighbors leave only m−1 available positions). Thus those classes are unbalanced. No shorter-than-m cyclic interval can include one selected vertex from each orientation: the four cross distances in cyclic edges are at least m−1, and both endpoints count as labels. The singleton budgets used by the two directions are disjoint.

Let M_+,M_- be the maxima of the two local singleton masses in each orientation. In particular M_++M_-≤U. In each mark-local Ptolemy bound, their sum in that orientation is at least M, so
```
W_± ≤ M_±(1−a−M_±)/(a+M_±) = M_±/(a+M_±)−M_± .
```
Concavity gives W≤g_a(v), where v=M_++M_-≤U and g_a(v)=v/(a+v/2)−v. On any interval where a>(a+v/2)^2 this function is increasing. If instead we only know a≥a_0 we may replace a by a_0 in the upper bound and check monotonicity at a_0. Thus the combined unbalanced plus crossing budget in the usable range is
```
U+W ≤ U/(a+U/2).
```
This is the new aggregation: using the earlier bound separately in two orientations could charge nearly the full U twice.

### 3. The new all-support region

**Theorem (m=8).** Every convex 17-gon with U/S≤1/19 has a split with J≥0, with that split given by a largest balanced cut. Hence it satisfies MAX(8), regardless of the number of support sites.

With u=1/19 put a_0=27/100 and a_min=(1−u)/17. A largest balanced cut has a≥a_min, and only two disjoint balanced cuts exist, each of mass at most a. Consequently 1−U≤3a+W. If a≤a_0, concavity of a−(a+u/2)^2 and its positive endpoint values show that g_a is increasing up to u. The last two inequalities imply
```
1 ≤ 3a + U/(a+U/2) ≤ 3a + u/(a+u/2).
```
The right side is convex in a. At both endpoints of [a_min,a_0] it is strictly less than 1, a contradiction. Hence a>a_0. Now use the upper bound for W with a_0; it gives U+W≤u/(a_0+u/2)<2a_0/3 and U≤u<2a_0/7. These are the two sufficient inequalities of §1 at m=8. The exact rational endpoint and charge checks are in the independent checker.

**Uniform form.** For all m≥8, U/S≤1/(3m) suffices for J≥0 by the same method. At m=8 use the stronger 1/19 result. At m≥9 set u=1/(3m)≤1/27 and a_0=29/100. As above a_min=(1−u)/(2m+1). The g_a monotonicity holds throughout [a_min,a_0] up to u: at a_min use u/a_min=(2m+1)/(3m−1)<1 and a_min≤1/19; at a_0 check the fixed upper u=1/27. At a_min the convex-test function is at most 3/19+19/27<1; at a_0 it is bounded by f(a_0,1/27)<1, where f(a,u)=3a+u/(a+u/2). So a>a_0. Finally U≤1/(3m) <2a_0/(m−1), and U+W≤u/(a_0+u/2)≤1/(3m a_0)≤4a_0/(m−2), since 12a_0²>1. All comparisons are independent of support size. There is no claim that U≤S/(3m) holds for every high-chord polygon.

The exact checker enumerates 321552 cut and boundary assignments and separately verifies a strictly convex 17-site high-chord witness with U/S approximately 0.04, outside the old 1/60 window but inside the new 1/19 theorem. The symbolic interval and charge arguments, not the finite range of the audit, prove the general statement.



## A.9 Uniform signed tolerance



This is a quantitative reduction for the MAX(m) family of [Tomar v5](https://hexagonmath.org/pdf/2612.00226v5#page=56), not a proof that the required split exists in all polygons. It removes the need to derive a new near-zero repair threshold for each size.

Use $n=2m+1$, $F_k=m^2S-D-(m-1)R_k$, and the signed split score $J$ defined by the balanced-collapse identity and signed cap estimate (Appendix A.1), with $m$ far labels. **Theorem:** for $m\ge8$, existence of any split with $J\ge-S/(220m^3)$ implies MAX(m).

The usual signed estimate selects one cap endpoint and bounds its marked score below by $J+\Gamma$. Each nonomitted cap edge has coefficient at least
$$
\frac{(m-1)^2}{2m^2}\ge\frac{49}{128}>\frac38.
$$
Indeed the exact coefficient on an edge in position $j$ is $m^2(1-u-\sqrt{1-2u})$ with $u=j(m-j)/m^2$, and $1-u-\sqrt{1-2u}\ge u^2/2$. The other endpoint reverses the edge order. The far norm bound gives $J\ge-(m^2/4)P_F$, and yields $J\ge0$ if the squared half-angle sine $s^2$ is at most $\tfrac12+(m-1)/(4m^2)$ at every point of its far path. These calculations are the same as those in the full MAX(8) proof; only the dimension and constants change.

Normalize $S=1$, set $e=1/(220m^3)$, and assume $F^*\le0$ while some $J\ge-e$. The selected cap margin supplies an $m$-label path of length at most $e/(3/8)$; using it as the far path of a second split supplies another disjoint $m$-label path. Both are shorter than
$$
d=\frac{(m^2/4)e}{(3/8)^2}<\frac1{120m}.
$$
Collapse the paths to a template $a^m,b,c^m$. Write $A=|ab|,B=|bc|,L=|ac|$; the displaced labels move by at most $d$, perimeter falls by at most $2nd$, and any marked score changes by at most $Td$, where
$$
T=2nm^2+n(n-1)+2(m-1)(n-1)=4m^3+10m^2-2m.
$$
The outer marks of the template are $m(m-1)(A+B-L)-(m-1)A$ and its reflection. Set $C=T/[m(m-1)]=4m+14+12/(m-1)$. We obtain
$$
A+B+L\ge1-2nd,\qquad A+B-L\le \min(A,B)/m+Cd.
$$

If all three separations are at least $8md$, projection onto $ac$ gives cosine at either outer anchor at least $1-1/m-C/(8m)$, which for $m\ge8$ is greater than $1-2(33/50)^2$. Perturbing the endpoint rays by at most $2d$ increases the half-angle sine by at most $1/(2m)$. For $m=8,9,10$, direct rational checks give $(33/50+1/(2m))^2<\tfrac12+(m-1)/(4m^2)$. For $m\ge11$ the same bound is below $1/2$. Thus the actual far split passes.

The case $L<8md$ is impossible: then $A+B\ge1-(12m+2)d$, while
$$
L\ge (1-1/(2m))(A+B)-Cd>8md
$$
by the above uniform bounds. If $A$ or $B$ is below $8md$, merge the singleton into its nearer cluster. Displacement is at most $(8m+1)d$ and the new two centers are at least $(1-(20m+2)d)/2$ apart by the perimeter bound. From zero angle, the opposite $m$-label path's actual half-angle sine is bounded by
$$
\frac{8(8m+1)d}{1-(20m+2)d}\le\frac{64m+8}{100m-2}\le \frac{520}{798}<1/\sqrt2 .
$$
This split also passes. In every case signed collapse gives $F^*\ge0$. Thus a counterexample must have all $J< -S/(220m^3)$.

For a parameterized cut verifier using perimeter $2\sum x_K$, the uniform necessary row is $-110m^3J-\sum x_K\ge0$. Exact cap weights can be obtained without rounding a square root: for denominator $q$ and $r=j(m-j)$, use the integer $q(m^2-r)-\lceil\sqrt{(qm)^2(m^2-2r)}\rceil$, then take the adjacent minimum for the common cap coefficients. The uniform low-$U$ theorem (Appendix A.8) separately gives $3m\sum_{|K|<m}x_K-\sum x_K\ge0$ in a counterexample. Neither result chooses a largest anchor: the anchor-width branches must still cover every positive high-chord cut class.

For a largest **balanced-width** cut of mass $a$ (width $m$), the same edge-local charge also supplies $(m-1)U+(m-2)W/2\ge 2a$ in a hypothetical counterexample, where $W$ is the total mass of other width-$m$ cuts that cross it and $U$ is the total mass of narrower cuts. Indeed, the sufficient tests are $(m-1)U\le 2a$ and $(m-2)(U+W)/2\le2a$; if either fails, the displayed necessary row follows. A second useful consequence is $a/S\le(m-1)/(m+1)$, since any larger $a$ would make both sufficient tests hold by $U+W\le S-a$. These rows are valid even for lower-dimensional cases and may be multiplied by each nonnegative cut mass. In sectors anchored at narrower widths, the comparison requires selecting a largest width-$m$ cut separately.


## A.10 Quadratic tolerance and rational margins



For all $m\ge8$, the existence of a split with $J\ge-S/(285m^2)$ implies the planar MAX(m) condition of [Tomar v5, Proposition 10.4](https://hexagonmath.org/pdf/2612.00226v5#page=56). This improves the earlier cubic-scale tolerance (Appendix A.9); it does not claim existence of such a split for every polygon. At $m=10$ the same sharpened method furnishes the stronger $J\ge-S/20000$ threshold used in the 21-vertex transfer below.

Use the same signed collapse and angular estimates as the earlier tolerance proof. Normalize $S=1$ and suppose all marked scores are negative, but some $J\ge-e$. Two applications of the signed cap bound (coefficient $\gamma$ on each nonomitted edge), using the intermediate far bound $J\ge-m^2P_F/4$, give two disjoint $m$-label paths of length at most $d=(m^2/4)e/\gamma^2$. Collapse them to $a^m,b,c^m$, with each vertex displaced at most $d$, and put $A=|ab|,\ B=|bc|,\ L=|ac|$.

**Path-sensitive estimates.** The perimeter changes by at most $6d$, not $2(2m+1)d$: the two internal path lengths sum to at most $2d$, the bridge from one $m$-block to the other changes by at most $2d$, and the two bridges to the singleton change by at most $d$ each. Thus the total score changes by at most
$$
[6m^2+n(n-1)+2(m-1)(n-1)]d=(14m^2-2m)d.
$$
The template's outer marks then imply
$$
A+B+L\ge1-6d,\qquad A+B-L\le\min(A,B)/m+Cd,\qquad C=14+12/(m-1).
$$

For a cutoff $K$, if all separations are at least $Kd$, the projection argument bounds the cosine of each template outer angle below by $1-1/m-C/K$. Passing to either actual far path raises the half-angle sine by at most $4/K$. If $L<Kd$, then $A+B\ge1-(6+K)d$, and the lower bound $L\ge(1-1/(2m))(A+B)-Cd$ will contradict the chosen threshold. Finally, if $A<Kd$, merge $b$ into $a$, leaving centers with $2L\ge1-(6+2K)d$ since $A+B-L\le2A$. Use the actual far path of the $c$-block. Its cap endpoints are one label in the $a$-block and the singleton $b$, in some order. Relative to the common template ray of length $L$, the two actual rays perturb by at most $2d$ and $(K+1)d$. Normalizing a perturbed vector changes its unit vector by at most twice the vector perturbation divided by the original length. Hence the half-angle sine is at most
$$
(K+3)d/L\le 2(K+3)d/[1-(6+2K)d].
$$
The $B<Kd$ case is reflected. These bounds require no assumption of nondegenerate labels.

**Uniform arithmetic.** Take $e=1/(285m^2)$, $\gamma=3/8$, $d=16/2565$, $K=30$. At $m=8$, where the worse bounds on $1/m$ and $C$ are attained, $1-1/m-C/K>1-2(57/100)^2$. Thus in the separated case the actual sine is at most $57/100+4/30<1/\sqrt2$. The $L<Kd$ case is impossible because $(15/16)(1-36d)-(110/7)d>30d$. In the merged case the sine is at most $352/503<1/\sqrt2$. This is strictly below the far-path threshold squared $1/2+(m-1)/(4m^2)$ in both relevant branches. Some actual far path therefore has $J\ge0$, a contradiction to a strict counterexample.

**Sharper 21-vertex arithmetic.** At $m=10$ use $\gamma=7/16$, $e=1/20000$, $d=8/1225$, $C=46/3$, $K=28$. The template outer angle satisfies $1-1/10-C/28>1-2(57/100)^2$, so the first bound is $57/100+4/28$, with square below $209/400$. For small $L$, $(19/20)(1-34d)-(46/3)d>28d$. In the merged case the bound is $496/729$, whose square is also below $209/400$. All comparisons are rational after squaring. In cut half-masses, the new valid counterexample row at each split is $-10000J-\sum x_K\ge0$, and the general one is $-285m^2J-2\sum x_K\ge0$. The new rows may be multiplied by any cut coordinate and used alongside the older, weaker rows.

### Further sharpening: $S/(210m^2)$ uniformly and $S/14000$ at $m=10$

For a ray with original length $L$ and perturbation at most $\delta$, let $r=\delta/L<1$. Its direction rotates by at most $\arcsin r$, by tangency to the radius-$\delta$ ball about the original endpoint. Its unit vector therefore changes by at most $r\sqrt{2/(1+\sqrt{1-r^2})}$. The multiplier is at most $9/8$ for $r\le4/5$ and at most $6/5$ for $r\le9/10$. The separated-path half-angle error improves to $9/(4K)$, since both ray perturbations relative to their lengths are at most $2/K$. In the merged case, if $2(K+1)d/(1-(6+2K)d)\le9/10$, the improvement gives the half-angle bound $(6/5)(K+3)d/(1-(6+2K)d)$.

For the uniform result take $e=1/(210m^2)$, $d=16/1890$, $K=26$, and bound $C\le110/7$. The separated template sine is below $61/100$; adding $9/104$ stays below $1/\sqrt2$. The small-$L$ inequality and the merged perturbation bound both pass already with the worst $m=8$ constants. For $m=10$ take $e=1/14000$, $d=16/1715$, $K=23$, and $C=46/3$. The separated template sine is below $31/50$, and $(31/50+9/92)^2<209/400$. The small-$L$ lower bound exceeds $23d$, and the merged relative perturbation is below $9/10$ with final sine squared below $209/400$. These are rational comparisons. Thus the sharper necessary rows are $-105m^2J-\sum x_K\ge0$ in general and $-7000J-\sum x_K\ge0$ at $m=10$.

### Optional sharper constants at 23 vertices

For $m=11$ take $\gamma=7/16$, $e=1/16800$, $d=242/25725$, $C=76/5$, $K=23$. The separated template half-angle sine is below $31/50$; $(31/50+9/92)^2<63/121$. The small-$L$ inequality $(21/22)(1-29d)-(76/5)d>23d$ rules out that branch. In the merged branch the relative ray perturbation is at most $48d/(1-52d)<9/10$, and $((6/5)26d/(1-52d))^2<63/121$. Thus all necessary angular bounds pass, and the exact optional counterexample row is $-8400J-\sum x_K\ge0$. These constants improve the uniform 23-vertex tolerance, without asserting existence of a near-nonnegative split.


## A.11 Crossing bounds beyond the anchor width



For a circular Ptolemaic split metric on $2m+1$ vertices with $m\ge8$, write $S$ for total split mass. Fix any balanced-width cut $F$ of mass $a$ (not necessarily largest), let $W$ be the total mass of the other balanced-width cuts crossing it, and $U$ the mass of narrower cuts. Then
$$
(2a+U)(U+W)\le 2 S U.
$$
The edge-local Ptolemy paper note (Appendix A.8) obtained the same bound in a restricted regime by checking monotonicity. Here it holds for every $a$, every nonnegative mass profile arising from a Ptolemaic circular metric, and every balanced anchor. In the Euclidean MAX(m) lift it gives one exact quadratic row per balanced start, including starts other than the anchor used for reflection.

Use the same two disjoint singleton budgets. For $a>0$, their sum $v$ obeys $0\le v\le U$, and the two orientation-specific Ptolemy inequalities followed by Jensen give
$$
W\le \frac{vS}{a+v/2}-v.
$$
In normalized or unnormalized units this is equivalent to $aW\le h(v)$, where $h(t)=t(S-a-W/2)-t^2/2$. Now
$$
h(U)-h(v)=(U-v)\bigl(S-a-(W+U+v)/2\bigr)\ge0,
$$
since $a+U+W\le S$ and $v\le U$. Thus $aW\le h(U)$, which rearranges to the claimed inequality. No monotonicity of the ratio $tS/(a+t/2)-t$ is invoked. For $a=0$, the claim follows from $U+W\le S$. The argument applies directly to repeated labels and all zero-mass edges.

**Scope.** The quadratic row is necessary for any Euclidean candidate, but it is not by itself MAX(m), which requires a good marked vertex. The narrowly targeted use is to remove width-ten pseudomoments from the MAX(10) transfer and reuse the same row family at higher sizes. The underlying Ptolemy and circular split ingredients are not claimed to be new; the algebraic relaxation removes a condition from the existing local bound.

**Boundary stress test.** The exact audit reconstructs every cut and distance for every four-site multiplicity composition of 21 on a 3-by-4 rectangle: 23,940 anchor tests pass. One outside the old monotonicity condition has split parameters (a,U,W,S)=(1,4,2,7), in half-mass units, with both a and W positive. Its two sides in the new inequality are 36 and 56. This illustrates why removing the monotonicity condition is useful; the symbolic argument above is the proof.

### All widths, with a strictly lower-layer budget

The $23{:}30$ Istanbul block gives the same quadratic for **any** cut of width $w$ with $2\le w\le m$, not just balanced cuts. Let $U_w$ be total mass at widths strictly less than $w$, and $W_w$ the mass of other width-$w$ cuts crossing the anchor of mass $a$. Then
$$
(2a+U_w)(U_w+W_w)\le 2 S U_w.
$$
Rotate the anchor to $[0,w-1]$ and use the two oriented quadruples $(0,w-1,w,2w-1)$ and $(w-1,0,n-1,n-w)$. The anchor contributes to $X$, and width-$w$ starts in $1,\ldots,w-1$ or their reflections contribute to the corresponding $Y$-class. A charged singleton in the first orientation isolates $w-1$ or $w$. A cut isolating either singleton must contain the label in its smaller side: the other three cannot lie in an interval avoiding that label of width below $n-w+1>m$. The smaller interval containing the isolated label and excluding its two neighboring quadruple labels has width at most $w-1$. Reflection gives the same result for 0 and $n-1$ in the other orientation. The cyclic edge distance between any first-orientation singleton label and any second-orientation singleton label is at least $w-1$; hence these width-at-most-$w-1$ singleton budgets are disjoint. The aggregation proof above applies to $U_w$ exactly as before, since $a+U_w+W_w\le S$.

Consequently if there is no mass below width $w$, the positive width-$w$ cuts are pairwise disjoint. One may add one quadratic row per anchor and width to the Euclidean moment lift, to transfer geometric information to narrower layers without identifying a largest cut at that layer. The separate incidence checker checks 845,060 exact oriented cut assertions through $m=30$; the interval argument proves all sizes. This strengthens a necessary condition, not the MAX(m) conjecture itself.


## A.12 Sharp low-unbalanced-mass parameter choices



Combine the edge-local charge (Appendix A.8) with the unconditional crossing budget (Appendix A.11). For every $m\ge8$, letting $U$ be total narrower-than-balanced split mass and $S$ the perimeter in the full split-mass convention,
$$
\frac{U}{S}\le u_*:=\frac{4(m-2)}{(3m-2)(3m-4)}
\quad\Longrightarrow\quad J\ge0\ \text{at a largest balanced cut}.
$$
This improves the earlier $1/(3m)$ uniform threshold and gives $24/440=3/55$ for $m=8$, $36/899$ for $m=11$. It does not prove all of MAX(m).

Normalize $S=1$; let $a$ be the largest balanced cut mass, $W$ the sum of crossing balanced cuts. At most two disjoint balanced cuts exist, each of mass at most $a$. Thus $1-U\le3a+W$ and by the global budget $1\le f(a,U):=3a+U/(a+U/2)$. If $U\le u_*$, then $a\ge b_*=(1-u_*)/(2m+1)$ and $1\le f(a,u_*)$.

Set $a_*=(m-2)/(3m-2)$. Direct calculation gives $f(a_*,u_*)=1$ and
$$
1-f(b_*,u_*)=
\frac{2(m-1)(3m^2-10m+4)(15m^2-64m+52)}
{(2m+1)(3m-4)(3m-2)(13m^2-28m+12)}>0.
$$
Also $a_*-b_*=\frac{2(m-1)(3m^2-10m+4)}{(2m+1)(3m-4)(3m-2)}>0$. Convexity of $f$ in $a$ therefore gives $a\ge a_*$, including equality at the upper endpoint. Now $U+W\le u_* /(a_*+u_*/2)=4a_* /(m-2)$ and $U/a_*\le4/(3m-4)\le2/(m-1)$. Both sufficient charge inequalities hold; thus $J\ge0$.

A strict counterexample therefore satisfies the valid linear row
$$
(3m-2)(3m-4)\sum_{|I|<m}x_I-4(m-2)\sum_I x_I\ge0.
$$

### Optional affine/quadratic branch at high or low largest mass

In normalized mass units let $A_*=(m-2)/(2m)$. If $a\ge A_*$ and $U\le2a/(m-1)$, the inequality $U+W\le U/(a+U/2)$ makes $U+W\le4a/(m-2)$; hence a strict counterexample in this branch has $U>2a/(m-1)$. For $a\le A_*$, the bound $U\le4a^2/(m-2-2a)$ would give both sufficient conditions. Thus the low-anchor branch gives $U(m-2-2a)>4a^2$ for a strict counterexample. In particular both branches imply $(m-1)^2 U\ge2(m+1)a^2$: in the high branch use $a\le(m-1)/(m+1)$, and in the low branch use $4/(m-2)\ge2(m+1)/(m-1)^2$. Homogenize each with $S$ before forming moment rows. These are proved necessary conditions, not claims that the resulting systems are infeasible.

### A global quadratic envelope for the largest balanced cut

The two alternatives above give a useful unconditional quadratic row without branching. In normalized units set $g=(m-2)/(2m)$ and $c=(m-1)/(m+1)$. A strict counterexample has $a\le c$. If $a\ge g$, $U\ge 2a/(m-1)$; if $a\le g$, $U\ge4a^2/(m-2-2a)$. The lower-branch gap from the linear upper-branch requirement is
$$
 \frac{2a}{m-1}-\frac{4a^2}{m-2-2a}
 =\frac{4m\,a(g-a)}{(m-1)(m-2-2a)}
 \le \frac{4m^2\,a(g-a)}{(m-1)^2(m-2)}.
$$
For $0\le a\le g<c$,
$a(g-a)\le g^2/(4c(c-g))^2$, since the difference after clearing the denominator is $((2c-g)a-gc)^2$. Thus for all $a\le c$ a strict counterexample satisfies
$$
 U\ge \frac{2a}{m-1}
       -\frac{m(m+1)^2(m-2)}{2(m-1)^3(m^2-m+2)}(c-a)^2 .
$$
The high-anchor branch implies this immediately because a square is nonnegative. Homogenize with the perimeter to use this as a valid order-two row. At $m=12$ it is $89177US-16214aS+30(11S-13a)^2\ge0$; at $m=13$ it is $136512US-22752aS+143(6S-7a)^2\ge0$. Both are valid only when $a$ is a largest **balanced** cut. They are necessary conditions, not standalone certificates.


## A.13 Width-eight dominance in the 19-gon

### 1. Bound all crossings against short cuts

Take any width-eight cut $I$ of mass $a>0$, rotate to $I=[0,7]$, and write $W_8(I)$ for the total mass of other width-eight cuts crossing it. A width-eight interval that starts at $1,\ldots,7$ induces the adjacent-pair class $7,8\mid0,15$ of the quad $(0,7,8,15)$, so its whole oriented crossing family contributes to $Y$; the anchor contributes to $X\ge a$. The reflected quad $(7,0,18,11)$ does the same for the other crossing family. In the two quad orders call the singleton masses $(u,v,w,z)$, so Ptolemy is $XY\le uw+vz$ in Crofton coordinates.

The charged singleton classes $v,w$ can use **only widths at most seven**, even if width-nine mass is nonzero. They isolate 7 or 8 in the first orientation, and 0 or 18 in the second. A smaller cyclic interval containing the isolated site has at most seven positions between its two relevant neighboring quad sites; the complementary interval avoiding that site but containing the other three would need too many positions. These four classes are disjoint across orientations: a cyclic interval of size seven cannot contain both one of 7,8 and one of 0,18. For the two maxima $M_+,M_-$ of the charged singleton masses, $M_++M_-\le L$. If $Y$ includes $W_\pm$, then the remaining two singleton classes sum to at most $1-a-W_\pm-M_\pm$. Consequently
$$
W_\pm\le \frac{M_\pm}{a+M_\pm}-M_\pm,\qquad
W_8(I)\le\frac{v_0}{a+v_0/2}-v_0,\quad v_0=M_++M_-\le L
$$
by concavity. When $a>(a+L_0/2)^2$, monotonicity gives
$$
W_8(I)\le w(a):=\frac{L_0}{a+L_0/2}-L_0.
$$
For a lower bound $a\ge t$, one can replace the parameter $a$ by $t$ in this upper bound whenever $t>(t+L_0/2)^2$.

### 2. Find two heavy disjoint cuts

Let $a$ be the greatest width-eight mass, $b$ the greatest mass among the four width-eight intervals disjoint from its interval. These are the intervals starting at 8,9,10,11 in the chosen coordinates. Therefore $E\le a+4b+W_8(I)\le 5a+W_8(I)$. In particular $a\ge E_0/19$. For $a\in[E_0/19,3/20]$, the monotonicity condition above holds at both endpoints, hence everywhere by concavity of $a-(a+L_0/2)^2$. The convex function $5a+w(a)$ is less than $E_0$ at both endpoints, a contradiction. Thus $a>3/20$.

Put $p=37/63$. If $a\ge p$, use the first anchor alone. Otherwise we prove $a+b>p$. The four disjoint partners of the first anchor pairwise cross one another, so
$$
E\le a+b+W_8(I)+W_8(I_b).
$$
For a putative $a+b\le p$, divide $a\in[3/20,p]$ into rational cells $[l,h]$ of mesh $1/1000$ (truncate the last cell at $p$). In each nonempty case for $b$,
$$
b\in[\beta,\gamma],\qquad
\beta=(E_0-h-w(l))/4,\quad
\gamma=\min(h,p-l).
$$
The lower endpoint uses $E\le a+4b+W_8(I)$. The upper endpoint uses $b\le a$ and $a+b\le p$. In every nonempty cell, $\beta>0$, and the four endpoints satisfy the needed monotonicity. Since $z+w(z)$ is convex in $z$, the preceding cover of $E$ now gives
$$
E\le \max(l+w(l),h+w(h))+
       \max(\beta+w(\beta),\gamma+w(\gamma))< E_0.
$$
The rational checker verifies all 337 nonempty comparisons (largest upper bound below 0.878; $E_0>0.925$). It also checks all cyclic singleton classifications and the disjoint-partner property. The contradiction proves $a+b>p$, with $b=0$ permitted if $a\ge p$.

### 3. Mark outside the heavy cuts

Mark a label outside the union of the two heavy intervals (or the first interval alone); at least three labels remain outside a disjoint pair. In the Crofton marked score $2F_k$, each unit of width-eight mass gives +10 if the mark is not in its smaller side, and −14 if it is. A width-nine unit contributes at least −8; a shorter unit at least −20. This follows directly from the cut coefficient $(t-9)(t-18)$, with $t$ the side's total marked mass. Thus
$$
2F_k\ge 10E-24(E-a-b)-8B-20L
      =24(a+b)-14+6B-6L>0,
$$
since $L<1/70+B/2$ and $24p-14-6/70>0$. This proves the claimed region of MAX(9). The rational checker also gives a strictly convex 19-site H9 test example with $B<2.01\cdot10^{-7}$ and $E>0.999998$, showing this is not merely a singular zero-balanced-mass statement.


## A.14 Width-ten dominance in the 23-gon

### Crossing bound for width ten

Fix a width-ten interval $I=[0,9]$ of mass $a>0$. Its two crossing-start families are $1,\ldots,9$ and their reflections $14,\ldots,22$. Use the marked quadrilaterals $(0,9,10,19)$ and $(9,0,22,13)$ in the two orientations. In each case the anchor contributes to the $X$-class and the entire crossing-width-ten family contributes to the $Y$-class. For the first orientation Ptolemy charges the singleton classes isolating 9 or 10; for the second it charges 0 or 22. All of these classes use widths at most nine and the two charged cut budgets are disjoint, even when width-eleven mass is present. The exact cyclic audit exhausts the 253 possible cuts for these incidence assertions. Equivalently, a charged label must be inside a short interval avoiding its two neighbors in the quadruple, since the three other sites cannot fit in a short interval avoiding the charged site.

The two budgets sum to at most $L$. Apply the global crossing-budget argument (Appendix A.11) with $L$ as the short-cut budget; that argument uses only the oriented incidence assertions above, not that the anchor was balanced. This gives $W_{10}(I)\le L/(a+L/2)-L$. Set $L_0=1/40$, $E_0=187/200$, and $w(a)=L_0/(a+L_0/2)-L_0$. On $a\in[E_0/23,31/50]$, $a-(a+L_0/2)^2>0$ by concavity and its positive values at both endpoints. Thus the quotient minus its argument increases up to $L_0$, and $W_{10}(I)\le w(a)$ throughout this range.

### Heavy disjoint pair and a good mark

Choose a largest width-ten mass $a$, and let $b$ be the largest of the four disjoint width-ten partners. The four partners have consecutive starts and cross one another. Thus $E\le5a+W_{10}(I)$ and $E\le a+b+W_{10}(I)+W_{10}(I_b)$. The maximum of $5z+w(z)$ on $[E_0/23,4/25]$ is below $E_0$ by convexity and an exact endpoint check, so $a>4/25$. If $a\ge31/50$, it alone suffices for marking. Otherwise suppose $a+b\le31/50$. Use the two cells $[4/25,2/5]$ and $[2/5,31/50]$. For either cell $[\ell,h]$, $E\le a+4b+w(a)$ gives $b\ge \beta=(E_0-\max(\ell+w(\ell),h+w(h)))/4$. These lower bounds exceed $E_0/23$. Monotonicity of $w$ and the second cover give
$$
E\le31/50+w(\ell)+w(\beta)<187/200,
$$
respectively bounded by $11220529/12509700$ and $26801227/29261100$; contradiction. Thus the heavy disjoint cuts carry at least $31/50$ in total.

Pick a mark outside the heavy pair, or outside the first interval when it is heavy enough alone. Such a label exists. In $2F_k$ a cut contributes $(t-11)(t-22)$ per unit mass, with $t$ the number of labels on the side not containing the mark. Thus a width-ten cut contributes $+12$ if the mark is outside and $-18$ otherwise; widths 11 and at most 9 contribute at least $-10$ and $-30$. It follows that
$$
2F_k\ge30(a+b)-18+8B-12L\ge30(31/50)-18-12/40>0.
$$
This holds for repeated and coincident labels as well. For a strict counterexample, either $E<187/200$ gives $B+L>13/200$, or $L>1/40$ gives $B+(13/5)L>13/200$. Together they give the stated linear necessary row. In the half-mass convention this is $200\sum_{|K|=11}x_K+520\sum_{|K|\le9}x_K-13\sum_K x_K\ge0$.

The incidence audit also verifies exact high-chord triangles of multiplicities $(10,10,3)$ and $(11,11,1)$, with unique largest eligible masses at widths 10 and 11 respectively. This checks that the two anchor branches reflect genuine Euclidean polygons, not just points of a linear relaxation.


## A.15 Width-eleven regional reduction

### Width-eleven dominance gives a separate exact row

Let $B,E,L$ denote normalized masses at widths 12, 11, and at most 10. MAX(12) holds whenever $E\ge187/200$ and $L\le1/40$, and therefore every counterexample satisfies $200B+520L-13\ge0$. Apply the width-ten-dominance argument at 23 vertices (Appendix A.14) with width eleven instead. The all-width crossing budget (Appendix A.11) justifies $W\le L/(a+L/2)-L$ for a width-eleven mass $a>0$. There are four disjoint partners, still mutually crossing. The first convex endpoint test uses $a_{\min}=187/5000$ in place of $187/4600$; on $[187/5000,31/50]$, $a-(a+1/80)^2>0$ by its endpoint values, and $5a+(1/40)/(a+1/80)-1/40<187/200$ at $a=187/5000$ and $a=4/25$. The two subsequent pair-cover cells are unchanged and again force heavy disjoint mass at least $31/50$.

A mark outside the pair gets $+13$ on the heavy width-eleven mass, and each remaining width-eleven cut gets at least $-20$. Width twelve gives at least $-11$, and the smallest possible coefficient on shorter widths is $-36$. Thus the score in normalized full split weights is at least $33(31/50)-20+9B-16L\ge3/50>0$. The stated linear row follows exactly as in the 23-vertex argument: either $E<187/200$ or $L>1/40$. This is a direct proof of a region, not a certificate for the whole width-eleven anchor sector.



## A.16 Width-twelve regional reduction

### Direct dominant-width region and disjunctions

For normalized masses $B,E,L$ at widths 13, 12, and at most 11, the direct paired-cut argument (Appendix A.14) still gives MAX(13) when $E\ge187/200$ and $L\le1/40$. Use largest width-twelve mass $a$, four disjoint partners, and $w(a)= (1/40)/(a+1/80)-1/40$ from the crossing budget. The initial threshold $a>4/25$ follows by the convex endpoint comparison with lower bound $187/5400$. To force heavy disjoint total $p=63/100$, use the cells $[4/25,2/5]$ and $[2/5,63/100]$; their rational upper bounds on the putative $E$ are $5672813/6254850$ and $2251027/2410650$, both below $187/200$. Marking outside the heavy cuts gives $F\ge36p-22+10B-20L\ge9/50>0$. The necessary counterexample row is again $200B+520L-13\ge0$.

Both the four-anchor disjunction and the two-label marked deletion row are available from proved earlier cases, with the deletion row now using exact MAX(12). These are valid geometric separations, not numerical proof conditions. In parallel, the sharp high-chord direction theorem and bounded-defect reduction for strict counterexamples give an all-size structural route if repeated moment attempts stall.

