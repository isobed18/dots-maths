# Appendix B: Analytic and diameter-chain proofs

The balanced comparison, the one-axis deformation and the count-free median strip supply the tail without finite certificates.

## B.1 The balanced comparison inequalities

### 1. A fixed dual endpoint has a positive marked cap score

Write the cap as $p_0=b,p_1,\ldots,p_m=c$, $L=|bc|>0$, with length $P_B$, unordered distance sum $D_B$, and radials $R_k^B$. For $|\kappa|\le L$ set
$$
 \phi_\kappa(x)=\min_{0\le t\le1}\{|x-(b+t(c-b))|-\kappa t\}.
$$
It is 1-Lipschitz and $\phi_\kappa(b)=0,\ \phi_\kappa(c)=-\kappa$. Define $f_b(x)=|x-b|$. For $\kappa\le0$, the gradients of $f_b$ and $\phi_\kappa$ have **nonnegative inner product** wherever needed along the edges. In chord coordinates $b=(0,0),c=(L,0)$, put $u=\kappa/L$. For $-1<u\le0$, the unclipped optimizing chord coordinate is $x+|y|u/\sqrt{1-u^2}$. For $x<0$ it clips to $b$, so $\phi_\kappa=f_b$. For $x\ge0$, the horizontal derivative of $\phi_\kappa$ is nonnegative: it is $x/\sqrt{x^2+y^2}$ on clipping to $b$, $-u$ without clipping, and nonnegative on clipping to $c$ since in that case $x\ge L$. Its vertical derivative has the same sign as $y$, just like $f_b$. At $\kappa=-L$ the triangle inequality gives $\phi_{-L}=f_b$. On the chord axis the explicit scalar formula gives the same sign property for derivatives along axis edges. Away from the axis the formulas agree across clipping interfaces, or can be integrated piecewise. This reasoning includes either side of the chord and does not require a convex cap.

Let $\ell_j=|p_jp_{j+1}|$ for $1\le j<m$ and $q_j=j(m-j)/m^2$. The b-mark cost for this dual parameter satisfies
$$
 \begin{split}
 &m^2P_B-D_B-(m-1)R_b^B-
   m\sum_{i=1}^{m}(\phi_\kappa(p_i)-\phi_\kappa(c))\\
 &\quad\ge m^2\sum_{j=1}^{m-1}\ell_j(1-q_j-\sqrt{1-2q_j})
 \ \ge\ \frac{(m-1)^2}{2m^2}(P_B-|bp_1|). \tag{A}
 \end{split}
$$
To see this, use $D_B+(m-1)R_b^B=m\sum_{i=1}^m f_b(p_i)+D(p_1,\ldots,p_m)$. The first edge $bp_1$ cancels after telescoping: each remaining edge $p_jp_{j+1}$ contributes $m[j\Delta\phi_\kappa-(m-j)\Delta f_b]$ in addition to perimeter and internal distances. The latter cost at most $j(m-j)\ell_j$ on that edge. The gradient sign and the two unit-norm bounds imply that the absolute signed derivative is at most $m\sqrt{j^2+(m-j)^2}$ per unit length. This gives the first bound, and $1-q-\sqrt{1-2q}=q^2/(1-q+\sqrt{1-2q})\ge q^2/2$ gives the second. When $\kappa\ge0$, reflect the notation by reversing the cap, switching $b,c$ and using $-\kappa$ (the potential changes by a constant). Thus there is a c-mark bound with the last edge omitted instead. Zero edges are harmless.

### 2. The missing nearer-endpoint sign, and the first inequality (27)

Collapse the far chain to a single point $f$. If $f$ is nearer $b$, set $\kappa=|fb|-|fc|\le0$. Triangle inequality gives $|\kappa|\le L$, while convex interpolation of $|f-q(t)|$ on the chord gives
$$
 |fp_i|\le |fb|+\phi_\kappa(p_i),
 \quad |fc|=|fb|+\phi_\kappa(c).
$$
The exact b-mark score after collapse is
$$
  m^2P_B-D_B-(m-1)R_b^B+
          m^2|fc|-m\sum_{i=1}^m|fp_i|.
$$
It is bounded below by (A). If nearer $c$, use reversal. In particular the nearer endpoint, not merely the better endpoint chosen after evaluating both, always works. The tie case works at either endpoint. If $b=c$ use $\kappa=0,\phi=f_b$, so the derivative sign remains true and the argument still applies; alternatively use convex limits for the final inequality.

For the convex input polygon, let $A=\{f:|fb|\le|fc|\}$, $B=F\setminus A$, and $n(f)$ be the nearer endpoint. The proved balance identity says
$$
 \frac{|A|F_b+|B|F_c}{m}
      =E_{\rm bal}+\frac1m\sum_{f\in F}F_{n(f)}(P_f).
$$
Every collapsed term is nonnegative, proving $\max(F_b,F_c)\ge E_{\rm bal}$. This explicitly resolves the missing geometric hypothesis cited immediately after (27).

A second payoff in the prior work's notation: restrict the mark simplex in its minimax formula (3) to the **two endpoints**. For each $\kappa\le0$ use (A); for each $\kappa\ge0$ use the reversed bound. Consequently the optimized cap transport budget is nonnegative for every chain, with a margin at least
$$
 \frac{(m-1)^2}{2m^2}\,
 \min(P_B-|bp_1|,\ P_B-|p_{m-1}c|).
$$
Thus two-sided overhang cannot refute the sign of the full transport bound, even though it does refute exact reduction of the transport cost to the first-order vector norm. Combined with (2) of that note, a split whose far chain stays outside the chord's diameter disk now certifies MAX without any cap hypothesis.

### 3. The second inequality (27), directly on the far chain

Let $f_1,\ldots,f_m$ be the far chain; $g(x)=|xb|-|xc|$. Write $d_j=|f_jf_{j+1}|$, $s(x)=\sin(\delta(x)/2)$, where $\delta$ is the angle subtended by $bc$, and $r_j=\min(j,m-j)$. Endpoint coincidences do not affect edge integrals; use zero contribution on zero-length edges. If $b=c$, take $\delta=0$ away from the common point.

By the fixed-mark collapse comparison in the balance identity, $I/2$ equals
$$
 m^2P_F-D_F + m^2(|f_m b|+|f_1 c|)
                    -m\sum_{i=1}^m(|f_i b|+|f_i c|). \tag{B}
$$
Here $D_F$ is the unordered far distance sum. Bound $D_F\le\sum_j j(m-j)d_j$. On edge $j$, the signed endpoint term in (B) is the integral of $m[j\nabla f_b-(m-j)\nabla f_c]$ against the tangent unit vector. Both distance gradients are unit a.e. and $|\nabla f_b-\nabla f_c|=2s(x)$, so that vector has norm at most $m[|m-2j|+2r_js(x)]$. Algebra gives
$$
 I/2\ge\sum_j\int_{[f_j,f_{j+1}]}
      \left[j(m-j)(1-2s(x))+2r_j^2(1-s(x))\right]dx . \tag{C}
$$
For example, for $j\le m/2$ subtract the first term on the right from the coefficient $m^2-j(m-j)-m(m-2j)-2mjs$; the difference is $2j^2(1-s)$. Reversal covers the other indices.

The correction subtracted in $E_{\rm bal}$ is
$$
  \frac{m-1}{m}\sum_{a\in A,\,b'\in B}
        |g(a)-g(b')|.
$$
The equality follows because $g\le0$ on $A$ and $g>0$ on $B$. Bound a difference along the portion of the far chain between the two vertices by the integral of $2s$ on that portion. At most $j(m-j)$ cross-class pairs use edge $j$. Subtracting this estimate from (C) proves
$$
 E_{\rm bal}\ge \sum_j\int_{[f_j,f_{j+1}]}
   \left[
    j(m-j)\left(1-\frac{4m-2}{m}s(x)\right)+2r_j^2(1-s(x))
   \right]dx .
$$
Discarding the final nonnegative term gives exactly the second inequality (27). This argument is independent of the nearer-endpoint and transport proof. Convexity is used for the source's collapse identity converting $I/2$ to (B), not for the analytic edge inequalities.



## B.2 One-axis squeeze and the high-chord deficit

### 1. A single good axis for the whole affine path

Let $f\ge0$ be the angular Crofton deficit on the circle of directions modulo $\pi$, normalized so that $\int f=\varepsilon$. It is continuous for a finite polygon, for example by the formula $f(u)=w_K(u)/4-\mathbb E|\langle u,X-X'\rangle|/2$. Let $M^\pm f(\theta)$ be the supremum of averages on arcs of length at most $\pi$ starting at $\theta$ in either direction. For $b>\varepsilon/\pi$, each set $\{M^\pm f>b\}$ has measure at most $\varepsilon/b$. Indeed the primitive $F$ of $f-b$ has strictly negative drift over one period. The open right-bad set is $F(x)<\sup_{y\ge x}F(y)$; the future maximum is attained within the next period and is constant on each open component. To see the latter, it is locally constant whenever the inequality is strict, since a maximizing point lies strictly later and nearby values lie strictly below it. Thus $F$ has the same value at both ends of each component and $\int(f-b)=0$ there. A complement point exists by taking a maximum of $F$ on one period. Sum the components in a period, and reflect for the other direction.

For the stronger constant we use [Melas's sharp centered maximal theorem on the real line](https://annals.math.princeton.edu/2003/157-2/p08), whose weak-$(1,1)$ constant $(11+\sqrt{61})/12$ is $<157/100$. The same upper bound holds for centered periodic arcs of radius at most $\pi/2$: truncate the periodic $f$ to $N$ complete periods, apply the real-line theorem to interior periods with the same arcs, divide by the number of periods, and let $N\to\infty$. This step is not an assertion about an unbounded periodic real-line maximal operator.

Fix one original diameter and set $b=(9/10)\varepsilon$ for $\varepsilon>0$. The centered bad set $\{M f>b\}$ has measure at most $157/90<5\pi/9$. Hence an axis $\theta$ at angle at most $50^\circ$ from that diameter has **every** centered-arc average at most $b$. If $\varepsilon=0$, any axis in that interval works.

For the transverse squeeze $T_\lambda$ about this axis, $0<\lambda\le1$, let $L_\lambda$ be its diameter and let $\varepsilon_\lambda$ be its unnormalized deficit. As in the earlier fixed-axis calculation, the new angular weight in the original direction relative to $\theta$, say at angle $u$, is
$$
 K_\lambda(u)=\frac{\lambda^2}{(\lambda^2\cos^2 u+\sin^2 u)^{3/2}},
 \qquad \varepsilon_\lambda=\int f(\theta+u)K_\lambda(u)\,du .
$$
This follows by the angular derivative of $T_\lambda v/|T_\lambda v|$, equal to $\lambda/|T_\lambda v|^2$, and by scaling projected lengths by $|T_\lambda v|$. The kernel is even and decreasing in $|u|\in[0,\pi/2]$, so layer-cake over centered arcs at that fixed axis gives $\varepsilon_\lambda\le b\int K_\lambda$. We also have the pointwise estimate $\varepsilon_\lambda\le\varepsilon/\lambda$. The original diameter vector gives
$$
 L_\lambda\ge \sqrt{c^2+(1-c^2)\lambda^2}, \qquad c=321/500<\cos50^\circ.
$$
The exact audit verifies a rational cover of the $\lambda$-interval. For $\lambda\le47/100$, use subintervals of width $1/100$, bounding $\int K_\lambda$ at the upper end and $L_\lambda$ at the lower end. For $z=1-\lambda^2$ the degree-six Taylor upper bound for $\int K_\lambda/\pi=\int_0^\pi\sqrt{1-z\sin^2 v}\,dv/\pi$ is
$$
 1-\sum_{j=1}^{6}\frac{\binom{2j}{j}^{2}}{16^j(2j-1)}\,z^j.
$$
This uses the nonpositive binomial coefficients after the constant term and the exact even sine moments. The normalized upper bound on each of the 47 subintervals is $<147/50$ after multiplying by $9/10$. For $\lambda\ge47/100$, the pointwise bound $1/(\lambda L_\lambda)<147/50$ suffices. Thus the **same** axis satisfies
$$
 \boxed{\ \varepsilon_\lambda/L_\lambda \le(147/50)\varepsilon
             \quad\text{for all }0<\lambda\le1.\ } \tag{A}
$$
The normalization and the fixed-axis quantifier are necessary: one cannot select unrelated best axes as the squeezing scale varies. For an entirely elementary variant, the two one-sided bounds with $b=(23/20)\varepsilon$ give the factor $39/10$ by coarser interval checks; in that version the tail below starts at $m=4000$, as checked separately.
### 2. Width-sensitive quadratic deficit and the affine crossing

Write $H_y$ for the full vertical span of the polygon, and $E_+,E_-$ for the perimeter excesses of the two diameter chains (so $E=E_++E_-$). If $h_\pm$ are their absolute maximum heights, each chain through its highest point has length at least $2\sqrt{1/4+h_\pm^2}$ by Jensen on the two endpoint distances. Therefore
$$
 H_y^2=(h_++h_-)^2\le2(h_+^2+h_-^2)\le E+E^2/2.
$$
In the previous truncated reference-circle proof (Appendix B.3), use the actual span $H_y$ in place of the generic distance-difference bound $2h$. The same-group truncation height becomes $H_y/2$; the associated coefficient is $(1+H_y)/(1-H_y)$ on $e_x$. For cross-group pairs use a projected-gap threshold $b_0=8/25$. The far contribution is at most $(2 E\sqrt{e_x}+E^2)/b_0$. In the close case both sites lie in $(1/2-b_0,1/2+b_0)$, whose projected mass is at most $2\sqrt{e_x/(1/2-b_0)}$. The cross-pair probability is at most half its square, and the excess at most $H_y$. Thus the earlier circle argument now gives
$$
 \varepsilon\ge E/8-(2/b_0+1/\sqrt2)E\sqrt{e_x}-E^2/b_0
      +\left[2-\frac{1+H_y}{1-H_y}-\frac{2H_y}{1/2-b_0}-E\right]e_x.
$$
For $E\le17/10000$, we have $H_y\le33/800$; the bracket is $>453/1000$. Completing the square gives the unconditional local theorem
$$
 \varepsilon\ge E/8-30 E^2 \qquad(0\le E\le17/10000),
$$
as $1/b_0+(2/b_0+71/100)^2/[4(453/1000)]<30$. This improves both the range and the remainder in the previous proof and does not assume high chord.

Along the good-axis path, $S_\lambda/L_\lambda-2$ is continuous down to $\lambda=0$, where it is zero (the diameter segment's chosen projection stays positive). If the original $E>17/10000$, choose a scale at which the **normalized** surplus equals $17/10000$. The unconditional local theorem there gives a normalized deficit at least $629/5000000$. Thus (A) rules out this crossing whenever $(147/50)\varepsilon<629/5000000$.

For the preliminary bound we need no two-view estimate. Embed the boundary isometrically in its intrinsic arclength circle of circumference $S$ and let $\rho$ be the shorter arc distance. Euclidean distance is at most $\min(1,\rho)$. A uniformly located arc of length 1 separates two given circle points with probability $2\min(1,\rho)/S$, since $S\ge2$. If $p(u)$ is the law-mass of the arc starting at $u$, then $\int_0^S p(u)\,du=1$ by Fubini, and hence
$$
 M\le \mathbb E \min(1,\rho)
     =\int_0^S p(u)(1-p(u))\,du \le 1-1/S .
$$
Consequently $\varepsilon\ge E^2/(4S)$. In $H_m$, use $\varepsilon<S/(16m)$ to get $E<S/(2\sqrt m)$, whence
$$
 \varepsilon<\frac{1}{4\sqrt m(2\sqrt m-1)} .
$$
Thus for $m\ge2950$, $\sqrt m>5431/100$ implies $\varepsilon<1/23371$. The cutoff theorem in fact only needs this **absolute normalized deficit bound**, even without $H_m$: since $(147/50)/23371<629/5000000$, it rules out the crossing for every odd polygon in every size. For the elementary factor $39/10$, the same applies at $\varepsilon\le1/31100$, in particular when $m\ge4000$ in $H_m$.

With $E\le17/10000$, the quadratic theorem gives $E\le14\varepsilon$, then $E\le10\varepsilon$ and $E\le9\varepsilon$ by successive substitution in the remainder. In the original diameter coordinates, for $\varepsilon\le1/23371$ this gives
$$
 e_x\le(175/4)\varepsilon,\qquad H_y/2<1/100,\qquad E\le9/23371 . \tag{B}
$$
The squeeze bounds the original perimeter; it is not used to choose a split in a different polygon.


## B.3 Reference-circle perimeter budget

### 2. A truncated reference-circle budget

Take a diameter from $(0,0)$ to $(1,0)$, so the two hull chains are graphs $y_+(x),y_-(x)$, with upper and lower signs as usual. Define $P_x$ as the projection CDF and $e_x=\int_0^1(P_x-1/2)^2\,dx$. Along either graph let $\varphi=\sqrt{1+(y')^2}-1$. Then $|y'|=\sqrt{2\varphi+\varphi^2}\le\sqrt{2\varphi}+\varphi$, and the total integral of $\varphi$ over both chains is $E$. Integration by parts against $P_x-1/2$, on the sum of the nonnegative upper and reflected-lower functions, bounds $\mathbb E|y|$ by $2\sqrt{E e_x}+E/2$: here $\sum_{\rm chains}\int(P_x-1/2)^2=2e_x$. Since $M/2-M_x/2\le\mathbb E|y|$, the exact identity $e_x=\varepsilon/2-E/8+(M-M_x)/2$ gives
$$
 e_x\le\varepsilon/2+3E/8+2\sqrt{E e_x}
         \le\varepsilon/2+19E/8+e_x/2,
 \qquad e_x\le\varepsilon+19E/4 .
$$
Parametrize the upper hull chain by $x$ on a reference circle of length 2 and the lower by $2-x$. Partition the labels into a left group $x\le1/2$ and a right group $x>1/2$, with masses $L=1/2+\alpha,\ R=1/2-\alpha$. Then $|\alpha|\le\sqrt{2e_x}$ by CDF monotonicity.

For a pair in one group, its arc within that group's reference half-circle has length $d_\circ$. The hull arc along the same path has length $d_\circ$ plus the integrated strain $\varphi$ from above. At any point of that arc the probability that a same-group pair traverses it is at most $2ab\le L^2/2$ or $R^2/2$, where $a,b$ are the group masses on either side. Thus that strain contributes at most $\tfrac12\max(L,R)^2 E$ in expectation. Write $s=\min(x,1-x)$. On the same graph and in the same group, $d_\circ=|x-x'|$. On opposite graphs in the same group, the reference gap $d_\circ-|x-x'|$ is $2\min(s,s')$. But Euclidean excess above $|x-x'|$ is also at most $2h$, so we may replace that gap by $2\min(s,s',h)$ and still keep the same nonnegative strain allowance.

Let $l_\pm(t),r_\pm(t)$ count the probability masses, respectively in the left and right groups and upper and lower graphs, with $s>t$; put $l=l_++l_-$ and $r=r_++r_-$. For example the expected truncated reference gap in the left group is $4\int_0^h l_+l_-\,dt$ by tail integration (ties do not affect the integral). Summing both groups gives at most $\int_0^h(l^2+r^2)\,dt$. The two halves of the line CDF give the exact identity
$$
 e_x=\int_0^{1/2}\big[(l-\alpha)^2+(r+\alpha)^2\big]\,dt.
$$
Split this integral at $h<1/2$, writing $e_{\rm near},e_{\rm rest}$. If $\alpha\ge0$ the term $(r+\alpha)^2$ is at least $\alpha^2$, and if $\alpha<0$ use $(l-\alpha)^2$; hence $e_{\rm rest}\ge(1/2-h)\alpha^2$. For $h>0$ set $\lambda=2h/(1/2-h)$. Young's inequality proves
$$
 \int_0^h(l^2+r^2)\,dt
 \le(1+\lambda)e_{\rm near}
   +2h(1+1/\lambda)\alpha^2
 \le \frac{1+2h}{1-2h}\,e_x .
$$
When $h=0$, the left side is zero and the displayed bound still holds.

For opposite-group pairs, take the **line** reference $|x-x'|$, not the circle. If $|x-x'|\ge1/4$ the excess is at most $2(y-y')^2$; summing the square over all pairs costs at most $4\mathbb E y^2$. Because $y^2\le2E\min(x,1-x)+E^2$ and $\mathbb E\min(x,1-x)\le\int|P_x-1/2|\le\sqrt{e_x}$, this part costs at most $8E\sqrt{e_x}+4E^2$. If $|x-x'|<1/4$, both sites are in the middle interval $(1/4,3/4)$, of law-mass at most $4\sqrt{e_x}$ by the endpoint CDF bounds. The probability of a cross-group pair there is at most half that mass squared. The excess is at most $2h$, so this close part costs at most $16he_x$.

The baseline line mean is $1/2-2e_x$. Expanding the strain factor with $|\alpha|\le\sqrt{2e_x}$ yields the unconditional small-height estimate
$$
 M\le\tfrac12+E/8+(8+1/\sqrt2)E\sqrt{e_x}+4E^2
       -\left[2-\frac{1+2h}{1-2h}-16h-E\right]e_x . \tag{A}
$$
If $E\le139/100000$, then $h^2\le E+E^2$ implies $h\le187/5000$, and the square bracket in (A) is $>47/200$. Completing the square in $\sqrt{e_x}$, using $1/\sqrt2<71/100$, now gives $M\le1/2+E/8+85 E^2$, i.e. $\varepsilon\ge E/8-85E^2$. With $E\le6250\varepsilon$ at small $\varepsilon$, inversion proves $E\le8\varepsilon+O(\varepsilon^2)$. Indeed for small enough $E$ the quadratic inequality already gives $E\le16\varepsilon$, so the inverted $O(\varepsilon^2)$ constant does not require the whole 6250 factor.

All arc identities allow repeated boundary labels, including ties at the half-circle endpoints; collinear support has $E=0$ and satisfies the inequality directly.



## B.4 Median strip and 440 cutoff

### 1. A monotone edge budget for the balanced score

Start in generic strictly convex position with distinct projections along the chosen diameter. Write its endpoints as `(0,0),(1,0)` and reflect left-to-right if necessary so that the median projection `t≤1/2`. Take the `m` rightmost labels as the far block. By convexity it is consecutive, contains the right diameter endpoint, and splits into two x-monotone legs from its outer ends to that endpoint. The cap endpoints are `b,c` at abscissas at most `t`. Orient each leg towards the right. On a leg from the start of the original far block, orient so that its following cap endpoint is `b`, preceding one `c`, and let `j` be the number of far vertices already traversed. On the other leg reverse the chain, swap endpoints, and count anew. Thus `j` is nondecreasing, and can be extended by zero back to `t`.

Let `B(P)=|P-b|, C(P)=|P-c|, g=B-C`, and `p=j/m`. By the fixed-mark telescoping identity (B) (Appendix B.1), the within-far path bound and the cross-class correction bound by total variation of `g`, the contribution on the leg divided by `mj` is bounded below by the integral of
```
p ds + dB + (1−p)/p (ds−dC) − q(1−p)|dg|,    q=(m−1)/m.
```
Here the notation means integrate the displayed density with weight `mj`; the contribution where `j=0` is zero. The correction coefficient follows because at most `j(m−j)` cross-class pairs traverse this edge. Along the reverse leg the formula is unchanged with the swapped endpoints. The term `ds−dC` is nonnegative since distance is 1-Lipschitz.

For `a=x−t>0`, both endpoint distance gradients have horizontal components in `[u,1]` with `u=a/sqrt(a²+h²)`. Write their vertical components as `v_b,v_c`. They are in a common interval containing zero of width at most `h/a`: the two raw slopes have this property because the two heights share the same origin at `P` and the denominators are at least `a`; the increasing 1-Lipschitz map `s↦s/sqrt(1+s²)` preserves the width bound. In particular `|v_c|≤h/a` and `|v_b|+|v_b−v_c|≤2h/a`.

**Far part, a≥4h.** We have `dC≤dx+(h/a)|dy|`. Put `L=(ds−dx−(h/a)|dy|)_+`, so `0≤L≤ds` and `L≤ds−dC`. Since `p+(1−p)/p≥1`, the two nonnegative terms involving `ds` and `ds−dC` together are at least `L`. Replacing the correction factor by 1 and the positive part by its argument gives a lower bound
```
dB−|dg| + L ≥ ds + (2u−2)dx − (3h/a)|dy|
            ≥ [sqrt(1−9h²/a²)+2u−2] dx
            ≥ [1−(13/2)h²/a²] dx.
```
The middle step is Cauchy–Schwarz. The last uses `2u≥2−h²/a²` and `9/(1+sqrt(7)/4)<11/2`. Indeed `h²/a²≤1/16`, and rationalizing the square root gives the stated coefficient.

**Near part, a<4h.** Drop the two nonnegative terms. The horizontal part of `dB−|dg|` is at least `(2u−1)dx`. This integrates nonnegatively against `j` on the near part: `j` is a sum of indicators of suffix intervals, `2u−1` crosses zero only once from negative to positive, and its integral from `a=0` to `4h` equals `[2(sqrt(17)−1)−4]h>0`. Hence every suffix integral is nonnegative.

For the vertical part, take the leg on the upper graph (reflect vertically for the other one). Then the cap endpoint `b` is on the opposite graph, so `v_b≥0`; `c` is on its own graph and earlier in x. The upper graph is concave and a horizontal height is traversed at most once up and once down, in that order, ignoring finitely many flat-level exceptions that do not affect `|dy|`. At a level `y≥y_c` the two vertical gradient components are nonnegative. On an upward crossing the positive loss is `(v_c−2v_b)_+`. On a downward crossing it is `max(2v_b−v_c,v_c)`. If the upward loss is positive, at the later crossing both components have decreased (the same level and larger x), so the downward loss is at most the earlier `v_c`; the combined loss is at most 2. If the upward loss vanishes, the downward loss is itself at most 2. A lone crossing also costs at most 2. At a level `y<y_c` there is no upward crossing on this leg by concavity from `c`. The graph lies above the chord from `c` to the right diameter endpoint, so
```
|v_c| ≤ (y_c−y)/(x−x_c) ≤ y_c/(1−x_c) ≤ h/(1−t).
```
The downward loss is at most `2+|v_c|`. These bounds are on the sum of **positive parts**, so multiplying by the maximum `j_0` at `x=t+4h` is valid even if the two crossings have different counts. On the near part the vertical loss after integration is therefore at most `j_0 (2+h/R)h`, where `R=1−t` and the leg's vertical range is at most `h`.

On the far part the count is at least `j_0`. The positive horizontal bound integrates from `4h` to `R` to at least `R−(4+13/8)h`, dropping the positive endpoint correction. This remains valid with the zero-extended count if the leg starts after the dividing abscissa. Each leg has nonnegative balance as soon as
```
R − (4+13/8+2+h/R)h ≥ 0 .
```
For `h/R≤1/8` there is strict slack: `(4+13/8+2+1/8)/8=31/32<1`. Since `R≥1/2`, this includes `h≤1/16`. For `h=0` the horizontal inequality gives the sign directly. No empirical counts or high-chord assumption enter this argument.

**Limits.** The lower bound before splitting into near/far integrals (the telescoped signed derivatives and the charged total variation) is continuous on a fixed split: integrate on an affine parameterization of each edge, apply bounded convergence except isolated coincidences, and bound a vanishing edge by its length. We take a fixed-split subsequence of generic polygons, not continuity of the nearer-endpoint partition. To keep any selected limiting diameter, first squeeze a small amount perpendicular to it: all distinct nonparallel diameter segments shrink, and the two extreme sites on that diameter line are unique. Then approximate in convex order with generic distinct labels and take limits. A nonzero collinear degeneration is also obtained in convex order; a completely coincident one gives zero directly. The strict strip slack allows approximation at the closed threshold.

### 2. Elliptic moment and layer-cake perimeter bound

Define `z²=∫_0^1(P_x(s)−1/2)² ds` using the empirical projection CDF. Let the total upper and lower chain excesses over 1 be `e_+,e_-`, summing to `e`. Their heights satisfy
```
h² ≤ e+e²/2,       E|y| ≤ 2 sqrt(e) z + e/2.
```
The first follows by the two focal distance estimates at maximum height (or Jensen on the two chains). For the second, integrate the sum of their nonnegative heights against the projected law by parts. On a chain with `φ=sqrt(1+y'^2)−1`, use `|y'|≤sqrt(2φ)+φ`, Cauchy–Schwarz across both chains, and `|P_x−1/2|≤1/2`.

A site on chain σ lies in the ellipse with foci `(0,0),(1,0)` and focal sum `1+e_σ`. With `δ=(1+e_σ)²−1`, the ellipse yields
```
y² ≤ δ x(1−x)/(1+δ) + δ²/[4(1+δ)] ≤ 2e_σ x(1−x)+e_σ².
```
If `l(s),r(s)` are the masses in the respective left and right halves with `min(x,1−x)>s`, and the left mass is `1/2+α`, then
```
z²=∫_0^{1/2}[(l−α)²+(r+α)²]ds,       |α|≤sqrt(2)z .
```
The triangle inequality of this two-vector gives `(l+r)²≤2[(l−α)²+(r+α)²]`. Since `E[x(1−x)]=∫_0^{1/2}(1−2s)(l+r)ds≤z/sqrt(3)`, the focal estimate gives
```
E y² ≤ (2/sqrt(3)) e z + e².
```
This is stronger than bounding the factor `x(1−x)` by `min(x,1−x)`.

Use the same left and right groups and the reference circle parametrized by `x` and `2−x` as in the previous perimeter argument (Appendix B.3). The **same-group** excess above line distance is at most `(1+h)/(1−h) z² + e(1/8+z/sqrt(2)+z²)`: truncate the opposite-chain reference gap at `h` and bound the expected chain strain by `max(1/2+α,1/2−α)² e/2`. For clarity, the truncated gap is at most `∫_0^{h/2}(l²+r²)`, bounded by `(1+h)/(1−h)z²` by Young's inequality and `∫_{h/2}^{1/2}[(l−α)²+(r+α)²]≥(1/2−h/2)α²`.

For **opposite-group** pairs, put `a=|x−x'|`, `d=|y−y'|≤h`, and `F(a)=sqrt(a²+h²)−a`. At any cutoff `0<b<1/2`,
```
sqrt(a²+d²)−a ≤ (F(a)−F(b))_+ + d²/(2b).
```
For `a≥b` this is rationalization. For `a<b` the decrease in the left-hand expression from a to b is at most `F(a)−F(b)` by monotonicity of the negative derivative in d. On the opposite-group event `a<s` both sites are in the near-midpoint halves of bracket width s. Its probability is at most `2 l(1/2−s) r(1/2−s)≤z²/(1/2−s)`. For the last inequality, integrate the nonincreasing `l+r` on `[0,1/2−s]` using the two-vector bound above. Consequently layer cake charges the first term only
```
z² I(b,h),    I(b,h)=∫_0^b [1−s/sqrt(s²+h²)] /(1/2−s) ds .
```
In contrast, the single cutoff bound charges the full height at all short opposite-group gaps.

The opposite-group expected `d²` is at most `(1+2|α|) E y² + (E|y|)²`: expand the two signed first moments separately and bound their mixed term by the square of the sum of their absolute values. Using the bounds above, add the excesses to the line expectation `1/2−2z²`. Since `ε=(2+e)/4−E|X−X'|`, this gives `ε≥e/8−A e z−B e²+C z²` with
```
A=1/sqrt(2)+(1/sqrt(3)+sqrt(2)e+sqrt(e))/b,
B=5/(8b),
C=2−(1+h)/(1−h)−I(b,h)−[1+(2sqrt(2/3)+2)/b]e .
```
For `e≤21/2000` use `b=12/25`, `h≤103/1000`. The integral increases with h. On each of 48 subintervals `[u,v]` of width 1/100 bound it by `(F(u)−F(v))/(1/2−v)` at `h=103/1000`. The exact checker encloses this sum below `73/250` using integer square-root enclosures. The inequalities `1/sqrt(2)<.708,1/sqrt(3)<.578,sqrt(2)<1.415,sqrt(2/3)<.817` give `B+A²/(4C)<43/10` with `C>0`. Completing the square gives the unconditional local estimate
```
ε ≥ e/8 − (43/10)e²         (0≤e≤21/2000).
```

### 3. Affine crossing and the new cutoff

Reuse the directional centered maximal squeeze (Appendix B.2), now in a sector of radius `107π/360` around an original diameter, with maximal cutoff `(841/1000)ε`. Its bad-set measure is at most `(157/100)/(841/1000)<107π/180`. Thus one axis throughout can use the cosine lower bound `c=1487/2500<cos(107π/360)`. The rational checker verifies it via the alternating Taylor lower polynomial using `333/106<π<355/113`. Write `L_λ≥sqrt(c²+(1−c²)λ²)`. For `λ≤1/2`, use 250 intervals of width 1/500, the Taylor upper bound (degree 24 in `1−λ²`) on the ellipse integral at their right endpoint and the diameter lower bound at their left endpoint. By the centered-arc layer-cake argument these give `ε_λ/L_λ≤(72/25)ε`. For `λ≥1/2` the pointwise kernel bound `1/(λ L_λ)` is already less than `72/25`. No angle is selected separately at different λ.

If `ε≤1/3436`, a crossing at normalized excess `e_0=21/2000` would require deficit at least `e_0/8−(43/10)e_0²> (72/25)/3436`. The normalized excess tends to zero at the fully squeezed segment. Thus there is no crossing and `e≤(1/3436)/(1/8−(43/10)e_0)<37/10000`. This gives `h²≤e+e²/2<1/256`, so the strip theorem applies. In `H_m`, the arclength-circle truncation argument (Appendix B.2) gives `ε<1/[4 sqrt(m)(2 sqrt(m)−1)]`; the denominator is strictly larger than 3436 at `m=440` and increasing. This proves the stated infinite tail.

### 4. The larger signed strip and exact cone row

Omit the correction `q(1−p)|dg|`: it was needed only for Conjecture 10.6, not for the signed implication MAX(m) from J≥0 (Appendix A.7). The following works along any axis, translate/scale the projected interval to `[0,W]`, and choose a reflection with median `t≤W/2`. No sign relation between cap endpoint heights is needed. On each leg use `dB+L` instead of `dB−|dg|+L` above. For `a≥5h/2`, the result is
```
dB+L ≥ ds+(u−1)dx−(2h/a)|dy| ≥ [1−3h²/a²]dx .
```
Indeed `u≥1−h²/(2a²)` and `sqrt(1−4h²/a²)≥1−(5/2)h²/a²` on that interval. There is no horizontal loss on the near part. The total negative vertical variation in `dB` along either graph is at most h: on an upper concave graph the height first rises then falls, and the negative portions of `sign(y−y_b)dy` run toward `y_b` on opposite sides, with total length at most the full height span; on a convex lower graph use the reflected argument. Since `|v_b|≤1`, charging this to the count at `a=5h/2` loses at most `j_0 h`. The far horizontal integral is at least `R−(5/2+6/5)h` with `R=W−t`. Thus `J≥0` if `h≤10R/47`, in particular if `h≤5W/47`. At equality retain the positive endpoint correction, or use continuity of the homogeneous score and approximation from inside the strip. For a nonzero leg starting after the cutoff, the far integrand is itself nonnegative.

In the direction of a diameter `L`, a strict MAX counterexample therefore has transverse width `>5L/47`. Minkowski's inequality applied to the nonnegative vectors `(|dx_i|,|dy_i|)` of the edges gives `S≥2 sqrt(L²+h²)`, since their two coordinate sums are `2L,2h` by convexity. In particular `S/L>2 sqrt(1+25/2209)>179/89`. Thus `89S−179d(i,j)>0` for every site pair. In half-Crofton masses the row is `178−179·1_{cut separates i,j}`; multiply by any nonnegative cut or the perimeter to obtain an integer quadratic row. A second candidate row from `ε>1/3436` is already redundant for 29 labels: the largest value of `k(29−k)` is 210, so the smallest half-cut coefficient of `3436·29² S−8·3436 D−4·29² d(i,j)` is `6872−3364>0`. Do not use that redundant row as an advance.



## B.5 Improved cutoff: joint imbalance and truncated directional averaging

This section supersedes the numerical cutoff and strip constants in B.4. It does not supersede the underlying balanced comparison.

### B.5.1 Retain the vertical gradient difference

Use the far-chain telescope in the previous median proof. On each monotone leg toward the far extreme write $p=j/m$, $q=(m-1)/m$, $B=d(\cdot,b)$, $C_0=d(\cdot,c)$, and $g=B-C_0$. With weight $mj$, the density before the comparison is
$$
 p\,ds+dB+\frac{1-p}{p}(ds-dC_0)-q(1-p)|dg|.
$$
The last term is omitted for the signed score. Since $ds-dC_0\ge0$ and $p+(1-p)/p\ge1$, the two nonnegative terms with these coefficients together dominate $\min(ds,ds-dC_0)$. The replacement leaves $ds+dB-\max(dC_0,0)$, with the balanced correction still to subtract. This keeps the difference of vertical gradients rather than charging their absolute values separately.

For horizontal distance $a=x-t>0$ past the median and span $h$, put $u=a/\sqrt{a^2+h^2}$. The horizontal gradients are in $[u,1]$; the two vertical gradients lie in a common interval containing zero of length at most $h/a$. Indeed their raw slopes have this property and normalization $s\mapsto s/\sqrt{1+s^2}$ is increasing and 1-Lipschitz. If $dC_0\ge0$, use the difference of the two gradients. If $dC_0<0$, use the individual signed bound for $dB$, and for the balanced version use $|v_b|+|v_b-v_c|\le2h/a$ and $|u_b-u_c|\le1-u$. The far densities are thus at least
$$
 \begin{aligned}
 ds+(u-1)dx-(h/a)|dy| &\quad\text{(signed)},\\
 ds+2(u-1)dx-(2h/a)|dy| &\quad\text{(balanced)}.
 \end{aligned}
$$
The balanced bound also uses $q(1-p)\le1$. When $a$ is past the stated cutoffs, Cauchy–Schwarz gives the respective factors
$$
 g_1(s)=\sqrt{1-s^{-2}}+\frac{s}{\sqrt{1+s^2}}-1,\qquad
 g_2(s)=\sqrt{1-4s^{-2}}+\frac{2s}{\sqrt{1+s^2}}-2,\qquad s=a/h.
$$
Both factors are increasing.

For the signed proof start the far part at $s=21/20$. The near part has no negative horizontal contribution. Its negative vertical variation in $dB$ is at most $h$, by the two crossings of each height on a concave or convex chain. The far part dominates this loss since $\int_{21/20}^{521/200}g_1(s)\,ds>1$. Thus each leg works if its available horizontal length $R\ge(521/200)h$. Because $R\ge W/2$, the claimed $100/521$ strip follows.

For the balanced proof start at $s=21/10$. The earlier paired-height estimate bounds the near vertical loss by $j_0(2+h/R)h$ after factoring out $m$, with $j_0$ the count at the dividing abscissa. The near horizontal primitive is nonnegative against the nondecreasing count: the integrand $2a/\sqrt{a^2+h^2}-1$ changes sign once and has positive integral over this near interval. Since $\int_{21/10}^{21/4}g_2(s)\,ds>2+4/21$, the end contribution suffices whenever $h/R\le4/21$, including $h\le2/21$ after diameter normalization. The strict quadrature margins permit the same fixed-split limit for ties and degenerations. A leg starting beyond the cutoff has nonnegative far density and zero charged near count.

In a diameter direction of length $L$, a strict MAX counterexample must have $h>(100/521)L$. Edge-displacement Minkowski then gives $S\ge2\sqrt{L^2+h^2}>(4073/2000)L$, since the sums of absolute horizontal and vertical displacements equal $2L$ and $2h$. Thus in half-Crofton units the improved pair form is $4000T-4073d(i,j)>0$, where $T=S/2$.

### B.5.2 Truncate the directional maximal-function bound

Let $f$ be the nonnegative periodic Crofton deficit with angular integral $\varepsilon$. In the sector of radius $\theta_0=43/50$ radians about an original diameter, Melas's bound provides an axis whose centered arc averages are bounded by $\beta\varepsilon$, where $\beta=1823/2000$. The measure of the bad set is less than $2\theta_0$, since the maximal constant is less than $15676/10000$ and this is less than $2\theta_0\beta$. The diameter retains horizontal projection at least $c=65243/100000$.

For every centered arc of radius $u$, its deficit mass is at most $\varepsilon\min(1,2\beta u)$. Layer cake with the decreasing affine kernel $K_\lambda(u)=\lambda^2/(\lambda^2\cos^2u+\sin^2u)^{3/2}$ gives
$$
 \varepsilon_\lambda\le
 2\beta\varepsilon\int_0^{1/(2\beta)}K_\lambda(u)\,du.
$$
This improves the former estimate by using the same total deficit budget on all centered arcs. Under the change of variable $v=\arctan(\tan(u)/\lambda)$, then $t=\sin v$, the integral is $\int_0^{t_*}\sqrt{1+\lambda^2t^2/(1-t^2)}\,dt$, where $t_*=\tan(1/(2\beta))/\sqrt{\tan^2(1/(2\beta))+\lambda^2}$. The cutoff tangent is below $153/250$. The diameter of the deformed polygon is at least $L_\lambda=\sqrt{c^2+(1-c^2)\lambda^2}$.

For $\lambda\in[1/400,1/2]$ the exact audit bounds the cutoff at the left endpoint and the integrand at the right endpoint on a $1/2000$ grid, with monotone right sums inside each cell. The independent audit instead uses $\sqrt{1+x}\le1+x/2$, the analytic logarithmic primitive, and rational logarithm bounds on finer cells. For $\lambda\ge1/2$, use $1/(\lambda L_\lambda)$. For $\lambda\le1/400$, the full elliptic quadrant integral is at most $1+(11/7)(31/2)\lambda^2+\lambda/30$: split off the last angular length $1/30$, bounding the difference from $\cos v$ by $\lambda$ there, and elsewhere use $\cos v>1/31$. Consequently on the **same** axis and at all scales,
$$
   \varepsilon_\lambda/L_\lambda\le(559/200)\varepsilon .
$$
### B.5.3 Carry the same imbalance into both distance budgets

Use the deficit variables from the median proof: $e=S-2$, $h$ the transverse span, $z^2=\int_0^1(P_x-1/2)^2$, and left-half mass $1/2+\alpha$. For $0\le s\le1/2$ let $l(s)$, $r(s)$ be the interior masses on the two half-intervals. Then
$$
 z^2=\int_0^{1/2}[(l-\alpha)^2+(r+\alpha)^2]\,ds,\qquad
 q=|\alpha|/z\le\sqrt2
$$
when $z>0$; use $q=0$ when $z=0$. On $[s,1/2]$ one of the two squared terms is at least $\alpha^2$. The same-side truncated sum is therefore bounded by the triangle inequality in $L^2([0,h/2];\mathbb R^2)$:
$$
 \int_0^{h/2}(l^2+r^2)\,ds
 \le z^2\left(\sqrt{1-\tfrac{1-h}{2}q^2}+\sqrt h\,q\right)^2
 =z^2\sigma(q,h).
$$
The same-side chain strain is at most $e(1/8+qz/2+q^2z^2/2)$.

The retained tail budget also improves the short-gap bound on an opposite-half pair. For $s=1/2-u$, monotonicity of $l+r$ gives
$$
 \tfrac{s}{2}(l(s)+r(s))^2+(\tfrac12-s)\alpha^2\le z^2.
$$
Thus the probability that an opposite-half pair has gap below $u$ is at most $z^2(1-uq^2)/(1/2-u)$. Layer cake now charges $z^2(I-q^2J_1)$, where $I$ is the previous near-gap integral and
$$
 J_1=\int_0^{b}\frac{u\,[1-u/\sqrt{u^2+h^2}]}{1/2-u}\,du.
$$
The pointwise angular integrand in $I-q^2J_1$ increases with $h$, since $uq^2<1$ in this interval. Therefore its upper bound uses both integrals at the same upper $h_0$, bounding $I(h_0)$ above and $J_1(h_0)$ below. The far-gap variance bound still uses $(1+2|\alpha|)\mathbb E y^2+(\mathbb E|y|)^2$.

Combine these bounds with the focal-ellipse and first-moment inequalities of the median proof, and complete the square in $z$. The exact local proposition is
$$
 \varepsilon\ge e/8-Ke^2,\qquad 0\le e\le e_0=257/20000 .
$$
Here $b=49/100$, $h_0$ encloses $\sqrt{e_0+e_0^2/2}$, and for each rational interval $q\in[\ell,r]$ set
$$
\begin{aligned}
 A_r &= r/2+(1/\sqrt3+r e_0+\sqrt{e_0})/b,\\
 B &=5/(8b),\\
 C_{\ell,r}&=2-\sup_{q\in[\ell,r]}\sigma(q,h_0)-I(h_0)
 +\ell^2J_1(h_0)-\big[r^2/2+(2r/\sqrt3+2)/b\big]e_0 .
\end{aligned}
$$
The exact check proves every $C_{\ell,r}>0$ and bounds $K=\max_{\ell,r}(B+A_r^2/(4C_{\ell,r}))$. It computes $\sup \sigma$ by the unique stationary point and interval endpoints; the independent proof bounds the two summands separately on a finer $q$ grid. All scalar constants are rational enclosures.

### B.5.4 Crossing and the discrete high-chord threshold

In the affine path the diameter-normalized surplus tends to zero. At a crossing of $e_0$, the last proposition gives at least $e_0/8-Ke_0^2>(559/200)/2707$ normalized deficit. This is incompatible with the truncated directional bound when $\varepsilon\le1/2707$. Thus the original $e<e_0$; applying the local proposition there gives $e\le(1/2707)/(1/8-Ke_0)$. The exact check gives $e+e^2/2<(2/21)^2$, so the balanced strip applies.

For $m\ge2$, write $a_m=(2m-1)/((2m+1)(4m-1))$. The exact high-chord condition gives $\varepsilon<a_m S/4$. The arclength-circle bound gives $\varepsilon\ge(S-2)^2/(4S)$, so
$$
 \varepsilon<\frac{a_m}{2(1-\sqrt{a_m})}.
$$
The derivative numerator of $a_m$ is $-16m(m-1)$, and the last right-hand side increases with $a_m$. At $m=347$ it is strictly less than $1/2707$ by rational square-root enclosure. This proves the new tail.

### B.5.5 Exact checks and finite scope

The exact arithmetic check in the reproducibility package verifies the monotone strip integrals, truncated factor, joint-imbalance bins and exact high-chord step. The second audit uses the logarithmic kernel envelope and independent quadrature/enclosures of the imbalance coefficients. The strict crossing comparison uses both accepted proof variants. A high-chord 29-label rational rectangle with corner multiplicities $(14,1,13,1)$ and height $1/100$ satisfies every old pair inequality but fails the new necessary condition. Its best marked score is strictly positive by direct radical enclosure, as required.



For the finite transfer, each reflection-parity Gram block of an average with the anchor reflection has rank at most two: a zero-sum contrast of a fixed parity is either unchanged or negated by the reflection, so the bilinear form within that parity is just the original planar Gram form. Every principal cubic minor of either block must vanish. The resulting restriction is algebraic, not a linear moment inequality and not an assertion that the full reflected Gram matrix has rank two.


## B.6 Ordinary tail from the angular and suffix-radial comparison

This section is separate from the balanced-split cutoff of B.5. It proves the ordinary perimeter separation and Theorem 2′.

### B.6.1 Far part and orientation

Use the signed collapse and count telescope in the median proof. The pointwise density on a far leg, with weight $mj$, is
$$
        p\,ds+dB+\frac{1-p}{p}(ds-dC_0),\qquad p=j/m,
$$
where $B=d(\cdot,b)$, $C_0=d(\cdot,c)$; a zero-count interval contributes zero. This is the **signed** density, not the balanced density with its extra correction. The signed implication $J\ge0\Rightarrow\max_k F_k\ge0$ is the fixed-mark signed comparison already proved in the finite appendices.

Orient a diameter horizontally, normalize its length to one, and reflect so the median projection $t\le1/2$. Choose the $m$ rightmost labels. Convexity gives two monotone legs oriented towards the right diameter endpoint, with the cap endpoint $b$ on the opposite graph from that leg. Write $R=1-t$, and let $h=h_++h_-$ be the sum of the separate positive heights above and below the diameter (the transverse span). If $h=0$, the previous signed strip lemma applies. Set $\eta=\max(h_+,h_-)/h\in[1/2,1]$.

Here is a stronger angular budget than the componentwise far bound. The horizontal direction is positive; at horizontal distance $a=x-t>0$, the raw slopes of the gradients of $B$ and $C_0$ lie in $[-h/a,h/a]$ and differ by at most $h/a$. Indeed, if the slopes have the same sign their difference is at most the larger magnitude; otherwise the sum of the height differences of the endpoints is at most $h$. For any two raw slopes with difference $\Delta$, the largest angle between their unit gradients is $2\arctan(\Delta/2)$: differentiate the difference of the two arctangents, whose extremum occurs at opposite slopes. Thus their Euclidean unit-gradient difference has norm at most
$$
        \frac{h/a}{\sqrt{1+h^2/(4a^2)}}=\frac1{\sqrt{s^2+1/4}},
        \qquad s=a/h.
$$
The two nonnegative far-budget terms again dominate $\min(ds,ds-dC_0)$. For $dC_0\ge0$, apply the gradient-difference estimate to $ds+dB-dC_0$. If $dC_0<0$, use $ds+dB$ and the nonnegative horizontal component of the $B$-gradient, so $dB\ge-[(h/a)/\sqrt{1+(h/a)^2}]\,ds$. This is at least as strong as the gradient-difference bound. In either case the resulting signed density is at least $g(s)\,dx$ whenever $g(s)\ge0$, with
$$
                      g(s)=1-\frac1{\sqrt{s^2+1/4}}.
$$
Fix $q=87/100>\sqrt3/2$, so $g$ is positive and increasing on the far part. The count $j$ is nondecreasing on each leg. If $j_0$ is the count at $x=t+qh$, and $r=R/h>q$, the far term is at least $m j_0h\int_q^r g(s)\,ds$. A leg beginning beyond the cutoff has zero near contribution and nonnegative far contribution.

For comparison, the componentwise bound in Appendix B.5 $\sqrt{1-s^{-2}}+s/\sqrt{1+s^2}-1$, used with a far endpoint $r=521/200$ in the preceding strip proof or with $q=521/500$ and the suffix argument, gives a useful separate nonoptimized check: the latter version yields the ordinary cutoff $48$. The result below uses the angular estimate.

### B.6.2 Near part: a bound on each radial suffix, with its sign retained

Drop the nonnegative $ds$ and $ds-dC_0$ terms. Since $j$ is a nonnegative integer count, its weighted radial integral is a sum of suffix differences $B(x_c)-B(x')$ with $x_c=t+qh$. One may extend the count by zero to $t$. Reflect a lower leg vertically, so on either leg its graph is concave, $y\ge0$, and $b$ has height $-h b_0$. Let $x'=t+h x$ with $0\le x\le q$; put $w=y(x')/h$, $c=(t-x_b)/h$, and
$$
     \gamma=\frac{r-q}{r-x},\qquad
     0\le w\le\eta_\ell:=h_\ell/h,\quad
     0\le b_0\le1-\eta_\ell,\quad c\ge0 .
$$
Concavity along the chord from $(x',y(x'))$ to the terminal diameter endpoint gives $y(x_c)\ge\gamma y(x')$. Thus the loss in this individual suffix divided by $h$ is **at most**
$$
 U(c,w,b_0)=
 \sqrt{(x+c)^2+(w+b_0)^2}-
 \sqrt{(q+c)^2+(\gamma w+b_0)^2}.
$$
This difference is nonincreasing in $c$, nondecreasing in $b_0$, and nondecreasing in $w$. To check, the first term has the smaller horizontal and the larger vertical argument, so its horizontal normalized component is no larger and its vertical normalized component is no smaller. The latter component in the second term acquires a further factor $\gamma\le1$ on differentiation in $w$. The comparisons at a zero argument follow by continuity. Hence the upper bound at $c=0,w=\eta_\ell,b_0=1-\eta_\ell$ is at most
$$
             \sqrt{1+x^2}-
             \sqrt{q^2+\left(1-\eta\frac{q-x}{r-x}\right)^2}.
             \tag{1}
$$
Here $\eta\ge\eta_\ell$ and the subtracted nonnegative vertical argument is decreasing in $\eta$. Taking the positive part provides a common loss bound for every suffix on both legs. In particular one does not incur one full height of loss at every level of the near-leg calculation.

A sufficient condition, uniform over counts, is therefore
$$
  \int_q^r g(s)\,ds
  \ \ge\ \max_{0\le x\le q}
      \left[
        \sqrt{1+x^2}
        -\sqrt{q^2+\left(1-\eta\frac{q-x}{r-x}\right)^2}
      \right]_+ .                         \tag{2}
$$
The left side increases in $r$, and the right side decreases in $r$ and increases in $\eta$. The argument treats generic positions first. Strict inequalities in the finite checks and the continuity of $F_k$ extend the implication needed below to repeated labels and convex-order degenerations; for any strict counterexample, generic approximation stays a strict counterexample with diameter and span converging.

### B.6.3 Two exact checks of the perimeter gate

Split $[1/2,1]$ into 1,000 intervals of length $1/2000$; for each interval $[\eta_-,\eta_+]$ the certificate gives an $r>q$ at which (2) holds at $\eta_+$. Exact rational proposals have denominator 200,000. In the first checker the antiderivative
$$
 s-\operatorname{arsinh}(2s)
$$
gives an enclosed lower bound $I$ for the integral. Write the inverse hyperbolic sine as $\log(2s+\sqrt{4s^2+1})$; range reduction by powers of two and the positive atanh series on $[1,2]$ give two-sided rational bounds. To verify (2), set $y=q-x$, $E=(r-q+y)^2$, $A=1+(q-y)^2$, $B_E=q^2E+[r-q+(1-\eta_+)y]^2$, and $G=(A-I^2)E-B_E$. Branching in $y$ certifies either $G\le0$ or $4I^2 B_E E-G^2\ge0$ on each interval by Bernstein coefficients. Squaring is used only where $G>0$. The second checker independently bounds the integral by monotone left sums and verifies the radical inequality directly, subdividing $x$ with exact square-root enclosures. Both checks cover their entire domains, with 7,862 and 350,176 visited subdivisions, respectively.

In a strict counterexample with $\eta$ in a certified bin we must have $R/h<r$, or both legs would have nonnegative signed contribution. Since $R\ge1/2$, $h>1/(2r)$. By the triangle inequality through the extreme of each half-chain,
$$
  S\ge\sqrt{1+4h_+^2}+\sqrt{1+4h_-^2}
   >\sqrt{1+(\eta_-/r)^2}+\sqrt{1+((1-\eta_-)/r)^2}.
$$
For fixed $r$, that symmetric convex function increases on $[1/2,1]$. The last exact lower bound is at least $1085865185031/500000000000$, strictly larger than $10857/5000$, in every bin. The perimeter claim follows on restoring $D$.

### B.6.4 From the perimeter gap to MAX(40)

Normalize $D=1$ and sample independent uniform labels $X,X'$. Parametrize the boundary by its intrinsic circle of circumference $S$. For the shorter arclength distance $\rho$, the probability that a uniformly shifted arc of length 1 separates the two sampled positions is $2\min(1,\rho)/S$. If $p(u)$ is the label mass of that arc, Fubini and Cauchy–Schwarz give
$$
 \mathbb E |X-X'|\le\mathbb E\min(1,\rho)
   =\int_0^S p(u)(1-p(u))\,du\le 1-\frac1S,
$$
using $\int_0^S p(u)\,du=1$. Therefore $\varepsilon=S/4-\mathbb E|X-X'|\ge(S-2)^2/(4S)$. On $H_m$, the exact averaging comparison is $\varepsilon<a_mS/4$, where $a_m=(2m-1)/((2m+1)(4m-1))$. If all marks fail, both inequalities require $(1-2/S)^2<a_m$. But the perimeter restriction requires $(1-2/S)^2>(857/10857)^2$. The rational comparisons $a_{40}<(857/10857)^2<a_{39}$ and the strict monotonic decrease of $a_m$ for $m\ge2$ prove the stated ordinary tail.



## B.7 Finite Ptolemy kernel cover for every size from $m=14$

### B.7.1 From a polygon to two intrinsic diameter chains

Write $\sigma=S/D_{\rm diam}$, and normalize $D_{\rm diam}=1$. Section B.6.3 forces $\sigma>10857/5000$ in a strict counterexample. Membership in $H_m$ and Section B.6.4 give
$$
 (1-2/\sigma)^2<a_m\le a_{14}=27/1595<9/529=(1-2/(23/10))^2 .
$$
Thus $\sigma<23/10$ for every $m\ge14$. Put $c_m=2m^2/((2m+1)(4m-1))=(1-a_m)/4$; $H_m$ requires $\mathbb E|X-X'|/\sigma>c_m\ge392/1595$.

Fix a diametral pair $A,B$; the resulting two boundary chains have lengths $a\le b$, $a+b=\sigma$, and $1\le a,b$. Parametrize both from $A$ to $B$ by their fractional arclength $t\in[0,1]$. Write $p=a/\sigma\in[1/\sigma,1/2]$. The diameter of the polygonal boundary, including all points of the sides, is still at most $1$: any two points in the convex hull are convex combinations of labels, and the triangle inequality bounds their distance by the label diameter.

For two sites on the same chain, the distance divided by $\sigma$ is at most
$$
 \min\{1/\sigma,\ p|t-u|\}\quad\text{or}\quad
 \min\{1/\sigma,\ (1-p)|t-u|\},
$$
depending on the chain. For opposite chains it is at most the minimum of
$$
 1/\sigma,\quad pt+(1-p)u,\quad p(1-t)+(1-p)(1-u),\quad
 \sigma p(1-p)(t+u-2tu).
$$
The two linear terms take the path through $A$ or $B$. For the last term, Ptolemy gives $|AB||XY|\le |AX||BY|+|AY||BX|$. Bound the four distances by the respective chain lengths $at,b(1-u),bu,a(1-t)$ and divide by $\sigma$. This also holds at the shared endpoints.

### B.7.2 Outward box bounds and the rounding budget

Partition $(\sigma,p)$ into closed rectangles with rational endpoints. On a rectangle $[\sigma_-,\sigma_+]\times[p_-,p_+]$, replace the cap by $1/\sigma_-$, the same-chain weights by $p_+$ and $1-p_-$, the two linear terms by their respective endpoint maxima in $p$, and the Ptolemy scalar by $\sigma_+p_+(1-p_+)$, since $p_+\le1/2$. Take the minimum of the resulting upper bounds. On each chain use sites $j/N$, $0\le j\le N$, with the two endpoints shared. The resulting $2N$-by-$2N$ symmetric matrix $K$ has zero diagonal. Every stored entry is rounded upwards to a multiple of $2^{-30}$. In the Ptolemy term its scalar is first rounded upwards to that grid, then the final entry is rounded upwards. No rounded result is treated as a lower bound on a distance.

Round each label along its own chain to a nearest grid site, with ties arbitrary, and let $w$ be the resulting probability vector. The actual distance between the two rounded boundary positions, divided by $\sigma$, is bounded above by the corresponding entry of $K$. The two rounding displacements, divided by $\sigma$, total at most $(1-p_-)/N$. Thus, for any probability distribution on the original labels,
$$
 \mathbb E|X-X'|/\sigma\ \le\ w^{\mathsf T}Kw +(1-p_-)/N.
$$
This step does not require injectivity of rounding or uniformity; uniformity is used only in the preceding $H_m$ identity. A diameter endpoint can be assigned to either chain, and the shared endpoint has a single mass in $w$.

### B.7.3 A certificate controlling every grid distribution

Anchor at $A$ and form $G_{ij}=K_{Ai}+K_{Aj}-K_{ij}$ with $i,j\ne A$. For a signed vector $z$ of total mass zero,
$$
 z^{\mathsf T}Kz=-\widehat z^{\mathsf T}G\,\widehat z ,
$$
where the hat removes $A$. For each parameter rectangle, the arithmetic check supplies an integer matrix $L$ and a dyadic $\alpha>0$. Put $Q=2^{54}$ and
$$
 R=Q(G+\alpha I)-LL^{\mathsf T},\qquad
 e=\max_i\sum_j|R_{ij}|.
$$
All entries of $R$ are integers. The symmetric absolute row-sum bound gives $G\succeq-(\alpha+e/Q)I$. The recorded $L$ may be regenerated by rounding a floating-point Cholesky proposal with scale $2^{27}$; **only the reconstructed integer residual is used as evidence**.

For the exact probability vector $q$ listed for this rectangle, set $z=w-q$. Since $w,q$ are nonnegative probability vectors, $\|\widehat z\|_2^2\le\|z\|_2^2\le2$. Expanding about $q$ consequently proves
$$
 \mathbb E|X-X'|/\sigma
 \ \le\
 2\max_i(Kq)_i-q^{\mathsf T}Kq
 +2(\alpha+e/Q)+(1-p_-)/N.                       \tag{B.7}
$$
Every product involving $q$ is rational. The reference probability vectors are not assumed to be supported on an actual polygon; they are test vectors for the matrix inequality.

### B.7.4 Coverage and replay

Reproducibility entry B7 uses $N=400$, a 202-rectangle cover, and $q$ with denominator $2^{20}$. The coverage check sorts all $\sigma$ endpoints. In each elementary $\sigma$ slab, it checks that the union of the active $p$ intervals contains the interval from $\lfloor 10000/\sigma_{\rm right}\rfloor/10000$ to $1/2$. This left endpoint is no greater than $1/\sigma$ anywhere in the slab. The intervals are closed, so atoms on any grid or parameter boundary require no separate case.

The exact replay recomputes (B.7) on every rectangle and bounds it strictly below $392/1595$. The smallest verified rational margin is
$$
 \frac{112249104968778979269359}{735563919939168370688000000}
 \;>\;\frac{15}{100000}.
$$
For the fast integer-product reconstruction, split each integer entry of $L$ into two base-$2^{13}$ limbs. A check verifies that the dimension times the square of the largest limb magnitude is below $2^{53}$, so every product and every partial sum in each limb product is an exactly represented binary64 integer. Recombine the integer limbs and check absolute row sums. A separate replay evaluates all matrix products directly in signed integer arithmetic, after checking via row norm bounds that no intermediate dot product can overflow. Neither replay accepts a numerical eigenvalue or an unvalidated Cholesky factor as a certificate.

This contradicts the high-chord threshold $c_m$ for every $m\ge14$ that could have all marks negative according to Appendix B.6. Degenerate, repeated-label, and projection-tie cases follow by the same strict-continuity argument as in Appendix B.6. This does not assert the existence of a nonnegative balanced split below the certified threshold of Theorem 2.

## B.8 A balanced split from separate chain heights and a nonuniform cover

This appendix proves the strengthened balanced tail. The balanced argument uses the actual score in Remark 10.5, not the sufficient angle-only form.

### B.8.1. The angular far bound and count retention

Normalize the diameter horizontally, reflect so the median abscissa $t\le1/2$, take $m$ rightmost labels as the far block, and orient each of its two convex monotone legs toward the right diameter endpoint. Put $R=1-t$, $h$ the full perpendicular span, $a=x-t$, and $s=a/h$. Along a leg, write $p=j/m$ for its known nondecreasing count, $A=(1-p)/p$ and $Q=\frac{m-1}{m}(1-p)\le1-p$. Work only at $j>0$, since the density is weighted by $mj$. By the existing exact telescope the balanced density is bounded below by
$$
 \left[p+A+r-Ac-Q|r-c|\right]ds,
 \qquad r=\nabla B\cdot w,\qquad c=\nabla C\cdot w,
$$
where $w$ is the unit forward tangent, $B,C$ the two distance-to-cap-endpoint functions; $dx\ge0$. Define
$$
 \delta=(s^2+1/4)^{-1/2},\quad u=s/\sqrt{1+s^2},\quad v=1/\sqrt{1+s^2}.
$$
As in the signed suffix lemma, $\|\nabla B-\nabla C\|\le\delta$: the raw slopes differ by at most $1/s$ and the largest angular difference for two slopes separated by that gap is $2\arctan(1/(2s))$. Each individual forward horizontal gradient is at least $u$, with vertical magnitude at most $v$.

#### Far part $s\ge27/20$

We claim the displayed density is bounded below by
$$
 g(s)\,dx,\qquad
 g(s)=\min\{1-\delta^2,\tfrac32(1-\delta)\}.
$$
**Small count $0<p\le1/2$.** If $r-c\ge0$, write the density as $p+A+(1-A)c+(1-Q)(r-c)$; since $A\ge1$ and $c\le1$, this is at least $p+1$. If $r-c<0$, the full vector $(1+Q)\nabla B-(A+Q)\nabla C$ has squared norm $(A-1)^2+(1+Q)(A+Q)\|\nabla B-\nabla C\|^2$. Thus the score per $ds$ is at least
$$
 p+A-\sqrt{(A-1)^2+(2-p)(A+1-p)\delta^2}.
$$
We prove this is at least $g(s)$. The left before the square-root comparison, $p+A-g(s)$, is nonnegative. For $d=\delta\le1/2$ and $x=d^2$, put $g=1-x$; the squared difference reduces to $p^2+2-4p+(4p-p^2-3)x+x^2$. This decreases in $p\le1/2$, and at $p=1/2$ equals $(x-1)(x-1/4)\ge0$. For $d\ge1/2$, put $g=\frac32(1-d)$; the same squared difference multiplied by $p$ factors as
$$
 (1-d)(2p-1)\,[\,2dp^2-3dp-8d+2p^2-9p+4\,]/4.
$$
The bracket is nonpositive: with $d=1/2+x$ it is $(3+2x)p^2-(21/2+3x)p-8x$. Thus the factored product is nonnegative. Since $g(s)>0$, the $ds$ lower bound also gives its $dx$ version.

**Larger count $1/2\le p\le1$.** Rewrite the negative $r-c$ branch around $\nabla B$, obtaining $p+A+(1-A)r+(A+Q)(r-c)$. Bounding the last term by $-(A+Q)\delta$ retains the smaller coefficient $A+Q$, not $1+Q$. For the nonnegative branch the corresponding bound follows by rewriting around $\nabla C$ and dropping the positive term. In both branches the density is at least $T\,ds+(1-A)u\,dx-W|dy|$, with $T=p+A-(A+1-p)\delta$, $W=(1-A)v$. Since $A\ge1-p$ and $\delta\ge v$,
$$
 T-W\ge1-2\delta+p(2\delta-v)\ge1-\delta-v/2>0.
$$
The strict last bound follows from $s\ge27/20$, $\delta<7/10$, and $v\le3/5$. Using $|dy|\le ds$ gives the lower horizontal density
$$
 p(1+\delta)+A(1-\delta-u+v)+(u-v)-\delta.
$$
It increases in $p\in[1/2,1]$: if the coefficient of $A$ is nonpositive this is immediate; otherwise its derivative is at least $-3+5\delta+4u-4v\ge-3+v+4u>0$, because $u\ge4/5$. At $p=1/2$ the bound is $\tfrac32(1-\delta)$, which implies the claim.

#### Near part and quadrature

Use the paired-height bound of Section B.5.1, valid whenever the two cap endpoints are on the designated opposite/own legs in the diameter-median split. After factoring out $m$, the near-part vertical loss is at most $j_0 h(2+h/R)$ for $j_0$ the count at $s=27/20$. Its horizontal primitive is nonnegative on every suffix, since $2u-1$ changes sign only from negative to positive and $2(\sqrt{1+(27/20)^2}-1)-27/20>0$. This proof is unchanged; the original short-paired-crossing bound uses $h/R$ symbolically, not the old strip cutoff. Extend counts by zero on portions before the first far label.

The two branches defining $g$ are positive, increasing, and concave for $s\ge27/20$; concavity of their minimum follows from intersecting hypographs. The exact integer-radical checker proves
$$
 \int_{27/20}^{409/100}g(s)\,ds>2+100/409
$$
in two ways: a monotone left Riemann sum with 128 intervals, and the concave trapezoid lower bound with eight intervals. In particular any leg extending from the dividing abscissa to $R/h\ge409/100$ has a weighted gain of at least $mj_0h\int g$, more than its charged near loss. If it starts later, the near count is zero and the remaining far integrand is positive. Ties and degenerations follow by the same fixed-split continuity argument as in the prior strip theorem; $h=0$ is the flat case covered directly. Because $R\ge1/2$, the claimed absolute span follows.

### B.8.2. Separate chain heights on the near legs

Normalize the diameter to one, align it horizontally, reflect so the median projection is $t\le1/2$, and let $R=1-t$. The two diameter chains have lengths $1+e_+,1+e_-$, where $e=e_++e_-=S-2$. Write $U_\sigma$ for the largest absolute height on each chain. A chain passes from one diameter endpoint through its highest point to the other; the corresponding ellipse gives
$$
 U_\sigma\le \frac12\sqrt{2e_\sigma+e_\sigma^2}.
$$
Let $\eta=\max(e_+,e_-)/e$ for $e>0$ and $e_*=257/10000$. For a closed $\eta$ interval $[l,u]$, put
$$
 V=\frac12\sqrt{2u e_*+(u e_*)^2},\qquad
 H=\frac12\left(\sqrt{2l e_*+(l e_*)^2}+\sqrt{2(1-l)e_*+((1-l)e_*)^2}\right).
$$
Then $U_\sigma\le V$ separately and $U_++U_-\le H$. In the latter claim the sum is decreasing in $\eta$ by concavity of $x\mapsto\sqrt{2x+x^2}$ and increasing in $e$. Outward rounding each radical preserves both bounds. Use the same **fixed** upper envelope $H$ for the near/far cutoff $a=(27/20)H$ and all horizontal-gradient estimates; one never divides by an upper bound as if it were the actual span.

Keep the exact balanced telescope with its charged variation term. For the near part the horizontal primitive is nonnegative on all suffixes, as in Section B.8.1. Revisit its vertical estimate for a leg on the upper chain. The cap endpoint on the opposite chain gives a nonnegative vertical component; the cap endpoint $c$ on the leg's own chain satisfies $0\le y_c\le U_+$. At levels $y\ge y_c$ the paired-crossing loss is at most 2 per level. At levels $y< y_c$ there is only a descending crossing since the own cap endpoint preceded the leg, and the chord from $c$ to the right endpoint gives $|v_c|\le y_c/(1-x_c)\le U_+/R$. The positive-part loss is at most $2+U_+/R$, over a vertical set of measure at most $U_+$, not $H$. Reflect for the lower leg. Multiplying by its dividing count $j_0$ and by $m$ gives the common bound $mj_0 V(2+2V)$, as $R\ge1/2$.

For the far part, with $s=(x-t)/H$ Section B.8.1 yields $mj\,g(s)\,dx$ with the nonnegative increasing concave function
$$
 g(s)=\min\left(1-\frac1{s^2+1/4},\ \frac32\left(1-\frac1{\sqrt{s^2+1/4}}\right)\right).
$$
Here $j\ge j_0$, so the far gain is at least $mj_0 H\int_{27/20}^{1/(2H)} g(s)\,ds$. If no far vertex has been traversed at the dividing abscissa, $j_0=0$ and the remaining far density is already nonnegative. These estimates prove the claim once
$$
 H\int_{27/20}^{1/(2H)}g(s)\,ds>V(2+2V)
$$
is checked on a cover of $[1/2,1]$. The primary exact check uses 300 closed intervals and concave trapezoids; a separate implementation bounds the integral from below by left sums. Each comparison uses only numerator/denominator integer arithmetic and outward square-root enclosures. The endpoint $\eta=1$ includes a flat second chain, and the planar segment $e=0$ is immediate. Strict margins permit convex-order approximation on the closed cutoff; for a fixed split pass the continuous charged variation lower bound, not the possibly discontinuous nearer-endpoint assignment.

### B.8.3. A finite perimeter exclusion

Put $a_m=(2m-1)/((2m+1)(4m-1))$ and $c_m=(1-a_m)/4$. For two independent uniform labels let $\mu=\mathbb E|X-X'|$. Membership in $H_m$ gives $\mu/S>c_m$, while the arclength-circle comparison gives $(1-2/S)^2<a_m$. The thresholds $a_m$ decrease, since the numerator in $a_m-a_{m+1}$ is $8(2m^2-1)$. At $m=75$ we have $a_{75}=\frac{149}{45149}$ and $c_{75}=\frac{11250}{45149}$. The rational guard $(7/107)^2>a_{75}$ excludes $S\ge107/50$.

It remains to exclude $20257/10000\le S\le107/50$. On this band use the kernel of Section B.7, with a nonuniform arclength grid. In a closed parameter rectangle for $(S,p)$, let $r_i$ bound half of the larger adjacent arclength gap at site $i$, scaled by the largest fractional length of that chain on the rectangle. Shared endpoints use the larger chain share. Round radii and all kernel entries up to multiples of $2^{-30}$. The actual site rounding charges at most $r_i$ for every label assigned to site $i$. For the resulting probability vector $w$, the triangle inequality gives
$$
 \mu/S\le w^\mathsf{T}Kw+2r^\mathsf{T}w .
$$
If $q$ is an exact reference probability vector and the anchored Gram matrix is bounded below by $-\delta I$, expansion at $q$ gives
$$
 \mu/S\le 2\max_i((Kq)_i+r_i)-q^\mathsf{T}Kq+2\delta .
$$
The last term uses $\|w-q\|_2^2\le2$. The certified residual, not the numerical factorization proposing it, supplies $\delta$.

The exact cover has 549 closed rectangles. Denominators of the parameter endpoints and reference weights are $10^5$ and $2^{22}$ respectively. The rational upper bound is strictly below $c_{75}$ on every rectangle. To cover the real parameter domain, sort all $S$ endpoints and, on each resulting slab, cover $p\in[1/S_{\rm right},1/2]$ by the union of the closed $p$ intervals whose rectangles span the slab. That interval contains the actual parameter range at every point of the slab. The companion package includes a separate rational geometry sweep and exact integer products. Thus $H_m$ for $m\ge75$ implies $S<20257/10000$ at diameter one. Section B.8.2 gives a nonnegative balanced split, as asserted. The perimeter argument uses high chord alone; it never assumes that each ordinary score is negative.

## B.9. Disjoint crossings and the exact balanced tail from 40

**Theorem.** Tomar's actual balanced-split assertion holds for every convex cyclically labeled polygon in $H_m$ when $m\ge40$. Together with the independent pentagon argument, it holds for $m=2$ and all $m\ge40$. This extends the published Version 2 tail by 35 sizes, $40,\ldots,74$. It does not settle the intervening sizes $3,\ldots,39$.

## Scope and literature

[Tomar, *Euclidean prices for tensors and graphs*, v5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57) is the primary target. The conjecture concerns the actual charge-corrected score; the angle-only lower bound is not equivalent. [Dumitrescu's metric inequalities](https://jocg.org/index.php/jocg/article/view/2940) concern unmarked distances. [Bronder's Petersen theorem](https://arxiv.org/abs/2612.10117) is an adjacent but different CAT(0) problem. A search for the named conjecture and alternate balanced-collapse, high-chord, perimeter and two-disk lens formulations did not locate a competing proof for this range; no priority assertion. Ordinary MAX and the sharp CAT(0) corollary already held at every relevant size and are unchanged; the graph-tensor interpretation remains conditional.

## 1. A perimeter strip with disjoint positive crossing charges

The analytic step establishes a stronger separate fact: if diameter is one and $S-2\le19/400$, a nonnegative actual balanced split exists without assuming membership in $H_m$. In the near portion of the diameter-median proof, a level above its own cap cannot contribute positive losses on both ascending and descending crossings. On levels below the cap, an averaged opposite-cap gradient bounds the charged loss more tightly than its pointwise maximum. These are statements about the charged density in the existing telescope, not unweighted numerical proxies.

Use the diameter-median count telescope and the far angular lemma. Along each leg the graph is concave and nonnegative after reflecting the lower leg; the leg is oriented toward the right diameter endpoint (1,0). The opposite cap endpoint is b and the own earlier cap is c = (x_c,y_c). The median projection is t ≤ 1/2, R = 1 − t, and x_c ≤ t. Let U bound the current leg's height and V ≥ U bound either chain. Let H be a fixed common upper envelope for the sum of the two chain heights on a closed excess-share interval. Put q = 27/20, a = qH, X = t + a, k = a/R < 1. The near part is [t,X]; extend counts by zero before the first far label. Put M = max y over that restricted near part.

With count j > 0, set p = j/m and A = (1 − p)/p, and use the weighted density m j times

$$
F=p\,ds+A(ds-dC)+dB-(1-p)|dB-dC|.
$$

This lower bounds the actual original density by increasing its variation coefficient from (m − 1)(1 − p)/m. Let u = (x − t)/sqrt((x − t)^2 + H^2). The horizontal components of both distance gradients lie in [u,1]. The estimates below retain (2u − 1) dx as baseline. Its integral against the monotone count is nonnegative by the unchanged suffix primitive 2 sqrt(1 + q²) − 2 − q > 0.

### 1.1. Positive above-cap charges are disjoint

For any level y ≥ y_c, both vertical components v_b and v_c are in [0,1]. On ascent, dropping the nonnegative terms gives a positive loss relative to the horizontal baseline of at most max(v_c − 2v_b,0) per vertical unit. On descent dC ≤ dx; both count terms together absorb at least

$$
(p+A)\,ds-A\,dx\ge\sqrt{(p+A)^2-A^2}\,|dy|=\sqrt{1+(1-p)^2}\,|dy|.
$$

If dB − dC ≥ 0, the radial gradient is p dB + (1 − p) dC and its vertical loss is at most |dy|. Therefore no positive loss remains, and its horizontal part is at least u dx. If dB − dC < 0, the radial gradient is (2 − p) dB − (1 − p) dC, with horizontal part at least [(2 − p)u − (1 − p)] dx ≥ (2u − 1) dx. The positive loss per vertical unit is bounded by max((2 − p)v_b − sqrt(1 + (1 − p)^2),0) ≤ 2 − sqrt(2) < 1. The omitted own-cap vertical term is favorable.

A positive charged descent therefore requires v_b > 1/2, regardless of p. If the prior ascending crossing at that level had positive charge, it required 2v_b < v_c ≤ 1 and thus v_b < 1/2. At a fixed level v_b is nonincreasing in x, because b lies to the left and on the opposite graph. The positive charges are therefore disjoint. Their sum per above-cap level is at most 1, even with different counts, after upper bounding each positive weighted charge separately by its vertical loss times m j_0, where j_0 is the dividing count. After removing m j_0, the total above-cap cost is at most max(M − y_c,0).

### 1.2. Below-cap loss uses a decreasing vertical gradient

By concavity there is no ascent below y_c, and the below-cap part of the near graph is a terminal descending interval, possibly empty. The original unabsorbed positive vertical loss bound there is 2v_b + |v_c|. The chord from c to the right diameter endpoint gives |v_c| ≤ U/R. The opposite-cap horizontal displacement is at least x − t and the vertical displacement at most H, so v_b ≤ [1 + ((x − t)/H)^2]^(-1/2).

On the below-cap interval I = [s,X], h(x) = [1 + ((x − t)/H)^2]^(-1/2) is decreasing and r(x) = −y'(x) ≥ 0 is nondecreasing by concavity. Thus

$$
\int_I h(x)r(x)\,dx\le\operatorname{mean}_I(h)\int_I r(x)\,dx.
$$

When the interval length is zero, the bound is direct. Otherwise it follows by integrating (h(x) − h(z))(r(x) − r(z)) ≤ 0 on I × I. The uniform mean of h on I is no larger than its mean on [t,X], which is q^(-1) times the integral of (1+w²)^(-1/2) over [0,q]. By a decreasing left rule with 200 subintervals and upward radicals with denominator 10^10, the exact upper enclosure on that mean is β = 164435180433/200000000000 < 33/40.

The full below-cap loss, after removing m j_0, is thus ≤ (2β + U/R)B, where B is the below-cap decline. The maximal count is charged **before** the averaging step, to each nonnegative loss; no assertion about identical crossing counts is needed.

### 1.3. Eliminate the cap height and cover the strip

If x_* is any near point attaining M, the chord from x_* to (1,0) gives y(X) ≥ (1 − k)M. The total below-cap descent is thus ≤ min(kM,max(y_c − (1 − k)M,0)). The loss after removing m j_0 is bounded by

$$
(M-y_c)_+ + (2\beta+U/R)\min\{kM,(y_c-(1-k)M)_+\}.
$$

This piecewise affine function takes its maximum at y_c = 0, (1 − k)M or M, or is constant beyond M. These three values are M, kM ≤ M, and (2β + U/R)kM. Because M ≤ U ≤ V and R ≥ 1/2, use the ceiling

$$
V\max\{1,(2\beta+2V)2a\}.
$$

Any j_0 between the one-sided counts at X upper bounds the near count and lower bounds the far count. A flat level is irrelevant to vertical variation. The dB = dC branch is included in the nonnegative branch. When j_0 = 0, the near count is zero and the far density is nonnegative. Repetitions and degenerations follow by the fixed-split bounded-convergence argument for the telescope, with strict finite margin allowing a small uniform buffer for geometric approximation. The entirely flat case is direct.

### 1.4. Two exact quadratures

On each closed excess-share interval use outward angular envelopes from the two focal inequalities. The old far angular density is increasing and concave on the integration interval; exact left sums or trapezoids at outward radical enclosures bound its integral from below. At e = 19/400, two independent exact replays verify strict margins: 750 closed eta bins × 180 trapezoids give at least 390104850 / 10^12; 700 bins × 420 left sums give at least 291475573 / 10^12. The gradient-average upper bound is computed by a separate reverse-monotone sum. The telescope and charged total-variation limit avoid any assumption that nearer-endpoint partitions are continuous.

## 2. Outward two-disk kernel at arclength nodes

With diameter endpoints $O=(0,0)$, $T=(1,0)$, a site at fractional arclength $u$ on a chain of length $\lambda$ belongs to both disks of radii $A=u\lambda$ and $B=(1-u)\lambda$ about $O,T$. On a closed chart tile, use the upper endpoint for $S$ and the chain's share to enlarge both radii. Then $x$ lies in $[\max(0,1-B),\min(1,A)]$. The maximum possible $y^2$ is bounded by the maximum there of $\min(A^2-x^2,B^2-(1-x)^2)$. One function decreases and the other increases on $[0,1]$, so evaluate their minimum at the crossing $x=(1+A^2-B^2)/2$ clamped to the interval. The implementation uses a dyadic enclosure of that crossing and outward square roots. At the shared endpoints use their exact coordinates. For each pair use the largest admissible coordinate gap horizontally, and vertically the larger site height for equal chain signs or their sum for opposite signs. Take the Euclidean bound from these two gaps and divide by the least $S$ on the tile. The pointwise minimum with the older Ptolemy arclength kernel remains an upper kernel.

The rounded empirical distribution $w$ still satisfies $\mu/S\le w^\mathsf{T}Kw+2r^\mathsf{T}w$ with the original per-site rounding radii $r$. For a rational reference $q$ and an exact anchored Gram lower bound by $-\delta I$, expansion about $q$ and $\|w-q\|^2\le2$ give

$$
\mu/S\le 2\max_i((Kq)_i+r_i)-q^\mathsf{T}Kq+2\delta.
$$

All weights, bounds, and matrix residuals are checked by exact integer or rational arithmetic. Cholesky is only a proposal for an exact residual witness. Limb product, signed subtraction, and row-sum bounds are guarded against overflow. The certificate may use either the original or the improved lens kernel on each tile.

## 3. Contradiction on the complete high-chord chart

For $H_m$, $\mu/S>c_m=2m^2/((2m+1)(4m-1))$ and $(1-2/S)^2<a_m=1-4c_m$. The $c_m$ increase and $a_m$ decrease; exactly $c_{40}=3200/12879$. The arclength comparison at $S=87/40$ has exact positive slack $3680/10831239$ against $a_{40}$, excluding all higher perimeters. The geometric strip covers all $S\le819/400=2.0475$. On the intervening band, the certified tile union covers every actual pair $1/S\le p\le1/2$. The independent coverage algorithm sorts the $S$ endpoints and checks the union of all active closed $p$-intervals on each slab against $1/S_{\rm right}$, which is no greater than $1/S$ anywhere on the slab. This is a sufficient exact cover of the curved domain, including all shared boundaries.

The complete replay verifies 41 slabs and all 462 closed matrix leaves, each strictly below $c_{40}$, with exact minimum energy margin

$$
\frac{7780252032969984473}{60819357932878160707190784}>0.
$$

The exact deletion control rejects a cover with all $p=1/2$-touching tiles removed. These checks rule out the remaining perimeter band, giving a nonnegative split in the strip and proving the theorem. The compact certificate is pinned by SHA-256 in the companion package. The two independent rational quadratures, exact tile cover and all matrix reconstructions are included in the reproducibility package. The unrestricted $m=39$ chart is not settled by this certificate.

## B.10. High-chord mass guard and the exact balanced tail from 39

**Theorem.** Every convex cyclic-order labeled polygon in Tomar's high-chord class $H_m$ has a split of nonnegative actual $E_{\rm bal}$ for every $m\ge39$. This improves the general cutoff 40 by one size. Combined with the independent pentagon theorem, the verified sizes are $m=2$ and every $m\ge39$; the unrestricted sizes $3,\ldots,38$ are not settled here.

## Literature and scope

The target is [Tomar, *Euclidean prices for tensors and graphs*, v5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57). Searches for the named problem, perimeter and diameter-chain concentration, Ptolemy kernels, and probability mass constraints did not identify this high-chord restriction on the rounded distribution in the checked sources. [Dumitrescu's unmarked polygon bounds](https://jocg.org/index.php/jocg/article/view/2940) address a different objective. The guard is a conditional strengthening of a perimeter certificate, not a uniform improvement of the mean chord bound for all polygons. We make no priority claim and do not change the previous ordinary MAX, CAT(0), or conditional tensor-rank conclusions.

## 1. Mass restriction within the same chart

Keep the diameter-one normalization and the nonuniform arclength sites. Let $w$ denote the rounded probability vector of the actual labels, $K$ the rational distance upper kernel on a rectangle, and $r_i\ge0$ the scaled site-error radii. Put $C=\max_{ij}K_{ij}>0$, $r_*=\max_i r_i$ and $c=c_{39}=3042/12245$. The diameter endpoints give a positive kernel entry. Since the rounded kernel is zero on its diagonal, the triangle-inequality rounding estimate yields

$$
\frac{\mu}{S}\le w^\mathsf{T}Kw+2r^\mathsf{T}w
              \le C(1-\|w\|_2^2)+2r_* .
$$

Under the contradiction assumption $H_{39}$, the mean chord satisfies $\mu/S>c$, so necessarily $\|w\|_2^2<L=1+(2r_*-c)/C$. The same reasoning holds for higher $m$, for which the threshold is no smaller. The estimate is used only under this assumption.

Let $q$ be an exactly normalized reference probability and let $\gamma$ be the independently checked anchored Gram residual bound. Expansion about $q$ leaves the same two rational potential terms as the earlier certificate, plus at most $\gamma\|w-q\|_2^2$. Both distributions are nonnegative, so $w^\mathsf{T}q\ge0$ and

$$
\frac{\mu}{S}\le
 2\max_i((Kq)_i+r_i)-q^\mathsf{T}Kq
  +\gamma\min\{2,L+\|q\|_2^2\}.
$$

An exact upper value below $c$ refutes the high-chord assumption on that rectangle. This keeps the same fixed arithmetic enclosure on each closed rectangle and does not use continuity of the empirical probability vector.

## 2. Exact disposition of the real chart

The geometric strip proves a balanced split whenever $S\le819/400=2.0475$. The arclength-circle bound excludes $S\ge87/40$, since the rational guard at $m=39$ is

$$
\left(1-\frac2{87/40}\right)^2-(1-4c_{39})
       = \frac{17192}{92682405}>0.
$$

On the remaining band, we use the exact 462-row parent chart of the earlier $m=40$ proof. Of these rows, 381 already lie strictly below the new threshold by their original, exactly reconstructed energies. Twelve further parent rows are requalified by the mass guard using the same exact factors and weights. This does not interpolate a bound from $m=40$, which would be invalid at the lower threshold.

The surviving gap rectangles from the closed real chart were covered by 84 new exact matrix rows: 63 lens, 18 fine ordinary and 3 ordinary rows. The weighted potentials and guarded Gram residuals were evaluated with direct signed integer products for all 84 new rows, and separately with guarded exact integer limbs. The check on the 12 requalified parent rows independently rebuilt integer reference potentials and regenerated the exact Gram residual. The exact real-domain audit uses the $S$ endpoints and all closed $p$-interval endpoints as atoms, with lower transverse guard $1/S_{\rm right}$ on each slab. It finds 23 gaps before the new rows and none afterwards across 38 slabs and 486 atoms. Removing all tiles touching $p=1/2$, or removing the last new leaf, is detected as incomplete. Thus the argument covers real parameter values and does not merely test polygons on a finite grid.

For the inherited, requalified, and new rows, respectively, the exact lower energy margins are

$$
\frac{1533141631083485409}{115650755165477611283415040}.
$$

$$
\frac{1200446337659464296962254279115703169}{8140543587694770809627976914788616849326080}.
$$

$$
\frac{29250476115842822731042290956296849}{33917440690642218095490405340710715785216}.
$$ The smallest of these is the margin of the combined proof. The parent and patch inputs have immutable digest pins in the companion reproducibility package. All arithmetic needed for acceptance is exact; the numerical proposal stage is not used in this transfer.

No row in the statement is inferred from an all-splits-negative relaxation or from an artificial pseudometric. Separate non-Euclidean obstruction examples to the Ptolemy-only strategy are not counterexamples to this planar problem.

## B.11. The all-pentagon balanced case

**Theorem.** Every convex cyclically labeled pentagon in $H_2$ admits a split with Tomar's actual $E_{\rm bal}\ge0$. More precisely, in a convex-cut decomposition any far edge whose consecutive-pair cut has maximal mass is an admissible choice.

The result holds for cyclic-order degenerations and for either consistent convention for closer-endpoint ties. It is a size case of [Tomar, *Euclidean prices for tensors and graphs*, v5, Conjecture 10.6 and Remark 10.5](https://hexagonmath.org/pdf/2612.00226v5#page=57). Tomar's earlier geometric CAT(0) result for the five-cycle complement concerns the ordinary inequality, not this balanced score. The elementary weighted product bound is the triangle-free case of [Motzkin–Straus](https://doi.org/10.4153/CJM-1965-053-6). Searches by the named problem and cut/Ptolemy terminology in the primary literature found no earlier proof of this stated balanced case; no priority claim.

## Argmax split from Crofton cuts and Ptolemy

Index cyclically modulo five. Euclidean distance is a nonnegative integral of line cut indicators. On a convex boundary, apart from a null set of lines, the smaller side consists of a singleton or a consecutive pair. Record its mass as $s_i$ or $c_i$, the latter for $\{i,i+1\}$. Put $A=\sum_i s_i$, $C=\sum_i c_i$. The perimeter $S$ and chord sum $D$ satisfy $S=2(A+C)$ and $D=4A+6C$. Therefore $H_2=(7D-20S)>0$ is equivalent to $C>6A$. Normalize $C=1$ so $A<1/6$. If one first needs a limiting representation for a convex-order degeneration, the cut weights stay bounded by the perimeter; the finite closed cut cone gives the same distance identities in the limit. No step below supposes that the nearer-endpoint classes are continuous.

Take the consecutive far edge $i,i+1$ with cap endpoints $i-1,i+2$, and set $T=s_i+s_{i+1}$, $q=c_{i-1}+c_{i+1}$. Let $U=d(i,i+2)-d(i,i-1)$ and $V=d(i+1,i-1)-d(i+1,i+2)$. The cuts give $d(i,i+1)=T+q$ and $U+V=2q$. The signed collapse term is $J=3d(i,i+1)-2(U+V)=3T-q$, by the two-vertex specialization of the telescope. If the closer-endpoint classes do not split the far vertices, the charge is zero. If the two are in opposite classes, $U,V\ge0$, or both are nonpositive with their sum nonnegative, in which case both vanish. Thus in the mixed case the charge is $(|U|+|V|)/2=q$. This bounds either consistent convention on exact ties and gives $E_{\rm bal}\ge3T-2q$ in every case.

For the four cyclic vertices $i-1,i,i+1,i+2$, Euclidean Ptolemy bounds the crossing product by the two noncrossing products. Expanding each product in the ten cut masses and dividing by two yields

$$
c_i(c_{i-1}+c_{i+1})
 \le s_i(c_{i+2}+s_{i+2})+s_{i+1}(c_{i-2}+s_{i-1}).\qquad\text{(P)}
$$

Indeed, all other quadratic terms cancel in the difference of the two sides of Ptolemy.

Write $M=\max_i c_i$ and $P=\sum_i c_i c_{i+1}$. The weighted edge sum of a five-cycle (also of its complement) on weights totaling $a$ is at most $a^2/4$: move weight between nonadjacent positive sites until at least one vanishes in the nondecreasing direction, leaving support on a clique of size at most two, and then apply the elementary product bound. Summing (P) and applying this to the distance-two pairs of singleton weights gives $P\le AM+A^2/4<M/6+1/144$. On the other hand, $\sum c_i^2\le M$, so the sum of all pair products of distinct consecutive-pair weights is at least $(1-M)/2$; the complementary cycle contributes at most $1/4$, giving $P\ge1/4-M/2$. The combined bounds imply $M>35/96$.

Choose any $i$ attaining $M$. Inequality (P) gives $Mq\le(M+A)T$, hence $q\le51T/35$, including $T=0$. Our split therefore satisfies $E_{\rm bal}\ge3T-2q\ge3T/35\ge0$. This proves the theorem.

## Audit and scope

Cyclic rotation of the displayed ten-cut formula gives the same five exact polynomial identities, independently checked by integer coefficient expansion. The proof is for every actual convex pentagon, not a finite sample and not a change to the general cutoff above the small case. No particular spectral assertion or ordinary MAX improvement is inferred from the stronger balanced mark.

## B.12. Zero-sum centering and the exact balanced tail from 38

**Theorem.** Every convex-order polygon in Tomar's high-chord class $H_m$ has a split with actual $E_{\rm bal}\ge0$ for all $m\ge38$. The pentagon theorem is independent. The verified unrestricted sizes in this paper are $m=2$ and $m\ge38$.

## Literature and scope

The problem is [Tomar, *Euclidean prices for tensors and graphs*, v5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57). Searches for the named balanced problem and for weighted chord, perimeter, and centered distance-kernel bounds found no matching earlier proof of this specific tail. Centering on the zero-sum space is an elementary identity, not a priority claim. The new result uses that identity and exact checks in a new real chart. It leaves the earlier ordinary MAX theorem, the CAT(0) corollary, and the conditional tensor-rank statement unchanged. The examples showing insufficiency of Ptolemy alone are non-Euclidean and do not obstruct this proof.

## 1. Centered residual on the full coordinate set

Let $K$ be the exact outward kernel on a chart tile and $z=w-q$, where $w$ is the rounded empirical probability and $q$ an exact reference probability. For any rational $u_i,t_0$ put

$$
G^c_{ij}=-K_{ij}+u_i+u_j-t_0 .
$$

Since $\sum_i z_i=0$, the last three terms cancel in its quadratic form and $z^\mathsf{T}G^c z=-z^\mathsf{T}Kz$. A lower estimate $G^c\succeq-\gamma I$ therefore gives the required upper bound $\gamma\|z\|_2^2$. Combined with the preceding high-chord mass guard, its coefficient is bounded by $\min\{2,L+\|q\|_2^2\}$. The mean-centering terms need not equal exact row means: rounding them cannot affect the zero-mass identity.

For reproducibility let $E$ be the integer scale of the kernel. Take the integer floor of each row mean at scale $E$ for the one-body terms, and the integer floor of their mean for the common subtraction. If $G=E G^c$ and an integer factor proposal is $Y$ at scale $2^{30}$, the shifted residual reconstructed exactly is

$$
R=(2^{60}/E)G-YY^\mathsf{T}+2^{60-k}I.
$$

Its maximum absolute row sum $r$ gives $\gamma=2^{-k}+r/2^{60}$, with the symmetric row-sum bound. The verifier guards every reconstruction and subtraction, uses exact integer products (direct or bounded limbs), and does not assume that $K$ has negative type. This is the centered analog of the earlier anchor proof, with the same rational potential terms and site-rounding radii.

## 2. Exact transfer

Write $c_m=2m^2/((2m+1)(4m-1))$. At $m=38$, $c_{38}=2888/11627$. The same independently verified perimeter strip covers $S\le819/400$. At the other end, the arclength-circle guard at $S=87/40$ has positive exact margin $2048/88004763$ over $1-4c_{38}$, so $H_{38}$ excludes all greater perimeters.

The combined chart uses 342 earlier matrix rows verified at the stricter $c_{38}$ threshold (339 raw and three with the mass guard), and 171 centered rows: 22 re-proved from the $m=39$ chart and 149 new rows. The 149 new rows were replayed exactly, with direct signed products for 20 and exact guarded limb products for the rest; the 22 preceding rows were separately recomputed. The independent real-domain audit removes all residual gaps, verifies 38 slabs and 514 atoms, and detects deletion of the equal-share boundary. Among the 513 active rows the exact minimum energy margin is

$$
\frac{1181754457123648007428292383113270651}
 {15443471967358821487887788309376998022578176}>0.
$$

The lower strip, the closed real chart, and the upper guard together prove the result at $m=38$; $c_m$ is increasing, so they also prove the tail. The earlier $m=39$ certificate is retained as a pinned comparison and does not serve as a substitute for these stricter checks. No unrestricted smaller size, except the separately proved $m=2$, is claimed here.



## B.13. Discrete arclength and eleven certified fixed sizes

The separately verified cases at the eleven fixed label counts combine with B.12 to prove the actual balanced split for every $m\ge27$. The count interpolation is recomputed at each size.

## B.13.1. 75 labels


**Theorem.** Every convex cyclically labeled 75-label polygon in \(H_{37}\) has a nonnegative actual balanced split. Together with the existing exact theorem for every \(m\ge38\), this proves the tail \(m\ge37\). The fixed-grid argument in this note is for \(n=75\) labels; it is not extrapolated to a different \(n\). The separately proved pentagon case is unchanged. No unrestricted claim is made for \(3\le m\le36\).

### Sources and relation to the existing proof

The target is [Tomar, *Euclidean prices for tensors and graphs*, v5, Conjecture 10.6 and Remark 10.5](https://hexagonmath.org/pdf/2612.00226v5#page=57). Tomar's numerical searches and earlier ordinary MAX proofs do not supply this balanced result. We searched the named conjecture and formulations involving diameter, perimeter, Ptolemy, and weighted chord sums, and compared [Dumitrescu's unmarked polygon inequalities](https://jocg.org/index.php/jocg/article/view/2940). No matching proof of this specific extension was located in the checked sources; this is not a priority claim. The transfer uses the previous exact mass guard and centered Gram machinery, a stronger independently verified strip, and a finite-label improvement to the upper arclength bound. The geometric CAT(0) and ordinary MAX statements are unchanged; the tensor-rank consequences retain their earlier hypotheses.

### 1. A discrete rather than smooth Jensen upper guard

Normalize the planar diameter to one and write \(S\ge2\) for the perimeter. Slide an arc of length one uniformly around the arclength circle. If \(P\) is the fraction of the \(n\) labels on the arc, then \(\mathbb{E}P=1/S\). For two independent uniform labels, write \(\rho\) for the shorter arc separation. The measure of shifts separating the pair is \(2\min(1,\rho)\), because both the arc and its complement have length at least one. For a fixed arc, the probability that precisely one of the two labels lies inside is \(2P(1-P)\). Since Euclidean distance is at most \(\min(1,\rho)\), the scaled mean chord satisfies
\[
 \frac{\mu}{S}\le\frac{\mathbb E\min(1,\rho)}{S}
             =\mathbb E[P(1-P)].
\]
Repeated labels are counted with multiplicity. The argument does not require any independence between the occupancies of different arcs.

The random variable \(P\) always belongs to the grid \(\{0,1/n,\ldots,1\}\). Let \(F_n\) be the piecewise affine interpolation of \(f(x)=x(1-x)\) on that grid. Its slopes are nonincreasing, so it is concave and agrees with \(f\) at every possible value of \(P\). Jensen's inequality gives
\[
 \frac{\mu}{S}\le F_n(1/S) = \frac{S-1}{S^2}
                    -\frac{\{n/S\}(1-\{n/S\})}{n^2}.
\]
Here braces denote fractional part. \(F_n\) is nondecreasing on \([0,1/2]\) (for odd \(n\) the central interval is flat), so the full upper bound is nonincreasing in \(S\ge2\). At \(S=87/40\) and \(n=75\), the exact conclusion is \(c_{37}-F_{75}(1/S)=4/532875>0\), where \(c_{37}=2738/11025\). Thus the high-chord hypothesis is impossible above the same upper chart endpoint. Smooth Jensen alone would not exclude this endpoint for \(m=37\).

### 2. Exact closure of the remaining strip-to-arc band

The independent descending-gradient proof gives a nonnegative actual balanced split at diameter one whenever \(S-2\le49/1000\), with exact positive certified margin \(1279058540/10^{12}\). It preserves the opposite-cap gradient's decreasing numerator, applying reversed Chebyshev on the terminal interval and matching the actual weighted near and far terms. Its proof and verifier are supplied in the companion archive. Below \(S=2.049\) no perimeter certificate is required.

Use the existing chart only for \(2.049\le S\le87/40\). The verification retains 336 exact old matrix certificates at the stricter \(c_{37}\) (335 unmodified, one mass-reguarded), separately reconstructs 20 parent centered matrices at the new threshold, and checks 78 new centered rows over the remaining 10 original gaps. All new matrices are evaluated with exact arithmetic, 20 directly by signed integer dot products and the others by guarded exact limbs. The independent real-parameter audit pins all four chart data sets and verifies 34 slabs and 434 atoms, with zero gaps after append. Deleting all upper transverse boundary rows produces gaps, as required by the control. The smallest combined strict matrix margin is
\[
 \frac{13687641281255456580308343467089}
 {226838458113367936310079639270509772800}>0 .
\]
Thus the high-chord class cannot occupy the remaining band, and the lower strip establishes the \(m=37\) case. The previously proved \(m\ge38\) theorem supplies the rest of the tail. The matrix certificate does not rely on a continuous Jensen extrapolation, a guessed finite sample, or any non-Euclidean relaxation counterexample.



## B.13.2. 73 labels


**Theorem.** Every convex cyclic-order labeled polygon in \(H_{36}\) has a split with nonnegative actual balanced score. Combine with the separately proved \(m=37\) and \(m\ge38\) cases to obtain every \(m\ge36\), alongside the independent pentagon case. The unrestricted cases \(3\le m\le35\) are not settled here. The finite-label upper guard below is specific to \(n=73\), not a claimed monotonicity across label counts.

### Prior work and question

The target is the actual balanced score in [Tomar, *Euclidean prices for tensors and graphs*, version 5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57). Prior-art checks used the named conjecture, labeled convex high-chord polygons, arclength-grid occupancy and midpoint constraints, with [Dumitrescu's distance inequalities](https://jocg.org/index.php/jocg/article/view/2940) as the unmarked comparison. No matching earlier proof of this size was located; this is not a priority claim. The ordinary marked theorem and sharp CAT(0) statement are unchanged, and tensor-rank conclusions still use their earlier hypotheses.

### Actual geometric strip and discrete upper cutoff

The terminal-drop strip certifies an actual balanced split at diameter one whenever \(S-2\le521/10000\). It uses the same-edge horizontal gain on below-cap descending edges, with exact outward upper bounds and a separate lower bound for the far integral. At the near cutoff \(q=4/3\), the horizontal suffix primitive has zero full integral and nonnegative suffix integrals. The associated far angular lower estimate retains the count and is checked with the refined algebraic guard. The main exact quadrature uses 850 closed share intervals and 144 trapezoids, with certified margin \(37404657/250000000000\); a separate 950-bin, 600-step left sum gives \(95711053/10^{12}\). The endpoint degenerations pass through the continuous charged lower bound, not through the nearer-cap class.

For the upper guard use the earlier finite-label arclength interpolation with \(n=73\). Let \(F_{73}\) be the concave linear interpolation of \(w(1-w)\) at \(j/73\). It agrees with the integrand on all possible arc occupancies, and \(\mu/S\le F_{73}(1/S)\). It is nondecreasing on \([0,1/2]\). At \(S=108853/50000=2.17706\), the count interval is \([33/73,34/73]\), and
\[
 c_{36}-F_{73}(1/S)=\frac{810}{82951102091}>0,\qquad
 c_{36}=\frac{2592}{10439}.
\]
Thus \(H_{36}\) excludes this and every larger perimeter. Two new certified closed tiles cover the upper-band extension beyond the former chart endpoint \(2.175\), rather than extrapolating the earlier cover.

### Exact chart transfer

Use the usual conditional high-chord mass guard and centered quadratic certificate. The lower strip covers \(S\le2.0521\); the finite-label upper guard excludes \(S\ge2.17706\). In between, 326 older matrix rows are requalified at the stricter threshold, five former \(m=37\) rows are re-proved, and 43 new centered rows fill the remaining gaps. All 43 new matrices were replayed with exact guarded residuals, the first 20 by direct signed integer products. The exact real-domain coverage checker accepts the full closed chart and rejects deletion of the equal-share boundary. In particular the interval \([2.17000,2.17706]\) is not borrowed from the previous endpoint.

The smallest positive margin among the 374 active matrix rows is
\[
 \frac{2532780794960967438643040820955555637}
 {1151504659745438742726948018142126305968128}>0 .
\]
The strict normalized chord inequality defining \(H_{36}\) is incompatible with these chart bounds. Thus a high-chord polygon must lie in the geometric strip, proving the theorem. No stage treats relaxed chart moments as a true Euclidean shape, or an obstructive pseudometric as a planar counterexample.



## B.13.3. 71 labels


**Theorem.** Every convex cyclic-order labeled polygon in \(H_{35}\) has a split with nonnegative actual balanced score. It follows that the balanced split holds for all \(m\ge35\), by the existing cases \(m=36,37\) and the tail starting at 38. This does not settle unrestricted \(3\le m\le34\); the pentagon is independent.

### Sources and scope

The target is the actual balanced score of [Tomar, *Euclidean prices for tensors and graphs*, v5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57). The scoped search for high-chord balanced splits, perimeter cutoffs and labeled chord estimates included [Dumitrescu's unmarked distance inequalities](https://jocg.org/index.php/jocg/article/view/2940). The unmarked results do not directly give this split; no matching result was located in the checked sources, without a priority claim. Ordinary MAX and its geometric CAT(0) corollary are unchanged; graph-tensor consequences retain their spectral hypotheses.

### Two exact endpoint bounds

At diameter one, the actual remaining-drop strip covers \(S\le 205410/100000\). The exact rational check uses 800 closed share boxes and 144 subdivisions, with positive strict gap \(186524243/500000000000\). Unlike a total-variation relaxation, the same-edge sign of the remaining vertical displacement bounds the charged contributions after a local peak. The directed tangent integrals and the cutoff keep the near/far balance in the actual score.

At the upper endpoint \(S_*=217971/100000\), use the discrete arclength bound from B.13 with \(n=71\) labels:
\[
  F_{71}(1/S_*)=\frac{S_*-1}{S_*^2}
       -\frac{\{71/S_*\}(1-\{71/S_*\})}{71^2},
 \qquad c_{35}-F_{71}(1/S_*)=\frac{62}{50910687243}>0 .
\]
Here \(c_{35}=2450/9869\). Since \(F_{71}\) is nondecreasing on \([0,1/2]\), the high-chord condition excludes every \(S\ge S_*\). Smooth Jensen does not exclude \(S_*\), and the fixed-grid bound is not extrapolated to any other value of \(m\).

### Exact closure of the middle chart

The centered Gram test requalifies 322 previously verified base rows using the high-chord mass guard. It reconstructs ten further rows at the stricter threshold and proves twenty new rows using direct signed integer products. The new closed rectangle with scaled coordinates \([217706,217971]\times[45877,50000]\) is essential to extend the upper endpoint, rather than an extrapolation. The entire real chart is covered by 352 exact rows; a boundary-deletion control fails as expected. The smallest exact matrix margin is
\[
 \frac{1492788860385088196603970330540245459}
 {3269798629820976996559956978102488201691136}>0.
\]
Thus high-chord polygons cannot lie in the remaining perimeter interval. The geometric strip supplies the actual split below it. The companion exact replay covers both the endpoint arithmetic and the exact matrix chart.


## B.13.4. 69 labels


**Theorem.** Every convex cyclic-order labeled polygon in \(H_{34}\) has a split with nonnegative actual balanced score. In combination with the previous cases the tail begins at \(m=34\), with \(m=2\) separately established. This does not settle any unrestricted case in \(3\le m\le33\).

### Sources and relevance

The audited statement is [Tomar v5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), not the already established ordinary marked inequality. We checked the named conjecture and formulations using chord balance, perimeter and discrete arclength, and compared [Dumitrescu's unmarked inequality](https://jocg.org/index.php/jocg/article/view/2940). No matching proof of this step was identified in the checked scope. The article's geometric CAT(0) conclusion is unchanged, and so are its conditions on graph-tensor exponents.

### Lower and upper endpoints

At diameter one, the actual cap-lead argument verifies a balanced split for \(S-2\le109/2000\). An upper peak reached by a short lead forces all above-cap ascents to have insufficient vertical slope contribution; otherwise the lead pays a shifted below-cap integral. Each alternative gives a valid whole-interval bound before their minimum is taken. The certificate uses 600 closed share boxes and 128 integral subdivisions; the smallest exact margin is \(23820193/62500000000>0\).

At \(S_0=218253/100000\), the fixed-label argument of B.13 uses \(n=69\) and the adjacent grid occupancies 31 and 32. It gives
\[
 c_{34}-F_{69}(1/S_0)=\frac{2536}{15586537995}>0,
 \qquad c_{34}=\frac{2312}{9315}.
\]
The composed bound is nonincreasing in the perimeter. Smooth Jensen is insufficient at this endpoint; the discrete bound excludes \(S\ge S_0\) from \(H_{34}\).

### Exact real middle chart

The chart covers \(S\in[2.0545,2.18253]\). At the stricter threshold, 314 prior base rows are exactly requalified and 12 rows from the preceding repair are re-proved. We verify 40 new matrices, 20 by direct signed products and 20 by guarded exact integer-limb products. One new closed rectangle covers the upper extension \([217971,218253]\times[45818,50000]\) in scaled chart coordinates. The exact closed cover accepts the real domain and fails after deleting its upper transverse boundary rows. The whole chart has strict matrix margin at least
\[
\frac{5600722108248252805470790168948465009}
 {1828531192068483885621488833370696083046400}>0.
\]
The high-chord condition is impossible in that remaining band. The actual geometric strip therefore supplies the desired split for every member of \(H_{34}\).


## B.13.5. 67 labels


**Theorem.** Every convex cyclic-order labeled polygon in \(H_{33}\) has a split with nonnegative actual balanced score. Together with the previous results this gives the actual balanced split for all \(m\ge33\) and, independently, \(m=2\). Unrestricted \(3\le m\le32\) are not covered.

The target is [Tomar, *Euclidean prices for tensors and graphs*, v5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), not ordinary MAX. The scoped check included the named conjecture, the equivalent high-chord balanced-score clause, count-sensitive arclength and [Dumitrescu's unmarked inequalities](https://jocg.org/index.php/jocg/article/view/2940). No matching previous proof was located, without a priority assertion. Neither the ordinary geometric claim nor the hypotheses of the graph-tensor consequence change.

Normalize diameter to one. The independently audited own-cap recovery gives the actual balanced strip \(S\le205590/100000\). The cap-lead and same-edge decomposition lower-bounds the below-cap branch without discarding horizontal gain; a bounded Taylor remainder improves the opposite-cap integration. Its exact check yields margin \(78289917/10^{12}>0\).

At \(S_*=218553/100000\), the \(67\)-label interpolation of B.13 uses the adjacent counts 30 and 31 and gives
\[
 c_{33}-F_{67}(1/S_*)=\frac{17696}{42840686209}>0,
 \qquad c_{33}=\frac{2178}{8777}.
\]
Since this upper chord bound is nonincreasing in \(S\), the high-chord condition excludes every \(S\ge S_*\). The exact crossing is \(8777/4016\); the chosen grid endpoint is strictly above it. No single fixed-label grid is used for different sizes.

Across the remaining closed chart, 311 exact old rows are requalified (308 unmodified and three reconstructed with the mass guard), 13 linked rows are reconstructed at the new threshold, and 44 new matrix rows are verified. Twenty new products use direct signed integers; 24 use guarded exact limbs. The independent real sweep checks 32 closed slabs and 373 atoms with zero gaps. Deleting the equal-share boundary rows fails, and independent deletion of the unique upper shim leaves the feasible extension uncovered. The minimum exact matrix margin is
\[
\frac{486224368481948783266540864873192317}
 {968483661210151715560278014652406430695424}>0.
\]
Consequently no member of \(H_{33}\) occupies the middle interval. The lower geometric strip supplies the actual balanced split.


## B.13.6. 65 labels


**Theorem.** Every convex cyclic-order labeled polygon in \(H_{32}\) admits an actual nonnegative balanced split. Together with the previous cases this proves the split for every \(m\ge32\) and the independent case \(m=2\). The unrestricted cases \(3\le m\le31\) remain open here.

The scope is [Tomar v5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), not ordinary MAX. The closest checked unmarked distance inequalities do not imply this actual split, and the tensor-rank consequences retain their previous hypotheses.

At diameter one the independently audited cap-lead argument with the second horizontal Taylor credit gives the actual balanced split for \(S-2\le7/125\). Its exact trapezoid enclosure has strict margin \(94596767/250000000000\), and the independent directed left-rule check has margin \(312252559/10^{12}\). With 65 cyclic labels, the adjacent count interpolation of this appendix uses counts 29 and 30 at \(S_*=218869/100000\) and gives
\[
 c_{32}-F_{65}(1/S_*)=\frac{1094}{23487926735}>0,\qquad c_{32}=\frac{2048}{8255}.
\]
This bound is nonincreasing in \(S\); thus a high-chord polygon cannot have \(S\ge S_*\).

At the stricter threshold, 305 previously verified bounds pass (303 raw and two independently rebuilt after mass restriction); 12 rows from the previous size are re-proved, and 105 new matrices are checked. The first 20 new products use direct signed integer arithmetic, with guarded exact limbs for the remainder. The real-domain audit discards two leaves strictly below \(p=1/S\) and still proves full coverage with 34 slabs and 431 atoms. Deleting the equal-share boundary reopens gaps, and the new upper band is certified independently of the previous perimeter endpoint. The strict minimum matrix margin is
\[
\frac{43210641797509442941831589958591369329}{43720325908529199881906670959792924403957760}>0.
\]
The middle band is therefore excluded from \(H_{32}\), so the lower geometric strip supplies the required actual split.


## B.13.7. 63 labels


**Theorem.** Every convex cyclic-order labeled polygon in \(H_{31}\) admits an actual nonnegative balanced split. Together with the previous cases this proves the actual split for every \(m\ge31\) and the independent case \(m=2\). The unrestricted cases \(3\le m\le30\) are not covered here.

The target is [Tomar, *Euclidean prices for tensors and graphs*, v5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), rather than ordinary MAX. The nearest unmarked chord results, such as [Dumitrescu](https://jocg.org/index.php/jocg/article/view/2940), do not retain the split or its endpoint correction. The scoped literature check did not find this exact 63-label result. No priority or change of the spectral hypotheses is asserted.

### Lower and upper perimeter bounds

At diameter one, the directional far lemma retains the horizontal displacement instead of treating the two cap gradients as independent scalar losses. It bounds the actual negative-branch density by a directional function of their mutual cosine and the horizontal component. The same-sign cap reduction and an opposite-sign directed ratio enclosure give a positive integrated density over the far leg. Combine this with the previously audited near-leg charge bound. The exact rational proof covers \(S-2\le23/400\) with a strict certified lower margin \(684140863/10^{12}\) on the weakest checked box. This is the native balanced score, including cap correction, not an unpenalized decomposition.

The finite count interpolation of B.13 uses 63 labels and adjacent counts 28 and 29 at \(S_*=219208/100000\):
\[
 c_{31}-F_{63}(1/S_*)=\frac{10}{636991047}>0,
 \qquad c_{31}=\frac{1922}{7749}.
\]
The exact critical crossing is \(1107/505\), and the preceding grid endpoint fails the strict upper guard. Therefore the monotone arclength bound excludes \(S\ge S_*\) from the high-chord class. This uses the actual fixed-label grid, not smooth Jensen or a change in label count.

### Exact middle chart

In the remaining closed perimeter band, 301 prior route matrices requalify at the new bound (299 raw and two independently mass-reguarded); 13 matching centered routes from the preceding size are re-proved. Two additional inherited rectangles lie strictly below \(p=1/S\) and are omitted from the covered physical region. The 145 new centered rows cover all remaining gaps, including the new upper band. Twenty use direct signed integer products and the rest use guarded, exact integer limbs.

The independent real-domain sweep passes all 34 closed slabs and 471 rational atoms after the two infeasible leaves are omitted. Removing the equal-share boundary exposes 33 gaps; removing the new upper shim leaves a genuine uncovered interval. The complete exact replay gives minimum positive new-matrix margin 201426016777427690107339346889816359/1367017223105856735912710564276588953731072.

The strict high-chord inequality excludes the remaining chart. The lower geometric strip supplies the actual nonnegative split.

### Uniform implication for larger label counts

The same cutoff is sufficient for all larger odd polygons by the smooth
arclength inequality: already at m=32 its strict margin at this perimeter is
71774948/6197976182255, and the high-chord threshold increases with m.
Reusing the exact normalized matrix chart under a stronger chord threshold
does not require reusing the 63-label discrete occupancy bound.


## B.13.8. 61 labels


**Theorem.** Every convex cyclic-order labeled polygon in \(H_{30}\) has an actual nonnegative balanced split. The same conclusion holds for all \(m\ge30\), and the independent pentagon proof remains in force. The unrestricted cases \(3\le m\le29\) are not settled here.

The object is [Tomar v5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), not ordinary MAX. The literature check used the named high-chord assertion, cyclic order and finite arclength, and compared unmarked polygon distance-sum results such as [Dumitrescu](https://jocg.org/index.php/jocg/article/view/2940). No matching 61-label proof was located in the checked sources; neither a priority assertion nor any strengthened spectral hypothesis is made.

### Delay credit in the actual score

At diameter one, the exact directional/delay geometry proves the actual balanced split in the strip \(S-2\le3/50\). A positive above-cap height makes the crossing occur later. The resulting lower bound on below-cap angular payment is charged only against a verified nonnegative residual; this couples losses and gains that were previously bounded separately. The full rational enclosure has minimum strict margin \(558127/125000000000\). Its near-critical interval also passes an independent exact directed quadrature on a different mesh. Both arguments bound the actual balanced score, including the radial correction.

### Fixed-size upper guard and exact chart

At \(S_*=219571/100000\), the discrete interpolation in B.13 for \(n=61\) yields
\[
 c_{30}-F_{61}(1/S_*)=\frac{10356}{97225819229}>0,\qquad
 c_{30}=\frac{1800}{7259}.
\]
The exact crossing is \(7259/3306\). The bound decreases with perimeter; thus the strict high-chord class excludes \(S\ge S_*\). At the same endpoint the smooth bound is already below \(c_{31}\) by \(6789106802/373590324893709\), so the middle chart and the ordinary arclength guard also work for every larger \(m\) without pretending that the 61-label count grid transfers.

At the stricter middle-chart threshold, 289 already verified raw bounds qualify, three more old bounds are reproduced with the mass guard, and six centered rows from the 65-label certificate are re-proved. There are 75 new exact matrices, checked with direct signed products for the first 20 and guarded exact limbs for the remainder. Two nominal leaves are discarded by strict exact feasibility inequalities; neither is used to cover the physical chart. The independent sweep gives 29 closed real slabs, 375 rational interior atoms, and zero uncovered atoms; all 30 vertical boundary faces are checked separately. Removing coverage at equal share creates 29 gaps. Two exact cells cover the new upper strip.

The complete exact chart replay gives minimum strict new-matrix margin 876953804804269452949052915846649/7137395126929951506546439709175958208512. Independently replaying the four smallest reported rows with direct signed products gives exactly the same values.

The strict high-chord premise excludes the remaining perimeter band. The lower strip therefore supplies the required actual split.


## B.13.9. 59 labels


**Theorem.** Every convex cyclic-order labeled polygon in \(H_{29}\) admits an actual nonnegative balanced split. The conclusion holds for every \(m\ge29\) and the independent pentagon case remains established. These results do not settle unrestricted \(3\le m\le28\).

The target is [Tomar v5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), rather than the ordinary marked chord inequality. The literature check used the named conjecture, normalized labeled high-chord polygons, directional far-chain geometry and count-sensitive arclength. Unmarked estimates such as [Dumitrescu](https://jocg.org/index.php/jocg/article/view/2940) do not impose the signed split and endpoint correction. No novelty priority or additional spectral consequence is asserted.

### Same-peak cancellation and the 59-label upper guard

At diameter one the signed-suffix argument bounds the actual balanced score when \(S-2\le627/10000\). The same summit constrains ascent and descent, so the proof does not maximize those two positive charges at incompatible summits. This gives a single directional bound on the sufficient strip, with no subdivision in the below-cap height. The exact 900-cell-per-median left-rule replay has minimum lower margin \(468914117/10^{12}\); a separate mesh and integral discretization certify \(222224473/500000000000>0\).

At \(S_*=219959/100000\) the exact 59-label arclength guard gives
\[
 c_{29}-F_{59}(1/S_*)=\frac{1172}{88052887085}>0,\qquad c_{29}=\frac{1682}{6785}.
\]
The exact crossing is \(20355/9254\). For larger \(m\) the smooth bound at this same perimeter is already below \(c_{30}\) by \(9292925800/351204659842379\). Thus no fixed-label count interpolation is extrapolated to another size.

### Exact closed middle chart

The chart requalifies 282 older bounds (279 prior raw, three exact mass-reguarded), replays 16 linked rows from the 61-label proof, and verifies 60 new matrices. Twenty new rows use direct signed integer products and the remainder use exact guarded integer limbs. There are no feasibility-only leaves in this patch. The independent sweep covers 29 real slabs and 363 rational interior atoms with zero gaps; all 30 boundary faces, with 522 rational atoms, pass separately. Removing the equal-share cover opens gaps, and both cells covering the new upper strip are certified.

The exact full replay yields strict least new-matrix margin 57039579173889686634287675145798299/319804951991909562536448536682268312207360. A separate direct signed-integer replay checks the four lowest new rows and the closest parent row, reproducing their exact values.

No high-chord polygon occupies the remaining perimeter band. The lower geometric strip therefore gives an actual nonnegative split.


## B.13.10. 57 labels


**Theorem.** Every convex cyclic-order labeled polygon in \(H_{28}\) has an actual nonnegative balanced split. Together with the earlier arguments the conclusion holds for every \(m\ge28\) and for the independent case \(m=2\). The unrestricted cases \(3\le m\le27\) are not settled here.

### Scope and primary sources

The claim is the actual balanced score in [Tomar, *Euclidean prices for tensors and graphs*, v5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), not ordinary MAX. Searches of the named conjecture and alternative phrasing involving Euclidean far chains, marked chords and discrete occupancy did not locate this fixed-label proof in the checked primary sources. Related [unmarked distance inequalities](https://jocg.org/index.php/jocg/article/view/2940) do not select an actual balanced split. This comparison is not a priority claim.

### The two perimeter cutoffs

The same-peak signed-suffix estimate in B.13.9 supplies the actual split for \(S-2\le627/10000\) at diameter one. Both exact quadratures of that proof are included; no size-conditioned improvement is needed here. For \(n=57\), the short-arc count interpolation and its exact guard at \(S_*=220377/100000\) give
\[
c_{28}-F_{57}(1/S_*)=\frac{526}{2943575589}>0,\qquad
c_{28}=\frac{1568}{6327}.
\]
The exact crossing is \(703/319\). The guard excludes \(S\ge S_*\); the preceding arclength bound at a different label count is not reused. The new endpoint is above \(2.2\), so the integer arithmetic is justified by the separately verified envelope through \(14/5\), not by changing a constant in an old domain assertion. Kernel bytes match that audit.

### Closure of the true middle chart

The stricter threshold accepts 271 previously verified raw bounds and three mass-reguarded old rows. Nineteen linked rows from the 59-label proof are rechecked, and 177 additional centered matrices validate exactly. Twenty new matrices are checked with direct signed products and the remainder with guarded exact integer limbs. No row is accepted by an infeasible-leaf mask.

The independent real-domain audit covers 35 closed slabs, 572 rational atoms, and all 36 vertical faces with 775 boundary atoms. Removing the equal-share edge leaves 35 gaps as a control. The new upper band uses the closed share intervals ending and starting at 47688, respectively; each was independently reproduced with direct integer products. Original and portable matrix replays agree on the minimum strict margin
\[
\frac{5294183784584461572863609376839201}
{251130550362991031568783758797807747596288}>0.
\]
Thus no high-chord polygon can occupy the remaining perimeter band. The lower strip supplies the nonnegative actual split. No spectral assumption or Boolean-complexity consequence changes.


## B.13.11. 55 labels


**Theorem.** Every convex cyclic-order labeled polygon in \(H_{27}\) admits an actual nonnegative balanced split. Combining with the already verified \(m\ge28\) theorem gives the balanced tail for every \(m\ge27\). The independent pentagon and heptagon cases remain in force. The unrestricted cases \(4\le m\le26\) are not claimed.

The assertion is [Tomar v5, Remark 10.5 and Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), not ordinary MAX. The checked related [unmarked perimeter bounds](https://jocg.org/index.php/jocg/article/view/2940) do not retain the marked split and the complete endpoint correction.

### Size-conditioned endpoints

At diameter one, the exact geometric proof supplies the actual split for \(S-2\le33/500\) when \(m\le28\). It retains the opposite cap's starting radical and the curved horizontal baseline, together with the per-occupied-count angular contribution on the far leg. The exact 850-cell trapezoid enclosure has minimum lower margin \(47883/10^{12}\), with independent directed left-rule margin \(21/(2\cdot10^{11})>0\). A separate left-rule computation restricted to \(m\le27\) gives \(8549/10^{12}\). This is not a uniform all-size lower strip.

For \(n=55\), the exact upper guard at \(S_*=220826/100000\) is
\[
 c_{27}-F_{55}(1/S_*)=\frac{774}{7147585555}>0,\qquad
 c_{27}=\frac{1458}{5885}.
\]
The crossing is \(1177/533\). Because the bound decreases with perimeter,
\(S\ge S_*\) is excluded from the high-chord class. The independently audited
integer lens envelope through \(14/5\) covers the implemented band.

### Exact real middle chart

There are 263 inherited raw bounds and two old rows whose mass guard is explicitly re-proved. Nineteen centered rows from the 57-label proof are rechecked, along with 124 new exact matrices. The first 20 new checks use direct signed integer products and the rest use guarded exact integer limbs. No row is accepted by a feasibility-only mask.

Separate arithmetic verifies 34 real slabs and 475 interior atoms, together with all 35 closed boundary faces and 677 boundary atoms. Removing coverage at equal share exposes 34 gaps. The two actual new upper extension tiles share the closed boundary at scaled share 47642, and their exact arithmetic is separately reproduced. The original exact replay and the portable flat replay agree on the positive minimum new-cell margin
\[
 \frac{535280945760886078641261894225065961}
 {3877176636257691324835668997148374445588480}>0.
\]
The chart excludes the remaining perimeter band. The size-conditioned lower strip completes this size; the conclusion for larger sizes uses the earlier proof.



## B.14. Every high-chord Euclidean heptagon has a balanced split

**Theorem.** Let $P$ be a cyclically labeled convex Euclidean heptagon, allowing the limiting degeneracies of convex boundary order. Put $D=\sum_{a<b}|p_ap_b|$, let $2W$ be its perimeter, and suppose $11D-126W\ge0$. Then some far triple of consecutive labels has a nonnegative *actual* balanced score $E_{\rm bal}$ for every assignment of its closer-cap ties. In fact, on that far chain the cap chord subtends $\sin(\theta/2)\le5/9$ everywhere the cap rays are defined. Writing $r_0+r_1$ for the length of its far chain, the same split has

$$ E_{\rm bal}\ \ge\ 2s_1+(r_0+r_1)/20,$$

where $s_1$ is the Crofton singleton weight of its middle far label.

This proves the heptagon case ($m=3$) of [Tomar v5, Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), including the non-strict high-chord boundary. The source already proves the seven-cycle-complement graph-tensor exponent by a different approach (§10.2, Theorems 8.6/8.12), so this is a result about the balanced-collapse conjecture, not a new tensor exponent. It does not settle the conjecture for general $m$.

The proof consists of a short geometric reduction and one explicit, exact quadratic certificate with 57 positive integer multipliers. The coefficient check has no floating-point arithmetic, sampled polygon, solver dependency, Gram approximation, or rounding assumption.

## 1. Cut notation and a pointwise viewing-angle bound

Use the half-Crofton normalization so the coefficient of a cyclic cut in each distance is its nonnegative cut weight. Index $i$ modulo seven. The cuts have smaller side a consecutive block of length one, two or three, and their weights are denoted $s_i,p_i,c_i$ according to that length and starting index. Write $C,P_2,S_1$ for the respective total weights of lengths three, two and one. Each nonconstant cut crosses two perimeter edges, so $W=C+P_2+S_1$. It contributes $j(7-j)$ times its weight to $D$ if its smaller side has size $j$. Consequently

$$H:=11D-126W=6C-16P_2-60S_1.$$

For the far triple starting at $i$ the cap endpoints are $L=p_{i-1}$ and $R=p_{i+3}$; to distinguish vertex notation from cut weights write $d_i=|LR|$. For any $X$ in the convex hull of the far triple, any line realizing its cut isolates $X$ from both caps. The half-Crofton mass of all lines isolating $X$ from both caps is $(|XL|+|XR|-d_i)/2$, by adding the first two distances and subtracting the third. Thus $|XL|+|XR|\ge d_i+2c_i$. The law of cosines gives

$$d_i^2=(|XL|-|XR|)^2+
             4|XL||XR|\sin^2(\theta/2)
       \ \ge\ (|XL|+|XR|)^2\sin^2(\theta/2).$$

So $\sin(\theta/2)\le d_i/(d_i+2c_i)$ whenever the denominator is positive. Also $d_i+c_i\le W$, since the cap chord does not cross this triple cut.

If $c_i>2W/7$, then $d_i/(d_i+2c_i)<5/9$, by $d_i\le W-c_i$. If $22c_i>9d_i$, then $d_i/(d_i+2c_i)<11/20<5/9$. It therefore suffices to exclude simultaneously

$$ 2W-7c_i\ge0,\qquad 9d_i-22c_i\ge0\quad(0\le i<7). \tag{*} $$

An all-collapsed polygon has $E_{\rm bal}=0$ and can be dealt with separately. Assume $W>0$ below.

## 2. Certificate excluding the entire residual in real Euclidean geometry

Suppose that (*) holds. Rotate the labels so $c_0=\max_i c_i$; this merely picks a canonical equivalent cyclic indexing. Put the 21 cut weights in the vector $w$, indexed first by length, then by start. For every pair of indices $a,b$, the linear form $\ell_{ab}(w)=|p_ap_b|$ is the sum of the weights of cuts separating $a,b$. All polynomial rows below are homogeneous in $w$.

Start with the following **42 nonnegative linear forms**, in the listed order:

1. The 21 entries of $w$.
2. $H$.
3. The seven forms $2W-7c_i$ in starting-index order.
4. The six forms $c_0-c_i$ for $1\le i\le6$.
5. The seven forms $9d_i-22c_i$ in starting-index order.

For a real Euclidean polygon, each of the following **1,148 quadratic rows** is nonnegative under these assumptions:

1. The 903 products of two of the 42 linear forms, including squares.
2. The three Ptolemy inequalities and one squared-quadrilateral inequality for each of the 35 quadruples $a<b<c<d$. The Ptolemy inequalities compare each product of opposite pair distances against the sum of the other two products. The squared row is
   \[
   \ell_{ab}^2+\ell_{bc}^2+\ell_{cd}^2+\ell_{da}^2
      -\ell_{ac}^2-\ell_{bd}^2=|p_a-p_b+p_c-p_d|^2\ge0.
   \]
3. The three triangle inequalities for each of the 35 triples, multiplied by $W$.

The exact coefficient list in reproducibility entry B16 specifies a sum of 57 of these rows with positive integer coefficients; all other rows receive coefficient zero. In the resulting homogeneous quadratic, **every** coefficient of a monomial $w_jw_k$ is a negative integer. The largest is $-1002$ and the smallest is $-407313$. As at least one $w_j$ is positive, this quadratic is strictly negative, whereas it is a nonnegative combination of valid rows. This contradiction rules out (*).

This step uses real Euclidean squared geometry, not just circular cut weights and Ptolemy.

### Exact replay

From this directory run:

~~~sh
python3 -O -B check_crofton_ellipse_farkas.py
~~~

The checker constructs the 21 binary cut generators, every linear distance and every allowed row from their mathematical definitions; it independently checks the $H$ and perimeter expansions and all 231 monomial signs. It takes only the row indices and positive integer multipliers from the certificate. Any numerical search used to discover the multipliers is not an input to the proof. Because $H\ge0$ is an allowed linear row, strict positivity of $H$ is not needed.

## 3. From the observer angle to the actual tied balanced score

Here are the details of the heptagon score estimate used in the last step. Let the selected far labels be $f_0,f_1,f_2$, with cap endpoints $L,R$. Denote its two far-side lengths by $r_0,r_1$ and the three singleton weights by $s_0,s_1,s_2$ in far order. Set $u_j$ equal to half the increase of $\delta=|fL|-|fR|$ along far side $j$. Ordered convexity gives $u_j\ge0$. The Crofton expansion of $J=I/2$ is

$$ J=4(r_0+r_1)+6(s_0+s_2)+2s_1-6(u_0+u_1). $$

For completeness, a singleton cut isolating a far label contributes 10 to $J$ per unit weight, an isolated consecutive pair inside the far triple contributes 4, and a cut splitting both far triple and cap contributes $-2$. The last class partitions according to the far side it crosses and has weights $u_0,u_1$. The two side lengths satisfy $r_0=s_0+s_1+p_1+u_0$ and $r_1=s_1+s_2+p_0+u_1$, with $p_0,p_1$ the contained pairs. These facts give the displayed form.

Use the conservative nearer-cap penalty obtained by summing the absolute cross-class differences of $\delta$, with coefficient $2/3$. This is the correction written using absolute cap imbalances. The printed formula uses magnitudes of the cap-distance imbalances, so this is its actual correction; the same bound would also be valid if a text extraction lost the outer absolute bars. If one or two far labels choose $L$, the conservative penalty is respectively $(8u_0+4u_1)/3$ or $(4u_0+8u_1)/3$; if all choose one cap it is zero. Equal values at ties can be put in any order within their block without changing the cross-class sum, so all choices are covered.

On the first side with unit tangent $v$ and unit rays $U_L,U_R$ toward the caps, the same identities have integral forms

$$ s_0=\tfrac12\int (1+v\cdot U_L)\,ds,\qquad
   u_0=\tfrac12\int v\cdot(U_R-U_L)\,ds. $$

On the second side replace the singleton by $s_2=\tfrac12\int(1-v\cdot U_R)\,ds$, with the analogous $u_1$. The elementary distance differentiation behind these formulas is valid almost everywhere. Substituting gives, after multiplication by three, a directional term bounded below by

$$21-\|aU_L-bU_R\|\quad\text{or}\quad21-\|aU_R-bU_L\|,$$

where $(a,b)\in\{(22,13),(20,11),(18,9)\}$ depending on that side's correction. In each case $a-b=9$ and $4ab\le1144$. Thus the bound from the angle is at least $21-\sqrt{81+1144\sin^2(\theta/2)}$. This is the branch-angle estimate applied to the actual $E_{\rm bal}$.

Section 2 gives a split with $\sin(\theta/2)\le5/9$ along both sides. Since $81+1144(5/9)^2=35161/81<(417/20)^2$, every unit of its far-chain length contributes at least $(21-417/20)/3=1/20$, and the middle singleton contributes the displayed $2s_1$. Vanishing sides have zero integral, and isolated coincidences with a cap do not change the estimate. The theorem follows.



## B.15. Every high-chord Euclidean nonagon has a balanced split

**Theorem.** Let $v_0,\ldots,v_8$ be cyclically labeled vertices of a convex Euclidean nonagon, including the limiting degeneracies of convex boundary order. Write $2W$ for its perimeter and $D=\sum_{a<b}|v_av_b|$. If

$$ H_4:=15D-288W\ \ge\ 0,$$

there is a consecutive four-label far block whose **actual balanced score** is nonnegative for every closer-cap tie assignment. With distinct vertices, some far block has strictly positive score for every such tie assignment.

This proves the nonagon case $m=4$ of [Tomar v5, Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), including the non-strict high-chord boundary. The proof uses the combined polarized viewing-angle bound in B.15.A and five exact finite quadratic certificates covering a short case split. No assumptions about numerical experiments, Fourier approximations, or approximate optimization enter the conclusion. The nonagon graph-tensor exponent is already known in the same source (§10.2); this is a result on the specific balanced-collapse conjecture, not a new exponent or a result for all $m$.

## 1. Crofton notation and necessary inequalities under failure

Let $s_i,p_i,t_i,c_i$ be the nonnegative Crofton weights of the cuts isolating a consecutive block of one, two, three, or four labels, respectively, starting at index $i$ modulo nine. The use of the half-measure normalization means the length of every chord is the sum of the weights of cuts separating its endpoints. A cut crosses two perimeter edges, so $W$ is the sum of all 36 weights. A cut with smaller side of size $j$ contributes $j(9-j)$ times its weight to $D$. Therefore the coefficient of its weight in $H_4$ is respectively $-168,-78,-18,12$ for $j=1,2,3,4$.

For each $i$, take far block $v_i,\ldots,v_{i+3}$ and cap chord length $d_i=|v_{i-1}v_{i+4}|$. The Crofton ellipse argument of B.14 gives, on each far side,

$$ \sin(\theta/2)\ \le\ \frac{d_i}{d_i+2h}, $$

where $h$ is the total weight of all cuts that separate **both** vertices of that side from **both** cap endpoints. The argument is that every such line separates the entire side segment from the two cap endpoints. Thus the Crofton triangle slack $ (|XL|+|XR|-d_i)/2 $ is at least $h$ throughout that segment, and the cosine law gives the bound. If the cap chord vanishes the viewing angle is zero almost everywhere; vanishing far sides do not matter.

The nonagon polarized estimate in B.15.A guarantees $E_{\rm bal}\ge(\text{far-chain length})/2000$ for every tie assignment whenever $\sin(\theta/2)\le19/35$ along the entire far chain. Therefore $8d_i\le19c_i$ suffices, using $h\ge c_i$ on all its sides. As $d_i\le W-c_i$, so does $27c_i\ge8W$.

Suppose, toward contradiction, that **each** split has some negative tie assignment. This forces for every $i$

$$ 8W-27c_i\ge0,\qquad 8d_i-19c_i\ge0. \tag{A} $$

We allow non-strict inequalities in the proof certificates. In the distinct-vertex case the same argument starting from a nonpositive assignment on each split also gives exactly (A), because the viewing-angle estimate is strictly positive whenever the far chain has positive length. The all-collapsed input has $E_{\rm bal}=0$, so in our contradiction argument we can assume $W>0$.

## 2. Five cases cover the whole possible remainder

Rotate the cyclic labeling to make $c_0$ a maximum. For this split, the three side masses $h_j$ have the form $c_0+b_j$ with

$$ b_0=p_0+t_0,\qquad b_1=p_1+t_0+t_1,\qquad b_2=p_2+t_1.$$

Indeed a cut whose side includes both endpoints of a chosen far segment and excludes both cap endpoints must isolate a consecutive sub-block of the four far labels. The formula lists every size-two or size-three such cut, in addition to the size-four cut. Choose a side $j$ where $b_j$ is smallest, with any minimizer at equality. If $8d_0\le19(c_0+b_j)$ then the uniform viewing-angle estimate would apply on each side. Thus any remaining case satisfies

$$ 8d_0-19(c_0+b_j)\ge0,\qquad b_\ell-b_j\ge0\quad(\ell\ne j). \tag{B}_j $$

Let $k$ be the number of far labels choosing the preceding cap $L=v_8$ in one bad assignment for split zero. The difference $\delta_r=|v_rL|-|v_rR|$ is nondecreasing in $r=0,\ldots,3$ in convex order. Because a tie has $\delta_r=0$, calculating as though the first $k$ labels choose $L$ leaves the penalty unchanged. In that calculation, for far side $r=1,2,3$, $N_r=\min(r(4-k),k(4-r))$ mixed pairs cross the side. Let $J=I/2$ be the charge-free signed score from the source. Then

$$4E_{\rm bal}=4J-3\sum_{r=1}^3N_r(\delta_r-\delta_{r-1}).$$

This is the exact absolute-imbalance definition in the rendered v5 source. Thus negative score for this branch implies

$$ 3\sum_{r=1}^3N_r(\delta_r-\delta_{r-1})-4J\ge0, \quad
  -\delta_{k-1}\ge0\ \ (k>0),\quad
  \delta_k\ge0\ \ (k<4). \tag{C}_k $$

We obtain the following finite covering:

- If the minimizing side is the middle side, take $(B)_1$.
- If the bad assignment has $k=0$ or $4$, use $(C)_0$ after reflection if needed, without a side premise.
- Otherwise the minimizing side is outer and $1\le k\le3$. Reflect the cyclic labels by $r\mapsto3-r\pmod9$ if needed so it is side zero, and take $(B)_0$ and $(C)_k$ for the resulting value of $k$.

Reflection preserves the maximality of $c_0$, swaps the two outer sides, and exchanges the names of the two caps. Thus these are exactly the five sufficient certificates one needs; no ordering assumption on any of the other eight far splits is made.

## 3. Each case ends in an exact coefficientwise contradiction

For each leaf take the 36 nonnegative weights, the single $H_4\ge0$ row, the nine first rows in (A), the eight maximality inequalities $c_0-c_i\ge0$ for $i>0$, the nine second rows in (A), and then the applicable (B) and (C) rows. Each is a nonnegative homogeneous linear form, and each product of two of them is a nonnegative homogeneous quadratic.

Other quadratic rows are the three Ptolemy inequalities for each quadruple, all three ways of designating disjoint opposite pairs in the squared Euclidean quadrilateral inequality, and the triangle inequalities multiplied by $W$. The squared row with square distances grouped as sides minus diagonals is the identity

$$|v_a-v_b+v_c-v_d|^2=
 |v_av_b|^2+|v_bv_c|^2+|v_cv_d|^2+|v_dv_a|^2
 -|v_av_c|^2-|v_bv_d|^2.$$

For one leaf the row pool also includes conditional negative-type quadratic rows with integer zero-sum vectors $z$. These are exact Euclidean facts in any dimension:
$-\sum_{i<j}z_i z_j |v_iv_j|^2=|\sum_i z_i v_i|^2\ge0$.
The checker verifies the zero-sum property of each vector before using it.

Each JSON certificate gives nonnegative integer multipliers for enough of these rows that **all 666 coefficients** of a monomial $w_u w_v$ in their combined polynomial are strictly negative. Since $W>0$, one square $w_u^2$ is positive and the combined polynomial is strictly negative. This contradicts its construction from nonnegative rows.

| Case | Artifact | Positive multipliers | Largest coefficient |
|---|---|---:|---:|
| Middle side | Certificate: side 1 | 96 | −849 |
| Same nearer cap | Certificate: branch 0 | 187 | −3410 |
| Outer side, $k=1$ | Certificate: side 0 branch 1 | 169 | −691012 |
| Outer side, $k=2$ | Certificate: side 0 branch 2 | 112 | −900 |
| Outer side, $k=3$ | Certificate: side 0 branch 3 | 110 | −766 |

In particular, this is not a proof using only circular cut metrics: it uses genuine Euclidean quadratic inequalities. The certificates are homogeneous, so the boundary case $H_4=0$ requires no approximation argument.

## Exact reproduction

Run both standard-library arithmetic checks from this directory:

~~~sh
python3 -O -B check_combined_polarized_balanced_angle.py
python3 -O -B check_nonagon_ellipse_residuals.py
~~~

The latter reconstructs every distance form, all permitted polynomial rows, the area-free cyclic cut count identities, and every coefficient from the selected multipliers. The numerical routine used to search for multipliers is not needed to read or verify the proof. The five leaves negate the supposition that each split has a bad tie assignment, which gives a **single split good for all assignments**, rather than a choice of split depending on each resolution of ties.


## B.15.A. Combining the charge with the radial norm

**Theorem.** Use the actual balanced score of [Tomar v5, Remark 10.5](https://hexagonmath.org/pdf/2612.00226v5#page=57) on any consecutive far chain of $m\ge2$ labels of a convex Euclidean $(2m+1)$-gon. If the cap chord subtends at most $60^\circ$ along that chain, then all admissible closer-cap tie assignments give

$$ E_{\rm bal}\ge \sum_{j=1}^{m-1} \frac{j(m-j)}{2m}|f_jf_{j+1}|\ge0. $$

This strengthens the polarized angle bound obtained by separating the two charges by adding the mixed-cap charge **before** taking the norm, not as a separate adverse norm bound. It is only a test for a selected split. It does not assert that all high-chord polygons possess such a split.

## 1. The signed derivative carries the mixed-cap charge exactly

Write $L,R$ for the preceding and following cap endpoints. Let $\delta(x)=|xL|-|xR|$, $E(x)=\nabla|xL|$, and $B(x)=\nabla|xR|$. The difference $\delta$ is nondecreasing on the far chain: for earlier $X$ and later $Y$, crossing diagonals of the convex ordered quadrilateral $L,X,Y,R$ give $|LY|+|XR|\ge|LX|+|YR|$. Degenerate boundary-order cases inherit the distance inequality by limits. At an exact radial tie, we may reorder the assignments within a tied vertex group without changing the charge, since all the tied differences are zero. Thus for any particular choice of tie assignments we may calculate the charge as if the first $k$ labels chose $L$ and the remaining labels chose $R$, where $k$ is their actual count. No change to the geometric chain is made.

The mixed nearer-cap penalty is $(m-1)/m$ times the sum of the nonnegative differences $\delta(f_v)-\delta(f_u)$ over index pairs $u\le k<v$. Across side $j$ the number of these pairs is
$$N_j=\begin{cases}j(m-k),&j\le k,\\ k(m-j),&j\ge k.\end{cases}$$
Put $q_j=(m-1)N_j/m$. If $\tau_j$ is the forward side tangent, the mixed penalty is exactly $\sum_j q_j\int (E-B)\cdot\tau_j\,ds$. The case $k=0$ or $k=m$ has no charge. Gradients are used only almost everywhere along positive-length sides, where all relevant distance functions are Lipschitz.

## 2. Polarize the complete combined functional

For the consecutive far chain the Crofton expansion of $J=I/2$ is:

$$J=m^2\bigl(|Lf_1|+\sum_j|f_j f_{j+1}|+|f_mR|\bigr)
       -\sum_{u<v}|f_u f_v| -m\sum_u(|Lf_u|+|f_uR|).$$

For each side write $x_j=j(m-j)$; the triangle inequality bounds the within-far sum above by $\sum_j x_j|f_j f_{j+1}|$. Forward and backward telescoping in the cap connector terms subtract the integral of $[m(m-j)E-mjB]\cdot\tau_j$ along side $j$. Combining this **linearly** with the exact mixed penalty before any estimate gives

$$E_{\rm bal}\ \ge\ 
\sum_j\int \left[m^2-x_j-
   \left\|(m(m-j)+q_j)E-(mj+q_j)B\right\|\right]ds.$$

Let $\eta=\|E-B\|=2\sin(\theta/2)$. The squared norm in this expression is exactly

$$ m^2(m-2j)^2+\bigl(m(m-j)+q_j\bigr)\bigl(mj+q_j\bigr)\eta^2.$$

This is valid for the underlying geometric chain, including any radial ties. Zero-length sides contribute zero; isolated cap coincidences on a nonconstant side do not affect its integral. If the caps coincide their coincident radial gradients give $\eta=0$ almost everywhere on any positive-length side.

## 3. Uniform 60° and a sharper exact nonagon test

Put $a=(m-1)/m$. Because $0\le q_j\le ax_j$, a pointwise sufficient condition for a nonnegative coefficient on side $j$ is

$$ \eta^2\le
 \frac{2m^2+x_j}{m^2(1+a)+a^2x_j}. $$

Indeed, squaring the desired comparison with $m^2-x_j$ gives the numerator after a common factor $x_j$ is canceled. The displayed cutoff increases with $x_j$, since differentiating yields a positive numerator proportional to $1+a-2a^2=(1-a)(1+2a)$. It is greater than $1$ for every side and every finite $m$. When $\eta\le1$, the squared gap between $m^2-x_j$ and the norm is at least $x_j[m^2(1-a)+(1-a^2)x_j]\ge m x_j$. The sum of the two nonnegative square roots in this gap is at most $2m^2$, proving the theorem's $x_j/(2m)$ lower bound.

For $m=4$, the two outer sides allow $\eta^2\le112/95$ and the middle side allows $\eta\le12/11$. In particular the exact rational test $\sin(\theta/2)\le19/35$ works on every side: $361\cdot95=34295<34300=28\cdot35^2$. It gives the quantitative bound $E_{\rm bal}\ge (\sum_j|f_j f_{j+1}|)/2000$: for the outer sides the squared gap at $\eta=38/35$ is $3/196$, so their unsquared gap exceeds $(3/196)/26>1/2000$. The middle-side gap is $12-11(38/35)=2/35>1/2000$.

Via the Crofton ellipse inclusion in B.14, selecting a nonagon far cut with weight $c$ and cap chord length $d$ is therefore sufficient whenever $8d\le19c$, including whenever $c\ge8W/27$. In every $m$, $d\le2c$ or $c\ge W/3$ is likewise sufficient. None of these consequences alone supplies a global selection rule in the high-chord class.

