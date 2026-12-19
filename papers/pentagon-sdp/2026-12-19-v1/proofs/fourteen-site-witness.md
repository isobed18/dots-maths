# The rational fourteen-site pentagon witness

This proof supplies the upper endpoint in the two public pentagon SDP notes. It is an all-long-pair witness. See the [exact arithmetic replay](../repro/check-c5-14-ordinary.py).

**Witness.** There is a triangle-free link cone on fourteen unit radial sites, with a common angle in $(\pi/2,\pi)$ and rational distances, whose distance table is not pointwise dominated by any ordinary SDP table at the original capacity. This independent obstruction also persists under small independently varying link angles.

Blow up a five-cycle to groups of sizes $m=(2,3,3,3,3)$, joining every pair of sites in adjacent groups and no other pairs. Let all link angles give unit-radius chord $17/12>\sqrt2$; every distinct nonlink distance is two. The link graph is triangle-free, and every circuit has length at least $2\pi$, so its Euclidean cone is CAT(0). Write $A$ for the five-cycle adjacency matrix and $t=7/12$. For fixed group masses, the minimum of the quadratic form of $M=2J-D$ splits each group uniformly, reducing to
$$
M_0=\operatorname{diag}(2/m_i)+tA.
$$
The capacity can be computed throughout the common-decrement band $7/12\le t\le2-\sqrt2$. At a minimizer, a support of at least four contains an induced four-site path, on which the tangent $(1,-1,1,-1)$ has energy at most $3-6t<0$. A three-site two-edge path with center of diagonal $2/3$ is excluded by tangent $(1,-2,1)$, with energy at most $13/3-8t<0$. If the path center is the exceptional group of diagonal one, both leaves have diagonal $d=2/3$; stationarity forces equal leaf masses $y>0$, and the center-minus-leaf row difference is $(1-t)x+(2t-d)y>0$ for center mass $x>0$, again impossible. Every remaining three-site support is an edge and an isolated site. Lowering all its diagonals to $d$ gives energy at least $d(d+t)/(3d+t)$, by first splitting the adjacent pair equally and then optimizing the two resulting blocks. This bound is attained on the groups $(1,2,4)$ and $(1,3,4)$, which avoid the exceptional group. Supports of at most two have energy at least $1/3$, strictly larger since $t<d$. Thus $\lambda=d(d+t)/(3d+t)$ throughout the band. At $t=7/12$ we obtain $\lambda=10/31$ and $\mathcal C=104/31$ exactly, with masses $(8,8,15)/31$ on groups $(1,2,4)$.

Let $r=(9,20,16,16,20)$ and
$$
Q=\operatorname{diag}(r)\left(\tfrac58 I+J-A\right)\operatorname{diag}(r).
$$
The middle matrix is positive definite: on the constants its eigenvalue is $29/8$, and on their complement its smallest eigenvalue is $(9-4\sqrt5)/8>0$. Its off-diagonals are zero on short pairs and one on long pairs; this is a rational variant of the classical pentagon semidefinite witness (cf. [Lovász, 1979](https://doi.org/10.1109/TIT.1979.1055985)). Lift $Q$ to $Z_{ia,jb}=Q_{ij}/(m_i m_j)$ on the fourteen sites, including diagonal. Then $Z$ is PSD and entrywise nonnegative. Direct sums give
$$
S=\langle Z,J\rangle=39357/8,\quad
\langle Z,M\rangle=37271/24,\quad
\frac{\langle Z,M\rangle}{S}=\frac{37271}{118071}<\frac{10}{31}.
$$
Equivalently $\langle Z,J-2D/\mathcal C\rangle<0$. If an ordinary SDP table dominated $D/\mathcal C$, its centered matrix would be PSD and entrywise no greater than $J-2D/\mathcal C$, contradicting these inequalities. This supplies explicit nonnegative unordered weights $Z_{uv}$ for $u<v$: the ordinary objective is at most $S/4$, and the geometric score exceeds that bound by $25309/4992$ at the displayed weight scale. This is not a claim about a coherent spectral table.
