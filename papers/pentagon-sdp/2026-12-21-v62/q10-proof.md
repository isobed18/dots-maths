# Terminal B1 and D omission (q10)

For E13 in a hypothetical non-SPN minimum trim, let q be the terminal law
with omitted B1 (site 1) and D (site 3). Use the normalization and contact
rules of the main text. Both residual entries are positive: with either
omitted entry exact, deleting the other gives an exact kernel with at most
one omitted coordinate. Orient that coordinate nonnegative and translate
along the kernel to prove a PSD deletion.

A retained B1–C link exists because three A terms are insufficient. By
symmetry use C2. Its exact witness x is earlier than q. The checker
`check-q10.py` takes the 90 oriented endpoint forms, inserts the degree-four
floors, and removes common zero coordinates: 148 earlier support and
sign rows. Applying the mixed C/F omission exclusion of v30, the
retained-edge witness conditions, and the necessary B1-row increase gives
396 residue/sign rows on masks 244, 496 and 500. These imply that x fills
A and C; for z=q−x the A entries are nonpositive and the other B
entries are nonnegative. If x_D>0, the F entries of z are nonnegative
and at most one C entry is negative. These sign inequalities are weak.

Write $p=x_D$, $v=x_1$, $L_i=x_i-q_i$ on A,
$L=\sum_A L_i$, $P_B=\sum_{B\setminus\{1\}}z_b$,
$P_F=\sum_F z_f$, and $Z_C=\sum_C z_c$. Put $a=293/500$.
The exact C equations give
$$
2z_c=U_{cD}p+U_{c1}v-\sum_{b\ne1,\ b\in B}U_{cb}z_b.
$$
Substituting into the change at B1 from exact to charged yields
$$
0<g_q(1)\le a^2p-(2-a^2)v-\sum_A U_{1i}L_i.
$$
Thus $p>0$, $v\le k p$ with $k=a^2/(2-a^2)$, and the
weighted loss would have to be less than $a^2p$.

Since $x_D>0$, its D row is exact. The F rows at q are exact even
if some F at x is omitted:
$$
2z_f=\sum_A U_{fi}L_i+U_{fD}p-g_x(f),\qquad
2p+g_q(D)=\sum_{j\in C\cup F}U_{Dj}z_j.
$$
Insert the C and F identities and discard nonpositive terms. This gives
$2p\le2a^2p+a^2(v+L)$, hence $L\ge Qp$ with
$Q=2/a^2-2-k>0$.

Exact A row changes give
$m:=\max_i L_i\le(a/2)(P_B+P_F)$.
The charged B1 row at q gives $\sum_A U_{1i}\ge2-2a$ because the C
terms supply at most $a$ and each A mass is at most $1/2$. Therefore
$$
\sum_A U_{1i}L_i\ge a L-(5a-2)m.
$$

* If $Z_C\ge0$, equal mass gives
  $P_B+P_F=L+v+p-Z_C\le L+(1+k)p$.
* If $Z_C<0$, at most one C entry decreases. Its equation gives
  $-Z_C\le aP_B/2$; the positive C mass is at most $a(p+v)/2$.
  The D row gives $P_F\ge f p$, where $f=2/a-a(1+k)/2$.
  Equal mass now gives
  $(1-a/2)(P_B+P_F)\le L+(1+k-af/2)p$.

In both cases substitute the indicated upper bound for $m$, then
$L\ge Qp$ using the positive coefficient of $L$.
The resulting margins above $a^2p$, divided by $p$, are
$28004354947921/60673121500000$ and
$5624737724050201/21447948450250000$.
Both are positive and replayed by the checker. This contradicts the B1
row bound, proving the q10 exclusion.
