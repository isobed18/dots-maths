# Supplementary proof of the E3 ordinary comparison theorem

20 December 2026. All sections concern the physical matrix and original capacity defined in the preprint. An omission set, a positive residual support and a tangent sign cut are different masks. Section scopes below are complementary; no numerical solver is required by the companion exact replay.

## The four other twin-filled representatives

Use the initial E3 sign screen. Distinct normalized zero laws, with common total 1/λ and each active mass at most 1/2, order strictly by decreasing twin coordinates 9 and 10; these are active at every earlier law. If K is not SPN, each law omits at least two sites, and any law with exactly two omissions has both residuals strictly positive, by [Shaked–Monderer, Lemmas 3.1–3.2](https://arxiv.org/html/1604.02172v3). A fully zero residual also implies SPN: use its null vector to center onto the zero-sum tangent, where the E3 wall bound gives at most one negative eigenvalue, and apply [Zhou, Lemma 5.4](https://arxiv.org/html/2611.38525v3#S5.SS1).

For a terminal law q omitting a degree-four v with positive residual, all four genuine edges incident to v survive the trim: each coefficient is at least 2−3A=.242 for A=.586. [Dickinson–Hildebrand, Corollary 25](https://optimization-online.org/wp-content/uploads/2014/04/4315.pdf) forces a zero law exact at both ends of each such edge with an active endpoint. For a selected edge v–j, this witness is an earlier law x because q is not exact at v. Enumerate all earlier omission masks o and oriented secant sign charts (including common omitted coordinates deleted), retaining broad residual support o without v,j. If this support is empty, the full-null argument already suffices; if o has cardinality two, neither witness endpoint can be omitted. No strict lower bound on other residuals is used. The integer interval contractor uses the active/exact row constraints Mx=Mq=1 at their respective exact sites, copositive inequalities elsewhere, mass equality, a rational Rayleigh lower bound on total mass, and exact tangent cut tests. The finite search is quotiented by actual graph automorphisms preserving the component and relevant labels. Interval deletion and mass bounds are outward.

| Terminal omission mask and labels | Positive residual v excluded | Canonical charts before/after interval contraction |
|---|---|---|
| 5 = {0,2} | 2 | 279 / 0 |
| 18 = {1,4} | 1; 4 | 26 / 0; 27 / 0 |
| 34 = {1,5} | 5 | 246 / 6 across all witnesses |
| 42 = {1,3,5} | 1; 3; 5 | 299 / 0; 288 / 0; 246 / 0 |

For mask 34 retain the mandatory edge 5–9. Only earlier omissions 80={4,6}, with oriented signs 212 or 468, survive. The twin swap 9↔10 preserves these chart labels. For each such sign, normalize the positive and negative masses of the nonzero secant z=q−x separately to sum one. At the coarse bound box, use directed variables T_ij=U_ij·|z_j| and the linear bounds lo_ij·|z_j|≤T_ij≤hi_ij·|z_j|. Exact/inequality row subtraction gives homogeneous linear necessary conditions. Nonnegative integer row combinations contradict them on [0,1] for each coordinate and product. Exact gaps are 243828864078000 and 36854069330000 (32 and 35 rows), respectively. The code verifies the multipliers without any optimizer.

These four terminal representatives and their automorphic copies are closed, with the remaining representatives covered in the other sections.

## Representative 9: the two end omissions

Let \(M=2I+U\) be a genuine minimum trim of the original physical data at fixed simplex capacity \(\lambda\), and let \(K=M-\lambda J\). Under non-SPN, let \(q\) be the terminal inverse-one law omitting exactly \(0,3\). Its residual \(b=Kq=Mq-\mathbf1\) is positive at both omissions and zero elsewhere. Omission of degree-four site 0 forces every genuine edge there to be retained, including 0–1. By Dickinson–Hildebrand Corollary 25 there is an earlier law \(x\) exact at 0 and 1, since \(q\) is not exact at 0. Its residual \(a=Kx=Mx-\mathbf1\) is confined to its omissions and avoids the two witness endpoints. The strictly decreasing-9/10 wall orientation, support degrees, edge floors and exact outward intervals leave 45 canonical charts from 135. The companion replay checks 38 integer Farkas certificates in the ordinary lifted contact and secant-product relaxation (2,810 positive multipliers; minimum gap 17,795,431,280,816). These certificates are checked directly, without any numerical optimizer.

The seven surviving charts have earlier omission \(O\) and oriented sign mask \(s\) as follows. Both earlier residuals are positive, by the two-omission criterion.

| \(O\) | \(s\) | outward minimum of \(q_j,\ j\in O\) | signed upper cap | adverse profiles / walls |
|---|---:|---:|---:|---:|
| {2,5} | 244 | .252802 | .680500 | 88 / 148 |
| {5,6} | 118 | .231556 | .743000 | 90 / 150 |
| {5,6} | 244 | .282030 | .743000 | 90 / 152 |
| {5,6} | 246 | .232474 | .743000 | 86 / 150 |
| {2,7} | 244 | .282030 | .743000 | 90 / 152 |
| {2,7} | 436 | .231556 | .743000 | 90 / 150 |
| {2,7} | 500 | .232474 | .743000 | 86 / 150 |

Set \(\tau=a^Tq=b^Tx>0\) and \(N=(ab^T+ba^T)/\tau\). Positivity holds since \(q\) fills \(O\) and \(a\) is positive there. The two supports of the residuals are disjoint, \(N\ge0\), and \(P=K-N\) kills both \(x\) and \(q\). For any affected genuine edge \(j-i\), with \(j\in O\) and \(i\in\{0,3\}\), its new coefficient in \(M-N\) is nonnegative: \(\tau\ge b_i x_i\), where \(x_i>0\), and the degree-four omitted row \(j\) gives \(U_{ji}x_i\ge 1+a_j-3A/2>a_j\), with \(A=.586\). Hence \(N_{ji}\le a_j/x_i<U_{ji}\). Untouched genuine entries keep all certified interval lower bounds; only affected genuine entries may now use lower zero. The genuine upper bound in every retained chart remains \(A\).

Each \(j\in O\) has at most one nongenuine destination in \(\{0,3\}\). Since \(b_i\le 2A-1=.172\) for each degree-four omission, the total synthetic subtraction is at most
\[
\frac{.172\sum_{j\in O}a_j}{\sum_{j\in O}a_jq_j}
\le \frac{.172}{\min_{j\in O}q_j}.
\]
This is strictly below the chart cap in the table. For each orthant and each coordinate wall, form the outward tangent polytopes: genuine crossing entries at \(A\), same-sign entries at their surviving lower bounds, and synthetic same-sign entries ranging over the nonnegative subtraction simplex (synthetic crossing entries erased for a lower bound). The vertices are zero and one marked subtraction at full cap. Exact integer Bareiss tests yield the wall counts in the table, and no connected component contains a pair of antipodal sign masks. The physical genuine upper bound \(2-\sqrt2<A\) and strict synthetic cap margin allow multiplying the off-diagonal part by \(1+\varepsilon\) with \(\varepsilon>0\) sufficiently small, without leaving these outward bounds. A tangent subspace of dimension two with nonpositive energy before scaling would become strictly negative after scaling; its unit circle would connect antipodes through the adverse wall graph. Thus the original \(P\) has strictly positive second tangent eigenvalue.

The nonzero tangent vector \(x-q\) is a kernel of \(P\); hence the full tangent is positive semidefinite. The kernel vector \(x\) has nonzero total, so centering an arbitrary vector along \(x\) shows \(P\succeq0\). This is the desired ordinary comparison at original capacity, including restoration of the original genuine entries via nonnegative slack. The proof makes no path-strengthened or other-terminal claim.

## Representative 10: paired-witness closure

This packet is one branch of the ordinary finite Gram-comparison proof. It closes the terminal omission set \(\{1,3\}\), bitmask 10, in the eleven-site E3 triangle-free radial graph. The adjacency masks, in the label order \(0,\dots,10\), are
\[
(114,389,1546,404,1545,1793,1793,1546,106,244,244).
\]
The automorphism \((3,8,5,0,4,2,7,6,1,9,10)\) maps this set to bitmask 257. Nothing in this packet certifies another terminal orbit or an arbitrary metric.

## Reproduce the certificates

Keep the following six files together: `q10-replay.py`, `SOURCES.json`, `RECEIPTS.json`, `AUXILIARY.json`, `final-replay.py`, and `FINAL-RECEIPTS.json`. Then run

```console
python q10-replay.py
```

The wrapper uses the Python standard library and Node.js, not an LP solver. It regenerates the raw witness support/orthant census, verifies all integer duals, reruns the exact signed walls and third-witness chart exclusions, and checks the four final charts. For a quick separate check of those four, run `python final-replay.py FINAL-RECEIPTS.json RECEIPTS.json`. The legacy key `four-unresolved.json` in `RECEIPTS.json` names the four inputs of that last stage; it is not a list of cases remaining after the combined replay.

## Reduction and final check

Under the common E3 contradiction setup let \(K=M-\lambda\mathbf1\mathbf1^{\mathsf T}\), with \(M=2I+U\), and normalize a law \(p\) so the exact raw contact is 1. Let \(q\) be terminal with omissions \(1,3\); both residuals are positive under the non-SPN hypothesis. Mintrim leaves its incident edge 1–2 positive, so Dickinson–Hildebrand's witness criterion supplies an earlier law \(x\) with exact contacts 1 and 2. On \(q-x\), both twins 9,10 strictly decrease in the canonical orientation, while both 2 and 7 strictly increase by their contact equations. An earlier law supported inside the terminal support would be extendible beyond the terminal point with zero energy, so that case is absent. The earlier signed wall and residual-trimming steps, including the genuine third-witness branch, are part of the replay.

The split between the first signed cases can be checked independently as follows. If the earlier residual avoids 1, 3, 5 and 6, the two-law outer product modifies genuine edges and at most one synthetic 0–3 or 1–4 edge. Both synthetic patterns have a strict .840 signed envelope; a uniform bound on the actual synthetic sum is .172/(1/.586−1.5). The signed walls and strict diagonal reserve forbid a two-dimensional nonpositive tangent subspace. With a two-law kernel the repaired principal is PSD. For the conditioned signed envelopes, the same argument uses the chart's retained genuine bounds and certified residual-ratio bounds instead. The lone earlier support with only residual 3 uses the actual deletion of 3: every mixed sign of the remaining omitted pair is strictly positive by the principal sign-wall test, so a negative direction could be oriented and translated along the earlier law to contradict copositivity.

In the three shared-omission cases, both laws omit 3 and have positive residual there. The corrected principal with 3 deleted only needs the two synthetic 1–B entries (B={5,6}); each is at most .004271 by exact homogeneous contact inequalities. Its strict signed-wall envelope rules out a two-dimensional nonpositive tangent subspace and leaves only the span of the two laws in the full principal kernel. The original zero laws omitting 3 are exactly the two endpoints: mixed convex combinations have positive cross energy, while exterior combinations have a negative exclusive coordinate. The mandatory retained edge 3–2 must therefore have a third law positive at 3 and exact at 2,3. The complete three-law sign/contact scans have zero surviving records (476 outer comparisons in the first case, and no candidates in the other two after the necessary pair scans).

The final contact system may add the following redundant exact-row bound for a group of neighboring labels S, with b_j the outward edge upper bound. From M u=1 in that exact row and (U_ij−b_j)(1−2u_j)≤0,
    Σ_{j∈S} U_ij + 4u_i + Σ_{j∈S} 2b_j u_j + Σ_{j∉S} 2U_ij u_j ≤ 2 + Σ_{j∈S} b_j.
The last sum ranges over genuine neighbors outside S. All lifted variables and both sign-oriented cuts are bound to the preceding chart records in the exact replay.

The census reduces 288 raw records to 135 interval charts. The first integer duals exclude 91. Signed repairs and contact reductions leave four of the 44 survivors for the final stage. For a group of crossing edges \(G\) in its oriented sign cut, we certify a necessary lower bound \(\sum_{e\in G}U_e>t\) by testing the outward tangent matrix for positive definiteness at every vertex of the sliced box
\[
W_e^-\le U_e\le W_e^+,\qquad \sum_{e\in G}U_e=t.
\]
Other crossing entries take their upper endpoints and same-sign entries their lower endpoints. A point of smaller group sum can be saturated to the slice; each such increase only lowers the form on the prescribed orthant. Every slice vertex is an endpoint in all but at most one coordinate. Thus the strict PD argument applies to every smaller group sum, and the LP may use the conservative non-strict lower bound \(t\).

| Earlier omission | Positive residual | Cut mask | Cap rows | Exact slice vertices | Final Farkas leaves |
|---|---:|---:|---:|---:|---:|
| 96 | 96 | 244 | 81 | 4,037 | 19 |
| 96 | 96 | 500 | 95 | 4,660 | 1 |
| 98 | 96 | 244 | 102 | 4,204 | 7 |
| 98 | 32 | 244 | 102 | 4,204 | 7 |

Every leaf takes an integer nonnegative combination of outer linear constraints. For \(Az\le b\) and \(0\le z_j\le1\), a positive exact value
\(\sum_j\min(0,(YA)_j)-Yb\) for \(Y\ge0\) is incompatible with feasibility. The tree splitter uses covering closed child intervals; no unresolved leaf is omitted. This excludes all witnesses for the terminal case.

Reference: Peter J. C. Dickinson and Roland Hildebrand, [Considering copositivity locally](https://optimization-online.org/2014/04/4315/), Corollary 25. For the single-deletion SPN step see Naomi Shaked-Monderer, [SPN graphs: when copositive = SPN](https://arxiv.org/abs/1604.02172), Lemma 3.1.

## Original-principal translation for one path residual

**Scoped statement.** Let `M=2I+U`, let λ be the original simplex minimum, and let `K=M−λJ` be copositive. Suppose a zero law omits exactly {0,8} and one or both of {9,10}, and has a single strictly positive residual, at one of {0,8}. Then the original principal obtained by deleting that residual site is PSD, giving ordinary SPN at the original λ. The graph reflection `0↔3, 1↔8, 2↔5, 6↔7` gives the corresponding result for {1,3}. This statement does not assert that every law has a singleton residual, does not impose a path constraint, and does not cover two positive A residuals or positive residuals at both an A vertex and a twin.

## Sign-wall reduction

The exact outward cap form keeps every crossing at A, sets the same-sign entries to zero, and has diagonal 2. It lower-bounds physical energy in the named orthant. Fully labeled integer tangent tests give 70 adverse profiles and 114 deletion walls, with two complementary components of size 35. The component containing mask 116 gives both twins negative. Any physical nonzero nonpositive tangent direction has a genuine nonzero crossing product: otherwise the positive diagonal and nonnegative same-sign products would give positive energy. Consequently the outward cap is strictly negative for every compatible assignment of its zero coordinates. Flipping tied bits therefore stays inside one component, so the twin signs are strictly equal and can be taken negative. The checker independently verifies the wall counts and the graph reflection.

Normalize the law by λ, so active rows are 1 and every active mass is at most 1/2. Every omitted degree-four site requires all four neighbors active, with each incident coefficient at least k and their sum at least 2. Write d for the deleted residual site and b for the other omitted A site. In the original d-deleted principal the law is a true kernel. It suffices to exclude mixed profiles with b positive and twins negative, including tied assignments. After inserting the mandatory same-sign floors and screening by full tangent PD, the only candidates are masks 436, 468, 500 for d=0, and 181, 213, 245, 247 for d=8.

## Contact bounds

Let `P=u1+u3` and `z=1/A−1`. Define Z as the total of the five genuine coefficients from {1,3} to N, namely 1–2, 1–7, 2–3, 3–4, 3–7. The missing row 8 has neighbors {1,3,5,6}; since `u5,u6≤1/2`, it gives `P≥z`.

* If both twins are omitted, `u5=u6=1/2`, and all N masses are at least `(1−AP)/2`. Summing the active rows 1 and 3 gives `Z≤4(1−P)/(1−AP)≤4(2−1/A)/A<2.005`.
* If only twin 9 is omitted, let `v=u10`. All N masses are at least `(1−A(P+v))/2`. Write T for the total of the five active-twin links to N and W for its subtotal to 5,6. The active rows 1,3 and 10, separately and summed, give
  `Z≤4(1−P)/(1−A(P+v))`,
  `T≤2(1−2v)/(1−A(P+v))`, and
  `Z+T≤(6−4(P+v))/(1−A(P+v))`.
  Since `u5+u6=1−vW/2`, the omitted row 8 strengthens to `P≥z+vW/2`. The contact box `P∈[z,1], v∈[0,1/2]` uses these four bounds; omit the W constraint on boxes whose v-lower endpoint is zero.

All denominators are positive (at worst `1−3A/2>0`). On a rectangle `[Plo,Phi]×[vlo,vhi]`, use `(Plo,vhi)` for Z, `(Phi,vlo)` for T, and `(Plo,vlo)` for Z+T. The needed monotonicities follow by differentiating these linear-fractional expressions. For W use `2(Phi−z)/vlo` if `vlo>0`. Round every upper bound outward to the next multiple of 1/1000.

## Exact vertex and sign-cone replay

Only crossing entries are raised; only same-sign entries are lowered. At the remaining omitted degree-four site b, the n same-sign edges have sum at least `2−(4−n)A=(n−1)A+k`; lower monotonically to that sum, whose vertices are n−1 entries A and one k. This bank is disjoint from the crossing banks. For the crossing part in the one-twin case, use disjoint banks Z, W, T−W restricted to crossing entries. Enlarge each to the outward rectangle bounds and raise their total to the smaller of its joint cap and the sum of attainable bank maxima. This can always be done coordinatewise under the bank caps: the last two banks have only a joint T cap. On the resulting section, the first bank also has the lower bound “chosen total − T” (or zero). Partition each bank total at multiples of A. At fixed total, a bank has vertices with some caps A, one possible fractional entry, and all other entries zero. Each such pattern is affine in its total on its interval. With the total of all three banks fixed, all cell vertices are two-bound intersections; ranging over these and bank patterns covers the section by convexity. The both-twin case has just one marked crossing bank with cap 2.005.

For each resulting corner the checker subtracts `10⁻⁶ I` and proves positivity on its **designated sign cone**, not on the unqualified tangent. Normalize positive and negative masses to +1 and −1. On any nonempty face eliminate one coordinate of each sign; the exact affine Hessian and stationary law are computed by integer fraction-free elimination and adjugate back substitution. If the entire affine Hessian is PD, feasible stationary gradients on an active face certify its global constrained minimum by convexity. Otherwise the checker examines all nonempty faces. An indefinite affine Hessian cannot support an interior minimum of that face; if a singular PSD case ever occurred the checker would abort. Out-of-orthant stationary points do not certify anything but cannot minimize in that face. The arithmetic uses integers or exact rationals; all accepted upper cell bounds were rounded outward. A split replaces one closed interval by two closed intervals meeting at its exact rational midpoint on the 1/1000 grid, giving full coverage.

Replay with `node check-e3-sole-A-twin-translation.cjs`. Both twins omitted: 224 positive corners across the seven masks. Exactly one twin omitted: 79 accepted leaves, 72 bisections, maximum depth 10, and 9,361 successful corner tests including tests performed before bisection. Those are 79 accepted boxes, not 86. The listed counts are for the seven remaining mixed masks, not every preliminary graph cut.

The actual d-deleted principal is now PSD: a negative vector could be centered by the principal kernel into the zero-sum tangent without changing energy. Orient it so both twins and the other omitted A coordinate are nonnegative, then translate along the law to make it entrywise nonnegative while preserving negative energy, contrary to copositivity. Apply Shaked–Monderer Lemma 3.1.

**Primary tools only.** Shaked–Monderer, [SPN graphs: when copositive = SPN](https://arxiv.org/abs/1604.02172), Lemmas 2.10 and 3.1; Dickinson–Hildebrand, [Considering copositivity locally](https://optimization-online.org/wp-content/uploads/2014/04/4315.pdf), for the separate framework of minimum-trim edge witnesses. No such witness assertion is needed for the scoped statement.

## Representatives 513 and 522: one-twin signed repair

## Common argument

Use the minimum genuine trim at the original simplex capacity, with raw matrix M=2I+U and K=M−λ11ᵀ. Normalize law masses by λ. Write x for the earlier law and q for the terminal law; g_x and g_q are the nonnegative contact residuals Mx−1 and Mq−1. The common total mass makes these Kx and Kq. The tangent wall orders distinct laws by both twins; hence an earlier law fills both. The mandatory genuine edge w–v incident to an omitted degree-four path site w with g_qw>0 has a witness exact on both its endpoints and active on at least one. Its law is earlier because q is not exact at w. The selected edge is fixed by the stabilizer of the terminal omission mask: the induced path W=(0,1,8,3) has only identity or reversal, and reversal does not preserve either named mask.

Take T=xᵀKq=qᵀKx. For the positive-residual cases below T>0, as follows from the contact identities. With disjoint earlier source set H_x and terminal residuals, use
    N = (g_x g_qᵀ + g_q g_xᵀ)/T.
Then P=K−N has both x,q in its kernel. A degree-four earlier omitted source i satisfies g_xi≤U_ij x_j on any genuine edge ij, since the other three normalized contributions are at most 3A/2<1. As g_qj x_j≤T, the genuine entries of U−N stay in [0,A]. For the changed path rows of q, exact contact after correction and nonpositive nongenuine edits guarantee their own four genuine floors: any three contributions are at most 3A/2, each neighbor mass at most 1/2, hence each remaining genuine coefficient is at least 2−3A=.242. For unchanged incident edges at earlier omissions the original .242 floors still apply. On the slice z9=0 the only synthetic edits visible come from a path row of q and an earlier source i. They have simultaneous amplitudes
    (g_qw/q_i) θ_i,       θ_i=g_xi q_i/T,
with sum θ_i=1. Split the synthetic entries as a convex combination of single-source corners. In each sign orthant, a negative synthetic entry is paid only when both endpoints have the same sign; a true crossing is bounded from below in quadratic energy by putting its genuine coefficient at A. Sign reversal fixes the remaining twin bit to zero and leaves 512 cases. Exact Bareiss determinants certify strict positivity of the lower forms on the zero-sum slice; the convex combination remains positive there. Since x−q has zero sum and nonzero coordinate 9, and P kills x−q, subtract its multiple from an arbitrary tangent vector to reach z9=0 without changing energy. Then center an arbitrary vector using q. Thus P is PSD, and N≥0 proves SPN at the same λ.

## Mask 513: {0,9}

If at most one of the two omitted residuals is positive, Lemma 3.2 gives SPN. Otherwise use the retained edge 0–1. All 556 exact canonical interval charts are regenerated; 323 base Farkas exclusions leave 233 outer charts and 224 which can witness 0–1. Earlier residuals are degree four, avoid 0 and 1, and all lie in the q support. T>0 since g_q9>0 and x9>0. The only synthetic sources in the 0 row after deleting9 are 2,7,8. Across the 168 eligible coefficient conditions, certify 164 cap inequalities globally on their contact box and 4 after rational bisection, with exactly 13,6,6,6 disjoint-interior proof leaves. Directed rounded McCormick rows are outward; split partitions use shared endpoints, and the verifier confirms both children at every split. Every Farkas leaf is checked using an integer lower bound over the unit box; the smallest margin is 320490848279. Check the 20 support-specific singleton corners across all 512 signs (10,240 exact determinants). No chart is assumed feasible.

## Mask 522: {1,3,9}

Twin-only residuals close by the weighted guard. The purely single positive W cases are already the scoped actual-principal translation for a mixed pair with one twin omitted. The other possibilities are g_q-support masks 10, 514, 520 and 522. Use w–8 with w=1 whenever g_q1>0 and w=3 otherwise. For 10, 514 and 522 earlier residues all lie in H={2,4,5,6,7}; for 520 there may additionally be g_x1>0. In this latter case x1=q1=q9=0, so route the source 1 entirely to the deleted twin via N19=N91=g_x1/x9. This adds g_x1 to Nx at 1 and affects neither Nq nor Nx at 9. Apply the two-residual outer product to the H part only; for 520 the cross energy T is positive because g_q9>0 and x9>0, and the removed component contributes nothing to T. If g_q9=0 (case 10), T is still positive because q fills H, the earlier law has nonzero residual there, and the matrix is symmetric; an earlier true kernel closes from the base tangent inertia.

Regenerate 1,092 charts, confirm 504 exact base exclusions, and use the 85/85/89/85 necessary witness profiles for support masks 10/514/520/522. All 116 single-path coefficient conditions are certified. For the two-path profiles, an earlier source at 4 has only a synthetic edge to 1, while earlier source 5 or 6 may have two synthetic entries with a common convex weight. For each of 146 two-path source conditions, certify the relevant one-dimensional cap or a simultaneous two-row signed rectangle. The verifier also supports a monotone staircase of adjacent closed intervals in the first coefficient if required. It checks all of the LP inequalities corresponding to the selected corners, not separate unrelated maxima. The complete supplemental package uses 340 positive-gap integer duals (23,434 positive multipliers; minimum gap 1753218803743), and 45 zero or signed corners ×512 exact determinants. The routing edge 1–9 never appears in these signed forms.

## Representative 514: the inner site and one twin

20 December 2026. This packet establishes the ordinary Gram/SPN conclusion in the named E3 unit-radius link box **conditional on the last normalized zero omitting exactly sites 1 and 9**, or the images under a graph automorphism. In particular it covers inner low site 1 or 8 with one of twins 9 and 10. It is not the full E3 theorem, not an order-11 classification, and not a path-strengthened result. Kept on a private research branch; not a release.

## Setup and scope

The adjacency masks are (114,389,1546,404,1545,1793,1793,1546,106,244,244), zero-based. Set $H=\{2,4,5,6,7\}$, the common independent neighborhood of 9 and 10. The unshifted matrix $M=2I+U$ has each genuine edge coefficient in $[0,2-\sqrt2]$. It has no other off-diagonal entries. Put $A=293/500>2-\sqrt2$, and $K=M-\lambda J$, with $\lambda$ the original simplex minimum. A normalized law $q$ has nonnegative masses of sum $1/\lambda$, each at most $1/2$, and residual $g_q=Kq=Mq-\mathbf 1$ nonnegative and zero on its support. Minimum trim may decrease genuine coefficients at fixed $\lambda$ while retaining copositivity. An SPN conclusion for the trim implies it for the original matrix.

The outward sign-wall calculation has 70 adverse masks in two components of size 35, exchanged by negating all signs. One component has both twins negative. Every nonzero nonpositive tangent vector has all compatible sign choices in the same component, including ties: change one zero bit at a time along adverse walls. The outward cutoff is strict: a nonpositive actual tangent vector must have an oppositely signed genuine pair, so the cut lower bound at $A$ is strictly negative. Consequently both twins are strictly of the same sign, law differences are ordered by decreasing both twins, and omission of a twin is terminal. The semicircle argument also rules out a two-dimensional nonpositive tangent subspace.

If the matrix were not SPN, a law with at most two omissions cannot have at most one positive residual, by [Shaked–Monderer, Lemma 3.2](https://arxiv.org/pdf/1604.02172v3). Thus in the named support branch both residuals $g_{q,1},g_{q,9}$ are positive. An omitted degree-four site forces all four neighbors active and every incident genuine coefficient at least $2-3A=.242$: its raw contact is at least 1, and the other three terms contribute at most $3A/2$.

## The retained witness and exact reduction

Edge 1–8 is therefore retained. [Dickinson–Hildebrand, Corollary 25](https://optimization-online.org/wp-content/uploads/2014/04/4315.pdf) applied to the minimum trim supplies a law $h$ with zero residual on both endpoints and at least one of them active. It is earlier than $q$, since $g_{q,1}>0$. The read-only contractor regenerates all 462 canonical earlier/contact charts in this terminal support before the weighted ratio rejection. It uses active-row equalities and omitted-row inequalities, exact outward difference product bounds, signs, and cap positivity on common-deleted tangents. A conservative trial upper bound on $\lambda$ gives a lower bound on total normalized mass. These are necessary conditions, not claims that any surviving charts are realized.

On each outward adverse sign cone with positive low coordinate $w$, all endpoint and mixed Bernstein matrices are strictly positive on the tangent section $z_t=-s z_w$, for $t=9,10$ and $0\le s\le c_w$, where $c_0=c_3=.75$, $c_1=c_8=.4$. Thus $z_w^+<\min(|z_9|,|z_{10}|)/c_w$ when $z_w>0$. If $\sum_w g_{q,w}/c_w\le g_{q,9}+g_{q,10}$, the nonzero functional $g_q\cdot z$ strictly separates every oriented nonpositive tangent vector from zero. On the global hyperplane $g_q\cdot v=0$ one can center along $q$ without energy change, so $K$ has at most one negative eigenvalue and is SPN by the one-negative copositive decomposition criterion ([Zhou, Lemma 5.4](https://arxiv.org/html/2611.38525v3#S5.SS1), matrix statement only). The opposite weak inequality is therefore a valid necessary LP row.

The 272 base integer Farkas certificates leave 190 charts. After selecting the exact 1–8 witness, every expanded earlier positive-residual mask is a nonempty subset of $H$. Each of the 139 supplemental certificates excludes one hypothetical violation $g_{q,1}\ge c_i q_i$ for a synthetic index $i\in H\setminus N(1)=\{4,5,6\}$ present in $g_h$. Use $c_4=.720$ and $c_5=c_6=.437$, except that $c_i=.487$ for $i\in\{5,6\}$ if the earlier omissions are exactly $\{4,i\}$. The exceptional certificate resolves the chart with earlier omissions/residuals $\{4,5\}$ (mask 48), sign mask 244; its reflected 5↔6 case is a genuine automorphism. Integer Farkas recombination uses the fact that from $a\cdot x\le b$ and $0\le x_j\le1$, a positive $\sum_j\min(0,a_j)-b$ is impossible. No solver runs during replay.

## Why this gives SPN

Take $T=h^TKq=q^TKh>0$, since $h_9>0$ and $g_{q,9}>0$. Subtract
$$N=(g_hg_q^T+g_qg_h^T)/T.$$
It is entrywise nonnegative and $K-N$ kills both laws. All genuine edits retain nonnegative raw coefficients: at an earlier degree-four omitted site $i\in\operatorname{supp}g_h$, one has $g_{h,i}\le U_{ij}h_j$ for a genuine neighbor $j$, and $g_{q,j}h_j\le T$. Every mandatory genuine floor for an earlier omission persists on $z_9=0$, apart from edited row-1 entries. These are again at least .242 by the exact repaired raw $q$ row at 1: the other three genuine terms contribute at most $3A/2$, and synthetic nonlinks contribute nonpositively in this law row.

On $z_9=0$ the only synthetic edits are 1–4, 1–5 and 1–6. Set $\theta_i=g_{h,i}q_i/T$, so $\theta_i\ge0$ and $\sum_i\theta_i=1$. For a fixed sign cone, their lower bounds are a convex combination of baseline and single-entry reductions $-c_i$ on same signs. Synthetic contributions are dropped on opposing signs. Genuine crossing entries are bounded upward by $A$, and genuine same-sign entries below by their mandatory floor or zero. Reversing signs if needed makes the retained twin 10 nonpositive on this section, so 512 sign masks suffice per case. All 16,896 projected forms are strictly positive on the zero-sum section. In thousandths, the Schur test eliminates the five independent H coordinates with diagonal 2000. For H-by-low cross block $W$ and $h_0=2000\mathbf{1}-W^T\mathbf{1}$, the scaled pencil is $10000M_{\mathrm{low}}-5W^TW+h_0h_0^T$.

The normalized difference $h-q$ is a tangent kernel with nonzero 9 coordinate. Any tangent vector can therefore be centered into $z_9=0$ without changing the repaired energy. Centering a full vector along $q$ then proves $K-N\succeq0$, as required.

## Representatives 521 and 1545: the two ends and twins

## Gate and reduction

Fresh queries checked “CAT(0) triangle-free radial graph cone ordinary Gram comparison eleven site E3 copositive sign wall twin” and “copositive SPN Lorentz cone zero residual tangent same sign twin vertices Shaked Monderer Dickinson Hildebrand.” [Dickinson–Hildebrand](https://optimization-online.org/2014/04/4315/) Cor. 25 supplies the retained-edge witness; [Shaked–Monderer](https://arxiv.org/html/1604.02172v3) Lemmas 3.1–3.2 provide the actual-principal and two-omission criteria; [Zhou](https://arxiv.org/html/2611.38525v3#S5.SS1) Lemma 5.4 is the generic one-negative-to-SPN implication. The House of Graphs census is prior, and the preceding E9 publication concerns a different parent. No same E3 contact-and-witness classification was located; no priority claim. Chain: cut off necessary residual ratios, then retained witnesses eliminate the remaining chart states for these particular terminal supports.

Work in the minimum genuine trim at the original shift. Normalize law masses by λ and use raw row residual Mu−1. The certified 35-profile component has both twins 9 and 10 strictly negative on every nonpositive nonzero tangent. For W={0,1,3,8}, set c_0=c_3=.75 and c_1=c_8=.4. If w∈W is omitted by the law in question, its four incident entries are ≥.242. For an outward adverse direction with z_w>0, the 80 exact Bernstein section tests certify z_t+c_w z_w<0 for each t=9,10. To see why, any alleged inequality failure has z_t=−s z_w with 0≤s≤c_w. The section has an affine basis in s; the two endpoint quadratic forms and the cross coefficient are positive definite, so every Bernstein interpolation is positive, contradicting the chosen direction.

Consequently, if the law residual g satisfies Σ_{w∈W} g_w/c_w ≤g_9+g_10 and has no other positive coordinates, it has strict one-sided sign on the negative tangent cone. Indeed use min(|z9|,|z10|)>0 and the bounds just proved. On the full hyperplane ker g, centering along the normalized law preserves energy and yields a tangent vector, proving at most one negative eigenvalue and SPN. A zero residual is the true-kernel case of the same tangent inertia bound. This includes twin-only residuals. Hence the unsafe branch imposes the indicated linear opposite inequality on normalized contact rows.

## Two chart quotients and witness contradiction

Use q mask 521 or 1545, representing the one-/two-twin omission cases by automorphism. The earlier law fills both twins. Certified direction/contact intervals, exact common mass, mandatory omitted degree-four floors, and the minimum trial-energy lower bound on total normalized mass leave 470 and 462 canonical charts. Outer McCormick products plus the necessary unsafe inequality give 448 and 429 integer Farkas contradictions (minimum gaps 17858283405456 and 18056516452915), leaving 22 and 33 outer charts. These counts alone are not a proof. Independently regenerate and read the certificate arrays, then expand the surviving chart orbits under the terminal-support stabilizer.

If a positive W residual exists, orient it to include 0. With sole residual 0, exact conditioned deletion-0 tests force the remaining omitted labels weakly concordant in a negative tangent. The actual principal has kernel q and is PSD by translating toward q, contradicting COP if there were a negative direction.

Otherwise retained edges 0–5 and 0–6 must have earlier witnesses. All remaining open chart images restrict their omission masks respectively to {68,132,192} and {36,132,160}, with both omitted residuals positive. All 30 ordered distinct pairs among {36,68,96,132,160,192} are incompatible by exact common-deletion orthant cuts. Thus both witnesses necessarily have support mask 132={2,7}. If residual 3 is positive then the retained degree-four edge 3–2 must have an earlier witness; otherwise some positive twin residual t is present and 2–t is retained by the earlier omission of 2. The corresponding witness in either case must have omission mask in {96,160,192}, contradicting exact incompatibility with 132. This covers reflection and twin swap; no fitted threshold or assumption that loose charts are realizable is used.

The verified solver-free packet uses Python and Node standard libraries. SHA-256 503fd23360299a32bebb11da48789705ae0cf29492588a760335783f7c820ab4. Independent clean replay reproduced the chart arrays, 30 incompatible ordered pairs, and both exact contradiction arrays.

## Representative 1537: the complementary H-only source

The possible positive residuals, up to swapping twins, are site 0 alone, a nonempty subset of the twins alone, or site 0 and at least one twin. In the first case the actual principal with 0 deleted has kernel q; a negative direction can be centered, oriented using the concordant twin signs, and translated by q to contradict copositivity. The second case is the twin-only criterion in the paper. In the mixed case the retained edge 0–1 forces the earlier witness. Of 436 possible witness charts after the base integer exclusion, 426 have earlier residual supported in H, and the other ten are exactly the site-8 charts in the next section. The only potential synthetic entries on the deleted9 slice are 0–2 and 0–7. For each earlier support and allowable source, the 298 Farkas duals bound the applicable ratio g_q0/q_i; the verification covers all such source conditions. The 17 source corners have 8,704 strict integer determinants. Use the common two-kernel repair with T>0 because an omitted twin has positive terminal residual and both fill earlier. Genuine floors occur on every degree-four omitted row of q or x: when a genuine edge to the retained twin is modified, the relevant earlier row is still exact at x, all nonlinks enter nonpositively and the other three genuine products are bounded by 3A/2. Both kernels then yield PSD by centering. No separate feasibility assumption is made for any surviving outer chart.

## Representative 1537: the site-8 exception

This section handles the non-H earlier retained-witness branch for the named physical E3 ordinary Gram problem. This packet by itself does not prove the H-only star, the sole-0 residual, the whole terminal {0,9,10} branch, or full E3. It adds no path-strengthened claim.

Use E3 graph masks (114,389,1546,404,1545,1793,1793,1546,106,244,244), degree-four set {0,…,8}, twin set T={9,10}, H={2,4,5,6,7}. Work at original capacity lambda in a genuine minimum trim, M=2I+U, K=M-lambda J. Each zero law is normalized to common total 1/lambda; its nonnegative residual is Mu−1=Ku, and each coordinate is at most .5. The physical bound is 0≤U≤2−sqrt(2)<A=.586. The 35-mask outward sign component strictly orders twin coordinates down for all law secants, so every earlier law has both twins active. The independent scope and sources are as in the E3 parent notes: Dickinson–Hildebrand Corollary 25 (retained witnesses), Shaked–Monderer Lemmas 3.1 and 3.2 (small omission/actual principal), Zhou §5.1 (copositive inertia). No matching named E3 theorem located in primary scope check.

## Coverage and exact ratio bounds

Assume non-SPN, terminal law q omits O={0,9,10}; its residual b has positive b0 and at least one positive twin residual. Up to twin symmetry, masks g_q are 513 or 1537. (Residual supported only on T and the sole-0 residual are handled separately.) The omitted degree-four row 0 retains edge 0–1. Dickinson–Hildebrand supplies an earlier law x exact at 0 and 1 with at least one endpoint active, because q is not exact at 0. The H-only case, in which a=Kx has positive support entirely in H, is intentionally excluded from this packet.

The baseline exact directed interval contractor yields 1,399 canonical charts. Exact integer replay of its contact relaxation plus weighted residual guard gives 718 contradictions and 681 outer charts. The weighted guard is necessary for failure: b0≥.75(b9+b10). Among the 681 charts, impose g_q∈{513,1537}, exact 0 and 1, at least one active 0/1, and some positive earlier residual outside H. There are exactly ten charts, IDs 1225,1226,1228,1229,1318,1319,1320,1323,1324,1325. Their earlier omission is {2,8} or {2,7,8}, and the positive residual a is supported at 8 and possibly 2 and/or 7. Actual chart symmetries include 2↔7. No residual support appearing only in these outer charts is presumed physically feasible.

Forty additional integer Farkas certificates verify, on every one of these ten charts,
    a8 < .250 x0,
    a8 < .075 x9,
    b0 < .150 q2,
    b0 < .150 q7.
The competitors add the respective weak reversed inequality to the same lifted contact rows and are impossible. All certs use the old .75 guard, not a sharper conditioned variant. Total multiplier terms 3,662; minimum exact integer gap 576403707453. Generator optionally uses SciPy; replay needs no optimizer.

## Repair with the bad earlier residual

Let tau=a^T q=b^T x>0, and subtract N=(ab^T+ba^T)/tau. The positive residual supports are disjoint and N kills both original residuals exactly: Nx=a, Nq=b. Thus P=K−N has kernels x,q. Every genuine edit occurs between an earlier residual source j of degree four and a terminal omitted i. Since x_i>0 and n_ji x_i≤a_j, the omitted row j gives
  (U_ji−n_ji)x_i≥1−3A/2=.121,
hence the repaired genuine coefficient stays at least .242. This preserves the mandatory floor on EDITED genuine entries; keep the chart lower and upper bounds on all untouched genuine entries, and keep the chart upper bound also on edited entries.

On tangent slice z10=0, the signed nongenuine changes are n08, n89 if b9>0, and n02/n07 for whichever earlier H sources are positive. They satisfy n08<.250 and n89<.075 by tau≥b_i x_i and the first two inequalities. Also sum(n02,n07)≤.150, since b0≤.150q_j at each positive H source and tau≥sum_(j in H) a_j q_j. Any synthetic 8–10 term vanishes on the slice. If H support is empty, omit its simplex.

Orient z0≤0; ties are allowed. For each of the 512 tangent sign charts of the ten remaining coordinates, put genuine crossing entries at chart upper bounds, genuine same-sign entries at their valid lower bounds and use the two individual synthetic caps only on same-sign pairs. For the nonnegative H subtraction simplex check zero and one full-cap vertex (the latter only lowers energy on a same-sign pair). The exact integer Bareiss replay proves all 10,240 tangent forms strictly positive. The actual repaired quadratic form on that tangent slice is therefore nonnegative. For an arbitrary tangent vector, center by x−q, whose coordinate 10 is x10>0, to enter the slice without changing its P energy. For an arbitrary vector, center first by q to make the total zero. Hence P is PSD, providing the original-capacity ordinary comparison in this branch.

## Representative 1538: the inner path site and both twins

The retained edge 1–8 has an earlier witness x because q is not exact at 1. All 942 exact surviving interval charts for this terminal mask are replayed using the earlier weighted residual guard: 438 checked integer Farkas exclusions leave 504 outer charts. Expanding the stabilizer orbits and requiring the witness to be exact at both endpoints, active at at least one, gives g_x supported in H in every remaining possible chart. This is a support consequence, not a feasibility claim for the outer charts.

Let T=xᵀKq>0. Subtract N=(g_x g_qᵀ+g_q g_xᵀ)/T, giving two true simplex kernels. On genuine ij with i in the earlier positive residual support, its degree-four omitted row gives g_xi≤U_ij x_j because the other three contributions are <λ, and g_qj x_j≤T. Thus genuine edits stay in [0,A]. The only nongenuine edits are at 1–4 and 1–5/6. The repaired 1 row has exact q contact, so its four genuine links are still ≥.242: all nonlink edits in that row are nonpositive, while the other three genuine contacts contribute at most 3A/2 after normalization.

For i∈H, every active mass u_i exceeds ell=.2499. With both twins absent, there are at most two positive W neighbors, and the active neighbor's row implies its mass ≤(1−U_ij u_i)/2. Since U(1−Uu_i) is increasing for the allowed U and mass, this gives u_i≥(1−A)/(2−A²)>ell. Let s=u0+u8 and r=g_q1/λ. From the omitted 1 row, r≤A(s+1)−1. For i=5,6 put t=u_i. The active rows of 0 and 8 give t U_ij≤1−2u_j for the two contributors; hence t≥[1−s(1−s)/ell]/2. If s≤.889, use r<.43 ell. If s≥.889, the difference [1−s(1−s)/ell]/2−[A(s+1)−1]/.43 is positive and increasing, checked by exact arithmetic at .889. Therefore r<.43 u_i. For i=4 and s≤.965 use r<.61 ell. Otherwise u0≥.465, the other active neighbor contributes at most A/2, and u4≥[1−A/2−.465(.07)/ell]/2; multiplying by .61 exceeds .172, an upper bound on r. Thus r<.61u4.

The signed nongenuine entries are a convex combination of a single signed entry of magnitude up to .61 at 1–4 or .43 at 1–5/6, plus the zero corner: weights θ_i=g_xi q_i/T sum to 1 over H. On tangent slice z9=0 normalize the remaining twin bit to negative by overall reversal. All 512 masks ×3 signed corner forms are strictly PD under the outward .586 genuine cap and mandatory .242 floor on same-sign genuine links incident to 1. These are sign-orthant lower bounds; adding a negative edge pays only when its endpoints have the same sign. Convexity handles the signed envelope. Center a tangent vector using x−q (nonzero coordinate9, because earlier x fills both twins), then center any vector using q. The repaired matrix is PSD, proving the ordinary SPN statement.

    node support-interval.cjs 1538 budget
    python3 -S ratio-lp.py 1538 repro
    python3 -S check-ratios.py
    node check-terminal-1-both.cjs

## Representative 1546: mixed pair and both twins

## Setup and witness reduction

Use adjacency masks `(114,389,1546,404,1545,1793,1793,1546,106,244,244)`, true cap `a=2−√2`, rational outward cap `A=.586`, and raw matrix `M=2I+U`. Put `K=M−λJ` at the **original** simplex minimum λ, after a minimum-total genuine trim preserving that minimum. Hence K is copositive. Write each zero law x in the normalization `Mx=1+g_x`, that is, divide a simplex law by λ; every active mass is at most 1/2, and its residual is zero. Omitted degree-four rows force all four neighbors active and each of their genuine coefficients at least `2−3A=.242`. The known outward sign-wall certificate has 70 adverse masks and two complementary components of 35. In the component containing 116, the coordinates 9 and 10 are strictly negative on all nonzero nonpositive tangents, including ties. All distinct zero-law secants are nonpositive, so if the terminal law q omits both twins, any other law fills both.

Let `H={2,4,5,6,7}`. If q has no positive residual at 1 or 3, its residual is supported on the twin pair and the preceding twin-normal criterion closes: center along q on the residual-orthogonal hyperplane and use twin concordance, or use the tangent index and one-negative-eigenvalue SPN lemma for a true null law. Otherwise choose w=1 when `g_q,1>0`, and w=3 otherwise. The genuine edge (w,8) is retained by the omitted degree-four contact at w. By Dickinson–Hildebrand Corollary 25 it admits a zero-law witness x with both residuals zero on those endpoints and at least one endpoint active. The terminal law q is not this witness, since its residual at w is positive.

The existing exact support, interval and Farkas replay reduces the 1,404 canonical two-law charts to 756 outer charts. The witness filter gives exactly 79 remaining charts for each positive residual mask `2,8,10,514,520,522,1538,1544,1546`. In every such chart the earlier residual is nonzero and supported in H. There is no omitted stabilizer orbit: the stabilizer fixes W=`{0,1,3,8}` pointwise because their induced path is 0–1–8–3 and its nontrivial reversal moves q1546. It may interchange the twins, H5/H6, and H2/H7. The labels of the witness edge and the two W caps are invariant; both overlap sources use the same caps.

## Signed construction and slice

With the above (non-simplex) normalization let `r=g_qᵀx=g_xᵀq>0`; equality follows from symmetry and equal law mass. Positivity follows because q fills H and the selected predecessor residual there is nonzero. Subtract `R+Rᵀ`, where `R=g_x g_qᵀ/r`, from M. The corresponding shifted matrix K′ kills x and q exactly because their residuals vanish on their own supports. All changes are downward. Every genuine edited cell (i,j) stays in the cap box: i is an omitted degree-four predecessor vertex, so `x_j>0` and `g_x,i ≤ U_ij x_j` because the other three contacts total less than one; then `R_ij ≤ g_x,i / x_j ≤ U_ij`. Any nongenuine changes are negative and only join H to W1/W3. Exact contacts of the repaired matrix re-establish the same `.242` genuine lower floor at every omitted degree-four site of either law: nongenuine terms are nonpositive, the remaining genuine caps are unchanged, and active masses stay at most one half.

For each i with positive predecessor residual set `θ_i=g_x,i q_i/r`. These θ_i sum to one, and a nongenuine correction in row i is `θ_i g_q,w/q_i`. Therefore it is enough to check cap endpoints with one source row marked, using bounds specific to that row. On the tangent slice `Σz=0, z9=0`, use the 512 sign masks with bit10 zero (global sign reversal). Keep diag 2000, genuine opposite-sign rows 586, same-sign genuine .242 floors (scale 1000) at W1,W3 and the marked source i. For that source put the full negative bound in each applicable nongenuine same-sign cell, ignore opposite-sign decreases. This produces a lower quadratic on the designated sign cone; floors at other already omitted rows can be dropped. Under the checks below all resulting tangent matrices are PD, actually without restricting to that sign cone. Convex combination by θ_i proves positivity on the slice, even at zero-coordinate ties. Since `x9>0=q9`, subtract multiples of q and x−q to enter the slice; both are killed by K′, proving PSD and therefore ordinary SPN for K.

## One positive W residual

Normalize all q masses as above. Put `ell=.2499`. Every active H mass q_i is at least `(1−A)/(2−A²)>ell`: it has at most two active W neighbors, each with mass s bounded by `(1−U q_i)/2`; the function `U(1−U q_i)` is increasing on the cap interval. If w=3, its only nongenuine sources in H are 5 and 6. Put `s=q8, t=q_i, γ=g_q,3`. The omitted row 3 gives `γ≤A(s+3/2)−1`. The active row 8 gives `U_8i t≤1−2s`; the other active W neighbor of i supplies at most A/2. Therefore
`2t≥1−A/2−s(1−2s)/ell`. At `s≤.455`, the simpler `t≥ell` yields `γ<.590t`. At `s≥.455`, the difference
`[1−A/2−s(1−2s)/ell]/2 − [A(s+3/2)−1]/.590`
is positive at .455, has positive derivative there, and is convex. This uses no assumption about the residual at the other W site and no assumption that it is active.

If w=1, sources 5 and 6 have active neighbors 0 and 8 only. Put `s=q0+q8, t=q_i, γ=g_q,1`. Then `γ≤A(s+1)−1`, and the two active rows give `2t≥1−s(1−s)/ell` by concavity of `p(1−2p)` and t≥ell. For `s≤.889`, the baseline again gives `γ<.430t`; for `s≥.889` the same convexity check, now for
`[1−s(1−s)/ell]/2 − [A(s+1)−1]/.430`,
gives the conclusion. The remaining nongenuine source is 4; it has only the active neighbor 0, so `q4≥(1−A/2)/(2−A²/2)` and `.610 q4>2A−1≥γ`. Rational assertions for every stated threshold are in the replay. The single-column matrix checks comprise 2,560 cuts for each w.

## Both W residuals positive

The three relevant residual masks are 10, 522 and 1546. Among their 237 exact outer witness charts, precisely 102 have a positive predecessor residual at an overlapping source (5 or 6). For each chart and overlap source, the attached 204 exact Farkas multipliers rule out `g_q,1≥.150 q_i` and `g_q,3≥.285 q_i`, respectively. The inner LP search is only a producer; replay uses integer arithmetic alone. A bad-ratio row is the exact affine contact inequality `1 + D q_i ≤ 2q_w+ΣU_wj q_j`, with products lifted as in the original McCormick chart. The latter constraints, their ratio-residual necessary condition under non-SPN, and all original chart contradictions are replayed unchanged. The smallest signed integer certificate gap is 225860239786. The combined slice uses both signed entries at the same source row simultaneously (not two independent single-edge passes); all 2,560 exact tangent cuts are PD. Source 4 still uses the single nonlink cap .610; sites 2 and 7 have no nongenuine source cell. This proves the two-column case. Reflection 0↔3, 1↔8, 2↔5, 6↔7 gives the orbit mate.

