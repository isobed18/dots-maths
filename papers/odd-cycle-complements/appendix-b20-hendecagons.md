# B.20. Every high-chord Euclidean hendecagon has a balanced split

**Theorem.** Let $v_0,\ldots,v_{10}$ be a convex Euclidean eleven-label polygon in cyclic boundary order, including limiting collinear and repeated-label configurations. Let $D=\sum_{a<b}|v_av_b|$ and $2W$ be its perimeter. If $H_5=19D-550W\ge0$, then some consecutive five-label far block has nonnegative **actual** balanced score for every assignment of its closer-cap ties. With distinct vertices there is a block with strictly positive score for every tie assignment.

This proves the $m=5$ case of [Tomar v5, Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), not a new eleven-cycle-complement tensor exponent (the value $169/6$ already follows in v5 from Theorem C and Theorem 8.12 under the stated hypotheses), nor a result for larger $m$. The argument is a homogeneous exact certificate in fourteen leaves.

## 1. Geometry and exact branch reduction

Use the half-Crofton normalization so a chord length is the sum of weights of the cyclic cuts crossing it. The 55 weights are indexed by smaller consecutive block length $1,\ldots,5$ and its start. The total cut weight is $W$. With length-$j$ mass $C_j$, cut counting gives
$$H_5=-360C_1-208C_2-94C_3-18C_4+20C_5.$$

For a five-label far block with cap endpoints $L,R$, put $d=|LR|$. If $h$ is the total cut weight putting **both endpoints of a far side** opposite **both** caps, then every point $X$ of the side has $|XL|+|XR|\ge d+2h$. This follows because the half-Crofton triangle slack $(|XL|+|XR|-d)/2$ includes each such cut. The cosine law yields $\sin(\theta_X/2)\le d/(d+2h)$ wherever the rays are defined. Coincident caps or zero-length sides have the natural zero angle or zero integral interpretation. These are the actual Crofton masses, not guessed lower bounds.

For nearer-preceding count $k$, the $j$th side ($j=1,\ldots,4$) carries $N_j(k)=\min(j(5-k),k(5-j))$ pairs in the mixed charge. This uses the convex order monotonicity of $\delta=|XL|-|XR|$: for earlier $X$ and later $Y$, the crossing-diagonal triangle inequality gives $|LY|+|XR|\ge|LX|+|YR|$. Tied values are zero, so rearranging the **assignments within the tied group** into an initial left group and a terminal right group leaves the charge invariant; no rearrangement of geometric points is needed. Limits preserve the distance inequalities.

Put $q_j=4N_j(k)/5$ and $x_j=j(5-j)$. Telescoping the radial terms and adding the absolute mixed charge **before** taking norms gives the combined polarized bound in B.15.A:
$$ E_{\rm bal}\ge\sum_j\int
  \left[25-x_j-\sqrt{25(5-2j)^2+
          [5(5-j)+q_j][5j+q_j]\,(2\sin(\theta/2))^2}\right]ds. \tag{1} $$
Before taking the norm the corresponding lower term on side $j$ is
$$ (25-x_j)r_j-[5(5-j)+q_j]\Delta_j|XL|
          +[5j+q_j]\Delta_j|XR|. \tag{2} $$
These follow by replacing within-far distances by their chain paths, and using the exact charge $(4/5)\sum_j N_j(k)(\delta_j-\delta_{j-1})$; the cap-distance gradients have norm one almost everywhere. Zero-length sides and isolated cap coincidences do not change the estimates.

The table gives rational half-angle sines whose side coefficient in (1) exceeds $1/1000$:

| $k$ | Sufficient half-sines, first side to last side |
|---|---|
| 0 | $11/15,11/15,11/15,11/15$ |
| 1 | $57/107,28/45,33/50,2/3$ |
| 2 | $57/100,23/43,13/22,8/13$ |

For counts 3,4,5 reverse the respective rows of 2,1,0. The uniform value $57/107$ works on every side; the exact tests are rational squared comparisons.

Assume all far splits have some negative tie assignment. For distinct vertices one may instead assume some nonpositive assignment on each split, because all far chains then have positive length and a passing angle test gives strict positivity. Deal separately with the all-collapsed $W=0$ case, whose scores vanish. Since $h\ge c_i$ for each far side of start $i$, $d_i+c_i\le W$, and $57/107$ suffices, the supposition gives for every $i$
$$25W-82c_i\ge0,\qquad25d_i-57c_i\ge0. \tag{A}$$

Rotate a maximizing $c_i$ to start zero. Reflect if necessary so the bad nearer-preceding count at split zero has $k\le2$. Write $J=I/2$ for the charge-free signed score. Its distance expression is
$$J=25\bigl(|Lf_0|+\sum_{j=1}^4|f_{j-1}f_j|+|f_4 R|\bigr)
       -\sum_{a<b}|f_af_b|-5\sum_a(|f_aL|+|f_aR|).$$
This expression also follows by counting each cut generator in the source integral. The exact bad-branch score row is $4\sum_jN_j(k)(\delta_j-\delta_{j-1})-5J\ge0$, with sign rows $-\delta_{k-1}\ge0$ if $k>0$ and $\delta_k\ge0$ if $k<5$. Bad score forces some side to fail its sufficient test; for table entry $a/b$ the failure row is $(b-a)d-2ah\ge0$. For $k=0$ the weaker joint rows $2d-11c_0\ge0$ and $2W-13c_0\ge0$ suffice to exclude the entire branch.

The eight baseline certificates exclude $k=0$ completely, $k=1$ with failing side 1,2 or 3 (counting side starts from zero), and $k=2$ on every side. Thus only $k=1$ with failed initial side remains. All three later sides necessarily pass their respective tests, since a failure of any one of them was excluded independently.

## 2. Weighted reserves on the surviving branch

For the original split zero, number sides by $j=0,1,2,3$, and denote their lengths and ellipse masses by $r_j,h_j$. The three passed guards give $56h_1-17d\ge0$, $66h_2-17d\ge0$, $4h_3-d\ge0$. The exact weighted local leaves 2 and 3 additionally exclude $h_2\le d/2$ and $h_3\le d/2$ on this same branch. These leaves do not require the yet-unproved full conclusion.

Thus (1) gives a score reserve greater than or equal to
$$\mathcal R=r_1/25+21r_2/5+12r_3/5.$$
For side 1 use $\sin(\theta/2)\le28/45$; for sides 2 and 3 use $\sin(\theta/2)\le1/2$. Specifically the corresponding upper norms are $\sqrt{25+(5394/25)(56/45)^2}$, $\sqrt{25+4814/25}$, and $\sqrt{225+3016/25}$, all strictly below the base coefficient less its reserve coefficient. The exact first-side term (2) is $21r_0-(116/5)\Delta|XL|+(41/5)\Delta|XR|$. Therefore a bad score forces
$$580\Delta|XL|-205\Delta|XR|-525r_0-r_1-105r_2-60r_3\ge0. \tag{B}$$
In particular the first directional term is nonpositive as well. Both conclusions follow from summing the actual lower contributions, not from assuming each side independently nonnegative.

## 3. Four adjacent re-splits exhaust the rest

Keep this oriented labeling. Consider starts **5 and 6**: the two far chains share four labels. Choose one adverse assignment for each, independently, as the contradiction hypothesis permits. If the preceding-cap count on a split belongs to $[a,b]$, we have the sign rows $-\delta_{a-1}\ge0$ if $a>0$ and $\delta_b\ge0$ if $b<5$. Putting $\bar N_j=\max_{a\le k\le b} N_j(k)$ gives the necessary score row $4\sum_j\bar N_j(\delta_j-\delta_{j-1})-5J_i\ge0$ because every radial increment is nonnegative; no common maximizing assignment is assumed for the four separate maxima. For interval $[0,0]$ also use $2d_i-11c_i\ge0$ from the same-cap angle estimate.

The four pairs of intervals below are exhaustive for the two counts. Each is incompatible with the exact premises from §§1–2:

| Count at start 5 | Count at start 6 | Certificate | Positive rows | Largest coefficient |
|---|---|---|---:|---:|
| $[0,0]$ | $[4,5]$ | reserve 50-645 | 243 | −86532 |
| $[0,0]$ | $[0,3]$ | small 50-603 | 103 | −4022 |
| $[1,5]$ | $[0,3]$ | small 515-603 | 118 | −9236 |
| $[1,5]$ | $[4,5]$ | small 515-645 | 198 | −5756 |

This exhausts the all-bad supposition. The conclusion is one split safe under **every** tie assignment, not a separate split chosen after each assignment. Reflection was used only before the residual branch was fixed; both adjacent starts are in that remaining orientation.

## 4. Exact certificate and replay

Each leaf sums nonnegative homogeneous quadratic rows with positive integer multipliers. These include products of the leaf's nonnegative linear forms; Ptolemy, squared quadrilateral and triangle-times-$W$ rows; and the following genuine Euclidean conditions as needed:

- Conditional negative type for exact integer zero-sum vectors $z$, since $-\sum_{i<j}z_i z_j|v_iv_j|^2=|\sum_i z_i v_i|^2\ge0$.
- Squares of linear forms in the cut weights (used in the last interval certificate).
- The barycentric ellipse rows: for $X=\sum_i\lambda_i f_i$, if $h$ is the cut weight isolating the entire chosen subset from both caps, then $|XL|+|XR|\ge d+2h$. Euclidean variance gives the squared inequality
  $$2\sum_i\lambda_i(|f_iL|^2+|f_iR|^2)-4\sum_{i<j}\lambda_i\lambda_j|f_if_j|^2-(d+2h)^2\ge0.$$
- Local gradient rows $(d+2h)\Delta\delta\le2dr$, since $|\nabla\delta|=2\sin(\theta/2)$, and individual squared cap-distance midpoint rows. The latter use the lower bound $Q$ from cuts separating both endpoints of a side from a fixed cap: with endpoint distances $d_a,d_b$ they are $2(d_a^2+d_b^2)-r^2-4Q^2\ge0$ by the squared midpoint identity.

In each leaf every one of the **1,540 monomial coefficients** in the summed quadratic is strictly negative. As $W>0$, one cut weight and hence its square is positive. This contradicts the nonnegativity of the summed rows. The integer replay reconstructs the rows and coefficient signs; no numerical solve or metric lifting is assumed valid.

See reproducibility entry B20 for the fixed fourteen-leaf verification package.

The replay uses eight baseline leaves, two side-reserve leaves, and four adjacent interval leaves. The separate integrated-angle charts and non-Euclidean obstruction are not premises of this full proof.
