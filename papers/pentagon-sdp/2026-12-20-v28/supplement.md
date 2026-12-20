# Exact terminal-cover proofs for E25

This supplement belongs to *Original-capacity Gram comparison on the eleven-site E25 radial link*. Use its notation, with \(O_u=\{i:u_i=0\}\), \(g_u=Ku\), \(A=293/500\), and \(\sum_i u_i=1/\lambda\).

## 1. Finite charts and integer inequalities

A chart records the two omission sets, their positive residual supports, and a compatible sign mask of \(q-x\). The earlier law fills twins 0 and 9. Delete common omitted coordinates in a tangent test; enforce opposite fixed signs for coordinates omitted by just one of the two laws. A lower energy envelope uses upper conductances across the sign cut and lower conductances on the same side of the cut. Necessary contact floors follow from the degree-four omitted rows. A positive-definite lower envelope excludes a sign chart; a non-positive-definite one does not establish feasibility. Graph symmetry permutes the entire heterogeneous instance, not the values within the instance.

Contract rational boxes using \(2u_i+\sum_j U_{ij}u_j\ge1\), with equality at exact rows, plus equal total law mass and contrast rows. A row of \(M(q-x)=g_q-g_x\) is nonnegative if the earlier law is exact there, nonpositive if the terminal law is exact, and zero if both are exact. The all-ones simplex trial yields a lower bound on \(1/\lambda\) from the upper conductances. Interval product and ratio bounds round outward.

Lift each directed coefficient-mass product and use the four affine McCormick inequalities for its two factors on their current intervals. Apply the same inequalities to a difference of products with a shared conductance. With all variables in \([0,1]\), a nonnegative integer multiplier \(y\) on the regenerated linear system \(Lz\le b\) proves impossibility if
\[
\sum_i\min(0,(y^{\mathsf T}L)_i)-y^{\mathsf T}b>0.
\]
For a ratio bound, add its violation as an extra linear row via the lifted products and exclude it by the same test. Discovery solver statuses are not used in the replay.

## 2. Retained witnesses without terminal twins

For mask 20 a retained edge at omitted site 2 needs an exact earlier witness; its 265 canonical witness charts contract to none. For mask 260, site 8 similarly gives 192 charts and no survivor. Both omitted residuals must be positive by Shaked-Monderer, Lemma 3.2. The interval cover for mask 1284 excludes all 1,805 canonical earlier-law charts; its remaining sole-law possibility has zero residual by minimal trim.

For mask 1028 the omissions are \(\{2,10\}\). The two positive residuals force witnesses on all eight incident edges. Compare \((2,1)\) against \((10,1),(10,4),(10,5),(10,6)\), and \((10,1)\) against \((2,3),(2,6),(2,7)\). These seven pairs connect all eight edges. Distinct witnesses must meet both ordered secant constraints with the terminal law plus a third one with each other. The raw chart generator allows distinct witnesses even if their labels coincide. It leaves 26 distinct-law charts for each of the seven pairs; all 182 are excluded by exact integer multipliers. Thus a single earlier witness \(x\) is exact at every edge endpoint and fills both twins, so its positive residual is supported only at 8.

The actual principal \(K[-8]\) has \(x[-8]\) as kernel. Translate any negative vector along \(x[-8]\) onto the tangent. If the signs on the remaining omissions agree weakly, orient them nonnegatively and translate by a large positive multiple of \(x[-8]\); the resulting nonnegative vector would have negative energy, contradicting copositivity. It therefore suffices to test mixed signs on those omissions. The 41 labeled predecessor charts give two reflected exceptions \((O_x,s)=(338,474),(450,498)\). The canonical contact record \((O_q,O_x,\operatorname{supp}g_x,s)=(1028,338,256,474)\) is excluded by an integer certificate of gap 62590576527370. Use the graph reflection \((2\ 10)(3\ 5)(4\ 7)\) to exclude the other. The actual principal is PSD, and Lemma 3.1 gives SPN.

## 3. Two-kernel signed repairs

Let an earlier \(x\) have positive residual only in \(H=\{1,4,6,7,8\}\), which \(q\) fills. With \(\tau=g_x^{\mathsf T}q=g_q^{\mathsf T}x>0\), subtract
\[
N=(g_xg_q^{\mathsf T}+g_qg_x^{\mathsf T})/\tau.
\]
The revised matrix kills both laws. In the revised exact row of a degree-four omission, three genuine terms contribute at most \(3A/2\) and the synthetic terms are nonpositive; every incident genuine coefficient is therefore still at least \(.242\). The original genuine upper cap remains valid. The two kernels \(q,x-q\) shift arbitrary vectors onto \(\mathbf1^{\mathsf T}z=z_0=0\) without changing revised energy. Indeed \(x_0>q_0=0\) and \(x-q\) has zero mass.

The synthetic part is a convex combination over sources \(i\), with weights \(\theta_i=g_{x,i}q_i/\tau\) summing to one. At source \(i\), the magnitudes \(g_{q,j}/q_i\) in its synthetic cells must be considered jointly. Test every vertex of their cap polygon on all signs of the slice. A synthetic decrease on opposite signs helps the form, so it may be set to zero in its lower envelope. The actual repaired genuine part is enclosed by the same genuine box for every source. Convexity in the polygon and then in the source weights proves slice positivity.

For masks 5 and 1029 the exact linear base exclusions leave 433 of 629 charts and 1,120 of 1,426, respectively. In all mixed survivors the earlier residual is supported in \(H\). The cap polygons are boxes for the individual magnitudes intersected, where needed, with a bound on the sum of both magnitudes at the same source. The replay reconstructs the required 255 and 738 ratio tests respectively, checks all their integer certificates, and tests every identified cap polygon on 512 slice signs. Singleton and twin-only cases do not require a synthetic ratio argument.

For masks 517 and 1541 choose a witness on \(2,3\) or \(10,5\) if the corresponding special terminal residual is positive. The degree-three endpoints are always active. The invariant chart condition requires some special site in \(\{2,10\}\) to have positive terminal and zero earlier residual. Among 1,698 and 1,803 canonical charts, this condition leaves three and six charts whose earlier positive residual intersects these special sites. The nine integer certificates exclude them. Thus the earlier residual is in \(H\). If neither special residual is positive, twin-only separation applies.

An applicable source \(i\) of a nongenuine special cell has at most two active neighbors under \(q\), each satisfying \(q_j\le(1-U_{ij}q_i)/2\). Because \(U(1-Uq_i)\) increases on the cap interval, \(q_i\ge(1-A)/(2-A^2)>.2499\). The special residuals are at most \(.172\), giving individual cap \(.689\). For source 8 and both special cells, set \(p=q_3+q_5,\ t=q_4+q_7\le1,\ u=q_8,\ \eta=U_{38}+U_{58}\). The active rows give \(\eta u\le2(1-p)\) and \(\eta\ge2(1-2u)\), thus \(p\le1-u+2u^2\). The sum of the residuals is at most \(A(p+t+2)-2\le .344-Au+2Au^2\); its ratio to \(u\) is less than 1.1 on \([.2499,1/2]\). The common-source polygon has individual caps \(.689,.689\) and sum cap 1.1. The slice bank checks 28,160 exact signed forms.

## 4. A singleton special residual for mask 1029

Take the singleton positive residual at 2; the case at 10 is its reflection. The omissions are \(0,2,10\). On \(K[-2]\) use the kernel-centering and same-sign translation argument of Section 2. The mandatory degree-four floors leave one pair of mixed projected cuts, represented by mask 1490.

Write \(p=q_3+q_5,\ t=q_4+q_7,\ u=q_8,\ v=q_9\), and put \(x=U_{34},w=U_{57},\eta=U_{38}+U_{58},\alpha=U_{49}+U_{79},\beta=U_{19}+U_{69},\gamma=U_{89}\). Set \(d=1-A/2,\ b=1/A-1\). The active rows 1 and 6 give \(q_1+q_6=1-\beta v/2\). The omitted special rows and active rows 4 and 7 give respectively
\[
p+t\ge 2b+\beta v,\qquad p+t\ge1+dp-\alpha v/2.
\]
Summing rows 3, 4, 5 and 7, and using \(u\ge(1-Ap-\gamma v)/2\), yields
\[
x+w+(2+A)(p+t)+\tfrac12\eta(1-Ap)+(\alpha-\eta\gamma/2)v\le4+2A.
\]
Here the two \(x,w\) product terms are at least \(x+w-A(2-p-t)\), since neither pair mass exceeds one. Substitute the maximum of the lower bounds on \(p+t\); the result is minimized at the kink \(p_*=(2b-1+(\beta+\alpha/2)v)/d\), or bounded below by that kink value if it lies outside the feasible interval. Its remaining \(v\)-coefficient is at least \(2.100\beta+.757\alpha-A^2\). If \(\alpha+\beta\ge.455\), this is positive and the kink bound gives \(x+w+.328\eta\le1.519\), using the exact constants \(465/1414>.328\) and \(55599/36625<1.519\). If \(\alpha+\beta\le.455\), use this four-edge sum cap directly. Both cap systems involve only crossing edges of mask 1490. Their 19 and 5 rational vertices give positive-definite lower envelopes, concluding the actual-principal proof.

## 5. Scope and reproduction

The terminal proof uses the coarse 28-mask orientation, with both isolated masks. An independent adjacent-difference basis reproduces the census and excludes six isolated precursor charts, but the terminal proof does not rely on that sharpening. The companion replay regenerates all required chart covers and verifies the signed matrices and integer multipliers using Node.js, Python 3 and standard shell utilities, without a solver or network. This is an ordinary Gram certificate for one displayed graph throughout its independent physical box; it does not assert path strengthening.
