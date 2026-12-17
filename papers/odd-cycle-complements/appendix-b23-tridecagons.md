# B.23. Every high-chord Euclidean tridecagon has a balanced split

**Theorem.** Let thirteen labels in the Euclidean plane be in convex cyclic boundary order, including coincidences and collinear degenerations. Write \(D\) for the sum of unordered pair distances and \(S\) for the perimeter. If \(23D-468S\ge0\), one consecutive six-label far block has nonnegative actual balanced score under every assignment of closer-cap ties. With all positions distinct, one block has strictly positive actual score for every such assignment.

This settles \(m=6\) of [Tomar v5, Conjecture 10.6](https://hexagonmath.org/pdf/2612.00226v5#page=57), not the already-known conditional tensor exponent \(1125/28\) for the thirteen-cycle complement. This argument adds no size \(m\ge7\).

## 1. Cut weights and the actual charged score

Use the half-Crofton measure of unoriented lines. For convex cyclic input each proper cut isolates a consecutive block of smaller width \(1,\ldots,6\); the 78 masses are nonnegative, and the distance between two labels is the sum of the masses separating them. Let \(W\) be their sum, so \(S=2W\). The cut coefficients in \(23D-468S\) by width are
\[
 (-660,-430,-246,-108,-16,30).
\]
Write \(c_i\) for the weight of the width-six block at start \(i\); its cap chord \(d_i\) does not cross that cut, so \(d_i+c_i\le W\). A completely collapsed configuration (\(W=0\)) is immediate; otherwise \(W>0\).

Let \(f_0,\ldots,f_{5}\) be a far block with preceding and following caps \(L,R\). Define \(d=|LR|\), \(A_a=|Lf_a|\), \(B_a=|Rf_a|\), and \(\delta_a=A_a-B_a\). The ordered crossing-diagonal triangle inequality gives nondecreasing \(\delta\) along the entire far chain, also at its interior side positions. Once the nearer-preceding count is \(k\), the nearer labels may be treated as an initial part of length \(k\) and a terminal part of length \(6-k\). A closer-cap tie has \(\delta_a=0\); sorting only the assignments inside the zero group leaves the total absolute mixed charge unchanged. This does not reorder geometric sites.

For general \(m=6\) let \(P_F\) be the far path length including its two cap edges, \(D_F\) the sum within the far labels, and \(r_j=|f_{j-1}f_j|\) for \(1\le j<m\). The signed charge-free score is
\[
 J=m^2P_F-D_F-m\sum_a(A_a+B_a).
\]
For completeness, on a cut with both caps on one shore and \(j>0\) far labels separated from them, the connector path crosses twice and the radial sum counts \(2j\); the coefficient of \(J\) is \((m-j)(2m-j)\). If the caps are split it is \(-j(m-j)\), since the connector crosses once and the radial sum counts \(m\). Cuts separating no relevant labels contribute zero. This is also the half-Crofton form of the charge-free score at degeneracy.

Put \(N_j(k)=\min(j(m-k),k(m-j))\). Exact telescoping gives the mixed charge \((m-1)\sum_jN_j(k)(\delta_j-\delta_{j-1})/m\). Consequently an adverse score forces the linear row
\[
 (m-1)\sum_jN_j(k)(\delta_j-\delta_{j-1})-mJ\ge0.
\]
It also forces \(-\delta_{k-1}\ge0\) when \(k>0\) and \(\delta_k\ge0\) when \(k<m\). A coarser valid row, used for all candidate blocks, replaces \(N_j(k)\) by \(j(m-j)\), since the differences are nonnegative. Each adverse assignment may be taken independently of those on other blocks.

On side \(j\), put \(a=j(m-j)\) and \(q=(m-1)N_j(k)/m\). Charging within-far distances along the far subchains gives \(D_F\le\sum_j a r_j\). The two radial sums telescope against the cap edges: \(\sum A_a-mA_0=\sum_j(m-j)\Delta_jA\) and \(\sum B_a-mB_{m-1}=-\sum_j j\Delta_jB\). Thus the directional loss term on side \(j\) is \(U\Delta_jA-V\Delta_jB\), with \(U=m(m-j)+q\) and \(V=mj+q\). If the caps subtend angle \(\theta\) at the running side point, its norm is \(\sqrt{m^2(m-2j)^2+4UV\sin^2(\theta/2)}\). The remaining base coefficient is \(m^2-a\).

The actual half-Crofton mass \(h_j\) separating both side endpoints from both caps gives \(|XL|+|XR|\ge d+2h_j\) all along the side. The cosine law (or the ellipse identity at fixed sum) gives \(\sin(\theta/2)\le d/(d+2h_j)\) when the denominator is positive. Coincident caps give identical gradients almost everywhere and zero angle, and zero-length sides contribute zero. The following rational half-sine cutoffs, with column \(j=1,\ldots,5\), leave a positive coefficient \(>1/4000\) by exact squaring:
\[
\begin{array}{c|ccccc}
k&1&2&3&4&5\\
0&19/26&29/39&29/39&29/39&19/26\\
1&10/19&21/34&25/38&2/3&25/37\\
2&5/9&19/36&17/29&21/34&17/27\\
3&23/39&21/37&19/36&21/37&23/39
\end{array}
\]
Counts above three use the reflected rows. The uniform value \(10/19\) leaves a coefficient \(>1/4000\) in every case. Hence the negation of the theorem implies the global rows \(9d_i-20c_i\ge0\), \(9W-29c_i\ge0\) for every start. If all positions are distinct, a passing angle test gives a strictly positive score because every far chain has positive length, so the same weak rows also follow when there is one *nonpositive* assignment per split. This proves that the same eventual contradiction gives the strict distinct-position assertion, rather than assuming it.

## 2. The exhaustive finite chart

Assume that every block has an adverse assignment as above. Rotate a maximizing \(c_i\) to start zero and reflect if its chosen adverse count exceeds three. For \(k=0\), the uniform \(19/26\) on its row gives the two necessary rows \(7d-38c_0\ge0\) and \(7W-45c_0\ge0\). For \(k=1,2,3\), at least one of its five far sides fails its passing test. If its threshold is \(a/b\), the necessary failure row is \((b-a)d-2ah_j\ge0\). Counts one and two retain all five sides. Count three stays the same under reflection about the chosen far block and has a palindromic angle row, so only three sides are needed. Reflection preserves all global guards and the maximality of \(c_0\). This gives exactly \(1+5+5+3=14\) covering leaves.

All coefficient certificates use products of nonnegative cut-weight or necessary linear forms and homogeneous Euclidean quadratic rows. The basic quadratic families are cyclic Ptolemy and the squared quadrilateral inequality
\[
 |AB|^2+|BC|^2+|CD|^2+|DA|^2-|AC|^2-|BD|^2\ge0,
\]
which is the squared norm of \(A-B+C-D\). The new cap-projection rows for each far side \(P,Q\) and its caps \(L,R\) are
\[
 2d|PQ|\ \pm\big[(|QL|^2-|QR|^2)-(|PL|^2-|PR|^2)\big]\ge0.
\]
They follow from the exact dot-product identity and Cauchy--Schwarz, not from assuming that squared radial differences are monotone. The optional branch-aware midpoint rows in the replay are also genuine: along a side, \(|\nabla\delta|\le2d/(d+2h)\) where the denominator is positive, so \(2d|PQ|-(d+2h)(\delta_Q-\delta_P)\ge0\). If \(P,Q\) are both in the nearer-left part, let \(v=-\delta_Q\); if both are in the nearer-right part, let \(v=\delta_P\); otherwise set \(v=0\). Monotonicity of the actual unsquared \(\delta\) gives \(|\delta(X)|\ge v\) at the midpoint \(X\). The midpoint identity then gives
\[
 |PL|^2+|PR|^2+|QL|^2+|QR|^2-|PQ|^2-(d+2h)^2-v^2\ge0 .
\]
These rows are safe at zero ties, collapsed sides and coincident caps. Replaying the supplied coefficients in fact needs no nonzero multiplier on the optional midpoint rows.

## 3. Exact contradictions

In each leaf a positive integer combination of its allowed nonnegative rows has all \(78\cdot79/2=3081\) quadratic monomial coefficients strictly negative. Since \(W>0\), at least one nonnegative cut variable is positive and its square has a negative coefficient. This contradicts nonnegativity of the combination. All fourteen leaves therefore fail, so one actual far block works against every tie assignment.

The fourteen fixed certificates in reproducibility entry B23 use 3,126 positive multipliers and pass 43,134 signed coefficient checks. A separate reconstruction evaluates each quadratic on coordinate basis vectors and their pair sums to recover each monomial coefficient, rather than importing the search or the official convolution. The largest coefficient over the fourteen leaves is \(-225\); the last \(k=1\), first-side branch has 473 positive multipliers and largest coefficient \(-89873\). The proof uses no approximated geometric input and no numerical search at replay time.

## 4. A quantitative version with the same leaves

In fact the selected block can be taken to satisfy \(E_{\rm bal}\ge\ell/4000\) simultaneously for every closer-cap tie assignment, where \(\ell=\sum_{j=1}^{5}r_j\) excludes the two cap links. If every block instead has some score below \(\ell/4000\), its far chain cannot have length zero (the collapsed-chain score is zero). Every passing angle gate still contradicts this hypothesis, since its pointwise coefficient is strictly greater than \(1/4000\).

In each leaf replace only its chosen adverse-score linear row and each coarse adverse-score linear row \(L\) by \(4000L+6\ell_i\), using their respective far-chain lengths. These shifted rows are nonnegative under the assumed failure: \(L=-6E_{\rm bal}\) for the exact score, and \(L\ge-6E_{\rm bal}\) for the coarse charge envelope. Multiply every other linear row by \(4000\), form products from the scaled linear rows, and multiply every geometric quadratic row by \(4000^2\). Keep the original positive integer multipliers. The certificate still has all coefficients strictly negative; the largest of the 43,134 coefficients is \(-3,595,272,000\). The quantitative replay uses the immutable original certificates and does not replace the qualitative proof.
