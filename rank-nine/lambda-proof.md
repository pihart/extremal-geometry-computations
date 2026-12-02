# Trace estimates for the laminated rank-nine reference form

**2026-11-28.** Let \(Q\) be a rank-nine Gram matrix with squared minimum four and Hermite invariant at least that of its dual. If \(\operatorname{tr}(Q^{-1}P_\Lambda)\le9\), where \(P_\Lambda\) represents the laminated lattice at minimum four, then
\[
 \sqrt{4m(Q^{-1})}\le 46/25 = 1.84.
\]
The simpler argument at the end gives \(15/8\) for both \(P_\Lambda\) and the simplex reference \(P_S\). These statements concern only the indicated trace domains. They require the block-coordinate lemmas of Géraud-Stewart and Naccache, independently of the census used to identify domains. [Original paper, Lemmas 12–13 and their applications, pp. 17–21](https://opencryptology.org/2026/2825.pdf#page=17)

### Block bounds

Put \(D=\det Q\) and \(u=m(Q^{-1})\). A counterexample to a proposed bound \(g\) must satisfy both \(4u>g^2\) and \(D<(4/g)^9\), since the Bergé–Martinet invariant is at most the larger Hermite invariant \(4D^{-1/9}\).

In the laminated coordinates of the cited paper write
\[
 Y=\begin{pmatrix} A & b\\ b^T & t\end{pmatrix},\quad
 \xi=A^{-1}b,\quad q=t-b^T\xi,\quad U=\operatorname{tr}(A^{-1}),
 \quad r=q(9-U)-1.
\]
The eight-dimensional block \(A\) is positive definite. The reference trace condition says \(\operatorname{tr}(Y^{-1})\le9\), so block inversion gives \(0\le |\xi|^2\le r\) and \((Y^{-1})_{99}=1/q\). Put \(T=(4/g)^9/512\). The cited lemma and coordinate formulas give
\[
  1/q\le\det Y=D/512<T,\qquad 1/q\ge 2u,\qquad
  \det A=\det Y/q<T/q .
\]
Hence \(1/T<q<2/g^2\) and \(0\le r\le9q-1\).

For each \(i\le8\), the lattice vectors corresponding to \(e_i\pm e_9\) have \(Y\)-squared length at least two. Taking the less favorable sign and summing gives \(16\le\operatorname{tr}A+8t-2\|b\|_1\). Since \(t=q+\xi^TA\xi\), and \(\|A\xi\|_1\ge\|A\xi\|_2\), every upper bound \(L\ge\lambda_{\max}(A)\) gives
\[
  16\le \operatorname{tr}A+8q+L\max(0,8r-2\sqrt r).
\]
Indeed the off-diagonal terms are at most \((8|\xi|-2)\|A\xi\|_2\), which is nonpositive if \(|\xi|\le1/4\), and otherwise at most \(L(8|\xi|^2-2|\xi|)\). The positive part increases with \(|\xi|\).

### Rectangle verification at 46/25

On a rectangle \([q_0,q_1]\times[r_0,r_1]\) let \(V=9-(1+r_0)/q_1\) and \(\beta=q_0/T\). Then \(U\le V\) and \(\det A^{-1}>\beta\). These are incompatible if \(V\le0\) or \((V/8)^8<\beta\). Otherwise choose a rational \(L>0\) with \(\alpha=1/L\) satisfying
\[
  8\alpha\le V,\qquad \alpha ((V-\alpha)/7)^7 <\beta .
\]
If the least eigenvalue \(x\) of \(A^{-1}\) were at most \(\alpha\), AM–GM on the other seven would bound \(\det A^{-1}\) by \(x((V-x)/7)^7\). This increases up to \(V/8\), giving the contradicted bound \(\det A^{-1}<\beta\). Thus \(L\) bounds the largest eigenvalue of \(A\).

For \(a\ge2\), the function \(\psi(x)=a\log x+(a-1)/x+2-a-x\) vanishes at one and has derivative \(-(x-1)(x-a+1)/x^2\). If \(L\le1\), or if \(L>1\) and \(\psi(L)\ge0\), then \(\psi(x)\ge0\) throughout \((0,L]\). Applying this to the eight eigenvalues of \(A\) gives
\[
 \operatorname{tr} A\le a\log(T/q_0)+(a-1)V+8(2-a).
\]
Use this upper bound in the contact inequality, replace \(q,r\) by \(q_1,r_1\) there, and discard the rectangle whenever its right side is below 16.

Run `python3 lambda-block.py`. Starting with the rectangle containing all possible \((q,r)\), it applies the two exclusion tests and bisects the longer side of each unresolved rectangle. For the contact test it selects \(L\) on the mesh \(1/256\), chooses \(a\) on the mesh \(1/512\), and proves \(\psi(L)\ge0\) by rational inequalities. For \(x\ge1\), the first twenty terms in the series for \(2\operatorname{arctanh}((x-1)/(x+1))\) bound \(\log x\) from below; the omitted tail is at most \(2y^{41}/(41(1-y^2))\) for \(y=(x-1)/(x+1)\). All square-root lower bounds use integer square roots. At \(g=46/25\), 183 rectangles require the contact test. Its largest accepted right side is at most \(15.999881\). The other rectangles are excluded by AM–GM. These are upper enclosures over a covering, with no inference about the optimal constant of the domain.

### The elementary 15/8 comparison

At \(g=15/8\) the elementary proof uses one rectangle per form. For the simplex reference, Lemma 13 and the coordinate formulas give \(\det Y=9D/5120\), \(\det Y\ge(81/100)/q\), \(1/q\ge20u/9\), and \(\operatorname{tr} A+10t\ge18\). The rational bounds below therefore follow from the determinant cutoff, \(4u>g^2\), and the two block lemmas.

| Reference | Upper bound \(T_0\) for \(\det Y\) | Lower bound \(q_0\) | Upper bound \(q_1\) | Upper bound \(r_1\) |
|---|---:|---:|---:|---:|
| \(P_\Lambda\) | 1.788 | .559 | .57 | .19 |
| \(P_S\) | 1.609 | .503 | .512 | .068 |

For the last column, AM–GM gives \((U/8)^8\ge\det A^{-1}> q_0/T_0\), whereas \(r\ge r_1\) would imply \(U\le9-(1+r_1)/q_1\). The corresponding rational inequalities contradict one another. The eigenvalue estimate above with \(L=3\), \(V=9-1/q_1\) holds in both rows. The logarithm bound is \(\log(T_0/q_0)<1.17\) for both. Taking \(a=4\) is valid up to \(L=3\) by the derivative test. Thus
\[
 \operatorname{tr}A\le 11+4(1.17)-3(1+r)/q_1.
\]

For \(P_\Lambda\), insert this in the contact inequality. The \(r\)-dependent part is at most \(-3r/q_1+3\max(0,8r-2\sqrt r)\), a convex function on \([0,.19]\). Its endpoint maximum is at most .98 using \(\sqrt{.19}>.43\). The resulting right side is below 15.957. For \(P_S\), use \(t=q+\xi^TA\xi\le q_1+3r\). The resulting upper bound for \(\operatorname{tr}A+10t\) is at most \(11+4(1.17)-3/q_1+10q_1+(30-3/q_1)r_1<18\). Both cases contradict their contact inequalities. The same script checks every rational comparison in these two rows.
