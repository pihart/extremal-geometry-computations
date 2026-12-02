# Doubling the charge-five optimizer

Each copy of the diagonal gluing of $D_5$ has Euclidean shape $D_{10}^+$. Its only nonzero vectors of squared norm below four are the roots $\pm e_i\pm e_j$ and half-vectors of squared norm $5/2$. Rotate the second copy by $U=R\oplus R$, where $R$ is the orthogonal circulant with first column
$$
h=(2192,10752,-868,-4963,6692)^T/13805.
$$
This rotation preserves the two chiral blocks. Let $\rho$ be the largest absolute pairing $|v^TUw|$ over roots $v,w$. Choose the diagonal stretch from the addition and doubling construction with $(r-r^{-1})/(r+r^{-1})=1/\rho$. The resulting energy of $(v,w)$ is
$$
\frac{\rho}{\sqrt{\rho^2-1}}
\left(\frac{a+b}{2}+\frac{v^TUw}{\rho}\right),
\qquad a=\|v\|^2,\quad b=\|w\|^2 .
$$

The exact checks in [verify.py](verify.py) give $\rho=4655/2761>5/3$. The bracket equals one on a single root and is at least one on every pair of roots. For a root and a half-vector, the absolute pairing is at most $\sum_i |h_i|<5\rho/4$ by the row and column sums of $U$, so the bracket exceeds one. For a root and a vector of squared norm $b\ge4$, Cauchy–Schwarz gives $|v^TUw|/\rho\le\sqrt{2b}/\rho<b/2$. If $a,b\ge5/2$, the bracket is at least $(a+b)(1-1/\rho)/2>1$. This proves that the gap equals $\rho/\sqrt{\rho^2-1}=4655/\sqrt{14045904}$.

For strictness, let $P$ be the coordinate shift $e_i\mapsto e_{i+1}$ modulo five and replace $R$ by $R\exp(t(P-P^T))$. With indices starting at zero, every maximizing absolute root pairing has the same signed expression $h_1-h_2-h_3+h_4$. Its derivative at zero is $-12250/13805$. The root pairs form a finite set, so their maximum decreases for small positive $t$. The strict half-vector bound and $\rho>5/3$ persist by continuity. Choosing the stretch again with this smaller $\rho$ therefore gives a larger gap.

Run `python3 -I -S -B verify.py` to check the orthogonality, extremal pairings, derivative and numerical inequalities using integer and rational arithmetic.
