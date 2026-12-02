# The simplex domain at rank nine

For the larger-Hermite member of a dual pair, scaled to squared minimum four, let $D=\det Q$ and $u=m(Q^{-1})$. If $Q$ has trace marking by $P_S$ in the notation of Géraud-Stewart and Naccache, then $\gamma'(Q)\le 46/25=1.84$.

Use the change of variables in §5.5 of their proof. The positive matrix $Y$ has blocks $A,b,t$ of sizes eight and one, $\det Y=9D/5120$, $\operatorname{tr}Y^{-1}\le9$, $(Y^{-1})_{99}\ge20u/9$, and $\operatorname{tr} A+10t\ge18$ from the nine simplex contacts. These identities are the only domain-specific ingredients. [Géraud-Stewart and Naccache, pp. 20–21](https://opencryptology.org/2026/2825.pdf)

Suppose $\gamma'(Q)>g=46/25$. Orientation gives $D<(4/g)^9$ and $u>g^2/4$. Write $q=t-b^TA^{-1}b$, $\xi=A^{-1}b$, $r=|\xi|^2$, $U=\operatorname{tr} A^{-1}$. The Schur complement gives
$$\det Y=q\det A\le D_0=\tfrac9{10}(2/g)^9,\quad 1/9<q\le9/(5g^2),\quad U+(1+r)/q\le9,\quad t=q+\xi^TA\xi.$$
In a box $q\in[l,h]$ we have $U\ge8(l/D_0)^{1/8}$, $r\le h(9-8(l/D_0)^{1/8})-1$. Within a further interval $r\in[v,w]$ we have $U\le U_+=9-(1+v)/h$. If the largest eigenvalue of $A$ is $x$, AM–GM for the other seven implies
$$U\ge 1/x+7(xl/D_0)^{1/7}.$$
The right-hand side increases at $x\ge(D_0/l)^{1/8}$. It thus certifies an upper endpoint $L$ for $x$ as soon as its value at $L$ exceeds $U_+$.

For $K\ge1$, put $F(z)=(1+K)\log z+K/z+1-K-z$. Its derivative is $-(z-1)(z-K)/z^2$, and $F(1)=0$. Consequently $F(L)\ge0$ implies $F(z)\ge0$ throughout $0<z\le L$ when $L\ge1$. Summing over the eight eigenvalues gives
$$\operatorname{tr} A+10t\le 8(1-K)+(1+K)\log(D_0/l)+KU_++10h+10Lw.$$
The [exact checker](simplex_domain.py) splits $q$ at width $1/500$, $r$ at width $1/200$, and chooses $L$ and $K$ in steps of $1/10$. Roots are bounded by integer powers on a rational grid. The logarithms use $\log z=2\operatorname{atanh}((z-1)/(z+1))$ with a rational geometric remainder. At $g=46/25$ every box has right-hand side below $17.964$, contradicting the required 18. Run `python3 simplex_domain.py 1.84` to reproduce the bound. This is a single-domain estimate; the global theorem also checks the other perfect-form domains.
