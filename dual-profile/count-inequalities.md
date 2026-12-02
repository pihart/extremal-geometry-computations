# Count inequalities for Corollary 8.6

Use the notation of Theorem 8.5. The count vector $m$ averages the shell counts of the lattice and its dual. All squared lengths below are in units of their common squared minimum $d$.

At each rank take $d$ equal to the claimed upper endpoint for $\gamma'_n$.
The half-sum inequality bounds the counts in a nonzero parity class.
For $0<s<1$, a pair of normalized squared length below $2-s$
precludes every other pair below $2+s$, by the parallelogram identity.
Otherwise the pairs below $2+s$ have absolute cosines at most $z=s/(2+s)$,
so the trace bound for their Gram matrix limits their number to
$\lfloor n(1-z^2)/(1-nz^2)\rfloor$ when $nz^2<1$.
A weighted count follows from the centered projectors $X_i=u_i u_i^t-I/n$,
one for each unit direction in the class. Choose $a_i\ge0$ so that
$\langle X_i,X_j\rangle\le-a_i a_j$ for $i\ne j$. With $D_0=1-1/n$
and $t_i=a_i/(D_0+a_i^2)$, set $S=\sum_i a_i t_i$. Since $t_i\ge0$
and $\|X_i\|^2=D_0$, we have
$$
 0\le\Big\|\sum_i t_iX_i\Big\|^2
 \le\sum_i(D_0+a_i^2)t_i^2-\Big(\sum_i a_i t_i\Big)^2=S-S^2.
$$
Thus the costs $a_i^2/(D_0+a_i^2)$ sum to at most one in each class.
In ranks $14$, $15$, and $19$--$21$, these weights and the cumulative
counts conditional on the shortest occupied interval suffice. Below
normalized squared length four all nonzero vectors lie outside the zero
parity class. Longer spatial sums must also count that class.

## Constraints from packing

The packing proofs (Zubrilina and Kravatskiy, as cited in §8) supply
two further kinds of constraints. In ranks $18$, $22$, $23$, and $26$,
their direct bounds on interval counts hold on each lattice and hence
on the weighted average $m$. In rank $26$ we add the interval lower
bounds for the signed compact corrections to the parity-class weights,
retaining the same upper bound for their sum. This direct inequality
and the parity counts suffice in rank $26$. In ranks $17$,
$18$, $22$, and $23$, the spatial sum bounds also give Fourier-transformed
constraints by Theorem 8.5 with $b=0$.
The densities have product $D^2$, where $D=v_n(\sqrt d/2)^n$. Dividing
by their common upper bound $U$ shows that each is at least $D^2/U$,
which exceeds the density thresholds required by these count estimates.

## The two cases in rank 16

In rank $16$ this density floor makes the packing estimates exhaustive
for the two ranges of the number of antipodal pairs of squared length
at most $53d/48$. A lattice with at least $3651$ pairs has density
strictly below $D$, so at most one partner has a high count. For two low
counts use the low-count test twice. For mixed counts normalize each
partner's test by $\widehat g(0)=1$ and take the pointwise minimum of
the two transforms as their common lower bound after Poisson summation.
Write $A_h<A_\ell$ for the high- and low-count spatial bounds. Since the
densities are $D/V$ and $DV$, the high partner's normalized weight in
the average is at least $D/(D+U)$. The weighted mean of the two spatial bounds
is therefore at most
$A_\ell+(A_h-A_\ell)D/(D+U)$. A separate test excludes each case at
the same $d$.

## Test functions and higher ranks

In ranks $16$–$18$, $22$, $23$, and $26$, the odd Laguerre expansion
also uses a positive multiple of the Fourier eigenfunction
$e^{-\pi z\|x\|^2}-z^{-n/2}e^{-\pi\|x\|^2/z}$ with $z>1$.

In even ranks $28$--$48$, the packing estimates
(Zubrilina and Kravatskiy, as cited in §8) supply a further saving:
the unused negative contribution of a vector in a spatial estimate gives
$b\ge0$ in Theorem 8.5. Here the spatial bound
holds for every lattice of the specified minimum. In particular, rank
$36$ uses the uniform bound on the spatial sum before the packing
proof's further deduction for a dual plane. Interval lower bounds for
$\widehat g+b$ now constrain $m$. For odd ranks $25$--$47$ the same criterion uses Laguerre index $n/2-1$.
In ranks $25$--$35$ the spatial bound comes from the angular packing estimate before any assumption of perfection. Ranks $37$ and $39$ use the joint-plane estimate with zero dual gap. Ranks $41$--$47$ use the uniform spatial bound, including the origin correction at rank $47$. The certificates enclose the half-integral powers in these bounds by rounding outward.
In every rank the certificate verifies the interval bounds and tail sign
and bounds $\sum_i h_i m_i$ under the applicable count constraints.
Substitution in Theorem 8.5 gives the strict bound.
