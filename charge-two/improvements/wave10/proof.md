# Wave 10: a maxima-specific active-basis cover

This is a general finite-cover improvement for c>=2. It uses the established
full-family local criterion and integral Hermite normal form, not the known c=2
classification. The vector lists below are valid at maxima represented by the
specified active bases; they are not asserted to describe minima throughout an
open neighborhood. The globally validated transverse solver needs only this
pointwise active-vector coverage.

## 0. A classical sharper minimum cap

Use Blichfeldt's bound, with the following elementary gauge proof included to
make the constants explicit. Normalize a lattice so its minimum distance is2.
Set f(x)=max(0,1-||x||^2/2). At any translate, let x_1,...,x_m be the lattice
points contributing positive weight. Their pairwise squared distances are at
least4, so

    m sum_i ||x_i||^2 - ||sum_i x_i||^2
      = sum_{i<j} ||x_i-x_j||^2 >= 2m(m-1).

Hence sum_i f(x_i)<=1 (the empty case is immediate). Integrating over a period
cell gives det(Lambda)>=integral f. In dimension n=2c, the latter integral is
2^(c+1) pi^c/((2c+2)c!). Rescaling a covolume-one lattice of squared minimum mu
to minimum distance2 gives

    mu^c <= 2^c (c+1)! / pi^c.

Since pi>3, the least integer B satisfying (3B)^c>=2^c(c+1)! is a strict cap
mu<B. This is the classical Blichfeldt bound, not a new packing result; compare
Wen, Chang and Weng, *Improved Upper Bounds on the Hermite and KZ Constants*,
2019, equation(2), https://www.cs.mcgill.ca/~chang/pub/WenCW19.pdf .

At c=2 the cap remains2. At c=3 it improves the elementary volume cap from3 to2:
the raw active-pairing matrix search is then3^15=14,348,907, and each pairing-grid
vector list has at most364sign pairs before pruning. These are exact input-size
bounds, not an executed c=3 enumeration. General counts remain large.

## 1. Every maximum has a full-rank shortest shell

In physical coordinates v=(x,y) with split form diag(I_c,-I_c), the tangent
derivative tensors are x y^T. At a local maximum they span all c-by-c matrices
and have a positive balance sum_v lambda_v x y^T=0 with every lambda_v>0.
The x projections span R^c: otherwise a nonzero vector annihilating all x would
annihilate the left side of every tensor, contradicting tensor spanning. Likewise
the y projections span R^c.

Consequently X=sum lambda_v x x^T and Y=sum lambda_v y y^T are positive definite,
and the weighted ambient covariance is

    sum_v lambda_v v v^T = diag(X,Y) > 0.

The full shortest shell therefore spans R^(2c). This does NOT say that an arbitrary
c^2+1-vector isolating support spans the ambient space; the rank-deficient supports
retained in previous waves remain necessary.

## 2. A bounded-index active basis and bounded pairing matrix

Put n=2c and choose n independent shortest integer columns V. Let G be the
compatible positive metric, det(G)=1, and mu its squared minimum. Let B be an
integer with mu<B for every compatible determinant-one lattice; Section0 supplies
such B. Write D=abs(det V), a positive integer.
The positive Gram matrix M=V^T G V has diagonal mu, so Hadamard gives

    D^2=det M <= mu^n, hence D <= mu^c < B^c.

For Q=V^T K V, compatibility Cauchy gives |Q_ij|<=mu<B. Its diagonal is even,
its signature is (c,c), and det Q=(-1)^c D^2. Thus enumerate all symmetric integral
Q with even diagonal and entries in {1-B,...,B-1}, retaining the indicated
signature and square-determinant/index conditions. This bound is directly on
pairings between shortest vectors and does not require LLL coordinate boxes.

Signed permutations of the chosen columns preserve shortestness and index, so
one may first retain one Q from each signed-permutation congruence class. For a
canonical Q, all Hermite embeddings in the next step must still be enumerated;
the change of active-basis order is not a reason to reuse just one old embedding.

## 3. Correct ambient Hermite normalization

Under the column-HNF convention, HNF(V^T)=V^T U for a unimodular integer U.
Transpose to obtain R=U^T V. This is a LEFT ambient coordinate change: it does not
replace the selected shortest columns by arbitrary linear combinations. In this
row-Hermite convention R is lower triangular, its diagonal is positive, and

    0 <= R[j,i] < R[i,i] for j>i,  product_i R[i,i]=D.

These conditions enumerate a finite complete set at each D. For each retained
Q and R put K'=R^{-T} Q R^{-1}. Retain it only if it is integral with even diagonal.
Its determinant and signature already make it even unimodular split. Primitive
columns and pairwise saturated column spans are additional necessary shortest-
vector conditions; their exact integer tests may safely prune R.

Every original maximum transforms to a metric with such a retained (Q,R,K').
Different records with the same K' may have different active-basis covers, so
they must not be discarded solely because their K' matrices coincide. Keep them
separate or union their finite vector lists before an explicitly justified merge.

## 4. A small complete active-vector list from integral pairings

At a represented maximum, each column r_i of R is shortest. For any other shortest
integer vector z, put w=R^T K' z. Each w_i is integral and satisfies

    |w_i| <= sqrt(q_G(r_i) q_G(z)) = mu < B.

Since R^T K' is invertible, enumerate the finite grid
w in {1-B,...,B-1}^n excluding zero and solve

    z=(R^T K')^{-1} w.

Keep integral z, normalize its sign and deduplicate. This produces at most
((2B-1)^n-1)/2 sign pairs and contains every shortest sign pair at the maximum.
Sign normalization must be done after inversion: the inverse map need not preserve
the first-nonzero sign. The implementation enumerates both w signs and normalizes z.

An independent cofactor bound can further prune the list. Write z=R a. Then
b=D a is integral, and Cauchy in M=R^T G R gives

    a_i^2 <= mu (M^{-1})_ii <= mu^n/D^2,
    hence |b_i| < B^c.

The second inequality uses the cofactor formula and Hadamard on the (n-1)-row
principal Gram minor, whose diagonal is mu. Keep only vectors satisfying this
integer coefficient bound, primitive vectors, the self-pairing bound, and
saturated-pair conditions against each R-column. The same vector up to sign is
exempt from the pair-independence test. All filters are necessary at the maximum.

These lists need not be complete in a neighborhood of the maximum or at other
metrics where the R-columns cease to be shortest. They are used only to cover
transverse active supports for candidate generation. Complete-shell validation
of every solved candidate is still performed independently.

## 5. General complete enumeration substitution

Enumerate the finite (Q,R,K') records and their finite vector lists. Enumerate every
(c^2+1)-subset that survives necessary pairing/saturation tests. Skip ambient
equal-length rank below c^2; merge branches only by previously proved exact kernel
or isometry equivalences. Apply the nonsingular compatibility solver, global
shortest-shell/local classifier and arithmetic deduplicator. Every maximum has
a record and all its active vectors in that record's list; Wave 3 supplies an
isolating transverse subset. Thus every maximum appears, and global validation
ensures every accepted output is a true maximum. All stages terminate by the
finite-cover and solver arguments already proved.

This replaces the LLL chart/type cover for maxima enumeration. It does not supply
a neighborhood-wide minimum formula or a practical complexity bound. Bounded
pairing-matrix enumeration and support subsets can still grow rapidly with c.

## 6. Exact c=2 cover counts

Here B=2, so Q has zero diagonal and six independent entries in {-1,0,1}:729
matrices before filtering. Exactly300 have determinant1 and120 have determinant4,
all split; no determinant9 occurs. Thus420 pairing matrices survive, falling into
six signed-permutation classes. The row-Hermite counts at indices1,2,3 are1,15,40.

For the six canonical Q matrices, seven Hermite embeddings produce integral-even
K'. Three fail necessary primitive/saturated-column conditions. The four remaining
records all have D=1 and R=I, with four marked K' matrices. These are complete
active-basis cover records, not four inequivalent maxima. Each record has at most
40 sign pairs before further necessary pruning. The previously enumerated858,236
LLL marked types are therefore unnecessary for this maxima-specific c=2 cover.

The input-cover counts and every signed-permutation assignment are recorded in
evidence/wave10-active-cover-c2.json. Candidate solving and its actual completion
status are separate evidence; a cover count alone is not an executed classification.

After primitive/pairing/cofactor and basis-pair saturation filters, the four
active-vector lists have9,9,12,16 sign pairs. Pairwise clique generation gives
126,126,246,480five-vector supports, respectively. Exact kernel grouping under
signed-permutation K-isometries leaves69,69,129,38groups (305total), with no ambient
rank skips. The branch manifest covers all four active-basis records, but those
305branches have not yet been solved in this wave.
