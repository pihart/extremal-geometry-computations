# Explicit Narain metrics

Run these commands from this directory with Python 3.10 or later and assertions enabled. The charge-17 verifier uses NumPy and SymPy. Charge 19 uses SymPy and a C++17 compiler (`c++`, or set `CXX` to the compiler executable). The charge-21 shell and charge-22/23 rotation checks use NumPy and a C11 compiler (`cc`).

| Command | Quantity checked |
| --- | --- |
| `python3 -B c13/full_certificate.py` | The rational charge-13 metric has 26 shortest vectors, all of spin zero. Its gap exceeds 1.5013. |
| `python3 -B c17/verify.py` | A rotated charge-17 gluing has one shortest antipodal pair. Its gap exceeds 1.6524. |
| `python3 -B c19/verify.py` | A charge-19 cyclic gluing has one minimizing representative up to cyclic shift and simultaneous sign. Its gap exceeds 1.8423. |
| `python3 -B uniform.py` | The two-torsion discriminant classes and equality witnesses for the uniform boost of gap 3/√2 at charges 21, 22, and 23. |
| `python3 -B c21/verify.py` | The shortest-shell moment identities and ranks 231 and 210 used for strict local maximality at charge 21. |
| `python3 -B orient/verify.py` | The rotated charge-22 and charge-23 gluings attain 2000/√847119 and 15/(2√11), respectively. |

The first three commands print the exact gap as a rational number. The matrix files `c17/metric17.json` and `c13/full_metric.json` give the rational metric and reduced enumeration data. The charge-19 generator and metric are specified by their circulant columns in `c19/verify.py`. At charges 22 and 23, `orient/rotation-22.txt` and `orient/rotation-23.txt` give the integer matrices whose scaled polar factors define the rotations.

The Gram matrices in `c17/L17d.json` and `orient/grams.json` are the entries L17d, Kp21, L22, and L23 in [Jacques Martinet’s Leech-section tables](https://jamartin.perso.math.cnrs.fr/Lattices/Lambda.gp).

## Rotating one factor

For the orthogonal pairing $O$ and stretch $r>1$, put $p=(r^2-1)/(r^2+1)$
and $C=(1-p^2)^{-1/2}$. A vector $(x,y)$ of initial energy
$E=(\|x\|^2+\|y\|^2)/2$ has deformed energy $E'=C(E+p\langle x,Oy\rangle)$.
In particular $E'\ge E/r=C(1-p)E$. For pure vectors the minimum is $2C$.

At charge 17, use the specified rotation and $r=157/100$. For a mixed
vector of nonzero spin $s$, the two squared norms are at least $3/2$ and
differ by $2|s|$, so $E\ge 3/2+|s|$. The inverse stretch gives
$E\le C(E'+p\sqrt{E'^2-s^2})$, ruling out $E'\le1.653$ for these vectors
(only $|s|=1$ could lie this low). At spin zero the norms agree.
The inequality $E'\ge E/r$ reduces enumeration to equal squared norms
below $21/8$ in matching discriminant classes. The least energy is
$1.652499\ldots$, attained by one antipodal pair.

At charges 22 and 23 use $p=391/1000$ and $p=7/15$, respectively.
To exclude energies below $2C$, only mixed vectors with $E<2/(1-p)$
require enumeration. Unequal squared norms differ by at least two,
giving $E\ge m(R^*)+1\ge 2/(1-p)$. For equal squared norms the
remaining shells are $8/3$ and $3$ at charge 22 and $3$ at charge 23.
The verifier uses the rational approximation $P$ to its orthogonal polar
factor $O$ and certifies
$E+p(\langle x,Py\rangle-\|P-O\|E)>2$ on every matching pair in these
shells. Here the error bound follows from $\|x\|\|y\|\le E$.

Pure vectors attain $2C$. Any mixed vector attaining $2C$ at the cutoff
must have equality in $E'\ge C(1-p)E$, which requires $x=-Oy$.
Thus the deformed components of every minimizing vector are collinear
after identification by $O$. Their tensors are orthogonal to the
skew-symmetric matrices, so the local maximality criterion gives a
further increase beyond $2000/\sqrt{847119}$ and $15/(2\sqrt{11})$,
respectively.
