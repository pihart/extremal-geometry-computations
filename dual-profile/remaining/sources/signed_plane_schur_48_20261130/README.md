# 48D lattice packing: signed weighted-plane Schur improvement

**Strict upper bound for all rank-48 lattice packings:**
`34507530298811410697/10^26 = 0.00000034507530298811410697`.
It is about 0.00921402% below the preceding project certificate, not 1%. The lattice-only scope does not imply any improvement for arbitrary periodic or unrestricted packings.

## Frozen inputs and scope

Previous project main `06ca5fea8349d78d88f797548a3914e619c70baa`, `LATTICE_UPPER_BOUNDS_9_48.json` row 48, exact preceding published upper `34510710122965769/10^23` = 0.00000034510710122965769. Replay that parent at the pinned package `verifications/lattice/joint_fourier_plane_20261122/`: its `certificates.json` Git blob `44879553832570a7361404829978e92574b838ff`, key 48, and `verify.py` blob `2a78b66931850a2bb4500c17c9368ee4ecd493b0`; it checks the archived parent proof SHA256 `bd9490675ecc38e96c4dddbc484ee7a99bae0a231902d5f3ac974eae9d2143b6` and manifest SHA256 `c757fa3830618af1d0ea1c19762f0bd54c0bbfe4c4aae866006989bcccea191d`. User's external benchmark is the archived modern Zubrilina bound 0.00000034530564242393277928… [pinned archive](https://github.com/AstroNinja389/sphere-packings/blob/7b63ee2094b7489aea3da83349c547c8da4cb388/proofs/bounds-25-48.json). Relative gain over that external exact comparator is about 0.066706%.

The prior rank-48 row has squared minimum 1, cutoff R=8/5, Gaussian scale τ=40, and unconditioned `gap=target=0`. Rank-48 angular matrices are A_j (j=0,…,10) in the normalized G_{2j}^{(48)} basis. Radial H=(h^6,h^9,h^12,h^15), h=(R−a)/(R−1) on 1≤a≤R and H=0 outside. Keep the parent scalar p and q, all radial values on the diagonal, and the origin mixed term zᵀH. The reciprocal tail stays identically the original verified nonnegative tail. **No extra reciprocal mass, shortest dual or arithmetic progression is assumed or collected here.** The exact unchanged Fourier-origin denominator is q(0)=9999999999682294079721/10^22, with p(0)=714402660417875271421/10^22.

## Signed angular subtraction

Let
`F(t)=(1/4−t²)(1−t²)t^16, w(a)=h(a)^15, λ=27/10^15.`
Replace the nonorigin kernel by K′(v,w)=K(v,w)−λ w(|v|²) w(|w|²) F(t). Here t is the normalized dot product, and w(a) on the right is the scalar radial feature; the same letter as the second argument can be avoided in production notation. The modification is *even*, and F(1)=F(−1)=0, so the diagonal and antipodal terms are unchanged exactly. The new contribution to every plane's off-diagonal sum is nonpositive, as proved below, so no prior sign certificate needs new numerical checking.

### Complete two-line and three-line proof

A two-dimensional lattice plane with support squared lengths in [1,R] has at most three opposite pairs: two distinct pairs in the same nonzero class modulo twice the plane lattice would give two nonzero half-sums with total squared lengths <2. Any two independent supported vectors generate the induced plane lattice: their area is ≤R=8/5<√3, whereas every plane lattice of min squared 1 has covolume ≥√3/2. In a two-line plane both sum and difference lie at or outside R, so |t|≤(a+b−R)/(2√(ab))≤1/2. The last inequality follows because a+b−√(ab) is increasing in each variable on [1,R], maximum R at (R,R). Hence F≥0.

In a three-line plane, since each two independent supported vectors generate the plane, a third line is represented by x±y: its two coordinates in the first-pair basis both have magnitude one, by the corresponding determinant indices. Use squared triangle sides a,b,c∈[1,R] and angles opposite them with cosines t_a,t_b,t_c, ignoring signs by evenness. The triangle is nondegenerate (even acute), as its maximum side-squared is <2. For interior a,b,c<R divide the weight sum by the positive product w(a)w(b)w(c). The inequality to prove is Σ F(t_a)/w(a)≥0. Boundary with zero weights follows by continuity. Let S=a+b+c, and set
`G(a)=a^10(S−2a)^16/(R−a)^15,qquad P(a)=bc−(S−2a)^2.`
The identity 1−t_a²=4·area²/(bc) and t_a²=(S−2a)^2/(4bc) show that the original signed sum has the sign of Σ G(a)P(a) after removing positive common factors.

Since the sum of the two smaller squared sides is at least 2, for any interpolation point x between the minimum and maximum squared sides, S−2x≥2−x. Therefore (log G)'(x)≥10/x−32/(2−x)+15/(R−x)>5/2. For y=x−1 in [0,3/5), multiply its gap over (1+y)(1−y)(3/5−y); the lower numerator is 3/10−7y/10+(57/2)y²−(5/2)y³≥3/10−7y/10+27y²>0 (negative discriminant). For a>b, d=a−b≤3/5, this gives
`(G(a)−G(b))/(G(a)+G(b)) ≥ tanh(5d/4) ≥ (5d/3)tanh(3/4)>d.`
Use concavity of tanh on positive arguments and tanh(3/4)>3/5, equivalent to exp(3/2)>4 (already true for the first four nonnegative Taylor terms). Hence the weighted differences are quantitatively controlled on the full interval.

Now ΣP(a)=−(3/2)Σ_{a<b}(a−b)² and P(a)−P(b)=3c(a−b), where sum over pairs means the three unordered pairs. The polarization identity gives
`Σ G(a)P(a)=−(ΣG/2)Σ_{pairs}(a−b)²+Σ_{pairs} c(G(a)−G(b))(a−b).`
Since c≥1, it suffices that Σ_{pairs}(G(a)+G(b))(a−b)²≥(ΣG/2)Σ_{pairs}(a−b)². For ordered a≤b≤c, put p=b−a and q=c−b. In the difference of those two sides the coefficients of G(a),G(b),G(c) are p²+pq, −pq, q²+pq. They sum to a nonnegative value because G(c)≥G(b) and p,q≥0. This proves the claimed plane sign. The eight ordered/sign versions of every pair of unoriented lines have the same F, so the conclusion applies to the source's exact ordered sum, without double counting.

### Exact PSD and composition with the radial moment charge

Write F=Σ_{j=0}^{10} c_j G_{2j}^{(48)}. Its exact constant is −47/339361136640, which can be checked either from the zonal basis or from the spherical moment ratio E[t^18(1−t²)] / E[t^16(1−t²)]=17/66>1/4. Some coefficients are negative, which is allowed: the verification condition is that *all residual harmonic matrices* A′_j=A_j−λ c_j e₄e₄ᵀ are PSD (strictly positive definite in this packet). Exact LDL checks this for all eleven. Thus Schur covariance becomes A′₀=A₀+[141/37706792960000000000000000] e₄e₄ᵀ. Nothing has changed in the diagonal part of the primal or the Fourier denominator. A larger λ is possible only up to approximately 2.796324069012e−14 for this direction, limited by degree 20. The simpler λ chosen above keeps all blocks strictly positive definite.

Independently define y=h³, r=887/8000 and ℓ=(r²,−2r−r²,1+2r,−1). For each legal radial coordinate, ℓᵀH=y²(1−y)(y−r)^2≥0, so for u=Σ_{v≠0}H, ℓᵀu≥0. After the angular subtraction has revised A′₀, its harmonic positivity gives
`uᵀA′₀u+2zᵀu ≥ uᵀA′₀u+2(z−γℓ)ᵀu,`
where γ=ℓᵀ(A′₀)^−1z/[ℓᵀ(A′₀)^−1ℓ]>0. This is a bound on the physical moment vector, *not* an additional alteration of the actual radial couple zᵀH. Complete the square to obtain s=(z−γℓ)ᵀ(A′₀)^−1(z−γℓ). The two credits are composed in this one inequality, not subtracted twice from independently optimized totals: covariance A′₀ already includes the angular subtraction, and the moment inequality is applied once to that covariance. The Fourier denominator remains q(0) with no debit or top-up. In comparison, angular-only gives a strict upper 0.00000034510689772694441820; the final (combined) certificate comes from the single new exact s≈3.5205855067245677.

Since off-diagonal kernel sums stay nonpositive, the parent radial certificate bounds the original scalar sum on Λ by p(0)+s. Poisson summation with unchanged nonnegative Fourier tail gives
`Δ_48 ≤ (5^24/24!)·(p(0)+s)/q(0) ≤ 34507530298811410697/10^26.`
The exact final rational comparison and positivity were replayed in hosted BigInt. Portable note script `verify.py` reads the original pinned JSON; no optimizer required. Reuse or replay the prior source for its p/q and plane/radial hypotheses, rather than treating the new script as a replacement for that proof.

## 44D test and ratio

On the transported 48→44 witness, the same weighted-plane proof also applies after harmonic re-expansion. The exact c₀ is −43/54203514880, the maximal e₄ capacity is ≈2.796324069012e−14, and it releases only ≈1.1577122e−6 of the existing moment-corrected origin allowance 1.06739804676. The practical target still needs approximately .0647 of allowance reduction on that source. Thus this lever does not establish a new 44D bound. The pivot to native48 gives a real strict lattice-only upper, not the 44D 1% objective.

## Replay

From the repository root, run:

```sh
python -B verifications/lattice/signed_plane_schur_48_20261130/verify.py verifications/lattice/joint_fourier_plane_20261122/certificates.json
```

This exact arithmetic delta check pins the previously verified witness by its Git blob hash. See the [parent replay](../joint_fourier_plane_20261122/) for the original continuum, radial and Fourier inequalities. A separate exact-rational implementation independently reproduced all eleven positive-definite blocks and the strict rational enclosure, including the positive outward slack of about 7.89×10⁻²⁸. The previous lattice result remains archived; no unrestricted register row was changed.
