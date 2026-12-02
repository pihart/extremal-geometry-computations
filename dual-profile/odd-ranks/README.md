# Odd-rank Fourier certificates

The twelve certificates cover every odd rank from 25 through 47. Each rational cutoff C gives γ′ₙ < C/(2π). The comparator for the same rank is the packing cutoff 8[U Γ(1+n/2)]^(2/n), with U taken from the exact rational entry of the pinned density register. The results ledger gives U, a rigorous interval for the comparator and gain, the rational normalized proof margin, and the witness digest.

## Proof

Use the balanced lattice and dual counting measure from [the even-rank proof](../remaining/PROOF.md). Both squared minima equal C/(2π) at the exact level to exclude. The Laguerre functions of odd degree again have Fourier eigenvalue −1, now with index n/2−1 half integral. The parity-prefix Gram bounds hold in any integral dimension.

For ranks 25 through 35 the unchanged angular packing verifier bounds the parent spatial numerator before any deductions requiring perfectness. It implies the upper budget Uₐ Γ(1+n/2)(8/C)^(n/2)−1, with Uₐ the rounded-up angular density, while the comparison always uses the stronger registered bound if available. For ranks 37 and 39 use the joint-plane parent with zero dual gap and its certified spatial numerator bound. For ranks 41, 43, 45, and 47 start with the positive spatial numerator ratio ρ in the baseline rigorous3 receipt. At rank 47 deduct the separately verified origin saving divided by Q(0). The reciprocal budget in these cases is ρ(τ/C)^(n/2)−1.

Round this budget upward. For the optional joint spatial row on a closed bin strictly outside the compact support, subtract an upper bound on the nonpositive parent spatial summand. Exclude all bins meeting any charged primitive-multiple window. Its positive scale 2(2ⁿ−1)(τ/C)^(n/2)/Q(0) is rounded downward. The marked parity budget and Gaussian tail checks then proceed as in the even proof. At Gaussian width 4 the exact narrow-term multiplier 4^(n/2) equals 2ⁿ. Thus the half-integral powers in the count budgets are outward enclosed and the final origin margin is a strict rational inequality.

The fresh replay authenticates the original packing archive and its manifest, reruns the relevant spatial numerator proof at each rank, recomputes interval and infinite-tail signs, verifies the exact margins, and compares against the pinned register using Arb. It does not run the optimizer.

## Replay

From this directory, using Python 3.13, download the [pinned higher-rank packing archive](https://raw.githubusercontent.com/AstroNinja389/sphere-packings/d7ffd0df47dfeb11814631858205f05ed73ec8ff/proofs/n25-48-proofs-r9.zip) as `high.zip`, then run

```sh
python -m pip install -r ../remaining/requirements.txt
python -B replay.py --receipts new-results.json
```

The verifier checks the archive SHA-256, `bd9490675ecc38e96c4dddbc484ee7a99bae0a231902d5f3ac974eae9d2143b6`, before extracting it. Use `--archive PATH` if you already downloaded it for the even-rank checks.
