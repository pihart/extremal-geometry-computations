# Finding a rank-26 certificate

This example reproduces the fit with two polynomials and a width-two Gaussian correction described in §8 at \(2\pi d=26.32924120\). The first input polynomial comes from the preceding bound \(26.32932031\). The second comes from an earlier degree-47 fit at \(26.3654\). Their odd Laguerre coefficients are in `search-rank26-inputs.json`. Table 2 gives the stronger cutoff obtained in later trials.

Use Python 3.13 with NumPy 2.3.1, SciPy 1.16.0, python-flint 0.9.0, and SymPy 1.14.0. With the two pinned archives linked in the [verification instructions](README.md), run

```sh
python -B search-rank26.py /path/to/native-proofs.zip \
    /path/to/n25-48-proofs-r9.zip --output example-witness.json
```

The script takes the interval grid and the weighted parity inequality from `rank26.json`. It reconstructs the parent shell-count row, adds five elementary parity inequalities, and fits the width-two Gaussian correction. It computes upper bounds for each input polynomial times its Gaussian on every interval, then minimizes the cost over convex combinations of the two functions and nonnegative count multipliers. In the stated environment the blend weights are approximately 0.99888450 and 0.00111550, with numerical budget 0.9999801406 against an origin allowance of one.

The script rounds the combined polynomial coefficients to 32 significant decimal digits and reads the decimal count multipliers as exact rationals. It passes the resulting witness to the same independent checker used for the published bounds. That checker reconstructs the count rows, bounds the combined function on its intervals and infinite tail, and verifies the positive origin margin. The output file is written only after this check succeeds.
