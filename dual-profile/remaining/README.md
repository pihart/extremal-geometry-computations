# Refined Bergé–Martinet bounds

The sixteen rational witnesses in `certificates/` certify strict bounds on
the dual minimum product. The first five use weighted parity counts. The
remaining eleven use the same count distribution on both sides of Poisson
summation and retain unused spatial slack from the cited packing proof.
PROOF.md gives the normalization and the count inequalities. The normalized
strict margins, outward-rounded table values, and witness digests are in
results.json.

From this directory install the versions in requirements.txt (Python 3.13).
For the packing inputs, download the [pinned higher-rank proof archive](https://raw.githubusercontent.com/AstroNinja389/sphere-packings/d7ffd0df47dfeb11814631858205f05ed73ec8ff/proofs/n25-48-proofs-r9.zip).
Set `BM_HIGH_ZIP` to its absolute path. Extract it and set `BM_HIGH` to the
absolute path of the extracted directory containing MANIFEST.json, p, p2 and
p3. The expected archive SHA-256 is
`bd9490675ecc38e96c4dddbc484ee7a99bae0a231902d5f3ac974eae9d2143b6`.

```sh
python -m pip install -r requirements.txt
python -B sources/angular_kernel_followup_20261122/verify.py "$BM_HIGH_ZIP" 28 30 32 34
for n in 36 38 40 42 44 46 48; do python -B parent_check.py "$n" || exit 1; done
python -B replay.py
```

The first two verification commands reproduce the underlying packing
estimates. The final command authenticates the extracted archive and the
local source files, computes rigorous bounds on each interval and on the
infinite tail, checks the exact sign of each margin, and regenerates
results.json.

The source estimates and their refinements come from the [pinned packing
repository](https://github.com/alexlegeartis/SpherePackings/tree/46bd543f0408f61d613f1ddb76ca729c1910b1ad/verifications/lattice).
The comparison uses its [exact density register](https://github.com/alexlegeartis/SpherePackings/blob/46bd543f0408f61d613f1ddb76ca729c1910b1ad/LATTICE_UPPER_BOUNDS_9_48.json).
