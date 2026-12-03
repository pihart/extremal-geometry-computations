# Computations for Extremal Geometry of Narain Lattices

[Paper on arXiv](https://arxiv.org/abs/2612.03720) · [Archived supplement on Zenodo](https://doi.org/10.5281/zenodo.24727515)

Reader archive release 2026-12-01. Distributed as `extremal-geometry-computations.zip`.

Extract the archive and run the commands from the directory containing this README. To verify every supplied file, run `shasum -a 256 -c SHA256SUMS` on macOS or `sha256sum -c SHA256SUMS` on Linux. Use Python with assertions enabled. The basic radial and spinning Fourier, graph and Golay checks use the Python 3.11+ standard library.

## Results and witnesses

| Manuscript result | Witness and verification |
|---|---|
| §4.2, charge-two example of Algorithm 4.1 | [Frame systems, solutions, and replay](charge-two/README.md). |
| Corollary 8.4, radial parity bounds | The rank-labelled global and weighted JSON files in `radial-fourier/` give the eleven tests. [Replay](radial-fourier/continuation-check.py) checks the interval and tail bounds. |
| Corollary 8.6, shell-count bounds | [Six rank-specific tests](dual-profile/README.md), [remaining even ranks and refined parity tests](dual-profile/remaining/README.md), and [odd-rank witnesses and verifier](dual-profile/odd-ranks/README.md). |
| Proposition 8.7, rank-nine census | [Determinant and trace witnesses](rank-nine/README.md), [simplex contact sum](rank-nine/simplex-domain.md), and [laminated contact sum](rank-nine/lambda-proof.md). |
| Proposition 8.8, strict bounds in ranks 10 and 11 | [Farey comparisons and rounding](hermite-trace/verify.py). |
| Corollary 8.10 and Appendix D, rank-seventeen obstructions | [Quadratures, contact polynomials, and replay](rank17-obstructions/README.md). |
| Corollary 9.1, finite-spin intervals and infinite tails | [Charge-indexed JSON verifier](spinning-fourier/verify.py) and [charge-twelve degree-39 check](spinning-fourier/charge-twelve/literature/global-degree39/independent_repaired_replay.py). |
| §9, finite-degree spinning comparisons | [Quadrature verifier](spinning-fourier/verify_quadrature.py) for the three `quadrature-*.json` witnesses. |
| §10.1–10.2, lower bounds at charges 10, 13, 17, 19, and 21–23 | [Charge-ten rotation](explicit-metrics/c10/README.md) and [metrics, input matrices, and checks for the other charges](explicit-metrics/README.md). |
| Proposition 12.6, odd Leech realization | [Golay words, permutations, and norm-four counts](golay/check_golay_display.py). |
| Lemma 14.2, seven-site order bound | [Branch enumeration](graph-classification/check_order_bound.py) generates all 3,789 states from the marked tetrad. |
| Proposition E.2, charge-ten coset spectra | [Integral spectrum](spinning-fourier/d10-level3-integral-witness.json) and [Fourier-invariance and optimality checks](spinning-fourier/verify_d10_level3.py). |

## Charge-two enumeration
In a Python 3.13 environment with SymPy 1.14.0 installed, run
```sh
(cd charge-two && python replay.py --solve)
```
The full replay regenerates 40 systems, solves for their 288 real roots, and checks that the 33 accepted occurrences represent one class of gap 2/3. Omit `--solve` to check the saved results. The area README describes the individual stages.

## Perfect-form trace bounds
Run `python3 hermite-trace/verify.py` for the exact Farey comparisons and outward rounding in ranks 10 and 11 of Table 2.

## Radial Fourier bounds
```sh
(cd radial-fourier && python3 -B continuation-check.py)
```
The eleven rational certificates in ranks 13 through 23 must each give a positive origin margin.

The [count inequalities for Corollary 8.6](dual-profile/count-inequalities.md) explain the parity weights, packing inputs, and rank-16 case split. The [Fourier checks with packing counts](dual-profile/README.md) cover ranks 16, 17, 18, 22, 23 and 26 using python-flint and the cited packing archives. The [rank-26 worked example](dual-profile/search-rank26.md) gives the search inputs and program.

For the five sharper parity bounds and the even-rank bounds above rank 26, see the [certificates and replay instructions](dual-profile/remaining/README.md). The [odd-rank replay kit](dual-profile/odd-ranks/README.md) contains the twelve witnesses for ranks 25–47, the replay instructions, and a link to the pinned packing input.

The [rank-17 checks](rank17-obstructions/README.md) verify the finite-degree parity obstructions and locate support of the endpoint measure.

## Spinning Fourier bounds
```sh
(cd spinning-fourier && for f in c[0-9]*.json; do python3 -I -S -B verify.py "$f" || exit 1; done)
python3 -I -S -B spinning-fourier/charge-twelve/literature/global-degree39/independent_repaired_replay.py
```
The charge-two file in the first command proves the spinning threshold is at most 27/40. The same command checks fixed-spin intervals and the infinite tail at charges 6, 9, 10, 11 and 13. Their respective strict upper bounds are 1.2100, 1.5838, 1.7125, 1.835 and 2.083996. The second command reconstructs the charge-12 degree-39 polynomial, checks the vacuum sign, twenty Sturm counts and 820 tail coefficient signs, giving the strict bound 1.9638.

The charge-eight spinning test gives 1.4498.

Comparison with the order-25 spinning estimates of [Afkhami-Jeddi, Cohn, Hartman, and Tajdini](https://arxiv.org/abs/2006.04839):

| Charge | Certified cutoff | Published estimate | Source |
|---:|---:|---:|---|
| 6 | 1.21 | 1.2103 | Table 1 |
| 8 | 1.4498 | 1.4556 | Table 1 |
| 9 | 1.5838 | ≈1.5851 | Figure 1 |
| 10 | 1.7125 | ≈1.7138 | Figure 1 |
| 11 | 1.835 | ≈1.8402 | Figure 1 |
| 13 | 2.083996 | ≈2.0899 | Figure 1 |

For the four figure entries, the [authors’ TeX source](https://arxiv.org/src/2006.04839) places the markers at horizontal coordinate 17.6c/15 and vertical coordinates −2.56168, −2.20138, −1.84733, and −1.14829, respectively. Its vertical axis gives the plotted gap as (y+7)·2.5/7. The estimates above are rounded to four decimal places; the comparison concerns this published truncation.

The three positive quadratures give lower bounds for the spinning threshold at the stated total Laguerre degrees. Run the quadrature verifier with python-flint installed.

```sh
(cd spinning-fourier && python3 verify_spinning.py charge8-unrestricted.json)
(cd spinning-fourier && python3 verify_quadrature.py quadrature-*.json)
```

Run `python3 -I -S -B spinning-fourier/verify_d10_level3.py` for the charge-ten Fourier-invariant coset spectra, the exact gap obstruction in that family, and the rotated doubling of the charge-five lattice.

## Rank-nine census bound

[Dutour Sikirić and van Woerden, version 2](https://arxiv.org/abs/2508.20719v2) classify all rank-nine perfect forms. [Géraud-Stewart and Naccache, Proposition 7 and §§6.1–6.2](https://opencryptology.org/2026/2825.pdf) give the trace reduction and determinant screening that lead to the archived population. The determinant witnesses and the three exceptional-form exclusions below establish the finer threshold $46/25$ for the dual minimum product.

The scan requires a C++17 compiler, GMP with C++ bindings, and SQLite development files. See `rank-nine/README.md` for compiler instructions. Download `hermite11_rank9_reproduction.zip` from [Géraud-Stewart and Naccache’s deposit](https://doi.org/10.5281/zenodo.23979316) and extract `k11_certificates_v3.sqlite` (SHA-256 `982eaf73232af64ccf3ad2123d5e1f3eef169976cb1a90b2f45eaae4389c59e8`). Substitute its absolute path below.
```sh
(cd rank-nine && python3 -B continuation-rank9-replay.py /absolute/path/to/k11_certificates_v3.sqlite)
(cd rank-nine && python3 -B simplex_domain.py && python3 -B lambda-block.py)
```
Of 4,487,813 archived forms, 549,941 pass the determinant cutoff. The single-vector and multivector witnesses exclude 549,716 and 222 of those, respectively, leaving three exceptional forms. The upstream archive `hermite11_verification_report.zip`, Phase 2c, Result 9, identifies those forms. The census replay checks the eleven-square decomposition of $P_K$ using `rank-nine/continuation-rank9-trace.json`. For the simplex form, `rank-nine/simplex_domain.py` bounds the sum of the nine contact norms by 17.964. For the laminated form, `rank-nine/lambda-block.py` bounds the sum of the eight smaller contact norms in the pairs $e_i\pm e_9$ by 15.999881. The respective required sums are 18 and 16.

## Binary graph presentations and Golay involutions
```sh
python3 -I -S -B graph-classification/check_order_bound.py
(cd golay && python3 -I -S -B check_golay_display.py)
```
The graph search exhausts 3,789 states for the seven-coordinate obstruction. The Golay check enumerates all 4,096 words and verifies the permutations, even lifts, weight orbits and displayed norm-four counts.

## Explicit metrics at charges 10, 13, 17, 19, and 21–23

Run `python3 -I -S -B explicit-metrics/c10/verify.py` for the charge-ten rotation and the variation of its extremal root pairings.

The [replay guide](explicit-metrics/README.md) gives the six commands, the required software, and the sources of the Gram matrices.

## Other inputs
The rank-four classification used at charge three is [Theorem 1.1 of the first paper](https://arxiv.org/abs/2611.38482v1). The packing upper bounds used as external inputs to the gap tables are recorded in the [rank-indexed source data](https://github.com/alexlegeartis/SpherePackings/blob/46bd543f0408f61d613f1ddb76ca729c1910b1ad/LATTICE_UPPER_BOUNDS_9_48.json).
