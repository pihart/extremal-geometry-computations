# Rank-nine Bergé–Martinet bound 46/25, version 1

Download `hermite11_rank9_reproduction.zip` from [the upstream reproduction deposit](https://doi.org/10.5281/zenodo.23979316). Its published SHA-256 is 22a9336ef6677171a1e9d6760f0ca21c11abf3b0cc9e3c62cfe009e1a6982776. Extract `hermite11_rank9_reproduction/project/certificate_database/k11_certificates_v3.sqlite`. The replay opens this external database read-only and checks its SHA-256 (982eaf73232af64ccf3ad2123d5e1f3eef169976cb1a90b2f45eaae4389c59e8).

In the extracted kit, with Python 3.11 or later, assertions enabled, a C++17 compiler supporting 128-bit integers, SQLite development headers/library, and GMP C++ headers/libraries, run

```sh
python3 -B continuation-rank9-replay.py /path/to/k11_certificates_v3.sqlite
python3 -B simplex_domain.py
python3 -B lambda-block.py
```

The first command counts the full 4,487,813 archived forms, of which 549,941 pass the determinant cutoff. Among those, a single-vector witness covers 549,716 and stored multivector witnesses cover 222. The three exceptional domains are anchored to their actual matrices. The script checks one by an exact trace decomposition. The last two commands supply the rational interval computations for the other two domains, whose arguments appear in simplex-domain.md and lambda-proof.md. The resulting upper bounds are 46/25 for the rank-nine Bergé–Martinet constant and 1058/625 for the charge-nine scalar gap.

The underlying classification and its initial reduction to the archived population are external mathematical inputs. Floating-point enumeration proposes candidate vectors. The program tests acceptance using exact arithmetic, with undecided rows passed on to separate checks. Set CXX and GMP_PREFIX if required for your compiler and library. Python numerical libraries are only used for optional witness discovery.
