# Charge-two enumeration, version 1

In a Python 3.13 virtual environment, install the exact arithmetic dependency
with `python -m pip install sympy==1.14.0`. From this directory run
`python replay.py` to regenerate the cover and all 40 equation systems,
compare each with the archived input, and recheck the accepted shortest shells
and integral isometries. Run `python replay.py --solve` to recompute the
real-root searches as well. Each run writes its results in a temporary directory.

For the proof that the shortest-vector search covers every maximum, read
`improvements/wave10/proof.md`; for equal-length equation grouping and its
rank bounds, read `improvements/wave18/proof.md`.
The per-record counts and checks are in `improvements/wave19/execution.md`.
Sources and frozen inputs come from enumeration project commit
f6315040d043cd6936ea19f5a877042434dbce69. This package concerns charge two.
