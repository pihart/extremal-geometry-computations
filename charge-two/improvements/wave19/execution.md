# Terminal flat-system regression

All 40 systems in the complete c2 flat cover completed, followed by full-shell
reclassification and cross-record integral equivalence checks.

| Record | Systems | Real roots | Nonpositive | Accepted occurrences |
|---|---:|---:|---:|---:|
| 0 | 9 | 70 | 62 | 8 |
| 1 | 9 | 70 | 62 | 8 |
| 2 | 16 | 128 | 114 | 14 |
| 3 | 6 | 20 | 17 | 3 |
| Total | 40 | 288 | 255 | 33 |

The 33 accepted occurrences merge into one integral-equivalence class with
squared minimum 4/3 and gap 2/3. Independent review reclassified every accepted
occurrence with its complete shortest shell and verified all local and four
cross-record witnesses, minima, source hashes, and branch accounting. It did not
independently recompute the rejected polynomial branches.

The sum of recorded solver times is approximately 582 seconds, versus 1,179
seconds for the previous completed 87-system run. These are observed local
execution times, not a controlled benchmark or a universal speedup guarantee.
The older Wave18 coordinate choice was explicitly interrupted before completing
its first raw Groebner basis; that artifact remains marked interrupted.

This reproduces the known c2 classification using direct equal-length flat
generation, exact symmetry grouping and an invertible coordinate change. It
validates a complete low-dimensional regression of the general method, not a
new optimality theorem. No c3 maximum classification is implied.
