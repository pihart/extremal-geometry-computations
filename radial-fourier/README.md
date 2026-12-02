# Exact radial bounds in ranks 13–23, version 2

From the extracted directory, run `python3 -B continuation-check.py` with Python 3.11 or later and assertions enabled. The verifier needs only the standard library. The eleven rational JSON witnesses are included. No external numerical search data are needed.

For each rank the verifier reconstructs the odd Laguerre polynomial and checks its rational envelope on closed intervals and its tail. In ranks 14, 15, 16, 17 and 18 the verifier tests the projector inequalities for every admissible unordered bin pair, including repeated bins, before bounding the integer bin occupancies. At the other six endpoints a second cumulative-count verifier also checks the margin. The class budget, positive origin margin and Poisson summation imply the strict Bergé–Martinet upper bound C/(2π) stated in the paper. Each endpoint is compared by rational arithmetic with the density-derived cutoff in Zubrilina, Table 1, https://arxiv.org/abs/2610.35830. An empty cap list is checked for every supplied certificate.

Expected C, in increasing rank: 15.825, 16.61, 17.425, 18.26, 19.1037, 19.958, 20.77, 21.59, 22.49, 23.43, 24.34. The output includes a PASS line and the origin margin for each rank.
