# Rank-17 parity obstructions and endpoint contacts

Run the following commands here with assertions enabled. The quadratures use Python 3.11 or later. The contact and dilation checks additionally use python-flint.

```sh
python3 -B verify_quadratures.py
python3 -B verify_contacts.py
```

The first verifier solves the moment equations on each list of rational nodes in `quadratures.json`, checks all weights are positive, and bounds the contribution of nodes below the sign cutoff. The bounds on the weighted sums are 261001 for degree 9 with cutoff 19.43 and tail 4, 261111 for degree 71 with cutoff 19.09209 and tail 2.5, and 262043 for degree 71 with cutoff 19.101 and tail 2.38. Each is strictly less than twice the number of nonzero parity classes.

The second verifier reconstructs the odd Laguerre polynomials in `contact-polynomials.json` and proves their signs away from the specified support intervals using rational coefficients. The first interval locates the first nonzero support radius. The last three force stationary zeros in the nonpositive tail. The intermediate intervals certify further points of support.

For the comparison with the projected native packing function, extract `native/oracle17a.json` from [the pinned packing archive](https://raw.githubusercontent.com/AstroNinja389/sphere-packings/d7ffd0df47dfeb11814631858205f05ed73ec8ff/proofs/native-proofs.zip) and run

```sh
python3 -B verify_native.py /path/to/native/oracle17a.json
```

The verifier checks the input digest, encloses the packing cutoff, and rules out every dilation of this one function as a parity certificate at the packing cutoff and at 19.14. It uses interval arithmetic to test the sign on the tail, the cost of an actual parity class, or the sign at the origin according to the dilation.
