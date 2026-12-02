"""Replay best radial certificates and compare with the published packing table."""
from fractions import Fraction as Q
from math import factorial, prod
from pathlib import Path
from importlib import import_module
import json
from compare import pi_lo,pi_hi
from global_shell import verify as verify_global
from weighted_verify import verify as verify_weighted

# The selected rank-14 certificate uses the common parameters of the other
# three weighted runs. Another certificate at the same cutoff is also saved.
cases=[
    ('global-r13-C15.825-e.30-k32-d41.json', '.0488231948'),
    ('weighted-r14-C16.61-e.35-k32-d39.json','.0352392080'),
    ('weighted-r15-C17.425-e.35-k32-d39.json','.0256118267'),
    ('weighted-r16-C18.26-e.35-k32-d39.json','.0187461206'),
    ('weighted-r17-C19.1037-e.38-k56-d47.json','.0138839313'),
    ('weighted-r18-C19.958-e.35-k32-d39.json','.0103704834'),
    ('global-r19-C20.77-e.30-k32-d41.json','.00782447361'),
    ('global-r20-C21.59-e.30-k32-d41.json','.00595808443'),
    ('global-r21-C22.49-e.30-k32-d41.json','.00456045297'),
    ('global-r22-C23.43-e.30-k32-d41.json','.00348596988'),
    ('global-r23-C24.34-e.30-k24-d31.json','.00264134013'),
]
if __name__=='__main__':
    if not __debug__:
        raise ValueError('enable assertions')
    wide=import_module('continuation-wide')
    for name,density in cases:
        data=json.loads(Path(__file__).with_name(name).read_text())
        n,c=data['n'],Q(data['C'])
        assert data['caps']==[]
        if 'units' in data:
            _,margin=verify_weighted(data)
        else:
            _,margin=verify_global(data)
            # These witnesses also pass the earlier independent verifier,
            # as the optional all-directions code bound is unused.
            assert wide.verify_wide(data)[1]==margin
        lower_gamma_squared=(factorial(n//2)**2 if n%2==0 else
                             Q(prod(range(1,n+1,2)),2**((n+1)//2))**2*pi_lo)
        assert (c/8)**n < Q(density)**2*lower_gamma_squared
        if n==14:
            assert c<Q(416,25)
        if n==16:
            assert c/(4*pi_lo)<Q('1.4556')
        print(f'PASS n={n} C={c} origin margin > {int(margin)}')
