"""Reconstruct the spatial parents and replay the selected odd-rank certificates."""
import argparse
from fractions import Fraction as Q
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile

from flint import ctx,arb,fmpq
HERE=Path(__file__).resolve().parent
if not __debug__: raise RuntimeError('Enable assertions')
cli=argparse.ArgumentParser()
cli.add_argument('--archive',type=Path,default=HERE/'high.zip')
cli.add_argument('--remaining',type=Path,default=HERE.parent/'remaining')
cli.add_argument('--receipts',type=Path)
args=cli.parse_args()
assert hashlib.sha256(args.archive.read_bytes()).hexdigest()=='bd9490675ecc38e96c4dddbc484ee7a99bae0a231902d5f3ac974eae9d2143b6'
with tempfile.TemporaryDirectory() as temp:
    high=Path(temp)
    with ZipFile(args.archive) as z:z.extractall(high)
    manifest=high/'MANIFEST.json'
    assert hashlib.sha256(manifest.read_bytes()).hexdigest()=='c757fa3830618af1d0ea1c19762f0bd54c0bbfe4c4aae866006989bcccea191d'
    for name,digest in json.loads(manifest.read_bytes()).items():
        assert hashlib.sha256((high/name).read_bytes()).hexdigest()==digest
    remaining=args.remaining.resolve()
    for name,digest in json.loads((remaining/'source-hashes.json').read_bytes()).items():
        assert hashlib.sha256((remaining/name).read_bytes()).hexdigest()==digest
    os.environ['BM_HIGH']=str(high)
    os.environ['BM_REMAINING']=str(remaining)
    from odd_fit import check,S
    records={}
    for file in sorted((HERE/'certificates').glob('rank*.json')):
        w=json.loads(file.read_bytes());n=w['n'];C=Q(w['C'])
        assert file.name==f'rank{n}.json' and not w.get('prefix')
        subprocess.run([sys.executable,'-E','-B',str(HERE/'verify_parent.py'),str(n),
                        'modern' if w['modern'] else 'raw'],check=True)
        assert check(w)==Q(w['margin'])>0
        U=next(Q(r['proof_upper_rational']) for r in S.read(remaining/'sources/register.json')['dimensions'] if r['dimension']==n)
        ctx.prec=512
        old=8*(S.ar(U)*arb(fmpq(n+2,2)).gamma())**arb(fmpq(2,n))
        assert old>S.ar(C)
        records[n]=dict(C=str(C),margin=w['margin'],density_rational=str(U),
                        comparator='8*(U*Gamma(1+n/2))^(2/n)',packing_C=old.str(25),
                        gain_C=(old-S.ar(C)).str(18),sha256=hashlib.sha256(file.read_bytes()).hexdigest())
        print(n,'replayed',C,records[n]['packing_C'],flush=True)
    assert records
    if args.receipts:args.receipts.write_text(json.dumps(records,indent=2)+'\n')
