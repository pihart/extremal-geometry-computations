"""Replay the 1.84 rank-nine database proof outside its three classical domains.

Usage: python3 continuation-rank9-replay.py PATH/TO/k11_certificates_v3.sqlite
Requires Python 3.11+, C++17, GMP/gmpxx and SQLite development headers/libraries.
Set CXX or GMP_PREFIX when the compiler or library uses a nonstandard location.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse
import hashlib
import importlib.util
import json
import os
import shutil
import sqlite3
import struct
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
HASH = '982eaf73232af64ccf3ad2123d5e1f3eef169976cb1a90b2f45eaae4389c59e8'
SPEC = importlib.util.spec_from_file_location('checks',HERE/'continuation-rank9-local.py')
checks = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(checks)


def replay(path):
    if not __debug__:
        raise ValueError('run Python with assertions enabled')
    with path.open('rb') as f:
        if hashlib.file_digest(f,'sha256').hexdigest()!=HASH:
            raise ValueError('unexpected SQLite SHA-256')
    cert=json.loads((HERE/'continuation-rank9-46-over-25-residual.json').read_text())
    assert cert['bound']=='46/25' and cert.get('residual')
    assert checks.verify(cert)==222
    witnesses={r['key']:r['upper'] for r in cert['forms']}
    special=json.loads((HERE/'continuation-rank9-trace.json').read_text())
    weights=checks.verify_trace(special)
    assert weights['0017:001746552']==11 and F(9,11) < F(46,25)**2/4
    # Bind the three externally handled domains and their trace certificates to
    # the actual database. No equivalence or equality is inferred from a key alone.
    db=sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)
    try:
        for ref in [*special,*cert['forms']]:
            row=db.execute('SELECT scale,gram FROM form WHERE key=?',(ref['key'],)).fetchone()
            assert row is not None and list(struct.unpack('<45h',row[1])) == ref['upper']
            if 'scale' in ref: assert row[0] == ref['scale']
    finally:
        db.close()
    cutoff=1088
    assert (F(4)/F(46,25))**9 < cutoff
    assert cutoff**55 < 2**246*3**197
    compiler=os.environ.get('CXX') or shutil.which('g++-15') or 'c++'
    prefix=os.environ.get('GMP_PREFIX')
    if not prefix and Path('/opt/homebrew/include/gmpxx.h').is_file():
        prefix='/opt/homebrew'
    flags=[] if not prefix else ['-I'+prefix+'/include','-L'+prefix+'/lib']
    with tempfile.TemporaryDirectory() as tmp:
        fast=Path(tmp)/'screen'
        single=Path(tmp)/'single'
        for dest,source,options in [
            (fast,'continuation-rank9-scan.cpp',['-lsqlite3']),
            (single,'continuation-rank9-single.cpp',flags+['-lgmpxx','-lgmp'])]:
            subprocess.run([compiler,'-O3','-std=c++17',str(HERE/source),*options,'-o',str(dest)],check=True)
        with subprocess.Popen([fast,path,str(cutoff)],stdout=subprocess.PIPE) as first:
            output=subprocess.run([single,'46','25'],stdin=first.stdout,stdout=subprocess.PIPE,
                                  text=True,check=True).stdout
            first.stdout.close()
            if first.wait()!=0:
                raise RuntimeError('incomplete initial scan')
    missing=set()
    for line in output.splitlines():
        key,_,*coords=line.split()
        assert key not in missing and list(map(int,coords))==witnesses[key],key
        missing.add(key)
    assert missing==set(witnesses)
    print('PASS: all 4,487,813 source rows replayed; all 222 residuals verified.')
    print('P_K is covered by the exact trace decomposition; P_S and P_Λ use the independent block estimates.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('database',type=Path)
    replay(parser.parse_args().database)
