"""Replay the inherited spatial estimate for an odd-rank witness."""
import importlib.util
import json
import os
from pathlib import Path
import sys

root=Path(os.environ['BM_REMAINING'])
archive=Path(os.environ['BM_HIGH'])
n=int(sys.argv[1])
if n<=35:
    from subprocess import run
    run([sys.executable,'-B',str(root/'sources/angular_kernel_followup_20261122/verify.py'),
         str(archive),'--worker',str(n)],check=True)
elif sys.argv[2]=='modern' and n in (37,39):
    sys.path.insert(0,str(archive/'p'))
    from flint import ctx
    ctx.prec=768
    folder=root/'sources/joint_fourier_plane_20261122'
    spec=importlib.util.spec_from_file_location('plane',folder/'verify.py')
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.verify(json.loads((folder/'certificates.json').read_bytes())[str(n)],
               json.loads((archive/'BOUNDS.json').read_bytes()))
else:
    dr=archive/'p/baseline'
    sys.path.insert(0,str(dr))
    from independent_master import verify
    report=verify(dr/f'res{n}a-r0-rigorous3.json',details=True,portable=True)['report']
    assert report['status']=='PASS' and report['unconditional_fourier_sign']
    print(n,'baseline spatial numerator verified')

    if sys.argv[2]=='modern' and n==47:
        from subprocess import run
        run([sys.executable,'-B',str(archive/'verify.py'),'47'],cwd=archive,check=True)
