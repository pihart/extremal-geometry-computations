"""Replay spatial source proofs used by the modern reciprocal rows."""
from pathlib import Path
import sys,json,subprocess,tempfile,zipfile,importlib.util,hashlib,os
root=Path(__file__).resolve().parent
archive=Path(os.getenv('BM_HIGH_ZIP',str(root.parent/'narain-bm-search/campaign/cache/narain-bm-certificates/inputs/high.zip')))
assert hashlib.sha256(archive.read_bytes()).hexdigest()=='bd9490675ecc38e96c4dddbc484ee7a99bae0a231902d5f3ac974eae9d2143b6'
def load(name):
    spec=importlib.util.spec_from_file_location('source_checker',root/'sources'/name/'verify.py')
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod
with tempfile.TemporaryDirectory() as tmp:
    H=Path(tmp).resolve();zipfile.ZipFile(archive).extractall(H)
    n=int(sys.argv[1])
    if n in (38,42,48):
        sys.path.insert(0,str(H/'p'))
        from flint import ctx
        ctx.prec=768
        mod=load('joint_fourier_plane_20261122')
        cert=root/'sources/joint_fourier_plane_20261122/certificates.json'
        mod.verify(json.loads(cert.read_bytes())[str(n)],json.loads((H/'BOUNDS.json').read_bytes()))
        if n==48:
            mod=load('signed_plane_schur_48_20261130')
            mod.check_plane_constants()
            print(mod.check(cert))
    elif n==36:
        mod=load('universal_refinements_20261122')
        assert mod.dim36(H)==json.loads((root/'sources/universal_refinements_20261122/certificates.json').read_bytes())['36']
    elif n in (40,46):
        mod=load('dual_mass_angular_energy_38_48_20261122')
        mod.verify(H,[n],None)
    elif n==44:
        subprocess.run([sys.executable,'-B',str(H/'p/verify.py'),'44'],check=True)
    print('PASS parent',n)
