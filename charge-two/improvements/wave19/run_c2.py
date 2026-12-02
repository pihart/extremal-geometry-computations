"""Stage-traced execution of the full flat manifest in ambient coordinates."""
from pathlib import Path
import hashlib,json,sys
from coordinates import build_ambient_system
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wave09'))
from run_branches import enumerate_branches

if __name__=='__main__':
    path=Path('evidence/wave18-systems-c2.json');raw=path.read_bytes();manifest=json.loads(raw)
    assert hashlib.sha256(Path('evidence/wave18-flats-c2-r2.json').read_bytes()).hexdigest()==manifest['source_sha256']
    for r in manifest['records']:
        i=r['source_record'];output=Path(f'evidence/wave19-enumeration-c2-{i}.json')
        try:
            enumerate_branches(r['K'],r['groups'],str(output),
                metadata=dict(manifest_sha256=hashlib.sha256(raw).hexdigest(),cover_record=i,coordinate_method='canonical ambient nullspace'),
                saturation_method='quotient_gram',system_builder=build_ambient_system,trace=True)
        except BaseException as error:
            if output.exists():
                report=json.loads(output.read_text());report.update(status='INTERRUPTED' if isinstance(error,KeyboardInterrupt) else 'FAILED',error_type=type(error).__name__,error=str(error))
                output.write_text(json.dumps(report,indent=2)+'\n')
            raise
