"""Group the c2 flat regression under explicit active-basis-preserving isometries."""
from pathlib import Path
from itertools import combinations
import hashlib,json,sys
import sympy as s
from flats import extend
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wave09'))
from group_supports import signed_permutation_isometries


def prepare():
    fp=Path('evidence/wave18-flats-c2-r2.json');raw=fp.read_bytes();flats=json.loads(raw)
    cp=Path('evidence/wave10-active-cover-c2.json');craw=cp.read_bytes();cover=json.loads(craw)
    assert hashlib.sha256(craw).hexdigest()==flats['source_sha256']
    assert len(flats['records'])==len(cover['records'])
    records=[]
    for i,(r,f) in enumerate(zip(cover['records'],flats['records'])):
        assert s.Matrix(r['R'])==s.eye(4) and f['source_record']==i
        K=s.Matrix(r['K']);isometries=signed_permutation_isometries(K);lookup={};groups=[];assignments=[]
        for j,state in enumerate(f['states']):
            if state['rank']<1:continue
            options=[]
            for U in isometries:
                key=()
                for v in state['witness']:
                    z=tuple(int(a) for a in U*s.Matrix(r['active_vector_signpairs'][v]))
                    row=(sum(a*a for a in z)-1,)+tuple(2*z[a]*z[b] for a,b in combinations(range(4),2))
                    key=extend(key,row)
                options.append((key,U))
            key,U=min(options,key=lambda a:a[0]);assert len(key)==state['rank']
            if key not in lookup:
                lookup[key]=len(groups);groups.append(dict(R=r['R'],rows=[[str(a) for a in row] for row in key],source_states=[]))
            number=lookup[key];groups[number]['source_states'].append(j)
            assignments.append(dict(source_state=j,group=number,isometry=[[int(a) for a in row] for row in U.tolist()]))
        records.append(dict(source_record=i,K=r['K'],groups=groups,assignments=assignments));print(i,len(groups),flush=True)
    result=dict(status='COMPLETE_C2_FLAT_SYSTEM_MANIFEST',source_sha256=hashlib.sha256(raw).hexdigest(),records=records,
                systems=sum(len(r['groups']) for r in records),scope='all required c2 flat ranks; metric systems not yet executed')
    Path('evidence/wave18-systems-c2.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':prepare()
