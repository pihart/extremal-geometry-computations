"""Necessary saturation of every independent triple of shortest vectors."""
from itertools import combinations
from math import gcd
from pathlib import Path
import hashlib,json,time


def triple_index(a,b,c):
    """Gcd of maximal minors: zero iff rank<3, otherwise saturation index."""
    result=0
    for i,j,k in combinations(range(len(a)),3):
        det=a[i]*(b[j]*c[k]-b[k]*c[j])-a[j]*(b[i]*c[k]-b[k]*c[i])+a[k]*(b[i]*c[j]-b[j]*c[i])
        result=gcd(result,det)
        if result==1:return 1
    return result


def allowed(a,b,c):return triple_index(a,b,c)<=1


def prune(c=3):
    start=time.monotonic();path=Path(f'evidence/wave13-vector-cover-c{c}.json');raw=path.read_bytes();source=json.loads(raw)
    records=[];rejections=[];removed=[]
    for index,record in enumerate(source['records']):
        R=record['R'];basis=list(zip(*R));bad=next((ids for ids in combinations(range(len(basis)),3) if not allowed(*(basis[i] for i in ids))),None)
        if bad is not None:
            rejections.append(dict(source_record=index,basis_triple=bad,index=triple_index(*(basis[i] for i in bad))))
            continue
        keep=[]
        for vi,z in enumerate(record['active_vector_signpairs']):
            bad=next(((i,j) for i,j in combinations(range(len(basis)),2) if not allowed(z,basis[i],basis[j])),None)
            if bad is None:keep.append(z)
            else:removed.append(dict(source_record=index,vector_index=vi,basis_pair=bad,index=triple_index(z,basis[bad[0]],basis[bad[1]])))
        records.append(dict(record,source_record=index,active_vector_signpairs=keep))
    result=dict(status='COMPLETE_TRIPLE_SATURATION_VERTEX_PRUNING',c=c,source_sha256=hashlib.sha256(raw).hexdigest(),
                records=records,rejected_records=rejections,removed_vectors=removed,
                input_records=len(source['records']),retained_records=len(records),
                input_vector_signpairs=sum(len(r['active_vector_signpairs']) for r in source['records']),
                retained_vector_signpairs=sum(len(r['active_vector_signpairs']) for r in records),seconds=time.monotonic()-start,
                scope='necessary at-maximum pruning using active-basis triples; no candidate-candidate-basis or all-candidate triple pruning yet')
    Path(f'evidence/wave14-triples-c{c}.json').write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k not in ('records','rejected_records','removed_vectors')},flush=True)

if __name__=='__main__':prune()
