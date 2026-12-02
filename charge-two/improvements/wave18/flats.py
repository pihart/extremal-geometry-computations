"""Exact equal-length rowspace closure before support enumeration."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import hashlib,json,sys,time
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wave04'))
from pruning import adjacency
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wave14'))
from triples import triple_index


def pivot(row):return next(i for i,a in enumerate(row) if a)


def reduce_row(row,key):
    row=list(map(F,row))
    for base in key:
        p=pivot(base);a=row[p]
        if a:row=[x-a*y for x,y in zip(row,base)]
    return tuple(row)


def extend(key,row):
    residual=reduce_row(row,key)
    if not any(residual):return key
    p=pivot(residual);a=residual[p];new=tuple(x/a for x in residual)
    rows=[tuple(x-base[p]*y for x,y in zip(base,new)) for base in key]
    rows.append(new);return tuple(sorted(rows,key=pivot))


def closure(key,rows):
    # Modular nonmembership is used only when every RREF denominator is a unit.
    # Zero modular residuals are always checked over Q before adding a vector.
    prime=2147483647
    if any(a.denominator%prime==0 for base in key for a in base):
        return frozenset(i for i,row in enumerate(rows) if not any(reduce_row(row,key)))
    modular=[tuple((a.numerator*pow(a.denominator,-1,prime))%prime for a in base) for base in key]
    pivots=[pivot(base) for base in key];result=[]
    for i,row in enumerate(rows):
        residual=[a%prime for a in row]
        for p,base in zip(pivots,modular):
            a=residual[p]
            if a:residual=[(x-a*y)%prime for x,y in zip(residual,base)]
        if not any(residual) and not any(reduce_row(row,key)):result.append(i)
    return frozenset(result)


def length_rows(record):
    R=s.Matrix(record['R']);D=int(R.det());C=D*R.inv();n=R.rows
    rows=[]
    for z in record['active_vector_signpairs']:
        b=C*s.Matrix(z);assert all(a.is_Integer for a in b);b=list(map(int,b))
        rows.append(tuple([sum(a*a for a in b)-D*D]+[2*b[i]*b[j] for i,j in combinations(range(n),2)]))
    return rows


def enumerate_record(record,max_rank,forward):
    vectors=record['active_vector_signpairs'];rows=length_rows(record);n=len(rows)
    neighbors=[set() for _ in rows]
    for i,row in enumerate(forward):
        for j in row:neighbors[i].add(j);neighbors[j].add(i)
    triples={}
    def valid(C):
        for i,j in combinations(sorted(C),2):
            if j not in neighbors[i]:return False
        for ids in combinations(sorted(C),3):
            if ids not in triples:triples[ids]=triple_index(*(vectors[i] for i in ids))<=1
            if not triples[ids]:return False
        return True
    first=closure((),rows)
    levels=[];states={():dict(witness=[],closure=first)} if valid(first) else {}
    allstates=[]
    for rank in range(max_rank+1):
        if rank:
            children={};seen=set();rejected=0
            for key,state in states.items():
                for i,row in enumerate(rows):
                    if i in state['closure']:continue
                    child=extend(key,row)
                    assert len(child)==rank
                    if child in seen:continue
                    seen.add(child);C=closure(child,rows)
                    if not valid(C):rejected+=1;continue
                    children[child]=dict(witness=state['witness']+[i],closure=C)
            states=children
        else:rejected=0;seen=set(states)
        ordered=sorted(states)
        serial=[[[str(a) for a in row] for row in key] for key in ordered]
        digest=hashlib.sha256(json.dumps(serial,separators=(',',':')).encode()).hexdigest()
        levels.append(dict(rank=rank,distinct_generated=len(seen),closure_rejected=rejected,retained=len(states),kernel_digest=digest))
        for key in ordered:
            allstates.append(dict(rank=rank,witness=states[key]['witness'],closure=sorted(states[key]['closure']),rows=[[str(a) for a in row] for row in key]))
    return levels,allstates


def run(c=2,max_rank=2):
    start=time.monotonic()
    if c==2:
        path=Path('evidence/wave10-active-cover-c2.json');raw=path.read_bytes();source=json.loads(raw)
        graphs=[adjacency(r['K'],r['active_vector_signpairs'],2) for r in source['records']]
        graph_source=None
    elif c==3:
        path=Path('evidence/wave14-triples-c3.json');raw=path.read_bytes();source=json.loads(raw)
        gp=Path('evidence/wave15-graphs-c3.json');graw=gp.read_bytes();g=json.loads(graw)
        assert g['source_sha256']==hashlib.sha256(raw).hexdigest()
        assert len(g['records'])==len(source['records'])
        graphs=[r['adjacency'] for r in g['records']];graph_source=hashlib.sha256(graw).hexdigest()
    else:raise ValueError('execution sources available for c2,c3')
    if not 0<=max_rank<=c*c-2:raise ValueError('rank outside anchored cover bound')
    records=[]
    for i,(r,g) in enumerate(zip(source['records'],graphs)):
        levels,states=enumerate_record(r,max_rank,g)
        item=dict(source_record=i,levels=levels)
        if c==2:item['states']=states
        records.append(item)
        if (i+1)%25==0:print('flat records',i+1,flush=True)
    result=dict(status='COMPLETE_BOUNDED_RANK_FLAT_EXPLORATION',c=c,max_rank=max_rank,
                source_sha256=hashlib.sha256(raw).hexdigest(),graph_source_sha256=graph_source,records=records,seconds=time.monotonic()-start,
                scope='exact compatible closures through specified rank; c3 maximum-required ranks4..7 are not covered unless explicitly reached')
    Path(f'evidence/wave18-flats-c{c}-r{max_rank}.json').write_text(json.dumps(result,indent=2)+'\n')
    print('completed',c,max_rank,'seconds',result['seconds'],flush=True)

if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 2,int(sys.argv[2]) if len(sys.argv)>2 else 2)
