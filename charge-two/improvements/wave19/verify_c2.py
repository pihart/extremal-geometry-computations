"""Audit complete record outputs and merge across their different integral forms.

Rechecks accepted candidates and witnesses, not every eliminated algebraic root.
"""
from pathlib import Path
import hashlib,json,sys
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wave09'))
from verify_run import decode
from run_branches import encode_candidate
from local import classify_local
from equivalence import JointEmbedding,integral_isometry,compare_values


def verify():
    path=Path('evidence/wave18-systems-c2.json');raw=path.read_bytes();manifest=json.loads(raw)
    flat_raw=Path('evidence/wave18-flats-c2-r2.json').read_bytes()
    assert hashlib.sha256(flat_raw).hexdigest()==manifest['source_sha256']
    flats=json.loads(flat_raw)
    assert flats['source_sha256']==hashlib.sha256(Path('evidence/wave10-active-cover-c2.json').read_bytes()).hexdigest()
    cover=json.loads(Path('evidence/wave10-active-cover-c2.json').read_text())
    assert [r['source_record'] for r in manifest['records']]==list(range(len(cover['records'])))
    assert manifest['systems']==sum(len(r['groups']) for r in manifest['records'])
    representatives=[];mapping=[];checked=0;branches=0;roots=0;sources={str(path):hashlib.sha256(raw).hexdigest()}
    for record in manifest['records']:
        i=record['source_record'];path=Path(f'evidence/wave19-enumeration-c2-{i}.json');raw=path.read_bytes();report=json.loads(raw)
        sources[str(path)]=hashlib.sha256(raw).hexdigest()
        assert report['status']=='COMPLETE_SUPPLIED_BRANCH_ENUMERATION'
        assert report['metadata']['manifest_sha256']==sources['evidence/wave18-systems-c2.json']
        assert report['metadata']['cover_record']==i
        assert report['metadata']['coordinate_method']=='canonical ambient nullspace'
        assert report['completed_branches']==report['total_branches']==len(record['groups'])
        assert [b['index'] for b in report['branches']]==list(range(len(record['groups'])))
        local=[decode(c) for c in report['representatives']]
        for candidate in local:assert candidate['K']==s.Matrix(record['K'])
        referenced=set()
        for b in report['branches']:
            assert b['real_roots']==b['nonpositive']+b['nonmaxima']+len(b['maxima'])
            branches+=1;roots+=b['real_roots']
            for entry in b['maxima']:
                referenced.add(entry['representative'])
                candidate=decode(entry['candidate']);source=local[entry['representative']]
                assert candidate['K']==s.Matrix(record['K'])
                result=classify_local(candidate['G'],candidate['K'],candidate['point'])
                assert result['local_maximum']
                assert result['field'].convert(result['shell'].minimum-candidate['minimum'])==0
                U=s.Matrix(entry['witness']);assert abs(U.det())==1 and all(a.is_Integer for a in U)
                assert U.T*source['K']*U==candidate['K']
                joint=JointEmbedding(source['point'],candidate['point'])
                G=source['G'].applyfunc(joint.convert_left);H=candidate['G'].applyfunc(joint.convert_right)
                assert all(joint.field.norm(a)==0 for a in U.T*G*U-H)
                assert joint.field.norm(joint.convert_left(source['minimum'])-joint.convert_right(candidate['minimum']))==0
                checked+=1
        assert referenced==set(range(len(local)))
        for j,candidate in enumerate(local):
            for k,source in enumerate(representatives):
                match=integral_isometry(source['G'],source['K'],source['point'],candidate['G'],candidate['K'],candidate['point'])
                if match['equivalent']:
                    U=match['witness'];break
            else:
                k=len(representatives);representatives.append(candidate);U=s.eye(candidate['G'].rows)
            mapping.append(dict(cover_record=i,local_representative=j,global_representative=k,
                                witness=[[int(a) for a in row] for row in U.tolist()]))
    largest=[i for i,a in enumerate(representatives) if all(compare_values(a['minimum'],a['point'],b['minimum'],b['point'])>=0 for b in representatives)]
    report=dict(status='VERIFIED_COMPLETE_FLAT_C2_RUN',sources=sources,branches=branches,real_roots=roots,
                accepted_candidates_rechecked=checked,classes=len(representatives),mapping=mapping,
                representatives=[encode_candidate(c) for c in representatives],largest_value_representatives=largest,
                scope='all augmented cover branches executed; accepted candidates and isometry witnesses rechecked; eliminated roots not independently recomputed')
    Path('evidence/wave19-completion-c2.json').write_text(json.dumps(report,indent=2)+'\n')
    print({k:v for k,v in report.items() if k not in ('sources','mapping','representatives')})

if __name__=='__main__':verify()
