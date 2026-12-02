"""Audit a COMPLETE conditioned checkpoint and recheck accepted certificates.

This does not independently rerun every eliminated polynomial branch.
"""
from pathlib import Path
import hashlib,json,sys
import sympy as s
for wave in ('wave05','wave07','wave08'):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/wave))
from algebraic import Representation,RealPoint
from local import classify_local
from equivalence import JointEmbedding,compare_values


def decode(encoded):
    t=s.Dummy('decoded_root')
    def polynomial(coefficients):
        return s.Poly.from_list([s.Rational(a) for a in coefficients],gens=t,domain=s.QQ)
    p=polynomial(encoded['polynomial_coefficients']);interval=tuple(map(s.Rational,encoded['isolating_interval']))
    assert p.count_roots(*interval)==1 and s.gcd(p,p.diff()).degree()==0
    point=RealPoint(Representation((t,),t,p,(t,),0),interval)
    G=s.Matrix([[polynomial(a).as_expr() for a in row] for row in encoded['G_coefficients']])
    return dict(G=G,K=s.Matrix(encoded['K']),point=point,
                minimum=polynomial(encoded['minimum_coefficients']).as_expr())


if __name__=='__main__':
    manifest_path=Path('evidence/wave09-conditioned-c2.json')
    manifest=json.loads(manifest_path.read_text())
    gram='--gram' in sys.argv[1:]
    report_path='evidence/wave09-gram-enumeration-c2.json' if gram else 'evidence/wave09-conditioned-enumeration-c2.json'
    report=json.loads(Path(report_path).read_text())
    assert report['status']=='COMPLETE_SUPPLIED_BRANCH_ENUMERATION'
    assert report['metadata']['manifest_sha256']==hashlib.sha256(manifest_path.read_bytes()).hexdigest()
    assert report['completed_branches']==report['total_branches']==len(manifest['groups'])
    assert [b['index'] for b in report['branches']]==list(range(len(manifest['groups'])))
    representatives=[decode(c) for c in report['representatives']]
    checked=0
    for branch in report['branches']:
        assert branch['real_roots']==branch['nonpositive']+branch['nonmaxima']+len(branch['maxima'])
        for entry in branch['maxima']:
            candidate=decode(entry['candidate']);source=representatives[entry['representative']]
            result=classify_local(candidate['G'],candidate['K'],candidate['point'])
            assert result['local_maximum']
            F=result['field']
            assert F.convert(result['shell'].minimum-candidate['minimum'])==0
            U=s.Matrix(entry['witness']);assert all(a.is_Integer for a in U) and abs(U.det())==1
            assert U.T*source['K']*U==candidate['K']
            joint=JointEmbedding(source['point'],candidate['point'])
            G=source['G'].applyfunc(joint.convert_left);H=candidate['G'].applyfunc(joint.convert_right)
            assert all(joint.field.norm(a)==0 for a in U.T*G*U-H)
            checked+=1
    expected=[]
    for i,a in enumerate(representatives):
        if all(compare_values(a['minimum'],a['point'],b['minimum'],b['point'])>=0 for b in representatives):
            expected.append(i)
    assert expected==report['largest_value_representatives']
    summary=dict(status='VERIFIED_COMPLETED_CHECKPOINT',branches=len(report['branches']),
                 real_roots=sum(b['real_roots'] for b in report['branches']),
                 accepted_candidates_reclassified=checked,classes=len(representatives),
                 scope='coverage accounting and accepted-candidate/witness rechecks; eliminated branches not independently rerun')
    output='evidence/wave09-gram-completion-check.json' if gram else 'evidence/wave09-completion-check.json'
    Path(output).write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
