"""Run every supplied transverse branch with global validation and deduplication.

Coverage of the supplied supports is an explicit caller theorem. Checkpoints are
IN_PROGRESS until every branch and candidate has been processed successfully.
"""
from pathlib import Path
import hashlib,json,sys,time
import sympy as s
for wave in ('wave04','wave05','wave06','wave07','wave08'):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/wave))
from transverse import build_system,saturate
from algebraic import solve_transverse
from ordered_field import RealField
from local import classify_local
from equivalence import integral_isometry,compare_values
from gram_saturation import saturate_gram


def encode_candidate(candidate):
    point=candidate['point'];t=point.representation.parameter
    return dict(polynomial_coefficients=[str(v) for v in point.representation.polynomial.all_coeffs()],
                isolating_interval=[str(v) for v in point.interval],
                G_coefficients=[[[str(v) for v in s.Poly(a,t,domain=s.QQ).all_coeffs()]
                                 for a in row] for row in candidate['G'].tolist()],
                K=[[int(a) for a in row] for row in candidate['K'].tolist()],
                minimum_coefficients=[str(v) for v in s.Poly(candidate['minimum'],t,domain=s.QQ).all_coeffs()],
                coefficient_order='descending')


def enumerate_branches(K,supports,checkpoint,metadata=None,saturation_method='explicit_minors',
                       system_builder=build_system,trace=False):
    if saturation_method not in ('explicit_minors','quotient_gram'):
        raise ValueError('unknown saturation method')
    started=time.monotonic();K=s.Matrix(K);representatives=[]
    report=dict(status='IN_PROGRESS',scope='all supplied branches only; cover theorem is caller responsibility',
                total_branches=len(supports),completed_branches=0,branches=[],representatives=[],
                metadata=metadata or {},saturation_method=saturation_method)
    def save():
        report['seconds']=time.monotonic()-started
        report['representatives']=[encode_candidate(c) for c in representatives]
        path=Path(checkpoint);temp=path.with_suffix('.pending')
        temp.write_text(json.dumps(report,indent=2)+'\n');temp.replace(path)
    save()
    for index,support in enumerate(supports):
        branch_start=time.monotonic()
        def checkpoint_stage(stage):
            if trace:
                report['active_branch']=dict(index=index,stage=stage)
                save()
                print(json.dumps(dict(branch=index+1,stage=stage,seconds=round(time.monotonic()-branch_start,3))),flush=True)
        checkpoint_stage('building')
        system=system_builder(K,support)
        checkpoint_stage('built')
        sat=saturate(system) if saturation_method=='explicit_minors' else saturate_gram(system,progress=checkpoint_stage)
        points=solve_transverse(system,sat)
        checkpoint_stage('real_roots')
        record=dict(index=index,real_roots=len(points),nonpositive=0,nonmaxima=0,maxima=[],
                    saturated_basis=[str(p) for p in sat['basis']],minor_count=sat['minor_count'])
        for point in points:
            field=RealField(point);G=system['G'].applyfunc(field.convert)
            if any(field.sign(G[:i,:i].det())<=0 for i in range(1,G.rows+1)):
                record['nonpositive']+=1;continue
            result=classify_local(system['G'],K,point)
            if not result['local_maximum']:
                record['nonmaxima']+=1;continue
            candidate=dict(G=G,K=K,point=field.point,
                           minimum=field.convert(result['shell'].minimum))
            # Do NOT require the representative support to be active: equal
            # equation kernels can arise from different-length supports.
            assigned=None
            for number,representative in enumerate(representatives):
                match=integral_isometry(representative['G'],K,representative['point'],
                                        candidate['G'],K,candidate['point'])
                if match['equivalent']:
                    assigned=number;witness=match['witness'];break
            if assigned is None:
                assigned=len(representatives);representatives.append(candidate);witness=s.eye(G.rows)
            record['maxima'].append(dict(representative=assigned,
                witness=[[int(a) for a in row] for row in witness.tolist()],
                candidate=encode_candidate(candidate),
                shortest_vectors=len(result['shell'].vectors),
                derivative_rank=result['balance']['rank'],
                positive_weights=[str(v) for v in result['balance']['weights']]))
        record['seconds']=time.monotonic()-branch_start
        report['branches'].append(record);report['completed_branches']+=1
        report.pop('active_branch',None);save()
        print(json.dumps(dict(branch=index+1,total=len(supports),real_roots=len(points),
                              maxima=len(record['maxima']),classes=len(representatives),
                              seconds=round(record['seconds'],3))),flush=True)
    if representatives:
        largest=[0]
        for i in range(1,len(representatives)):
            a,b=representatives[i],representatives[largest[0]]
            comparison=compare_values(a['minimum'],a['point'],b['minimum'],b['point'])
            if comparison>0:largest=[i]
            elif comparison==0:largest.append(i)
    else:largest=[]
    report.update(status='COMPLETE_SUPPLIED_BRANCH_ENUMERATION',
                  largest_value_representatives=largest)
    save();return report


if __name__=='__main__':
    source=Path('evidence/wave09-groups-c2.json');raw=source.read_bytes();manifest=json.loads(raw)
    source_path=Path('evidence/wave04-support-orbits-c2.json')
    if hashlib.sha256(source_path.read_bytes()).hexdigest()!=manifest['source_sha256']:
        raise RuntimeError('support source changed after grouping')
    enumerate_branches(manifest['K'],[g['support'] for g in manifest['groups']],
        'evidence/wave09-enumeration-c2.json',
        metadata=dict(group_manifest_sha256=hashlib.sha256(raw).hexdigest(),
                      fixed_K_only=True,raw_cliques=manifest['source_raw_cliques'],
                      input_supports=manifest['input_supports'],
                      rank_skips=len(manifest['rank_skips'])))
