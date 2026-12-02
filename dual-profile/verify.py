"""Check Fourier bounds for a dual pair against the cited packing counts."""
import argparse
from bisect import bisect_right
from fractions import Fraction as F
from hashlib import file_digest
import json
from math import comb, factorial, prod
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from flint import arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
NATIVE_HASH = '4cae881e275464d6555a9beff843c887141830da8978fd4ee8b75f0b4d968b8f'
DIM16_HASH = '6aecdfc93c617186127a3410ed45e330a581d60f1b0ed020f1cdded157a7ea67'


def verify_hash(path, expected):
    with path.open('rb') as stream:
        assert file_digest(stream, 'sha256').hexdigest() == expected, path


def ball(value):
    return arb(fmpq(str(value)))


def read(path):
    return json.loads(path.read_bytes())


def rank16_bound(cert, archive):
    from independent_fourier import transform, nonnegative_ray, gaussian_bins
    verify_hash(archive, DIM16_HASH)
    prefix = 'n16-check-kit-v6/tree/A/scratch/n16-parallel-directions-20261109/d1-kernel-audit/'
    C = F(cert['threshold'])
    upper = F(cert['packing_density_upper'])
    assert upper == F(3446286468307828932762819, 200000000000000000000000000)
    density = (C/8)**8 / factorial(8)
    edges = list(map(F, cert['reciprocal_edges']))
    values = list(map(F, cert['reciprocal_heights']))
    assert edges[0] == 1 and len(edges) == len(values)+1 and min(values) >= 0
    unit = 10**15
    lower = [int(v*unit) for v in values]
    assert all(F(k, unit) == v for k,v in zip(lower, values))
    ctx.prec = 768
    with ZipFile(archive) as kit:
        def record(name):
            return json.loads(kit.read(prefix + name))
        union = record('groupfloor-union-v1/groupfloor-v1-COMPLETE-DENSITY-INTEGRITY-v1.json')
        assert union['trace_family_union_complete']
        assert union['complete_integer_coverage'] == [
            {'interval': [0,3650], 'branch': 0}, {'interval': [3651,4528], 'branch': 1}]
        # Two high-count partners would have density product below density**2.
        assert density > F(union['branches'][1]['bound'])
        floor = F(union['trace_family_complement_rational_bound'])
        costs = []
        for i, tag in enumerate(('groupfloor-low-cert-v2', 'groupfloor-high-cert-v1')):
            if i == 1 and cert['case'] == 'low':
                break
            data = record(tag+'/cert/n016.json')
            audit = record(tag+'/cert/DENSITY-AUDIT-v1.json')
            assert audit['status'] == ('PASS_INDEPENDENT_CONDITIONAL_LOW_COUNT_N16_DENSITY',
                                       'PASS_INDEPENDENT_CONDITIONAL_COUNT_BAND_N16_DENSITY')[i]
            assert union['branches'][i]['interval'] == [audit.get('conditional_count_lower',0),
                                                        audit['conditional_count_upper']]
            assert F(audit['density_rational_bound']) == F(union['branches'][i]['bound'])
            floor = max(floor, F(audit['quadratic_threshold']), F(audit['frame_density_rational']))
            assert data['n'] == 16 and F(data['tau0']) == 16
            p,q = transform(16, [F(x)*comb(j+7,7) for j,x in enumerate(data['c'])])
            scale = C*C/16
            assert q(0) > 0 and nonnegative_ray(q, fmpq(str(scale)))
            cost = (F(str(p(0))) + 2*65535*max(map(F, audit['branches'][1]))) / F(str(q(0)))
            assert cost == F(audit['rho'])
            costs.append(cost)
            for left,right,k in zip(edges, edges[1:], lower):
                if k:
                    gaussian_bins(-2*65535*q/q(0),scale,[left,right],[-k],unit)
    rho = costs[0]
    if cert['case'] == 'mixed':
        assert costs[1] < rho
        rho += density/(density+upper)*(costs[1]-rho)
    return edges, values, rho*(16/C)**8-1, floor


def reciprocal_bound(cert, native, archive16):
    from independent_fourier import transform, nonnegative_ray, gaussian_bins
    n = cert['rank']
    C = F(cert['threshold'])
    if n == 16:
        return rank16_bound(cert, archive16)
    if n == 18:
        path = HERE/'refit-18.json'
        verify_hash(path,'cffc34e5ea5e4db0e0be379ad5ce3fc340780213c247454642c87dd2beddb637')
        source = read(path)
        tau = F(source['tau'])
        _,q = transform(n,source['d'])
        origin_ratio = F(source['upper'])*(8/tau)**9*factorial(9)
        floor = F(source['threshold'])
    else:
        from review_native_final import replay
        filename = {17: 'oracle17a', 22: 'mix22a', 23: 'mix23a'}[n]
        data = read(native / (filename + '.json'))
        report_name = filename + '-final-packing-proof.json'
        report = read(native / report_name)
        assert 'dual_flag' not in data
        assert replay(report_name)['upper'] == report['upper']
        tau = F(data['tau'])
        _, q = transform(n, data['d'])
        origin_ratio, floor = F(report['rho']), F(report['profile_threshold'])
    ctx.prec = 768
    scale = C*C/tau
    assert q(0) > 0 and nonnegative_ray(q, fmpq(str(scale)))
    edges = list(map(F, cert['reciprocal_edges']))
    values = list(map(F, cert['reciprocal_heights']))
    assert edges[0] == 1 and min(values) >= 0
    # The zero lower heights follow already from the sign on the whole ray.
    unit = 10**15
    lower = [int(v*unit) for v in values]
    assert all(F(k, unit) == v for k,v in zip(lower, values))
    for left,right,k in zip(edges, edges[1:], lower):
        if k:
            gaussian_bins(-2*(2**n-1)*q/q(0), scale, [left,right], [-k], unit)
    cost = ball(origin_ratio)*ball(tau/C)**ball(F(n,2)) - 1
    return edges, values, F(int((cost*unit).upper().ceil().unique_fmpz()), unit), floor


def rank26_row(archive):
    verify_hash(archive,'bd9490675ecc38e96c4dddbc484ee7a99bae0a231902d5f3ac974eae9d2143b6')
    with TemporaryDirectory() as tmp, ZipFile(archive) as kit:
        kit.extractall(tmp)
        # The two upstream archives have different modules of the same name.
        output = subprocess.check_output([sys.executable, '-B', str(HERE/'rank26_counts.py'),
                                          str(Path(tmp)/'p')],text=True)
    edges,values,cost = json.loads(output)
    return list(map(F,edges)),list(map(F,values)),F(cost),F(0)


def gaussian_allowance(n, C, edges, width):
    assert width > 1
    factor = ball(width)**ball(F(-n,2))
    slow = [factor*(-ball(C*u/(2*width))).exp() for u in edges]
    fast = [(-ball(C*u*width/2)).exp() for u in edges]
    # The ratio slow/fast increases from the first endpoint onwards.
    assert slow[0] > fast[0]
    scale = 10**55
    heights = [max(F(0),F(int(((a-b)*(2*(2**n-1))*scale).lower().floor().unique_fmpz()),scale))
               for a,b in zip(slow[1:],fast)]
    cost = F(int(((1-factor)*scale).upper().ceil().unique_fmpz()),scale)
    return heights,cost


def check(cert, native, archive16, archive26):
    from weighted_counts import weighted_row, projector_row
    from independent_fourier import transform, nonnegative_ray, gaussian_bins
    from native_lift_audit import exact_fields
    n = cert['rank']
    C = F(cert['threshold'])
    rows = []
    density_floor = F(0)
    for row in cert['rows']:
        price = F(row['price'])
        assert price > 0
        kind = row['type']
        if kind == 'counts' and n == 26:
            edges,values,cost,floor = rank26_row(archive26)
        elif kind == 'counts':
            data = read(native / ({17:'oracle17a',18:'oracle18a',22:'mix22a',23:'mix23a'}[n] + '.json'))
            edges = list(map(F, data['E']))
            values,cost,floor,_ = exact_fields(n, data, edges)
            assert edges[-1] < 4
        elif kind == 'threshold':
            s = F(row['offset'])
            z = 1 - 2/(2+s)
            assert 0 < s < 1 and n*z*z < 1
            limit = int(n*(1-z*z)/(1-n*z*z))
            edges, values, cost, floor = [F(1),2-s,2+s], [1,F(1,limit)], F(1), F(0)
        elif kind == 'weighted':
            edges,values,cost,floor = weighted_row(n,row)
        elif kind == 'projector':
            edges,values,cost,floor = projector_row(n,row['resolution'])
        else:
            assert kind == 'reciprocal'
            edges, values, cost, floor = reciprocal_bound(cert,native,archive16)
        assert edges[0] == 1 and len(values) == len(edges)-1
        rows.append((edges,[price*v for v in values],price*cost))
        density_floor = max(density_floor, floor)

    ctx.prec = 768
    density = ball(C/8)**ball(F(n,2)) / ball(F(n,2)+1).gamma()
    assert density*density > ball(F(cert['packing_density_upper'])*density_floor)
    weights = cert['odd_laguerre_coefficients']
    coeff = [F(0)]*(2*len(weights))
    for j,w in enumerate(weights):
        i = 2*j+1
        coeff[i] = F(w)*prod(F(n,2)+k for k in range(i))/factorial(i)
    p,q = transform(n, coeff)
    assert p == -q
    edges = list(map(F,cert['grid']))
    assert edges[0] == 1 and edges == sorted(set(edges))
    assert all(set(e) <= set(edges) for e,_,_ in rows)
    assert nonnegative_ray(-p, fmpq(str(C*edges[-1])))
    unit = 10**48
    heights = [sum(v[bisect_right(e,x)-1] for e,v,_ in rows if x<e[-1]) for x in edges[:-1]]
    width,price = map(F,cert['gaussian'])
    assert price >= 0
    allowance,cost = gaussian_allowance(n,C,edges,width)
    heights = [h + price*v for h,v in zip(heights,allowance)]
    nodes = gaussian_bins(p,C,edges,[int(h*unit//1) for h in heights],unit)
    margin = -F(str(p(0)))/(2*(2**n-1))-sum(cost for _,_,cost in rows)
    margin -= price*cost
    assert margin > 0
    print(f'Rank {n}: 2πγ′ < {C}, {nodes} sign intervals, origin margin {float(margin):.8g}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('native_archive', type=Path)
    parser.add_argument('--rank16-archive', type=Path)
    parser.add_argument('--rank26-archive', type=Path)
    parser.add_argument('--ranks', nargs='+', type=int, default=[16,17,18,22,23,26])
    args = parser.parse_args()
    if 16 in args.ranks and args.rank16_archive is None:
        parser.error('rank 16 needs --rank16-archive')
    if 26 in args.ranks and args.rank26_archive is None:
        parser.error('rank 26 needs --rank26-archive')
    verify_hash(args.native_archive, NATIVE_HASH)
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        with ZipFile(args.native_archive) as kit:
            kit.extractall(root)
        native = root / 'native'
        sys.path[:0] = [str(native), str(root/'support')]
        for n in args.ranks:
            cert = read(HERE / f'rank{n}.json')
            if n == 16:
                cases = cert.pop('cases')
                assert set(cases) == {'low', 'mixed'}
                for case, witness in cases.items():
                    assert not set(cert).intersection(witness) and 'case' not in witness
                    print(f'Rank 16 ({case} counts):', flush=True)
                    check(dict(cert, case=case, **witness), native, args.rank16_archive, args.rank26_archive)
            else:
                check(cert, native, args.rank16_archive, args.rank26_archive)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    main()
