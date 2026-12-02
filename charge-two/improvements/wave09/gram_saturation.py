"""All-real-full-rank saturation via Cauchy--Binet and quotient determinant DP."""
import sympy as s


def determinant_mod(matrix,basis):
    """Division-free subset determinant, reducing modulo an ideal after each step."""
    M=s.Matrix(matrix);n=M.rows
    if M.cols!=n:raise ValueError('square determinant required')
    reduce=lambda p:basis.reduce(s.expand(p))[1]
    M=M.applyfunc(reduce);values={0:s.Integer(1)}
    for mask in range(1,1<<n):
        columns=[j for j in range(n) if mask&(1<<j)];k=len(columns);value=s.Integer(0)
        for position,j in enumerate(columns):
            value=reduce(value+(-1)**(k-1+position)*reduce(M[k-1,j]*values[mask^(1<<j)]))
        values[mask]=value
    return values[(1<<n)-1]


def saturate_gram(system,progress=None):
    progress=progress or (lambda stage:None)
    y=system['variables'];J=system['jacobian']
    raw=s.groebner(system['polynomials'],*y,order='lex',domain=s.QQ);progress('raw_basis')
    if list(raw)==[1]:return dict(basis=raw,guard=s.Integer(1),raw_zero_dimensional=False,minor_count=0)
    gram=(J.T*J).applyfunc(lambda p:raw.reduce(s.expand(p))[1])
    guard=determinant_mod(gram,raw);progress('gram_determinant')
    if guard==0:
        return dict(basis=s.groebner([1],*y,domain=s.QQ),guard=guard,
                    raw_zero_dimensional=raw.is_zero_dimensional,minor_count=0)
    u=s.Dummy('inverse_gram_guard')
    lifted=s.groebner(list(raw)+[u*guard-1],u,*y,order='lex',domain=s.QQ)
    projected=[p.as_expr() for p in lifted.polys if not p.as_expr().has(u)]
    basis=s.groebner(projected,*y,order='lex',domain=s.QQ);progress('saturated_basis')
    if list(basis)!=[1] and not basis.is_zero_dimensional:raise RuntimeError('nonfinite saturated result')
    return dict(basis=basis,guard=guard,raw_zero_dimensional=raw.is_zero_dimensional,
                minor_count=0,guard_method='Cauchy-Binet quotient determinant')
