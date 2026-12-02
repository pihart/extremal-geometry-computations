"""Exact linear algebra in the number field of ONE selected real embedding."""
import sys
from pathlib import Path
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'wave05'))
from algebraic import Representation, RealPoint


class RealField:
    def __init__(self, point):
        self.source = point
        self.t = point.representation.parameter
        a,b = point.interval
        factors = [factor.monic() for factor,_ in point.representation.polynomial.factor_list()[1]
                   if (factor.eval(a)==0 if a==b else factor.count_roots(a,b)==1)]
        if len(factors)!=1:
            raise ValueError('selected root must identify exactly one irreducible factor')
        self.modulus = factors[0]
        self.point = RealPoint(Representation((self.t,),self.t,self.modulus,(self.t,),0),(a,b))

    def norm(self, value):
        return s.Poly(value,self.t,domain=s.QQ).rem(self.modulus).as_expr()

    def add(self,a,b): return self.norm(a+b)
    def sub(self,a,b): return self.norm(a-b)
    def mul(self,a,b): return self.norm(a*b)

    def div(self,a,b):
        b = self.norm(b)
        if b==0:
            raise ZeroDivisionError('zero in selected number field')
        return self.norm(a*s.invert(s.Poly(b,self.t,domain=s.QQ),self.modulus).as_expr())

    def convert(self, expression):
        numerator,denominator = s.cancel(expression).as_numer_denom()
        rep = self.source.representation
        return self.div(self.norm(rep.reduce(numerator).as_expr()),
                        self.norm(rep.reduce(denominator).as_expr()))

    def sign(self,value): return self.point.sign(self.norm(value))

    def rref(self,matrix,pivot_columns=None):
        M = s.Matrix(matrix).applyfunc(self.norm)
        limit = M.cols if pivot_columns is None else pivot_columns
        row,pivots = 0,[]
        for col in range(limit):
            pivot = next((i for i in range(row,M.rows) if M[i,col]!=0),None)
            if pivot is None:
                continue
            M.row_swap(row,pivot)
            inverse = self.div(1,M[row,col])
            for j in range(M.cols): M[row,j]=self.mul(M[row,j],inverse)
            for i in range(M.rows):
                if i==row or M[i,col]==0: continue
                coefficient=M[i,col]
                for j in range(M.cols):
                    M[i,j]=self.sub(M[i,j],self.mul(coefficient,M[row,j]))
            pivots.append(col);row+=1
            if row==M.rows: break
        return M,tuple(pivots)

    def rank(self,matrix): return len(self.rref(matrix)[1])

    def nullspace(self,matrix):
        R,pivots=self.rref(matrix)
        free=[j for j in range(R.cols) if j not in pivots]
        result=[]
        for j in free:
            v=s.zeros(R.cols,1);v[j]=1
            for i,p in enumerate(pivots): v[p]=-R[i,j]
            result.append(v)
        return result

    def solve_square(self,A,b):
        A=s.Matrix(A)
        if A.rows!=A.cols: raise ValueError('square matrix required')
        R,pivots=self.rref(A.row_join(s.Matrix(b)),pivot_columns=A.cols)
        return None if len(pivots)!=A.cols else R[:,-1]
