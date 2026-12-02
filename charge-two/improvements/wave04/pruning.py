"""Necessary arithmetic tests for simultaneous shortest vectors.
The supplied H must be a PROVED STRICT upper bound on the squared minimum.
"""
from math import gcd
from functools import reduce

def pairing(K,v,w):return sum(v[i]*K[i][j]*w[j] for i in range(len(v)) for j in range(len(w)))
def sign_representative(v):
 v=tuple(v)
 return v if next(x for x in v if x)>0 else tuple(-x for x in v)
def eligible_vertices(K,vectors,H):
 return sorted({sign_representative(v) for v in vectors if any(v)
                and reduce(gcd,map(abs,v))==1 and abs(pairing(K,v,v))<H})
def saturated_pair(v,w):
 return reduce(gcd,(abs(v[i]*w[j]-v[j]*w[i]) for i in range(len(v)) for j in range(i+1,len(v))),0)==1

def adjacency(K,vertices,H,require_saturation=True):
 return [{j for j,w in enumerate(vertices) if j>i and abs(pairing(K,v,w))<H and (not require_saturation or saturated_pair(v,w))}
         for i,v in enumerate(vertices)]
def cliques(adj,size):
 def rec(chosen,remaining):
  if len(chosen)==size:
   yield tuple(chosen);return
  while len(remaining)>=size-len(chosen):
   i=min(remaining);remaining.remove(i)
   yield from rec(chosen+[i],remaining & adj[i])
 yield from rec([],set(range(len(adj))))
