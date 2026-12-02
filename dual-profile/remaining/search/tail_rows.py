"""Bernstein tail constraints for the numerical search."""
from math import comb,factorial,ceil
import numpy as np
from scipy.special import eval_genlaguerre


def tail_rows(orders,alpha,factors,left,end,width):
    degree=int(orders[-1])
    edges=np.linspace(left,end,ceil((end-left)/width)+1)
    dx=edges[1]-edges[0]
    # Taylor coefficients on each cell in the unit variable; the positive
    # common factor exp(-left_edge/2) keeps magnitudes manageable.
    jets=np.zeros((len(edges),degree+1,len(orders)))
    for j in range(degree+1):
        selected=orders>=j
        jets[:,j,selected]=((-dx)**j/factorial(j)*factors[selected]
                *eval_genlaguerre((orders[selected]-j)[None,:],alpha+j,edges[:,None])
                *np.exp(-edges[:,None]/2))
    transform=np.array([[comb(i,j)/comb(degree,j) if j<=i else 0 for j in range(degree+1)] for i in range(degree+1)])
    finite=(transform@jets[:-1]).reshape(-1,len(orders))
    # Positive width powers and exp(-end/2) preserve each shifted sign.
    return np.vstack((finite,jets[-1]))
