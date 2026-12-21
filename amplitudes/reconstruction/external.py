"""Spin(9) physical bosons on the oriented four-plane. Exact sparse wedge and contraction."""
from itertools import combinations,product
from functools import cache
import sympy as S
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'verification'/'analytic'))
from check_cubic_phase import scalar_wave, GAMMA, two_form, lower, bracket
from check_component import add, scale, wedge, inner, bispinor_to_covector
X=tuple(range(8))
T=tuple(range(4,11))
U,V=2,3 # formal screen labels, not spacetime coordinates
screen=(U,V)+T
unit={():S.S.One}
top={X:-S.S.One}
rt=S.sqrt(2)
def sgn(k):return (-1)**sum(i>j for i,j in combinations(k,2))
def J(a,w):
    return add(lower(a,w))
def adj(a,w):
    d={}
    for k,v in w.items():
        for u,m in two_form(GAMMA[a-4]).items():
            if all(i in k for i in u):
                rest=tuple(i for i in k if i not in u)
                d[rest]=d.get(rest,0)+v*m*sgn(u+rest)/rt
    return {k:S.expand(v) for k,v in d.items() if v}
@cache
def C(i,j,k):
    if len({i,j,k})!=3:return {}
    if not i<j<k:return scale(C(*sorted((i,j,k))),sgn((i,j,k)))
    if i>=4:return scale(scalar_wave(i,j,k),S.I)
    if j>=4:
        a=next(t for t in T if t not in (j,k))
        return adj(a,C(a,j,k)) if i==U else scale(J(a,C(a,j,k)),-1)
    a=next(t for t in T if t!=k)
    return scale(J(a,C(U,a,k)),-1)
@cache
def H(i,j):
    # mixed direction = e_i e_j + e_j e_i, internal diagonal = aa-(uv+vu)/2
    if i>j:return H(j,i)
    if (i,j)==(U,V):raise ValueError('trace is dependent')
    if i==j and i in (U,V):return scale(unit if i==U else top,1/rt)
    if i==U:return scale(J(j,unit),1/rt)
    if i==V:return scale(adj(j,top),-1/rt)
    return scale(J(i,J(j,unit)),1/(rt*(1+(i==j))))
