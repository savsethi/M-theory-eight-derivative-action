"""Partial local density in oriented orthonormal frame. Inputs and scope in README.md."""
from pathlib import Path
from itertools import permutations,product
from functools import cache
from fractions import Fraction as Q
from math import prod
import os,sys
import sympy as S
P=Path(os.environ.get('P',Path(__file__).resolve().parents[1]))
sys.path[:0]=[str(P/f'goal-{i}') for i in ('239','257','025','265')]
import currents as C
from jet import evaluate as five
from metric import contractions
from tensor_basis import B, B_COEFFICIENTS
from mixed import combine,schema
C.Q=Q
C.frame()
def mixed(R,X,Y):
    def DG(J):
        return {(i,)+w:x*C.sign(w) for (i,),F in J.items() for u,x in F.items() for w in permutations(u)}
    factors=[R,R,DG(X),DG(Y)]
    v=0
    for a,w in B_COEFFICIENTS.items():
        t=B[a-1]
        i,j,k=schema(t)
        f=list(zip(t,factors))
        v+=w*combine(combine(f[0],f[i]),combine(f[j],f[k]))[1].get((),0)
    return v/ Q(96)
def odd(R,jets):
    # Return ordered T and D terms, including the 3! in the denominator of the action.
    z=0
    for (a,b,c,d),r in R.items():
        factor=C.g[a]*C.g[b]*C.g[c]*C.g[d]*r
        for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
            A=jets[i].get((),{})
            if not A:continue
            for m in C.axes:
                for left,right in [((a,m),(c,)),((a,),(c,m))]:
                    if left not in jets[j] or right not in jets[k]:continue
                    J=C.dual(C.wedge(jets[j][left],jets[k][right]))
                    z+=8*factor*C.stress(A,C.wedge({(m,):1},J)).get((b,d),0)
        for i,j,k in permutations(range(3)):
            if (a,) in jets[i] and (c,) in jets[j] and (b,) in jets[k]:
                J=C.dual(C.wedge(jets[i][a,],jets[j][c,]))
                z+=Q(16,3)*factor*C.D(jets[k][b,],J).get((d,),0)
    return z*Q(1,6)
def four(jets):
    # Degree-four ordered symbol. Use only available derivative words.
    @cache
    def B4(i,j,k,l):
        a,b,c,d=[v[u] for v,u in zip(jets,(i,j,k,l))]
        x,y=C.stress(a,b),C.stress(c,d)
        return C.pair(x,y)-Q(1,9)*C.pair(x,C.eta)*C.pair(y,C.eta)-2*C.pair(C.wedge(a,b),C.wedge(c,d))
    z=0
    for a,b in product(C.axes,repeat=2):
        for assignment in product((0,2),(0,2),(0,3),(0,3)):
            words=[()]*4
            for i,m in zip(assignment,(a,a,b,b)):words[i]+=(m,)
            if all(w in j for w,j in zip(words,jets)):
                z-=C.g[a]*C.g[b]*B4(*words)
    return z*Q(1,8)
def geometry(dyads,potential):
    # R_abcd = sum w A_ab B_cd. Curvature two-form R^a_b = sum w A^a_b B.
    R={}
    mats=[]
    forms=[]
    g=S.diag(*C.g)
    for w,A,H in dyads:
        L=S.Matrix(A);T=S.Matrix(H)
        assert L.shape==T.shape==(11,11) and L==-L.T and T==-T.T
        R=C.add(R,{a+b:w*x*y for a,x in L.todok().items() for b,y in T.todok().items()})
        mats.append(w*g*L)
        forms.append({(a,b):x for (a,b),x in T.todok().items() if a<b})
    @cache
    def pair(i,j):return mats[i]*mats[j]
    x=0
    if potential:
        for i,j,k,l in product(range(len(mats)),repeat=4):
            u=C.wedge(C.wedge(forms[i],forms[j]),C.wedge(forms[k],forms[l]))
            v=C.wedge(potential,u).get(tuple(C.axes),0)
            if v:
                a,b=pair(i,j),pair(k,l)
                x+=v*((a*b).trace()-a.trace()*b.trace()/4)
    t,L=contractions(dyads,C.g)
    return R,(t+4*L)/S.Integer(96),-4*x
def evaluate(dyads,jet,potential=None):
    """Local terms / b4 at a point. Includes only the specified projected quintic lift."""
    R,t,x=geometry(dyads,potential)
    first={k:v for k,v in jet.items() if len(k)==1}
    return dict(metric=t,anomaly=x,hhCC=mixed(R,first,first),hCCC=odd(R,[jet]*3),
                C4=four([jet]*4),transverse_lift=sum(five(jet)))
