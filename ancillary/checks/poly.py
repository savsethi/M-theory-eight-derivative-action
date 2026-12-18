"""Specialization to parallel G on a direct product of two space forms."""
from fr import *
import sympy as S
k,h,x=S.symbols('k h x')
tt,L=metric(k,h)
poly=S.expand((tt+4*L)/96)
print('R4',poly)
for r,table in rows.items():
    p=S.expand(sum(q*term(w,r,k,h,x) for w,q in table))
    print('R^%s'%r,p)
    poly+=p
print('FR',poly.subs({k:-4*h,x:-36*h}).expand())
assert poly.subs({k:-4*h,x:-36*h}).expand()==82944*h**4
print('alternate',poly.subs({k:2,h:-3,x:36}))
for t in (k,h,x):
    print('d/d%s'%t,poly.diff(t).subs({k:-4*h,x:-36*h}).expand())
