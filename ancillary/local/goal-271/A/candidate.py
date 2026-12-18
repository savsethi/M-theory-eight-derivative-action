"""Sealed fit, 2026-12-17 01:31:56 CST. Coefficients of S8/b4 in ordinary slots."""
from five import *
from graphs import reduce_basis
coef=[Q(-1,2),0,8,4,Q(5,108),0,Q(-5,54),0,-2,-2,0,0,4,0,4,-16,-4,0,0,8,-2,-2,6,8,0,8,0,Q(8,3),6,8]
names,_,_,free=reduce_basis()
words=[names[i] for i in free]
def value(row):return sum(x*y for x,y in zip(coef,row,strict=True))
if __name__=='__main__':
    for j,(word,c) in enumerate(zip(words,coef)):print(j,free[j],*word,c)

