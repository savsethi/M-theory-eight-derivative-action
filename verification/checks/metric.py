from itertools import combinations
import sympy as s
def metric(v):
    x,y,z=v
    A=x+y+z
    k=[-12*A,6*A-18*x,6*A-18*y,6*A-18*z,3*A]
    edges=k[:4]+[k[4]]*3
    # Diagonal sectional curvatures with no 4-cycle.
    # t8 on four copies +/-24, or on two equal pairs +/-8.
    t=576*sum(i**4 for i in edges)+384*sum(i*i*j*j for i,j in combinations(edges,2))
    L=384*(s.prod(k[:4])+3*k[-1]*sum(s.prod(u) for u in combinations(k[:4],3)))
    return (t+4*L)/s.Integer(96)
def mon(v):
    x,y,z=v
    a,b,c=x+y+z,x*y+x*z+y*z,x*y*z
    return [a**4,a*a*b,b*b,a*c]
if __name__=='__main__':
    q=s.symbols('x y z')
    pts=[(1,0,0),(1,1,0),(1,4,0),(1,1,1)]
    m=s.Matrix([mon(p) for p in pts]);v=m.inv()*s.Matrix([metric(p) for p in pts])
    assert s.expand(metric(q)-s.Matrix(mon(q)).dot(v))==0
    print('det',m.det(),'metric',v.T)
    total=v+s.Matrix([23490,-536544,209952,-279936])
    r=s.Matrix(mon(q)).dot(total)
    print('full',total.T,s.factor(r))
    for p in pts+[(1,4,9)]:
        print(p,metric(p),s.Matrix(mon(p)).dot(total))
