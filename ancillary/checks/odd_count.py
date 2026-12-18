from invariant_count import *

def elementary(k):
    return {mu:Fraction((-1)**(k-len(mu)),z(mu)) for mu in partitions(k)}

def det_count(h,degree):
    # determinant multiplicity: twist GL(d) by det, so all rows odd, length=d.
    n=11
    result=0
    for half in partitions((degree-n)//2):
        if len(half)>n:
            continue
        lam=tuple(2*k+1 for k in half)+(1,)*(n-len(half))
        beta=tuple(k+n-i-1 for i,k in enumerate(lam))
        m=sum(c*chi(beta,mu) for mu,c in h.items())
        assert m.denominator==1 and m>=0
        result+=m.numerator
    return result

e4=elementary(4)
forms6=plethysm(6,e4)
all_der=det_count(multiply(multiply(elementary(1),e4),forms6),29)
bianchi=det_count(multiply(elementary(5),forms6),29)
divergence=det_count(multiply(elementary(3),forms6),27)
currents=det_count(multiply(elementary(1),plethysm(7,e4)),29)
print('raw G^6 nabla G',all_der,'Bianchi part',bianchi,'divergence part',divergence,'G^7 vector currents',currents)
print('minus Bianchi',all_der-bianchi,'minus divergence',all_der-bianchi-divergence)
print('if all current divergences independent modulo those',all_der-bianchi-divergence-currents)
