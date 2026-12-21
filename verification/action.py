"""Evaluate the complete candidate directly in the final coordinates, without intermediate affine charts."""
import os,sys,json
from pathlib import Path
from fractions import Fraction as Q
P=Path(__file__).resolve().parent/'local'
os.environ['P']=str(P)
sys.path.insert(0,str(P/'goal-332/root'))
import action332 as a
fit=json.loads((P/'goal-412/data/fit.json').read_text())
assert fit['free']==[] and all(not v['linear'] for v in fit['rules'].values())
coefficients={k:Q(v['origin']) for k,v in fit['rules'].items()}
free={k:coefficients[k] for k in a.parameters()}
assert a.complete(free)==coefficients
def density(dyads,jet,dR,potential):
    terms,missing=a.density(dyads,jet,dR,potential,jet_order=4,free=free)
    assert not missing
    return terms
if __name__=='__main__':
    import sympy as s
    X=s.zeros(11)
    X[1,2],X[2,1]=1,-1
    terms=density([(1,X,X)],{():{(1,2,3,4):1}},{},{})
    assert terms['R3G2']==Q(-68,9) and terms['r2g4']==Q(901,4)
    assert terms['G8_000']==24**4*coefficients['G8_000']
    print('Test jet',terms['R3G2'],terms['r2g4'])
    terms=density([],{():{}},{},{})
    assert not any(terms.values())
    print('Flat zero jet passed')
