"""Partial local correction divided by b4. Only the listed sectors are present."""
from pathlib import Path
import sys
from fractions import Fraction
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'goal-271/A'))
from density import scalar
sys.path.insert(0,str(root/'goal-270'))
import action270 as action
# Importing 265 temporarily uses split signature. Action inputs are orthonormal Lorentzian.
action.C.frame()
action.C.Q=Fraction
def evaluate(dyads,jet,potential=None):
    out=action.evaluate(dyads,jet,potential)
    R=action.geometry(dyads,None)[0]
    out['R3G2']=scalar(R,jet.get((),{}))
    return out
if __name__=='__main__':
    import sympy as S
    a=S.zeros(11)
    a[1,2],a[2,1]=1,-1
    out=evaluate([(1,a,a)],{():{(1,2,3,4):1}})
    print(out)
    assert out['R3G2'] and out['metric']
