"""Partial b4 density. General lower frame jets as in 270; dR maps one-tuples to full R arrays."""
import importlib.util,sys,json
from pathlib import Path
from fractions import Fraction
from itertools import permutations
root=Path(__file__).resolve().parent
project=root.parents[1]
sys.path.insert(0,str(project/'goal-271/root'))
import action271
from density import contract,expand
spec=importlib.util.spec_from_file_location('odd312',root.parent/'A/density.py')
odd=importlib.util.module_from_spec(spec)
spec.loader.exec_module(odd)
def terms(name):
    return [(w,Fraction(v)) for *_,w,v in json.loads((root/name).read_text()) if Fraction(v)]
def expandjet(jet):
    return [{p+u:x for p,F in jet.items() if len(p)==n for u,x in expand(F).items()} for n in range(3)]
def evaluate(dyads,jet,dR,potential=None):
    ans=action271.evaluate(dyads,jet,potential)
    R=action271.action.geometry(dyads,None)[0]
    assert all(len(k)==1 for k in dR)
    ans['hhCCC'],ans['C5_extra']=odd.evaluate({():R,**dR},jet)
    J=expandjet(jet)
    def scalar(name,curved):
        out=0
        for w,c in terms(name):
            fields=([R] if curved else [])+[J[len(t)-4] for t in w[int(curved):]]
            if all(fields):out+=c*contract(w,fields,action271.action.C.g)
        return out
    ans['hCCCC']=scalar('h4.json',True)
    ans['G6_section']=scalar('lift6.json',False)
    return ans
if __name__=='__main__':
    import sympy as S
    a=S.zeros(11)
    a[1,2],a[2,1]=1,-1
    test=evaluate([(1,a,a)],{():{(1,2,3,4):1},(5,):{(1,2,3,4):1}}, {})
    print(test)
    assert test['R3G2']==S.Rational(-68,9) and test['G6_section']
