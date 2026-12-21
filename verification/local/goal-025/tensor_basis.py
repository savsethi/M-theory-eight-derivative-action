"""Ordinary-index bases (83),(85) in arXiv:2506.16391v3.

Each string lists covariant slots in an R or D_G tensor. A repeated label
contracts with one inverse diagonal metric. Slot zero of D_G is the derivative.
"""
from fractions import Fraction as Q
from itertools import permutations
import numpy as np
from quartic import DIM, ETA, flux, riemann

B = [
 ('abcd','efgh','eaghi','cbdfi'), ('abcd','efgh','eacgi','hbdfi'),
 ('abcd','efgh','eacgi','fbdhi'), ('abcd','efgh','icdgh','fiabe'),
 ('abcd','efgd','abchi','efghi'), ('abcd','efgd','abehi','cfghi'),
 ('abcd','efgd','abehi','gcfhi'), ('abcd','efgd','acehi','bfghi'),
 ('abcd','efgd','acehi','fbghi'), ('abcd','efgd','icegh','iabfh'),
 ('abcd','efgd','habfi','icegh'), ('abcd','efgd','cefhi','gbahi'),
 ('abcd','eafc','ibfgh','idegh'), ('abcd','eafc','ibdgh','iefgh'),
 ('abcd','eafc','bfghi','edghi'), ('abcd','eafc','bdghi','efghi'),
 ('abcd','eafc','beghi','dfghi'), ('abcd','eafc','iefgh','dbghi'),
 ('abcd','efcd','iaegh','ibfgh'), ('abcd','efcd','aeghi','bfghi'),
 ('abcd','efcd','aeghi','fbghi'), ('abcd','eacd','bfghi','efghi'),
 ('abcd','eacd','ibfgh','iefgh'), ('abcd','abcd','efghi','feghi')]

C = [
 ('abcde','abcde','fghij','fghij'), ('abcde','abcdf','eghij','fghij'),
 ('abcde','abcdf','gehij','gfhij'), ('abcde','abcfg','dehij','fghij'),
 ('abcde','abfgh','icdej','fghij'), ('abcde','abfgh','icdej','jfghi'),
 ('abcde','bacfg','dehij','hfgij'), ('abcde','bacfg','hdeij','ifghj'),
 ('abcde','bfghi','fghij','jacde'), ('abcde','abcfg','hdfij','ieghj'),
 ('abcde','abcfg','dfhij','gehij'), ('abcde','abfgh','cdfij','ieghj'),
 ('abcde','abfgh','cfgij','dehij'), ('abcde','abfgh','icdfj','ieghj'),
 ('abcde','afghi','bcdfj','gehij'), ('abcde','afghi','bfghj','icdej'),
 ('abcde','bacfg','hdfij','ieghj'), ('abcde','bafgh','icdfj','jeghi'),
 ('abcde','bcfgh','fdgij','iaehj'), ('abcde','bcfgh','fadij','ieghj'),
 ('abcde','bcfgh','dfgij','haeij'), ('abcde','bfghi','fcdej','jaghi'),
 ('abcde','bfghi','fcdgj','jaehi'), ('abcde','bfghi','facdj','gehij')]

B_COEFFICIENTS = {5:-384,8:-768,10:-384,12:-96,13:-192,14:192,16:128,20:-64,22:16,23:64,24:16}
C_COEFFICIENTS = {5:Q(8),6:Q(8,3),8:Q(-24),9:Q(8,3),12:Q(-192),14:Q(24),17:Q(48),18:Q(-24),19:Q(-192),22:Q(-8,3)}
B_RELATIONS = [
 {1:48,2:48,3:-48,4:36,6:96,7:48,8:-48,10:96,12:12,13:24,14:-12,15:8,16:8,17:-16,19:6,22:2,24:1},
 {1:-48,2:-48,4:-24,5:-24,6:48,8:-48,9:-24,10:-72,13:-24,14:24,22:-1,23:4},
 {1:12,2:12,3:-24,4:9,6:48,7:24,8:-24,10:24,12:6,13:6,15:4,17:-4,19:3,21:2},
 {1:12,2:12,3:-12,4:9,6:24,7:12,8:-12,10:24,12:3,13:6,15:4,17:-4,20:2},
 {3:4,6:-8,7:-4,8:4,12:-1,14:-2,18:4}, {4:1,11:2}]
C_RELATIONS = [
 {3:-1,4:12,5:-6,7:72,8:-9,9:-1,10:54,11:-6,12:-144,14:18,18:-27,21:18},
 {3:1,5:-6,7:-18,8:9,9:1,11:6,18:9,23:18},
 {1:1,4:96,5:-96,6:32,7:288,9:64,22:32},
 {10:-1,12:2,20:2}, {7:1,10:1,19:4}, {7:-1,10:-1,17:2},
 {1:1,2:-8,6:32,9:32,16:32}, {2:-1,4:-12,5:12,9:-4,11:-12,15:36},
 {10:1,12:-2,13:1}]


def relation_matrix(rows):
    import sympy as sp
    return sp.Matrix([[row.get(i,0) for i in range(1,25)] for row in rows])


def flux_tensor(momentum, polarization, axes):
    n = len(axes)
    four = np.zeros((n,)*4,dtype=object)
    for blade, value in flux(momentum,polarization).items():
        support = tuple(a for a in range(DIM) if blade & (1 << a))
        assert len(support) == 4
        for perm in permutations(support):
            inversions = sum(perm[i] > perm[j] for i in range(4) for j in range(i+1,4))
            four[tuple(axes.index(a) for a in perm)] = value * (-1)**inversions
    lower_p = np.array([ETA[a]*momentum[a] for a in axes], dtype=object)
    return np.multiply.outer(lower_p,four)


def curvature_tensor(momentum, diagonal, axes):
    # Twice the curvature is integral on the fixtures. Divide by four after
    # contracting two such tensors.
    result = np.zeros((len(axes),)*4,dtype=object)
    for indices, value in riemann(momentum,diagonal).items():
        result[tuple(axes.index(a) for a in indices)] = 2*value
    return result


def contract(labels, tensors, axes):
    seen = set()
    factors = []
    metric = np.array([ETA[a] for a in axes],dtype=object)
    for word, tensor in zip(labels,tensors):
        factor = tensor
        for slot,label in enumerate(word):
            if label not in seen:
                shape = [1]*len(word)
                shape[slot] = len(axes)
                factor = factor * metric.reshape(shape)
                seen.add(label)
        factors.append(factor)
    # Contract sparse relations, summing shared indices immediately. Every
    # label occurs twice, so a shared label disappears when its pair is joined.
    records = []
    for word,factor in zip(labels,factors):
        positions = zip(*np.nonzero(factor))
        records.append((word,{tuple(index):factor[index] for index in positions}))
    while len(records)>1:
        choices = [(len(set(records[i][0]) & set(records[j][0])), -len(records[i][1])*len(records[j][1]), i,j) for i in range(len(records)) for j in range(i+1,len(records))]
        _,_,i,j=max(choices)
        left_word,left=records[i]
        right_word,right=records[j]
        shared=tuple(label for label in left_word if label in right_word)
        left_shared=[left_word.index(label) for label in shared]
        right_shared=[right_word.index(label) for label in shared]
        left_keep=[k for k,label in enumerate(left_word) if label not in shared]
        right_keep=[k for k,label in enumerate(right_word) if label not in shared]
        lookup={}
        for coordinates,value in right.items():
            key=tuple(coordinates[k] for k in right_shared)
            lookup.setdefault(key,[]).append((tuple(coordinates[k] for k in right_keep),value))
        joined={}
        for coordinates,value in left.items():
            key=tuple(coordinates[k] for k in left_shared)
            prefix=tuple(coordinates[k] for k in left_keep)
            for suffix,other in lookup.get(key,[]):
                output=prefix+suffix
                joined[output]=joined.get(output,0)+value*other
        word=''.join(left_word[k] for k in left_keep)+''.join(right_word[k] for k in right_keep)
        records=[record for k,record in enumerate(records) if k not in (i,j)]
        records.append((word,{index:value for index,value in joined.items() if value}))
    assert records[0][0]==''
    return records[0][1].get((),0)


def tensor_amplitude(momenta, polarizations, gravitons=None):
    active = {a for p in momenta for a,value in enumerate(p) if value}
    active.update(a for polarization in polarizations for a in polarization)
    if gravitons:
        active.update(a for diagonal in gravitons for a in diagonal)
    axes = sorted(active)
    if gravitons:
        rs = [curvature_tensor(momenta[i],h,axes) for i,h in enumerate(gravitons)]
        fs = [flux_tensor(momenta[i+2],c,axes) for i,c in enumerate(polarizations)]
        return [Q(sum(contract(labels,[rs[i],rs[j],fs[k],fs[l]],axes) for i,j in permutations(range(2)) for k,l in permutations(range(2))),4) for labels in B]
    fs = [flux_tensor(p,c,axes) for p,c in zip(momenta,polarizations)]
    return [sum(contract(labels,[fs[i] for i in perm],axes) for perm in permutations(range(4))) for labels in C]


def combine(coefficients, values):
    return sum(Q(value)*values[i-1] for i,value in coefficients.items())

R4 = [('efab','fgbc','ghcd','heda'),('efab','hebc','fgcd','ghda'),
      ('efab','fgab','ghcd','hecd'),('efab','ghab','hecd','fgcd'),
      ('abcd','abcd','efgh','efgh'),('efab','ghab','efcd','ghcd')]
R4_COEFFICIENTS = {1:192,2:384,3:-192,4:-96,5:12,6:24}


def curvature_amplitude(momenta, gravitons):
    axes=sorted({a for p in momenta for a,value in enumerate(p) if value} | {a for diagonal in gravitons for a in diagonal})
    curvatures=[curvature_tensor(p,h,axes) for p,h in zip(momenta,gravitons)]
    return [Q(sum(contract(labels,[curvatures[i] for i in perm],axes) for perm in permutations(range(4))),16) for labels in R4]
