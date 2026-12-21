"""Sections 4 and 5. Rational reconstruction from tabulated amplitudes and responses."""
import json
from hashlib import sha256
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as Matrix, nmod_mat

here = Path(__file__).resolve().parent
root = here.parents[1]
old = root / "verification/local"
p = 1000003

def read(path):
    return json.loads(path.read_text())

def rows(path):
    return list(map(json.loads, path.read_text().splitlines()))

def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()

def reduce_q(x):
    return int(x.p) * pow(int(x.q), -1, p) % p

def build():
    tables = [old/f"goal-{path}.json" for path in
              ("392/data/ledger7", "392/data/ledger8", "412/data/new7",
               "412/data/new8", "412/A/rows")]
    response = {}
    for path in tables + [here/"additional.json"]:
        for r in read(path):
            name = r["name"]
            assert name not in response
            v = r["response"]
            if len(v) == 172:
                v = v + [0]*407
            elif len(v) == 260:
                v = [0]*172 + v + [0]*147
            else:
                assert len(v) == 147 and len(r["M"]) == 432
                v = r["M"] + v
            response[name] = list(map(Q, v))
    data = rows(here/"measurements.jsonl")
    states = read(here/"states.json")
    assert len(response) == len(data) == len(states["waves"]) == 658
    assert set(response) == {r["name"] for r in data} == set(states["waves"])
    for r in data:
        key = r["name"]
        wave = states["waves"][key]
        chart = states["charts"][wave["chart"]]
        assert digest(chart) == wave["chart"]
        assert digest([wave["labels"],chart]) == wave["hash"] == r["state"]
        assert digest(list(map(str,response[key]))) == r["H_sha"]
        r["H"] = response[key]
        r["b"] = Q(r["pole"]) + Q(r["hessian"]) - sum(map(Q,r["parents"].values()))
    return {r["name"]:r for r in data}

def block(table, names):
    return (Matrix([table[k]["H"] for k in names]),
            Matrix([list(map(Q,table[k]["T"])) for k in names]),
            Matrix([[table[k]["b"]] for k in names]))

data = build()
basis = sorted(k for k in data if data[k]["set"] == "basis")
extra = ["vv2", "w9", "C392-2001", "more0", "more1"]
test = sorted(k for k in data if data[k]["set"] == "test")
assert [len(basis),len(extra),len(test)] == [579,5,74]
assert set(basis+extra+test) == set(data)
H,T,b = block(data,basis)
F,U,a = block(data,extra)
# The diagonal blocks in lexical order within each type of measurement.
for name,i,j in [("R7",0,172),("C7",172,432),("C8",432,579)]:
    sub = [[reduce_q(x) for x in data[k]["H"][i:j]]
           for k in basis if data[k]["sector"]==name]
    minor = nmod_mat(sub,p)
    assert minor.nrows()==minor.ncols()==j-i and minor.det()
    print(name,j-i,"det mod",p,int(minor.det()))
# c = c0 + V alpha. Include the derivative of the solution with respect to probe4.
assert "probe4" in basis
rhs = Matrix([[x[0],*y,int(k=="probe4")] for x,y,k in zip(b.table(),T.table(),basis)])
solution = H.solve(rhs, algorithm="dixon")
assert H*solution == rhs
c0 = Matrix([[r[0]] for r in solution.table()])
V = Matrix([r[1:6] for r in solution.table()])
delta = Matrix([[r[6]] for r in solution.table()])
S = U-F*V
alpha = S.solve(F*c0-a)
c = c0+V*alpha
print("Schur determinant mod",p,reduce_q(S.det()),"scalar weights",alpha.entries())
assert reduce_q(S.det()) == 250013 and alpha.entries()==[0,1,1,1,1]
assert H*c-T*alpha==b and F*c-U*alpha==a
L,W,y = block(data,test)
assert L*c-W*alpha == y
print("74 tests passed, including",sum(data[k]["sector"] in ("hhC6","hC7") for k in test),"mixed")
assert not any((F*delta).entries()) and not any((L*delta).entries())
assert not any(delta.entries()[:432]) and sum(map(bool,delta.entries()))==130
# First consult the published coefficients here.
published = {r["id"]:Q(r["coefficient"]) for r in rows(root/"action/couplings.jsonl")}
assert c.entries()==[published[f"{t}_{j:03d}"] for t,n in [("R7",172),("C7",260),("G8",147)] for j in range(n)]
print("579 published coefficients recovered")
experiment = read(here/"experiment.json")
assert set(experiment)=={"83","85","195","197"}
total = Q(0)
shift = Q(0)
for mask,d in experiment.items():
    line = Matrix([list(map(Q,d["M"]+d["X"]))])
    lower = sum(Q(v) for _,_,v in d["parents"])
    prediction = lower+(line*c)[0,0]
    amplitude = Q(d["singlet"])+Q(d["hessian"])
    change = (line*delta)[0,0]
    assert prediction==amplitude and change
    print(mask,prediction,"difference",prediction-amplitude,"sensitive to probe4",bool(change))
    total += amplitude
    shift += change
assert shift and total==Q(195021217001096,225)
print("sum",total)

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--recompute", action="store_true",
                        help="also reconstruct the two pole contributions for each polarization")
    if parser.parse_args().recompute:
        from scattering import calculate, waves
        _, spinors, terms = waves()
        for mask, words in terms.items():
            vectors = []
            for j, ((u,v),word) in enumerate(zip(spinors,words,strict=True)):
                vectors.append([-u-j*v,v+j*u,v-j*u,u-j*v]+[0]*7)
                q = [-v,u,-u,-v]+[0]*7
                vectors.extend(q if k==2 else [int(i==k) for i in range(11)] for k in word)
            assert vectors == experiment[str(mask)]["wave"]
        values = dict(calculate())
        assert values.keys() == terms.keys()
        for mask, pair in values.items():
            row = experiment[str(mask)]
            assert pair == (Q(row["singlet"]), Q(row["hessian"]))
        print("All four pairs of pole contributions agree")
