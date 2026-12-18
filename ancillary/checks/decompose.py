"""Construct a rational image certificate for the SSG−BG algebraic difference."""
import json
from pathlib import Path
from flint import fmpq, fmpq_mat

here=Path(__file__).resolve().parent
ssg=here.parent/'local'

def read(p): return json.loads(p.read_text())

def row(d): return [fmpq(d.get(str(i),'0')) for i in range(147)]

q=read(ssg/'goal-187/primary-form-image.json')
metric_data=read(ssg/'goal-024/flux_scheme_maps.json')
m=metric_data['metric_pure_flux_image_basis']
euler=list(map(row,m+q['form_image_rows']))
source=q['joint_minor_source_rows_zero_based']
columns=q['joint_minor_columns_zero_based']
minor=fmpq_mat([[row[j] for j in columns] for row in (euler[i] for i in source)])
assert minor.det()==fmpq(q['joint_minor_determinant'])
data=read(here/'comparison.json')
diff=[fmpq(a)-fmpq(b) for a,b in zip(data['ssg'],data['bg'])]
x=minor.transpose().solve(fmpq_mat([[diff[j]] for j in columns]))
assert list((fmpq_mat([euler[i] for i in source]).transpose()*x).entries())==diff
parts=[{'type':'metric' if n<71 else 'form','index':n if n<71 else n-71,'coefficient':str(x[i,0])} for i,n in enumerate(source) if x[i,0]!=0]
for term in parts:
    if term['type']=='metric':
        original=metric_data['metric_pure_flux_independent_sources'][term['index']]
        slots=metric_data['metric_redefinition_slots']
        if original<len(slots):
            term['generator']={'kind':'symmetrized open edge','slots':slots[original]}
        else:
            closed=metric_data['metric_trace_sources_appended'][original-len(slots)]
            term['generator']={'kind':'metric times closed graph','slots':slots[closed]}
    else:
        term['generator']={'kind':'U=-star(wedge(Hess(f)))','basis_index':term['index'],'raw_graph_index':data['basis_raw_indices'][term['index']]}
(here/'decomposition.json').write_text(json.dumps({'difference':'SSG - BG/96','source':'goal-024/flux_scheme_maps.json:metric_pure_flux_image_basis then goal-187/primary-form-image.json:form_image_rows','minor_determinant':str(minor.det()),'terms':parts},indent=2)+'\n')
print('Selected 120-source joint minor:',minor.det())
print('Exact reconstruction on all 147 coordinates proved.')
print('Nonzero metric coefficients:',sum(p['type']=='metric' for p in parts))
print('Nonzero form coefficients:',sum(p['type']=='form' for p in parts))

for label,rows in [('metric-only',read(ssg/'goal-169/metric-flux-quotient.json')['quotient_rows']),('form-only',q['form_annihilator_rows'])]:
    residual=[sum(a*b for a,b in zip(row(r),diff)) for r in rows]
    print('Nonzero residual against '+label+' image:',sum(x!=0 for x in residual),'of',len(rows))
    assert any(residual)

raw_basis=read(ssg/'goal-024/flux_basis.json')['graph_coordinates_in_basis']
bg_change=fmpq_mat([[entry['sign']*x for x in row(raw_basis[entry['raw_graph_index']])] for entry in data['bg_graph_map']])
det=bg_change.det()
assert det!=0
print('Exact signed BG-to-SSG basis determinant:',det)
