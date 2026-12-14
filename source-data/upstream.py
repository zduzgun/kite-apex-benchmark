"""Small, model-free test of SAM geometry. Run alongside the two supplied reference files."""
from pathlib import Path
from collections import Counter
import json,inspect,hashlib,csv,importlib.metadata as md
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
import torch,numpy as np
from boltz.data.parse.schema import compute_chiral_atom_constraints as constraints
from boltz.model.potentials.potentials import ChiralAtomPotential
print(md.version('boltz'),md.version('rdkit'))
for fn in [constraints,ChiralAtomPotential]:
 p=Path(inspect.getfile(fn));print(p.name,hashlib.sha256(p.read_bytes()).hexdigest())
w=Path(__file__).resolve().parent
inputs=json.loads((w/'sam-query.json').read_text())
assert len(inputs)==18 and sorted(Counter(inputs.values()).values())==[1,17]
assert Counter(inputs.values())[inputs['8OWO']]==1
outpath=w/'upstream-replay.csv'
with outpath.open('w',newline='') as f:
 out=csv.writer(f);out.writerow('case center symbol n1 n2 n3 positive phi conflict initial_label cip_label'.split())
 for case,block in inputs.items():
    m=Chem.MolFromMolBlock(block)
    h=Chem.AddHs(m,addCoords=True)
    Chem.AssignStereochemistry(h,force=True,cleanIt=True)
    initial={a.GetIdx():a.GetProp('_CIPCode') for a in h.GetAtoms() if a.HasProp('_CIPCode')}
    copy=Chem.Mol(h)
    rdCIPLabeler.AssignCIPLabels(copy)
    a=constraints(h,{i:i for i in range(m.GetNumAtoms())})
    assert len(a)==6,len(a)
    coords=torch.tensor(m.GetConformer().GetPositions())[None]
    idx=torch.tensor([r.atom_idxs for r in a]).T
    phi=ChiralAtomPotential().compute_variable(coords,idx)
    if isinstance(phi,tuple):phi=phi[0]
    for r,v in zip(a,phi.flatten().tolist()):
        i=r.atom_idxs[-1];s=m.GetAtomWithIdx(i).GetSymbol()
        out.writerow([case,i,s,*r.atom_idxs[:3],int(r.is_r),v,int((v>0)!=bool(r.is_r)),initial[i],copy.GetAtomWithIdx(i).GetProp('_CIPCode')])
def load(path):
 with path.open() as f:rows=list(csv.DictReader(f))
 result={(r['case'],r['center']):r for r in rows}
 assert len(rows)==len(result)==108,path
 return result
a=load(w/'upstream.csv');b=load(outpath)
assert a.keys()==b.keys()
for key,r in a.items():
 t=b[key]
 assert r.keys()==t.keys() and all(t[k]==r[k] for k in r if k!='phi'),key
 assert np.isclose(float(r['phi']),float(t['phi']),atol=1e-6,rtol=0),key
 assert (float(t['phi'])>0)==(float(r['phi'])>0),key
assert Counter((r['symbol'],r['conflict']) for r in b.values())=={('S','1'):18,('C','0'):90}
assert all((r['initial_label']!=r['cip_label'])==(r['symbol']=='S') for r in b.values())
print('108/108 centers matched, absolute tolerance 1e-6 rad. 18 cases, two distinct input geometries (17 + 1).')

