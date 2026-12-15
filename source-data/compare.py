"""Check the 21 matched docking comparisons from paired binary outcomes."""
from pathlib import Path
import csv
import numpy as np
def read(name):
 with Path(__file__).with_name(name).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
pairs=read('contrasts.csv');ref=read('Matched-effects.csv')
groups={x:i for i,x in enumerate(sorted({r['cluster'] for r in pairs}))}
assert len(ref)==21 and len(groups)==923
v=np.zeros((923,21,2),dtype=int);counts=np.zeros((21,4),dtype=int)
for r in pairs:
 j=int(r['comparison'])-1;a,b=int(r['left']),int(r['right'])
 v[groups[r['cluster']],j]+=[a-b,1];counts[j]+=[a,b,int(a>b),int(a<b)]
rng=np.random.default_rng(20261205);chunk=[]
for _ in range(100):
 sums=v[rng.integers(923,size=(100,923))].sum(axis=1)
 chunk.append(100*sums[:,:,0]/sums[:,:,1])
lo,hi=np.quantile(np.concatenate(chunk),[.025,.975],axis=0)
for j,r in enumerate(ref):
 assert int(r['attempts'])==v[:,j,1].sum()
 assert counts[j].tolist()==[int(r[k]) for k in ['left','right','gains','losses']]
 assert np.allclose([lo[j],hi[j],100*v[:,j,0].sum()/int(r['attempts'])],[float(r[k]) for k in ['low_pp','high_pp','delta_pp']],rtol=0,atol=1e-10)
 print(r['contrast'],r['metric'],r['attempts'],r['delta_pp'],lo[j],hi[j])

