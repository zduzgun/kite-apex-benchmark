"""R5 exploratory paired contrasts. Run with Python 3.12 and NumPy in extracted Source-Data."""
from pathlib import Path
import csv
import numpy as np
root=Path(__file__).resolve().parent
def rows(name):
    with (root/name).open(encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f)
def write(name,records):
    with (root/name).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=records[0]);w.writeheader();w.writerows(records)
cases={r['pdb_id']:r for r in rows("Selection.csv") if r["known_pocket_status"]=="ready"}
ids=sorted(cases)
seeds=['20261201','20261202','20261203']
assert len(ids)==1396
keys=[(c,s) for c in ids for s in seeds]
store={m:{} for m in range(1,16)}
names=['pool_hit','top1_hit','top1_joint']
for r in rows("MN5.csv"):
    m=int(r["mask"]);k=(r["case"],r["seed"])
    assert k not in store[m] and all(r[t] in ('True','False') for t in names)
    vals=tuple(int(r[t]=='True') for t in names)
    assert vals[0]>=vals[1]>=vals[2]
    store[m][k]=vals+(int(r["poses"]),)
assert all(set(store[m])==set(keys) for m in store)
x={m:np.array([store[m][k] for k in keys],dtype=np.int64) for m in store}
for m in x:
    assert (np.maximum.reduce([x[g][:,0] for g in (1,2,4,8) if m&g])==x[m][:,0]).all()
    assert (sum(x[g][:,3] for g in (1,2,4,8) if m&g)==x[m][:,3]).all()
contrasts=[(6,14),(6,7),(6,15),(7,15),(14,15)]
mats=np.hstack([x[hi][:,:3]-x[lo][:,:3] for lo,hi in contrasts]).reshape(len(ids),3,-1).sum(1)
def intervals(cross):
    rng=np.random.default_rng(20261205)
    factors=['cluster','ligand'] if cross else ['cluster']
    ix=[np.unique([cases[c][f] for c in ids],return_inverse=True)[1] for f in factors]
    it=[]
    for _ in range(100):
        w=np.ones((100,len(ids)),dtype=np.int64)
        for ar in ix:
            size=int(ar.max())+1
            draws=rng.integers(size,size=(100,size))
            wt=np.stack([np.bincount(sample,minlength=size) for sample in draws])
            w*=wt[:,ar]
        it.append((w@mats)*100/(3*w.sum(axis=1,keepdims=True)))
    return np.quantile(np.vstack(it),[.025,.975],axis=0).T
cl=intervals(False);both=intervals(True)
results=[]
for i,(lo,hi) in enumerate(contrasts):
    for j,metric in enumerate(names):
        y=x[hi][:,j];base=x[lo][:,j];diff=y-base
        gain=int((diff>0).sum());loss=int((diff<0).sum())
        rec=dict(base_mask=lo,expanded_mask=hi,endpoint=metric,n=len(y),base=int(base.sum()),expanded=int(y.sum()),gains=gain,losses=loss,net=gain-loss,delta_pp=float(100*diff.mean()),cluster_low=cl[3*i+j,0],cluster_high=cl[3*i+j,1],cross_low=both[3*i+j,0],cross_high=both[3*i+j,1])
        results.append(rec)
        print(lo,hi,metric,rec['base'],rec['expanded'],gain,loss,gain-loss,' '.join(f'{v:.2f}' for v in list(rec.values())[-5:]))
write('KITE-paired.csv',results)
contributions=[]
for m,name in [(8,'KITE3'),(1,'KITE-GA'),(4,'QVina2.1'),(2,'GNINA')]:
    base=x[15-m];full=x[15];only=(full[:,0]>base[:,0])
    gain=full[:,2]>base[:,2];loss=full[:,2]<base[:,2]
    rec=dict(generator=name,poses=int(x[m][:,3].sum()),exclusive=int(only.sum()),exclusive_top=int(full[only,1].sum()),exclusive_joint=int(full[only,2].sum()),gain=int(gain.sum()),loss=int(loss.sum()),rank_miss_gain=int((gain & (base[:,0]>base[:,1])).sum()),pb_miss_gain=int((gain & (base[:,1]>base[:,2])).sum()))
    assert rec['gain']==rec['exclusive_joint']+rec['rank_miss_gain']+rec['pb_miss_gain']
    ref=next(t for t in rows('Table-S7.csv') if t['Added engine']==name)
    assert all(int(ref[k])==rec[f] for k,f in zip(['New pools','Joint gains','No near pose','Lower rank','PB22 failed','Joint losses'],['exclusive','gain','exclusive_joint','rank_miss_gain','pb_miss_gain','loss']))
    contributions.append(rec);print(list(rec.values()))
write('KITE-breakdown.csv',contributions)
unique=(x[6][:,0]==0)&(x[15][:,0]==1)
print('Baseline misses recovered by KITE3 and KITE-GA together',int((unique&(x[1][:,0]>0)&(x[8][:,0]>0)).sum()))
print('Full pose count',int(x[15][:,3].sum()))


# A single partition of the full and baseline outcomes by attempt.
groups=['no_near','lower_rank','pb_fail','joint']
part=[]
for g,label in [(0,'Neither'),(1,'KITE-GA only'),(8,'KITE3 only'),(9,'Both'),(10,'Baseline near')]:
    idx=(x[6][:,0]==1) if g==10 else ((x[6][:,0]==0)&(x[8][:,0]==bool(g&8))&(x[1][:,0]==bool(g&1)))
    counts=np.bincount(x[15][idx,:3].sum(1),minlength=4)
    part.append(dict(source=label,n=int(idx.sum()),**dict(zip(groups,counts))))
assert sum(q['n'] for q in part)==4188
write('KITE-pool-origin.csv',part)
tab=np.zeros((4,4),dtype=int)
np.add.at(tab,(x[6][:,:3].sum(1),x[15][:,:3].sum(1)),1)
assert tab.sum()==4188 and tab[:,3].sum()==2580 and tab[3].sum()==2480
assert tab[0,1:].sum()==272 and tab[0,3]==71
write('KITE-outcomes.csv',[dict(baseline=label,**dict(zip(groups,line)),total=int(line.sum())) for label,line in zip(groups,tab)])
print(tab)
