import csv,json,pathlib,collections,hashlib,numpy as np
d=pathlib.Path(__file__).resolve().parent
a=d
def read(f):
 with (a/(f+'.csv')).open(encoding='utf-8-sig') as s:
    yield from csv.DictReader(s)
def idx(r):return (r['case'],r['seed'])
sel={r['pdb_id']:r['cluster'] for r in read('Selection') if r['known_pocket_status']=='ready'}
mask={idx(r):r for r in read('Masked')}
mn=[r for r in read('MN5') if r['mask']=='15']
assert len(sel)==1396 and len(mask)==len(mn)==len(set(map(idx,mn)))==4188
assert set(idx(r) for r in mn)==set(mask)
res=collections.defaultdict(lambda:np.zeros(10,dtype=np.int64))
per=collections.defaultdict(lambda:np.zeros(10,dtype=np.int64))
for r in mn:
 t=r['top1_hit']=='True';p=r['pool_hit']=='True';j=r['top1_joint']=='True'
 assert not (t and not p)
 q=mask[idx(r)]
 returned=q['status']=='pose'
 u=returned and float(q['original_A'])<=2
 v=u and q['original_PB']=='True'
 z=[1,p and not t,not p,t,j,u,v,not returned,not returned and t,not returned and j]
 res[sel[r['case']]]+=z;per[r['seed']]+=z
rr=np.array([res[k] for k in sorted(res)])
assert len(rr)==923,len(rr)
def stats(x):
 n,r,s,t,j,u,v,miss,mt,mj=x.T
 return np.array([100*r/(r+s),r/s,100*(u-t)/n,100*(v-j)/n,100*(u-t+mt)/(n-miss),100*(v-j+mj)/(n-miss)]).T
rng=np.random.default_rng(20261214)
rows=np.concatenate([stats(rr[rng.integers(0,len(rr),(100,len(rr)))].sum(1)) for _ in range(200)])
stat={k:dict(estimate=z,ci95=[lo,hi]) for k,z,lo,hi in zip(['rank_pct_misses','rank_search_ratio','top_delta_pp','joint_delta_pp','top_returned_pp','joint_returned_pp'],stats(rr.sum(0)),*np.percentile(rows,[2.5,97.5],axis=0))}
report=dict(seed=20261214,draws=20000,clusters=len(rr),columns='n rank_miss sample_miss top joint plus_top plus_joint absent apex_top_if_absent apex_joint_if_absent',counts=rr.sum(0).tolist(),per_seed={k:v.tolist() for k,v in per.items()},stats=stat)
(d/'independent.json').write_text(json.dumps(report,indent=2))
print(report)
