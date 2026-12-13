"""Run with Python 3.11+ and NumPy. All paths are relative to this script."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,json,statistics
import numpy as np
here=Path(__file__).resolve().parent
def load(filename):
 with (here/filename).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
cpu=defaultdict(dict)
for r in load('CPU.csv'):
 assert r['arm'] not in cpu[r['id']]
 cpu[r['id']][r['arm']]=r
assert len(cpu)==1396 and all(set(r)=={'apex','gnina'} for r in cpu.values())
def paired(subset):
 data=defaultdict(lambda:np.zeros(2,dtype=int))
 A=G=0
 for x in subset:
  a,g=cpu[x]['apex'],cpu[x]['gnina']
  assert a['cluster']==g['cluster']
  i,j=int(a['top1_pb22']),int(g['top1_pb22'])
  A+=i;G+=j;data[a['cluster']]+=[1,i-j]
 m=np.array([data[k] for k in sorted(data)])
 rng=np.random.default_rng(20261205);d=[]
 for i in range(100):
  v=m[rng.integers(len(m),size=(100,len(m)))].sum(axis=1)
  d.extend(100*v[:,1]/v[:,0])
 return dict(n=len(subset),clusters=len(m),Apex=A,GNINA=G,delta_pp=100*(A-G)/len(subset),ci95_pp=np.quantile(d,[.025,.975]).tolist())
res={'all':paired(cpu),'both_completed':paired([x for x in cpu if all(t['status']=='ok' for t in cpu[x].values())])}
assert [res['all'][k] for k in ['clusters','Apex','GNINA']]==[923,863,809]
assert [res['both_completed'][k] for k in ['n','Apex','GNINA']]==[1339,831,809]
assert np.allclose(np.round(res['all']['ci95_pp'],1),[1.6,6.2])
runs=load('MN5.csv')
assert len(runs)==len({(x['case'],x['seed'],x['mask']) for x in runs})==62820
cases={r['case'] for r in runs}
assert cases=={k.upper() for k in cpu}
timed=cases-{r['case'] for r in runs if r['timing_protocol']!='original-up-to-five-per-H100'}
assert len(timed)==1244
groups=defaultdict(list);seq=defaultdict(list)
for r in runs:
 groups[r['engines'],r['seed']].append(r)
 if r['mask']=='15':seq[r['case']].append(tuple(int(r[k]=='True') for k in ('pool_hit','top1_hit','top1_joint')))
assert len(groups)==45 and all(len(v)==1396 for v in groups.values())
assert len(seq)==1396 and all(len(v)==3 for v in seq.values())
A=np.array(list(seq.values()))
assert (np.diff(A,axis=2)<=0).all()
pool,first,joint=A.sum(axis=(0,1)).tolist()
res['outcomes']=[4188-pool,pool-first,first-joint,joint]
assert res['outcomes']==[454,1030,124,2580]
res['pct_rank_loss_among_top1_failures']=100*(pool-first)/(4188-first)
s=A.sum(axis=1); res['near_all']=int(sum(s[:,0]==3));res['never_top1_despite_near_all']=int(sum((s[:,0]==3)&(s[:,1]==0)))
assert [res['near_all'],res['never_top1_despite_near_all']]==[1184,192]
res['per_setting']={}
for (name,seed),v in sorted(groups.items()):
 values=[100*statistics.mean(x[k]=='True' for x in v) for k in ('pool_hit','top1_hit','top1_joint')]
 values+=[statistics.mean(float(x['top1_rmsd_A']) for x in v if x['top1_rmsd_A']),statistics.mean(float(x['wall_s']) for x in v if x['case'] in timed)]
 res['per_setting'].setdefault(name,[]).append(values)
for name,arr in res['per_setting'].items():
 x=np.array(arr);res['per_setting'][name]=dict(mean=x.mean(axis=0).tolist(),sd=x.std(axis=0,ddof=1).tolist())
if (here/'Table-2.csv').exists():
 table=load('Table-2.csv')
 for r in table:
  key=next(iter(r.values())).lower().replace(' + ','+').replace('qvina2.1','qvina2').replace('kite-ga','kite_ga')
  x=res['per_setting'][key]
  for i,item in enumerate(list(r.values())[1:]):
   n=3 if i==3 else 2
   assert item==f"{x['mean'][i]:.{n}f} ± {x['sd'][i]:.{n}f}",(key,i,item,x)
print(json.dumps(res,indent=2))

