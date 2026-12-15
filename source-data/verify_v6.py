import csv
from pathlib import Path
q=Path(__file__).resolve().parent
import sys,io,zipfile,math,os,itertools
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np

def source(n):
 with (q/(n+'.csv')).open(encoding='utf-8-sig') as h:yield from csv.DictReader(h)
def save(n,rows):
 gold=list(source(n[:-4]))
 assert len(rows)==len(gold),n
 for row,ref in zip(rows,gold):
  assert set(row)==set(ref)
  for k,v in row.items():
   if str(v)==ref[k]:continue
   assert abs(float(v)-float(ref[k]))<1e-9,(n,k,v,ref[k])
 print('PASS',n,len(rows))
def index(rows):
 out={}
 for r in rows:
  k=r['case'],int(r['seed'])
  assert k not in out
  out[k]=r
 return out
def flag(s):
 assert s in ('1','True','0','False')
 return int(s in ('1','True'))
def hit(r):
 if not r:return 0
 assert math.isfinite(float(r)) and float(r)>=0
 return int(float(r)<=2)
D={r['pdb_id']:r for r in source('Selection') if r['known_pocket_status']=='ready'}
cases=sorted(D)
seeds=[20261201,20261202,20261203]
A=index(r for r in source('MN5') if r['mask']=='15')
P=index(source('Masked'))
assert set(A)==set(P)==set(itertools.product(D,seeds)) and len(A)==4188
pilot_stats=False
gn=index(source('GNINA-ALL-4188'))
assert set(gn)==(set(itertools.product(D,[20261201])) if pilot_stats else set(A))
rows=[]
for k in sorted(A):
 c,s=k; a=A[k];u=P[k];v=gn.get(k)
 assert (u['status']=='pose')==bool(u['original_A'])
 ah=hit(a['top1_rmsd_A']);uh=hit(u['original_A'])
 assert flag(a['top1_hit'])==ah and bool(u['original_PB'])==bool(uh)
 aj=ah and flag(a['top1_pb22']);uj=uh and flag(u['original_PB'])
 assert aj==flag(a['top1_joint'])
 r=dict(case=c,seed=s,cluster=D[c]['cluster'],ligand=D[c]['ligand'],apexplus_A=u['original_A'],apexplus_Top1=uh,apexplus_Joint=uj,apexplus_status=u['status'],apex_A=a['top1_rmsd_A'],apex_Top1=ah,apex_Joint=aj)
 if v:
  vh=hit(v['top1_A']);vj=vh and flag(v['pb22'])
  assert (vh,vj)==(flag(v['near_top1']),flag(v['top1_pb22']))
  r.update(gnina_A=v['top1_A'],gnina_Top1=vh,gnina_Joint=vj,gnina_status=v['status'],gnina_archive_sha256=v['archive_sha256'])
 rows.append(r)
assert [sum(x[f'{label}_{m}'] for x in rows) for label in ['apexplus','apex'] for m in ['Top1','Joint']]==[2835,2718,2704,2580]
assert sum(x['apexplus_status']!='pose' for x in rows)==95
assert [sum(r['gnina_'+m] for r in rows if r['seed']==20261201) for m in ['Top1','Joint']]==[876,844]
label={'apexplus':'Apex+','apex':'Apex','gnina':'GNINA 32/132'}
def interval(mat,keys,cases=cases):
 rng=np.random.default_rng(20261205);xs=[]
 blocks=[np.unique([D[c][key] for c in cases],return_inverse=True)[1].reshape(-1) for key in keys]
 assert len(set(blocks[0]))==(923 if len(cases)==1396 else 675)
 if len(keys)==2:assert len(set(blocks[1]))==(937 if len(cases)==1396 else 639)
 for _ in range(100):
  W=np.ones((100,len(cases)))
  for arr in blocks:
   m=1+max(arr)
   W*=np.stack([np.bincount(draw,minlength=m) for draw in rng.integers(m,size=(100,m))])[:,arr]
  v=W@mat
  xs.append(100*v[:,::2]/v[:,1::2])
 return np.percentile(np.vstack(xs),[2.5,97.5],axis=0).T
stats=[];mats=[]
for left,right in [('apexplus','gnina'),('apex','gnina'),('apexplus','apex')]:
 for metric in ('Top1','Joint'):
  for seed in seeds+['pooled']:
   if pilot_stats and right=='gnina' and seed!=seeds[0]:continue
   sub=[x for x in rows if seed=='pooled' or x['seed']==seed]
   a=np.array([x[left+'_'+metric] for x in sub]);b1=np.array([x[right+'_'+metric] for x in sub])
   both=int(sum(a*b1));neither=int(sum((1-a)*(1-b1)))
   gain=int(sum(a>b1));loss=int(sum(a<b1));n=len(sub);net=gain-loss
   assert gain+loss+both+neither==n
   stats.append(dict(contrast=label[left]+' vs '+label[right],metric=metric,seed=seed,n=n,left=int(a.sum()),right=int(b1.sum()),both=both,neither=neither,left_only=gain,right_only=loss,net=net,delta_pp=100*net/n))
   mats.extend([(a-b1).reshape(1396,-1).sum(1),np.full(1396,n//1396)])
ci=[];mat=np.stack(mats,axis=1)
for name,keys in [('receptor',['cluster']),('crossed',['cluster','ligand'])]:
 for r,(lo,hi) in zip(stats,interval(mat,keys)):
  r[name+'_low_pp']=lo;r[name+'_high_pp']=hi
  ci.append(dict(contrast=r['contrast'],metric=r['metric'],seed=r['seed'],n=r['n'],design=name,receptor_clusters=923,ligand_codes=937,replicates=10000,rng=20261205,estimate_pp=r['delta_pp'],lower_pp=lo,upper_pp=hi))
checks=[]
for t in source('Matched-effects'):
 if t['contrast'] not in {s['contrast'] for s in stats}:continue
 s=next(s for s in stats if s['contrast']==t['contrast'] and s['metric']==t['metric'] and s['n']==int(t['attempts']) and (s['seed']=='pooled' or s['seed']==20261201))
 assert [int(t[k]) for k in ('left','right','gains','losses')]==[s[k] for k in ('left','right','left_only','right_only')]
 assert np.allclose([s['receptor_low_pp'],s['receptor_high_pp']],[float(t[k]) for k in ('low_pp','high_pp')],rtol=0,atol=1e-10)
 checks.append(s)
assert len(checks)==12
gold=list(source('crossed'))
for s,t in zip(checks[:2],gold[:2]):
 assert s['contrast']=='Apex+ vs Apex' and s['seed']=='pooled'
 assert np.allclose([s['crossed_low_pp'],s['crossed_high_pp']],[float(t[k]) for k in ('low','high')],rtol=0,atol=1e-10)
print('Reproduced 12 receptor contrasts and 2 prior crossed contrasts.')
dev={r['case'] for r in source('Fixed') if r['dev']=='1'}
neither=[c for c in cases if c not in dev and D[c]['kite_mode_dev300']=='0']
assert len(neither)==927
ix=[i for i,x in enumerate(stats) if x['seed']=='pooled']
submat=mat[[cases.index(c) for c in neither],:][:,[j for i in ix for j in (2*i,2*i+1)]]
sens=[]
for name,keys in [('receptor',['cluster']),('crossed',['cluster','ligand'])]:
 for i,(lo,hi) in enumerate(interval(submat,keys,neither)):
  s=stats[ix[i]]
  a,n=submat[:,i*2:i*2+2].sum(axis=0)
  if name=='crossed' and s['contrast']=='Apex+ vs Apex':
   v=next(v for v in gold if v['subset']=='Neither' and v['estimand']==s['metric']+' gain pp')
   assert np.allclose([lo,hi],[float(v[k]) for k in ('low','high')],atol=1e-10,rtol=0)
  sens.append(dict(contrast=s['contrast'],metric=s['metric'],design=name,complexes=927,receptor_clusters=675,ligand_codes=639,n=n,net=a,delta_pp=100*a/n,lower_pp=lo,upper_pp=hi))
if not pilot_stats:save('EARLY-GROUPS-EXCLUDED.csv',sens)
if pilot_stats:save('BOOTSTRAP-VALIDATION.csv',checks)
else:
 save('THREE-METHODS-PAIRED-4188.csv',rows);save('PAIRED-COMPARISON.csv',stats);save('BOOTSTRAP-CI.csv',ci)

for r in source('THREE-METHODS-SUMMARY'):
 key=next(k for k,v in label.items() if v==r['method'])
 group=[x for x in rows if r['seed']=='pooled' or str(x['seed'])==r['seed']]
 assert len(group)==int(r['n'])
 for m in ['Top1','Joint']:
  y=sum(x[key+'_'+m] for x in group)
  assert y==int(r[m.lower()]) and abs(100*y/len(group)-float(r[m.lower()+'_pct']))<1e-9
 vals=[float(x[key+'_A']) for x in group if x[key+'_A']!='']
 assert abs(np.median(vals)-float(r['median_A']))<1e-9 and len(group)-len(vals)==int(r['no_pose_or_unmapped'])
assert sum(int(x['pose_count']) for x in gn.values())==508391
assert sum(hit(x['pool_min_A']) for x in gn.values())==3718
assert np.allclose(np.percentile([float(x['docking_s']) for x in gn.values()],[50,90]),[37.2,138.8],atol=.05)
for arm,ref in [('apex',[1249,911,863,0]),('gnina',[1195,838,809,57])]:
 c=[r for r in source('CPU') if r['arm']==arm]
 assert len(c)==len(set(r['id'] for r in c))==1396 and max(float(r['capped_s']) for r in c)<=240
 assert [sum(int(r[m]) for r in c) for m in ('pool','top1','top1_pb22')]+[sum(r['status']=='deadline' for r in c)]==ref
print('PASS: Table S16, GNINA pool and timing, separate 240-second CPU experiment.')

# Check both bands of the graphical summary against the counts for paired trials.
for band in source('TOC-BANDS'):
 m=band['metric']
 ref=next(x for x in stats if x['contrast']=='Apex+ vs GNINA 32/132' and x['seed']=='pooled' and x['metric']==m)
 assert [int(band[k]) for k in ('n','both','apexplus_only','gnina_only','neither')]==[ref[k] for k in ('n','both','left_only','right_only','neither')]
assert list(source('TOC-V6-MN5'))==[x for x in source('THREE-METHODS-SUMMARY') if x['seed']=='pooled']
assert list(source('Table-S16-by-seed'))==list(source('THREE-METHODS-SUMMARY'))
assert list(source('Table-S16-paired'))==[x for x in source('PAIRED-COMPARISON') if x['seed']=='pooled']
print('PASS: graphical summary and both Table S16 data files.')
