"""Recompute the post hoc checks using only the extracted numerical release."""
import csv, collections, statistics, numpy as np
from pathlib import Path
p=Path(__file__).resolve().parent
def read(f):return list(csv.DictReader((p/(f+'.csv')).open(encoding='utf-8-sig')))
def key(r):return r['case'],r['seed']
A={key(r):r for r in read('MN5') if r['mask']=='15'}
assert len(A)==4188
for cap in [1,3,5,9]:
 r=[x for x in read('caps') if int(x['cap'])==cap]
 assert len(r)==len(A) and set(map(key,r))==set(A)
 n,h,t=[sum(int(x[k]) for x in r) for k in ('n','pool','top')]
 print('S9a',cap,n,h,t,h-t,4188-h)
for limit in [1,1.5,2,2.5,3]:
 u,v=[sum(float(r[k])<=limit for r in A.values()) for k in ('best_mapped_rmsd_A','top1_rmsd_A')]
 print('S9b',limit,u,v,u-v,4188-u,round((u-v)/(4188-u),2))
x=read('rank_comparison')
print('S11a',len(x),[sum(int(r[k]) for r in x) for k in ['n_standard','n_masked','same_xyz','unequal_score','same_pool']],sum(r['same_pool']=='1' and r['same_top']=='0' for r in x),statistics.median(float(r['max_abs_delta']) for r in x))
B=read('Blind-checks')
for meth,seed in sorted(set((r['method'],r['seed']) for r in B)):
 r=[q for q in B if (q['method'],q['seed'])==(meth,seed)]
 cols=list(r[0])[4:];assert len(cols)==22
 print('S11b',meth,seed,len(r),sum(int(q['joint']) for q in r),sum(all(q[c]=='True' for c in cols if c!='minimum_distance_to_protein') for q in r))
cpu=[r for r in read('CPU') if r['arm']=='apex']
assert len(cpu)==1396
for r in cpu:
 z=A[r['id'].upper(),'20261201']
 assert (z['top1_hit']=='True')==(r['top1']=='1') and (z['top1_joint']=='True')==(r['top1']==r['top1_pb22']=='1')
runs=read('original-failures')
assert len(runs)==95
print('S12 archive',collections.Counter(x['status'] for x in runs))
F=read('features')
assert len(F)==54 and all(r['query']==r['crystal']==r['conformer']==r['feature'] for r in F)
O=read('orient')
assert len(O)==324 and all((float(x['phi'])>0)!=(x['positive']=='1') if x['symbol']=='S' else (float(x['phi'])>0)==(x['positive']=='1') for x in O)
print('S12 signed restraints',collections.Counter((r['symbol'],r['conflict']) for r in O))
R=read('sam-candidates')
assert len(R)==len(set((r['arm'],*key(r),r['sample']) for r in R))==1800
def det(r,t):return np.linalg.det([[float(r[t+str(i)+j]) for j in 'xyz'] for i in [1,2,3]])
for r in R:
 if r['SAM']=='1':
    v=det(r,'q');u=det(r,'g')
    assert np.allclose([v,u],list(map(float,[r['input_det'],r['pose_det']])),atol=1e-5)
    assert (v*u<0)==(r['input_CIP']!=r['pose_CIP'])==(r['arm'] in ('sam','rtx'))
for k in ['sam','ctrl','rtx']:
 for g in ['1','0']:
    x=[r for r in R if r['arm']==k and r['SAM']==g]
    print('S12',k,g,len(set(key(r) for r in x if r['reason']=='ok')),len(x),collections.Counter(r['reason'] for r in x))
def controls(k):return {(key(r),r['sample']):r['block_sha256'] for r in R if r['arm']==k and r['SAM']=='0'}
assert len(controls('sam'))==60 and controls('sam')==controls('ctrl')
P=read('pilot-ranking')
assert len(P)==802 and all(r['xyz_identical']=='True' for r in P)
print('pilot changed scores',sum(float(r['new_score'])!=float(r['old_score']) for r in P))
print('pilot changed Top1',[(r['case'],r['seed'],r['old_A'],r['new_A']) for r in read('pilot-paired') if r['scope']=='Primary' and r['method']=='Apex+' and r['hit_change']=='True'])

