"""Post hoc contrasts for early-group exclusions and retained candidate budgets."""
from check import *
import statistics
D={r['pdb_id']:r for r in read('Selection') if r['known_pocket_status']=='ready'}
old={r['case'] for r in read('Fixed') if r['dev']=='1'}
E={c for c,r in D.items() if c not in old and r['kite_mode_dev300']=='0'}
assert len(E)==927
S={c for c,r in D.items() if r['g2_stereo_difference']=='1'}
assert len(S)==241
caps=list(read('caps'))
per=collections.defaultdict(lambda:np.zeros(4,dtype=int))
for r in mn:
 c,s=idx(r);z=mask[c,s];u=z['status']=='pose' and float(z['original_A'])<=2
 per[c]+=np.array([int(u)-int(r['top1_hit']=='True'),int(u and z['original_PB']=='True')-int(r['top1_joint']=='True'),int(r['pool_hit']=='True')-int(r['top1_hit']=='True'),int(r['top1_hit']=='False')])
def weights(cases):
 labels=[[D[c][k] for c in cases] for k in ('cluster','ligand')]
 ix=[np.unique(g,return_inverse=True)[1] for g in labels]
 rng=np.random.default_rng(20261205)
 for _ in range(100):
    W=np.ones((100,len(cases)))
    for arr in ix:
        m=1+max(arr)
        W*=np.stack([np.bincount(q,minlength=m) for q in rng.integers(m,size=(100,m))])[:,arr]
    yield W
def compare(group,subset,writer):
 cases=sorted(subset)
 mat=np.stack([per[c] for c in cases])
 labels=['Top1 gain pp','Joint gain pp','Rank miss share pct']
 den=['attempts','attempts','misses']
 def stat(z):
    return np.stack([z[:,i]/(z[:,4] if i<2 else z[:,i+1])*100 for i in [0,1,2]+list(range(5,z.shape[1],2))],axis=1)
 mat=np.c_[mat,np.full(len(cases),3)]
 if group in ('All','Neither'):
    for k in ([1,3,5,9] if group=='All' else [9]):
        y=collections.defaultdict(lambda:np.zeros(2))
        for q in caps:
            if int(q['cap'])==k:y[q['case']]+=[int(q['pool'])-int(q['top']),1-int(q['top'])]
        mat=np.c_[mat,np.stack([y[c] for c in cases])]
        labels.append(f'Rank miss share at cap {k} pct')
 obs=stat(mat.sum(0,keepdims=True))[0]
 draws=np.vstack([stat(W@mat) for W in weights(cases)])
 assert np.isfinite(draws).all()
 for name,v,l,h in zip(labels,obs,*np.percentile(draws,[2.5,97.5],axis=0)):
    row=[group,len(cases),len({D[c]['cluster'] for c in cases}),len({D[c]['ligand'] for c in cases}),name,v,l,h]
    writer.writerow(row);print(*row)
with (d/'crossed.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow('subset cases clusters codes estimand value low high'.split())
 for name,g in [('All',set(D)),('Neither',E),('Unflagged',set(D)-S),('Flagged',S)]:compare(name,g,w)
R=list(read('pilot-ranking'));assert len(R)==802
for k in sorted(set(r['source'].split('#')[0] for r in R)):
 ds=[abs(float(r['old_score'])-float(r['new_score'])) for r in R if r['source'].split('#')[0]==k]
 print(k,len(ds),sum(v>0 for v in ds),statistics.median(ds),max(ds))

cap9={idx(r):int(r['top']) for r in caps if r['cap']=='9'}
eqpool={idx(r) for r in read('rank_comparison') if r['same_pool']=='1'}
gain={idx(r) for r in read('Masked') if r['status']=='pose' and float(r['original_A'])<=2<float(r['masked_A'])}
loss={idx(r) for r in read('Masked') if r['status']=='pose' and float(r['masked_A'])<=2<float(r['original_A'])}
print('mask change',len(gain),len(loss),len(gain-eqpool),collections.Counter(r['pool_hit'] for r in mn if idx(r) in gain))
print('cap9',collections.Counter((cap9[idx(r)],r['top1_hit']) for r in mn))
