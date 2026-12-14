from check import *
codes={r['pdb_id']:r['ligand'] for r in read('Selection') if r['known_pocket_status']=='ready'}
tors={r['case']:int(r['torsdof']) for r in read('TOC-torsions')}
cl={k:i for i,k in enumerate(sorted(set(sel.values())))}
li={k:i for i,k in enumerate(sorted(set(codes.values())))}
cases=sorted(sel)
ci,lii=np.array([(cl[sel[c]],li[codes[c]]) for c in cases]).T
A=collections.defaultdict(lambda:np.zeros(6))
fail=collections.Counter()
for r in mn:
 c,s=idx(r);q=mask[c,s];ret=q['status']=='pose'
 if not ret:fail[(q['status'],codes[c])]+=1
 h=ret and float(q['original_A'])<=2
 delta=int(h)-int(r['top1_hit']=='True')
 j=int(h and q['original_PB']=='True')-int(r['top1_joint']=='True')
 big=tors[c]>=20
 A[c]+=[1,delta,j,big,delta*big,j*big]
with (d/'failures.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['status','pdb_ligand_code','count'])
 for (k,c),n in fail.most_common():w.writerow([k,c,n])
raw=np.stack([A[c] for c in cases])
def score(z):
 n,t,j,m,u,v=z.T
 return 100*np.stack([t/n,j/n,u/m,v/m,u/m-(t-u)/(n-m),v/m-(j-v)/(n-m)]).T
def samples(mode):
 rng=np.random.default_rng(20261205)
 for _ in range(100):
    w=np.ones((100,len(cases)))
    for k,index in [('receptor',ci),('ligand',lii)]:
        if mode!=k and mode!='both':continue
        size=int(index.max())+1
        picks=rng.integers(size,size=(100,size))
        w*=np.stack([np.bincount(x,minlength=size) for x in picks])[:,index]
    yield score(w@raw)
with (d/'sensitivity.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['bootstrap','estimand','pp','lo','hi'])
 for mode in ['receptor','ligand','both']:
    ds=np.vstack(list(samples(mode)))
    assert np.isfinite(ds).all()
    for name,v,lo,hi in zip(['top','joint','20+top','20+joint','interaction_top','interaction_joint'],score(raw.sum(0)),*np.percentile(ds,[2.5,97.5],axis=0)):
        w.writerow([mode,name,v,lo,hi]);print(mode,name,*[round(z,3) for z in (v,lo,hi)])
q=list(csv.DictReader((a/'pilot-ranking.csv').open()))
print('ranking',len(q),sum(t['xyz_identical']=='True' for t in q),sum(float(t['new_score'])!=float(t['old_score']) for t in q))

