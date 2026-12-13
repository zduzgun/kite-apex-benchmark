"""Run from the extracted Source Data folder with Python 3.11+ and NumPy."""
import csv,collections,statistics as st,numpy as np
from pathlib import Path
F=Path(__file__).resolve().parent
def load(name):
 p=F/(name+'.csv')
 if not p.exists():p=F.parent/'tables'/p.name
 with p.open(encoding='utf-8-sig') as fp:return list(csv.DictReader(fp))
def emit(name,L):
 with (F/(name+'.csv')).open('w',newline='',encoding='utf8') as fp:
  w=csv.DictWriter(fp,L[0].keys());w.writeheader();w.writerows(L)
def flag(x):return int(x=='True')
R=load('MN5')
M={(r['case'],r['seed'],int(r['mask'])):r for r in R}
K=sorted((c,s) for c,s,j in M if j==15);assert len(M)==62820 and len(K)==4188
S={r['pdb_id']:r for r in load('Selection') if r['known_pocket_status']=='ready'}
T={x['case']:int(x['torsdof']) for x in load('TOC-torsions')}
H={x['case']:x for x in load('Fixed')}
old={c for c in S if H[c]['dev']=='1'};dev={c for c in S if S[c]['kite_mode_dev300']=='1'}
print('overlap',len(dev),len(old),len(old&dev))
t=set(S)-{x['case'] for x in R if x['timing_protocol']!='original-up-to-five-per-H100'}
assert len(t)==1244
F4=np.array([[[flag(M[c,s,j][v]) for v in ['pool_hit','top1_hit','top1_joint']] for j in range(1,16)] for c,s in K])
n=F4[:,-1,:].reshape(-1,3,3).sum(axis=1)
emit('Repeat',[dict(pool=i,first_or_joint=j,Top1=int(sum((n[:,0]==i)&(n[:,1]==j))),joint=int(sum((n[:,0]==i)&(n[:,2]==j)))) for i in range(4) for j in range(4)])
print('repeat',[(n[n[:,0]==3,j]==0).sum().item() for j in (1,2)])
B=[8,4,2,1];Q=[];U=[];L=[]
for j in range(1,16):
 A=F4[:,j-1,:];bits=[k for k in B if k&j]
 union=F4[:,np.array(bits)-1,0].max(axis=1)
 U.append(dict(mask=j,name=M[*K[0],j]['engines'],union_mismatch=int(sum(union!=A[:,0])),poses=sum(int(M[c,s,j]['poses']) for c,s in K),mapped=sum(int(M[c,s,j]['mapped']) for c,s in K),pose_count_mismatch=sum(int(M[c,s,j]['poses'])!=sum(int(M[c,s,k]['poses']) for k in bits) for c,s in K)))
 for k in B:
  if j&k:continue
  Z=F4[:,j+k-1,:];g=Z>A;l=Z<A
  Q.append(dict(base=j,added=k,pool_gain=g[:,0].sum(),pool_loss=l[:,0].sum(),first_gain=g[:,1].sum(),first_loss=l[:,1].sum(),joint_gain=g[:,2].sum(),joint_loss=l[:,2].sum(),previously_no_near=sum(g[:,2]&(A[:,0]==0)),previously_misranked=sum(g[:,2]&(A[:,0]==1)&(A[:,1]==0)),previously_failed_PB=sum(g[:,2]&(A[:,1]==1))))
  if j+k==15:print(list(Q[-1].values()))
emit('Transitions',Q);emit('Pool-check',U)
print('union',sum(x['union_mismatch'] for x in U),sum(x['pose_count_mismatch'] for x in U),collections.Counter(F4[:,np.array(B)-1,0].sum(axis=1).tolist()))
for j in [13,15]:
 a=[M[c,s,j] for c,s in K if c in t];print('timed',j,sum(flag(x['top1_joint']) for x in a),sum(flag(x['top1_hit']) for x in a),st.mean(float(x['wall_s']) for x in a))
cpu=load('CPU');D={(x['id'],x['arm']):float(x['capped_s']) for x in cpu}
print('ratio capped,completed',*[st.median(D[c,'gnina']/D[c,'apex'] for c,j in D if j=='gnina' and D[c,j]<=h) for h in [240,239.9999]])
P=load('Blind-checks');diag=[]
for m in ['Apex','DiffDock-L']:
 for s in ('20261202','20261203'):
  q=[x for x in P if x['seed']==s and x['method']==m];bad=[x for x in q if x['joint']=='0']
  assert all(x['joint']==str(int(all(v=='True' for v in list(x.values())[4:]))) for x in q)
  z=collections.Counter('|'.join(k for k in list(x)[4:] if x[k]!='True') for x in bad)
  print(m,s,len(q),len(q)-len(bad),sum(x['minimum_distance_to_protein']=='False' for x in bad),z['minimum_distance_to_protein'],sum(n for k,n in z.items() if '|' in k))
  diag.extend(dict(method=m,seed=s,failed_checks=k,n=v) for k,v in z.items())
emit('Check-patterns',diag)
G=load('Gains20');print('trace',sum(int(x['apex_n']) for x in G),sum(x['identical_order']=='True' for x in G),*[st.median(float(x[k]) for x in G) for k in ['apex_margin','plus_margin','max_matched_score_difference']])
if not (F/'Masked.csv').exists() and not (F.parent/'tables/Masked.csv').exists():quit()
P={(r['case'],r['seed']):r for r in load('Masked')};assert sorted(P)==K
def outcomes(x,a):
 near=int(bool(x[a+'_A']) and float(x[a+'_A'])<=2)
 if near:assert x[a+'_PB'] in ['True','False']
 return [near,near*flag(x[a+'_PB'])]
def run(which,c,s):
 x=P[c,s]
 if which=='A':return [flag(M[c,s,15][k]) for k in ['top1_hit','top1_joint']]
 if which in ['four','five']:return [int(H[c][which]),int(H[c][which+'_pb'])]
 return outcomes(x,which)
ids=sorted(S);groups=sorted(set(x['cluster'] for x in S.values()));assert len(groups)==923
sets={'all':set(S),'without213':set(S)-old,'without300':set(S)-dev,'neither':set(S)-old-dev,'flex':{c for c in S if T[c]>=20},'other':{c for c in S if T[c]<20}}
for v in sorted(set(r['stratum'] for r in S.values())):sets[v]={c for c in S if S[c]['stratum']==v}
C=[];data=[]
def calc(name,X,Y,subset,keys=K):
 pairs=[(c,s) for c,s in keys if c in subset]
 a,b=[np.array([run(k,c,s) for c,s in pairs]) for k in (X,Y)]
 arr=np.zeros((923,3));idx={k:j for j,k in enumerate(groups)}
 for (c,s),v in zip(pairs,a-b):arr[idx[S[c]['cluster']]]+=[*v,1]
 data.append(arr)
 for j in [0,1]:
  C.append(dict(contrast=name,endpoint=['Top1','Joint'][j],n=len(pairs),left=a[:,j].sum(),right=b[:,j].sum(),gain=sum(a[:,j]>b[:,j]),loss=sum(a[:,j]<b[:,j]),delta_pp=100*(a-b)[:,j].mean()))
for name,cs in sets.items():calc(name,'original','A',cs)
ok=[k for k in K if P[k]['status']=='pose']
assert len(ok)==4093
for name,X,Y in [('plus-mask','original','masked'),('mask-A','masked','A'),('plus-A','original','A')]:
 calc(name+' observed',X,Y,S,ok)
 calc(name+' planned',X,Y,S)
calc('fixed remaining','five','four',sets['without213'],K[::3])
V=np.stack(data,axis=1)
V=np.concatenate([V,V[:,[0]]/V[:,[0],2:]],axis=1)
rng=np.random.default_rng(20261205);draw=[]
for _ in range(100):
 sums=V[rng.integers(923,size=(100,923))].sum(axis=1)
 draw.append(100*sums[:,:,:2]/sums[:,:,2:])
draw=np.concatenate(draw)
for j,r in enumerate(C):
 r['lo'],r['hi']=np.quantile(draw[:,j//2,j%2],[.025,.975])
 print(r['contrast'],r['endpoint'],r['n'],r['left'],r['right'],r['gain'],r['loss'],*[round(r[k],2) for k in ('delta_pp','lo','hi')])
emit('Effects',C)
z={}
for label,x,y in [('equal',V[:,-1,:2].mean(axis=0)*100,draw[:,-1]),('interaction',np.array([C[8+i]['delta_pp']-C[10+i]['delta_pp'] for i in [0,1]]),draw[:,4]-draw[:,5])]:
 z[label]=[x.tolist(),np.quantile(y,[.025,.975],axis=0).tolist()]
 print(label,x,np.quantile(y,[.025,.975],axis=0))
print('K2',sum(x['engine']=='kite2' for x in P.values()),'ties',sum(int(x['tied'] or 0) for x in P.values()))

import json
(F/'boot.json').write_text(json.dumps(z),encoding='utf8')
