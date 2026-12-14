from check import *
sel={r['pdb_id']:r['ligand'] for r in read('Selection') if r['known_pocket_status']=='ready'}
tors={r['case']:int(r['torsdof']) for r in read('TOC-torsions')}
X=[]
for r in mn:
 c,s=idx(r);q=mask[c,s];ret=q['status']=='pose'
 h=ret and float(q['original_A'])<=2
 X.append((c,s,sel[c],tors[c],r['top1_hit']=='True',h,r['top1_joint']=='True',h and q['original_PB']=='True',q['status']))
codes=collections.Counter(x[2] for x in X if x[3]>=20 and x[1]=='20261201')
print(codes)
rep={k for k,v in codes.items() if v>1}
print(collections.Counter(x[8] for x in X),collections.Counter(x[8] for x in X if x[2]=='SAM'))
with (d/'ligand.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['group','cases','ligand_codes','attempts','apex_top','plus_top','apex_joint','plus_joint','no_rank','top_delta_pp','joint_delta_pp'])
 for k,b in [('all',X),('20+', [x for x in X if x[3]>=20]),('repeated20',[x for x in X if x[3]>=20 and x[2] in rep]),('single20',[x for x in X if x[3]>=20 and x[2] not in rep]),('excluding6',[x for x in X if x[2] not in rep])]+[(k,[x for x in X if x[2]==k]) for k in sorted(rep|{'SAM'})]:
    t,u,j,v=[sum(x[i] for x in b) for i in range(4,8)]
    row=[k,len(b)//3,len({x[2] for x in b}),len(b),t,u,j,v,sum(x[8]!='pose' for x in b),100*(u-t)/len(b),100*(v-j)/len(b)]
    w.writerow(row);print(row)
print('SAM clusters',len({r['cluster'] for r in read('Selection') if r['known_pocket_status']=='ready' and r['ligand']=='SAM'}))
for theta in (1.,1.5,2.,2.5,3.):
 t=sum(float(r['top1_rmsd_A'])<=theta for r in mn)
 p=sum(float(r['best_mapped_rmsd_A'])<=theta for r in mn)
 print(theta,p-t,4188-p,(p-t)/(4188-p))

