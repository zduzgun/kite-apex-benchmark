"""Recompute the per-method endpoints, without treating seed rows as new complexes."""
from pathlib import Path
from collections import defaultdict,Counter
import csv, json, math
import numpy as np

def read(p):
    with open(p+'.csv',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def src(n):return read('source-data/'+n)
def extra(n):return read('comparators/'+n)
def yes(x):return x in ('1','True')
def hit(x):return bool(x) and float(x)<=2
def pct(v):return 100*np.mean(v)
def check(c,k):
    if not c:raise ValueError(k)

out=Path('results')
out.mkdir(exist_ok=True)
torsions={r['case']:int(r['torsdof']) if r['torsdof'] else None for r in extra('torsions')}
known={r['pdb_id'] for r in src('Selection') if r['known_pocket_status']=='ready'}
full={r['pdb_id'] for r in src('Selection') if r['evaluation']=='1'}
check(set(torsions)==full and len(known)==1396 and len(full)==1512,'Panel mismatch')
for r in src('TOC-torsions'):check(torsions[r['case']]==int(r['torsdof']),r)
results=defaultdict(dict)
def add(method,r,seed,top,joint):
    case=r['case']
    if joint is not None:check(not joint or top,method)
    key=case,str(seed)
    check(key not in results[method],(method,key))
    results[method][key]=(int(top),int(joint) if joint!=None else None)
mn=src('MN5')
masks=defaultdict(list)
for r in mn:
    masks[int(r['mask'])].append(r)
    if r['mask']=='15':add('Apex',r,r['seed'],yes(r['top1_hit']),yes(r['top1_joint']))
for r in src('Masked'):
    top=hit(r['original_A'])
    add('Apex+',r,r['seed'],top,top and yes(r['original_PB']))
    add('Without KITE2',r,r['seed'],hit(r['masked_A']),hit(r['masked_A']) and yes(r['masked_PB']))
for r in extra('pocket'):
    gn=r['method']=='gnina'
    add('GNINA 32/132' if gn else 'Matcha',r,20261201 if gn else 777,hit(r['top1_A']),yes(r['top1_pb22']))
for r in src('GNINA-ALL-4188'):
    first=hit(r['top1_A']),yes(r['top1_pb22'])
    if r['seed']=='20261201':
        check(results['GNINA 32/132'][r['case'],r['seed']]==first,r['case'])
    else:
        add('GNINA 32/132',r,r['seed'],*first)
for r in extra('rlpp'):add('RL++',r,r['seed'],hit(r['top1_A']),yes(r['joint']))
for r in extra('kite2-cnn'):add('KITE2 CNN',r,20261201,hit(r['top']),hit(r['top']) and yes(r['pb']))
for r in extra('kite2-native'):add('KITE2 native',r,20261201,hit(r['top1_A']),None)
for r in extra('blind'):add('Blind Apex' if r['method']=='Apex' else r['method'],r,r['seed'],hit(r['top1_A']),yes(r['joint']))
winners={r['case']:r for r in extra('boltz-seeds') if yes(r['winner'])}
for r in extra('boltz-selected'):
    if r['models']=='0':check(r['case']=='9GC7' and r['status']=='E_CONFORMER' and not r['selected_seed'],r)
    else:check(winners[r['case']]['seed']==r['selected_seed'],r)
    add('Boltz-2',r,'best of 3',hit(r['top1_A']),yes(r['joint']))
for r in extra('native-archive'):add('Archived '+r['method'],r,r['seed'],yes(r['top1']),yes(r['joint']))
for r in extra('truba-settings'):add(r['method'],r,'single',hit(r['top1_A']),hit(r['top1_A']) and yes(r['PB22']))
def values(method,seed=None):
    return [v for (c,s),v in results[method].items() if seed is None or s==str(seed)]
def totals(v):
    return [len(v),sum(a for a,b in v),None if v[0][1] is None else sum(b for a,b in v)]
def parse(x):return None if x=='—' else int(x.split(' ')[0].replace(',',''))
report=[]
for m,D in results.items():
    seeds=sorted({s for c,s in D})
    expected=full if m in ('Blind Apex','DiffDock-L','Boltz-2') else known
    for s in seeds:
        check({c for c,t in D if t==s}==expected,(m,s))
        report.append([m,s,*totals(values(m,s))])
    if len(seeds)>1:report.append([m,'pooled attempts',*totals(values(m))])
with (out/'endpoints.csv').open('w',newline='',encoding='utf8') as f:
    w=csv.writer(f);w.writerow(['method','seed','attempts','top1','joint']);w.writerows(report)
plan=[('Apex+',20261201),('Apex',20261201),('GNINA 32/132',20261201),('Matcha',None),('RL++',20261201),
      ('KITE2 native',None),('KITE2 CNN',None),('Apex',None),('Apex+',None),('GNINA 32/132',None),('RL++',None),
      ('Boltz-2',None),('Blind Apex',20261202),('DiffDock-L',20261202)]
for (m,s),r in zip(plan,src('Table-1'),strict=True):
    measured=totals(values(m,s))
    target=[parse(v) for v in list(r.values())[4:6]]
    check(measured[1:]==target,(m,s,measured,target))
for name,methods,cols in [('S2',['gnina_8_9_archive','gnina_32_132','historical_apex','apex_g10_q20'],(2,4)),
                          ('S5',['Archived vina','Archived quickvina','Archived gnina'],(3,5))]:
    for m,r in zip(methods,src('Table-'+name),strict=True):
        check(totals(values(m))[1:]==[parse(v) for v in list(r.values())[slice(*cols)]],m)
for r in src('Table-S6'):
    name='Blind Apex' if r['Method']=='Apex' else r['Method']
    check(totals(values(name,r['Seed']))[1:]==[int(r['Top1']),int(r['Joint'])],name)
print('Verified Table 1 (14 rows), S2, S5 and S6 Top1 and joint counts.')
cpu=src('CPU')
for arm,r in zip(['apex','gnina'],src('Table-3'),strict=True):
    v=[x for x in cpu if x['arm']==arm]
    check(len(v)==1396 and [sum(yes(x[k]) for x in v) for k in ['pool','top1','top1_pb22']]==[parse(x) for x in list(r.values())[1:4]],arm)
    check(sum(x['status']=='deadline' for x in v)==int(r['Timeouts']),arm)
print('Verified Table 3, including timeouts.')
bands=['0–3','4–7','8–11','12–15','16–19','≥20']
def select(m,band=None,seed=None):
    return [row for (c,s),row in results[m].items() if (seed is None or str(seed)==s)
            and (band is None or (torsions[c]!=None and min(5,torsions[c]//4)==band))]
with (out/'by-torsions.csv').open('w',newline='',encoding='utf8') as f:
    w=csv.writer(f);w.writerow(['method','seed','active_torsions','attempts','top1','joint'])
    for m in results:
        for s in sorted({s for c,s in results[m]})+[None]:
            for i in range(7):
                w.writerow([m,s or 'all',bands[i] if i<6 else 'overall',*totals(select(m,i if i<6 else None,s))])



# Check the points in the two flexibility figures directly from case-level data.
names=dict(apex='Apex',apex_plus='Apex+',gnina='GNINA 32/132',rlpp='RL++',matcha='Matcha',boltz2='Boltz-2',blind_apex='Blind Apex',diffdock_l='DiffDock-L')
for row in src('FigS2-S4'):
    m=names[row['workflow']]
    i=None if row['band']=='All' else bands.index(row['band'])
    vals=select(m,i,20261202 if m in ('Blind Apex','DiffDock-L') else None)
    check(totals(vals)==[int(row[c]) for c in ('attempts','top1','joint')],row)
print('Verified Figures S2 and S4 across all eight workflows.')

history={x['case']:x for x in extra('truba-settings') if x['method']=='gnina_32_132'}
repeat={x['case']:x for x in src('GNINA-ALL-4188') if x['seed']=='20261201'}
check(set(history)==set(repeat)==known, 'GNINA 20261201 panel')
for case in known:
    check(all(float(history[case][k])==float(repeat[case][k]) for k in ('top1_A','pool_min_A','pose_count')),case)
print('Verified 1,396 GNINA outcome matches. Table S2 uses the TRUBA clock and Table S16 uses MN5.')
