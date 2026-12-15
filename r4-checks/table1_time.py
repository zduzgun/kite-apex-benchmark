"""Compare all ten reported Table 1 timing entries. Run from the unmodified kit root."""
from pathlib import Path
import csv,statistics as st
def data(f):return list(csv.DictReader(Path(f).open(encoding='utf-8-sig')))
def extra(n):return data('comparators/'+n+'.csv')
def select(rows,**keys):return [r for r in rows if all(r[k]==v for k,v in keys.items())]
if not __debug__:raise SystemExit('Run without -O')
tab=data('source-data/Table-1.csv')
import math,hashlib
folder=Path(__file__).resolve().parent
name='apex-plus-time.csv'
index={n:h for h,n in (line.split('  ',1) for line in (folder/'CHECKSUMS').read_text().splitlines())}
if hashlib.sha256((folder/name).read_bytes()).hexdigest()!=index[name]:raise ValueError('Timing data checksum mismatch')
t=data(folder/name)
for row in t:
 total=float(row['apex_plus_seconds'])
 part=row['kite2_generation_seconds']
 if not (math.isfinite(total) and total>0 and bool(part)==(row['status']=='pose')):raise ValueError('Invalid total or observation type')
 if part and not (0<float(part)<=total):raise ValueError('Invalid generation time')
p=select(data('source-data/Masked.csv'),seed='20261201')
def key(r):return tuple(r[k] for k in ('case','seed','archive_sha256','status'))
assert len(p)==len(t)==len(set(map(key,t)))==1396 and set(map(key,p))==set(map(key,t))
first=select(data('source-data/MN5.csv'),seed='20261201')
assert len(first)==len({(r['case'],r['mask']) for r in first})==1396*15
excluded={r['case'] for r in first if r['timing_protocol']!='original-up-to-five-per-H100'}
m=[r for r in first if r['mask']=='15' and r['case'] not in excluded]
def measure(i,rows,field,n):
 values=[float(r[field]) for r in rows if r[field]]
 assert all(math.isfinite(x) and x>0 for x in values) and len(values)==n and len(set((r['case'],r.get('seed','')) for r in rows))==len(rows)
 med=f'{st.median(values):.1f}'
 p90=f'{st.quantiles(values,n=10,method="inclusive")[8]:.1f}' if i!=6 else '—'
 val=tab[i]['Median / P90, s'].split(' (')[0]
 assert med+' / '+p90==val,(tab[i]['Method'],med,p90,val)
 print(f"{tab[i]['Method']}\t{field}\t{n}\t{med}\t{p90}")
print('method\tclock\tn\tmedian_s\tp90_s')
measure(0,t,'apex_plus_seconds',1396)
measure(1,m,'wall_s',1335)
measure(2,select(extra('pocket'),method='gnina'),'docking_s',1396)
measure(3,select(extra('pocket'),method='matcha'),'docking_s',1396)
measure(4,select(extra('rlpp'),seed='20261201'),'native_seconds',1390)
measure(6,t,'kite2_generation_seconds',1365)
measure(9,data('source-data/GNINA-ALL-4188.csv'),'docking_s',4188)
measure(11,extra('boltz-selected'),'seconds',1511)
measure(12,select(extra('blind'),method='Apex',seed='20261202'),'seconds',1512)
measure(13,select(extra('blind'),method='DiffDock-L',seed='20261202'),'seconds',1512)
