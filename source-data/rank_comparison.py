"""Compare archived scores in original order after removing KITE2 entries."""
import csv,io,hashlib,lzma,zipfile,re,statistics,sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
def read(z):return list(csv.DictReader(io.StringIO(z.read('index.csv').decode())))
def init():
 global M,P
 M=zipfile.ZipFile('MN5-poses.zip');P=zipfile.ZipFile('ApexPlus-poses.zip')
tag=re.compile(rb'<(KITE3_SOURCE_ENGINE|KITE3_ENGINE_RANK|CNNscore)>\s+(\S+)')
def parse(b):
 d={}
 for t in b.split(b'$$$$'):
    if not t.strip():continue
    props=dict(tag.findall(t))
    eng=props[b'KITE3_SOURCE_ENGINE'].decode()
    if eng=='kite2':continue
    k=eng+'#'+props[b'KITE3_ENGINE_RANK'].decode()
    assert k not in d
    lines=t.lstrip(b'\r\n').splitlines()
    # Some SDF records have blank title fields
    i=next(i for i,l in enumerate(lines[:6]) if b'V2000' in l)
    n=int(lines[i][:3])
    assert n>0
    d[k]=([l[:34] for l in lines[i+1:i+1+n]],float(props[b'CNNscore']))
 return d
def worker(ls):
 raw=lzma.decompress(M.read(ls[0][0]['file']))
 out=[]
 for r,p in ls:
    i=int(r['offset']);u=raw[i:i+int(r['length'])];v=P.read(p['file'])
    for b,row in [(u,r),(v,p)]:assert hashlib.sha256(b).hexdigest()==row['sha256']
    a=parse(u);m=parse(v)
    same=[k for k in a if k in m and a[k][0]==m[k][0]]
    delta=[abs(a[k][1]-m[k][1]) for k in same]
    x,y=next(iter(a)),next(iter(m))
    out.append([r['case'],r['seed'],len(a),len(m),len(same),sum(z>0 for z in delta),max(delta,default=''),x,y,int(x==y and x in same),int(len(same)==len(a)==len(m)),int(list(a)==list(m))])
 return out
if __name__=='__main__':
 with zipfile.ZipFile('ApexPlus-poses.zip') as z:q={(r['case'],r['seed']):r for r in read(z) if r['status']=='pose'}
 cases={}
 with zipfile.ZipFile('MN5-poses.zip') as z:
    for r in read(z):
        k=(r['case'],r['seed'])
        if r['mask']=='15' and k in q:cases.setdefault(r['case'],[]).append((r,q.pop(k)))
 assert not q
 with open('rank_comparison.csv','w',newline='') as f,ProcessPoolExecutor(12,initializer=init) as pool:
    w=csv.writer(f);w.writerow('case seed n_standard n_masked same_xyz unequal_score max_abs_delta winner_standard winner_masked same_top same_pool same_order'.split())
    for i,a in enumerate(pool.map(worker,cases.values()),1):
        w.writerows(a)
        if i%200==0:print(i,flush=True)
 print('complete',i)
