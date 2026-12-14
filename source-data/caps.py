"""Read unmodified Zenodo data in a Linux reproduction-kit directory. Requires mapping.py, truth/, MN5-poses.zip and source-data/MN5.csv."""
from pathlib import Path
import csv,io,hashlib,lzma,zipfile,re,sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(Path.cwd()))
from mapping import mapping_targets_noh_p,strip_hydrogens
from rdkit import Chem,RDLogger
import numpy as np
RDLogger.DisableLog('rdApp.warning')
def worker(group):
 c,ls=group
 with zipfile.ZipFile('MN5-poses.zip') as f:
    b=lzma.decompress(f.read(ls[0]['file']))
 out=[]
 for r in ls:
    i=int(r['offset']);val=b[i:i+int(r['length'])]
    assert hashlib.sha256(val).hexdigest()==r['sha256']
    hits=[];seen=set()
    for t in val.split(b'$$$$'):
        if not t.strip():continue
        eng=re.search(rb'<KITE3_SOURCE_ENGINE>\s+(\S+)',t)[1].decode()
        rank=int(re.search(rb'<KITE3_ENGINE_RANK>\s+(\d+)',t)[1])
        assert (eng,rank) not in seen and rank>0
        seen.add((eng,rank))
        if rank>9:continue
        block=t.removeprefix(b'\n')+b'$$$$\n'
        m=strip_hydrogens(next(Chem.ForwardSDMolSupplier(io.BytesIO(block),removeHs=True)))
        targets=mapping_targets_noh_p(m,Path('truth')/(c+'.sdf'))
        dist=np.sqrt(np.mean(np.sum((targets-m.GetConformer().GetPositions())**2,axis=2),axis=1)).min()
        assert np.isfinite(dist)
        hits.append((rank,float(dist)))
    assert len(seen)==int(r['poses'])
    for cap in (1,3,5,9):
        x=[v for k,v in hits if k<=cap]
        out.append([c,r['seed'],cap,len(x),x[0],min(x),int(x[0]<=2),int(min(x)<=2)])
 return out
if __name__=='__main__':
 cases={}
 with zipfile.ZipFile('MN5-poses.zip') as f:
    for r in csv.DictReader(io.StringIO(f.read('index.csv').decode())):
        if r['mask']=='15':cases.setdefault(r['case'],[]).append(r)
 with open('caps.csv','w',newline='') as f,ProcessPoolExecutor(12) as pool:
    w=csv.writer(f);w.writerow(['case','seed','cap','n','top_A','pool_A','top','pool'])
    for i,a in enumerate(pool.map(worker,cases.items()),1):
        w.writerows(a)
        if i%100==0:print(i,flush=True)
 print('complete',i)
