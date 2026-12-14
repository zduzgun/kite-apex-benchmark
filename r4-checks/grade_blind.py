"""Whole-receptor RMSD and PB22 for a returned DiffDock-L receipt."""
import argparse,csv,hashlib,json,subprocess,sys,tempfile
from pathlib import Path
sys.path.insert(0,str(Path('software/blind').resolve()))
from assess import evaluate
if not __debug__:sys.exit('Use the analysis interpreter without -O')
def pin(f):
 with f.open('rb') as p:return hashlib.file_digest(p,'sha256').hexdigest()
manifest=Path('F_Bench/data/input-index.json')
assert pin(manifest)=='4cacaa8c804e0579e9258e92e2a1abf5c34a4718c922c7d9bb4c6477bafe64c2'
base=json.loads(manifest.read_bytes())
extra=json.loads(Path('software/blind/extra.json').read_bytes())
assert len(base)==1396 and len(extra)==116 and not (base.keys() & extra.keys())
def receptor(c):
 if c in extra:return Path('software/blind/extra')/c/'receptor.pdb',extra[c]['files']['receptor.pdb']
 if c in base:return Path('inputs')/c/'receptor.pdb',base[c]['files']['receptor.pdb']
 raise ValueError('Unknown accession')
def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('receipt',type=Path)
 a=p.parse_args()
 trial=json.loads(a.receipt.read_bytes())
 c=trial['case'];s=int(trial['seed'])
 if trial['method']!='diffdock' or s not in (20261202,20261203):p.error('Expected DiffDock-L and a historical seed')
 if trial['status']!='returned' or trial['exit_or_check']:p.error('Keep failed receipt in denominator. No measured pose.')
 rec,h=receptor(c)
 cmd=trial.get('cmd',[])
 spec=json.loads(Path('s4/protocols.json').read_bytes())['diffdock'][c]
 def arg(name):
    if cmd.count(name)!=1:p.error('Missing or duplicate '+name)
    return cmd[cmd.index(name)+1]
 if len(cmd)<4 or Path(cmd[1]).name!='seeded.py' or cmd[2:4]!=[str(s),'module']:p.error('Seed or command mismatch')
 if arg('--complex_name')!=c or arg('--ligand_description')!=spec['smiles'] or spec['receptor']!=h:p.error('Case or protocol mismatch')
 if Path(arg('--protein_path')).parts[-2:]!=(c,'receptor.pdb'):p.error('Wrong receptor path')
 if any(Path(n).parts[0]!=c for n in trial['files']):p.error('Wrong predicted case directory')
 ref,=[r for r in csv.DictReader(open('comparators/blind.csv',encoding='utf-8-sig')) if r['case']==c and int(r['seed'])==s and r['method']=='DiffDock-L']
 if ref['receptor_sha256'] and ref['receptor_sha256']!=h:raise ValueError('Receptor mismatch')
 with tempfile.TemporaryDirectory() as work:
    sdf=Path(work)/'ordered.sdf'
    subprocess.run([sys.executable,'s4/collect.py',a.receipt,sdf],check=True,stdout=sys.stderr)
    result=evaluate(sdf.read_bytes(),c,1,True,rec,h)
    assert len(result['checks'])==22 and result['poses']==10
    result.update(method='DiffDock-L',seed=s,receptor_sha256=h,ordered_sha256=pin(sdf),
                  receipt_sha256=pin(a.receipt),original_status=ref['status'],original_top1_A=ref['top1_A'],original_joint=ref['joint'])
    result['status']='unmapped_top1' if result['rmsd_A'] is None else ('partial_pool_mapping' if result['mapped']!=result['poses'] else 'measured')
    if result['status']=='unmapped_top1':result['joint']=None
    print(json.dumps(result,indent=2,allow_nan=False))
    if result['status']!='measured':sys.exit(2)
if __name__=='__main__':main()
