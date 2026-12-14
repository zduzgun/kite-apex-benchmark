"""Recover geometry for specified cases only after reselect.py filter."""
from pathlib import Path
if not __debug__:raise SystemExit('Run without -O')
import sys,subprocess,json
import argparse,os
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('cases',nargs='+',type=str.upper)
p.add_argument('--out',type=Path,required=True)
a=p.parse_args()
cases=a.cases
if len(cases)!=len(set(cases)):p.error('Duplicate case')
if a.out.exists():p.error('Choose a new output file')
if not Path('selection/download.jsonl').is_file():
 p.error('Run .selection/bin/python software/selection/reselect.py filter from the study root first.')
sys.path.insert(0,str(Path('software/selection').resolve()))
import reselect as r
r.stamp('download',Path('selection/download.jsonl'))
panel={v['pdb_id']:v for v in r.rows(Path('selection/download.jsonl'))}
part=a.out.with_name(a.out.name+'.partial')
if not cases or not set(cases)<=set(panel):sys.exit('Specify eligible PDB codes')
with part.open('x') as out:
 for c in cases:
    subprocess.run([sys.executable,'software/selection/reselect.py','fetch','--case',c],check=True)
    res=r.geometry((Path('raw'),panel[c]))
    if not res or res['pdb_id']!=c:raise ValueError(c)
    print(json.dumps(res),file=out,flush=True)

os.link(part,a.out)
part.unlink()
