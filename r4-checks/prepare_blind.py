"""Regenerate the 116 additional whole-receptor inputs using the original preparation settings."""
from pathlib import Path
if not __debug__:raise SystemExit('Run without -O')
import sys,os,hashlib,json,csv
import argparse
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--case',type=str.upper)
p.add_argument('--geo',type=Path,default=Path('selection/geom.jsonl'))
p.add_argument('--out',type=Path,required=True)
a=p.parse_args()
home=Path('s4').resolve()
sys.path.insert(0,str(home/'prep'))
os.environ['RAW']=str(Path('raw').resolve())
import raw_panel,blind_prep
rescue=set(['11GN', '29MO', '37JY', '7FTG', '7ZWL', '8AD6', '8CLU', '8G5U', '8K5Q', '8KBH', '8P44', '8R5K', '8SMD', '8SMF', '8T6F', '8WJC', '8WTQ', '8WTR', '8XF7', '8ZEC', '9E4W', '9GC7', '9GHY', '9GLG', '9HB0', '9L2N', '9M5F', '9NLG', '9PQ5', '9PQ7', '9PTQ', '9RBZ', '9RJK'])
out=a.out
s=json.loads((home/'protocols.json').read_bytes())
panel=set(s['diffdock'])-set(json.load(open('F_Bench/data/input-index.json')))
assert len(panel)==116
if a.geo.name.endswith('.partial') or a.geo.resolve().name.endswith('.partial'):p.error('Incomplete geometry file')
rows={}
with a.geo.open() as stream:
    for row in map(json.loads,stream):
        c=row['pdb_id']
        if c in rows:p.error('Duplicate geometry record '+c)
        rows[c]=row
if a.case:
    if a.case not in panel:p.error('Not in the 116 extra cases')
    panel={a.case}
if not panel<=rows.keys():p.error('Missing geometry')
out.mkdir()
total=0
with (out/'comparison.csv').open('w',newline='') as f:
 w=csv.writer(f)
 w.writerow(['case','file','fresh_sha256','same'])
 for c in sorted(panel):
    p=out/c
    p.mkdir()
    r=rows[c]
    rec=blind_prep.receptor(raw_panel.read_block(r),r['assembly_copy_id'].split(':')[0])[0]
    files={'receptor.pdb':rec,**(blind_prep.rescued(s['diffdock'][c]['smiles'],c=='9GC7') if c in rescue else blind_prep.ligand(s['diffdock'][c]['smiles']))}
    for n,b in files.items():
        (p/n).write_bytes(b)
        same=b==(home.parent/'software/blind/extra'/c/n).read_bytes()
        w.writerow([c,n,hashlib.sha256(b).hexdigest(),int(same)])
        total+=int(same)
print(total,'of',len(panel)*5)
raise SystemExit(int(total!=len(panel)*5))

