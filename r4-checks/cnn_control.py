"""10GW first-seed control. Run in the extracted study root with the academic runtime."""
import argparse, copy, csv, hashlib, json, math, re, subprocess, tempfile
from pathlib import Path

def require(test, message):
    if not test:
        raise ValueError(message)

def verified(file, pin):
    raw = file.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == pin, str(file))
    return raw

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sdf', type=Path, help='10GW first-seed archive member from poses.py')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    binary = Path('software/kite-apex-plus')
    verified(binary, 'c4e8d35ef8a1b03e8bbf9c13e8005a147cf9d96ed2c8507d7b4d64d525ea209c')
    receptor = Path('inputs/10GW/receptor.pdb')
    verified(receptor, json.loads(Path('F_Bench/data/input-index.json').read_bytes())['10GW']['files'][receptor.name])
    sdf = verified(args.sdf, 'a8da2264a40daf0d8614d648d66e2c463d400b1a96715363e695097cb953f9ee')
    records = [x for x in sdf.decode().split('$$$$\n') if x.strip()]
    legacy = json.loads(Path(__file__).with_name('10GW-legacy.json').read_bytes())
    typed = json.loads(subprocess.check_output([binary, 'type-raw', receptor, args.sdf]))
    require(len(records) == len(typed['poses']) == 143 and len(legacy) == 133, 'pool')
    samples, rows = [], {}
    for rec, pose in zip(records, typed['poses']):
        name = rec.splitlines()[0]
        if '_kite2_' in name:
            continue
        old = legacy[name]
        historical = copy.deepcopy(pose['atoms'])
        hydrogens = [x for x in historical if x['channel'] == 13]
        require(len(hydrogens) == len(old['polar_H']) == 7, name)
        for atom, xyz in zip(hydrogens, old['polar_H']):
            atom['xyz'] = xyz
        rows[name] = dict(pose=name, archive=float(re.search(r'<CNNscore>\s*(\S+)', rec)[1]),
                          shift_A=math.dist(pose['center'], old['center']))
        # First letter denotes polar H coordinates, second the grid center.
        for a, atoms in [('L', historical), ('R', pose['atoms'])]:
            for b, center in [('L', old['center']), ('R', pose['center'])]:
                samples.append(dict(pose_id=name+'-'+a+b, center=center, atoms=typed['receptor']+atoms))
    require(set(rows) == set(legacy), 'mismatched names')
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/'case.json'
        for start in range(0, len(samples), 16):
            batch = samples[start:start+16]
            path.write_text(json.dumps(dict(case_id='10GW', poses=batch), separators=(',', ':')))
            result = json.loads(subprocess.check_output([binary, 'score-typed', path]))['cases'][0]['poses']
            require([r['pose_id'] for r in result] == [p['pose_id'] for p in batch], 'score IDs')
            for item in result:
                name, label = item['pose_id'].rsplit('-', 1)
                scores = item['scores']
                require(len(scores) == 3 and all(math.isfinite(x) for x in scores), 'CNN scores')
                rows[name][label] = sum(scores)/3
    with args.out.open('x', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['pose','archive','shift_A','LL','LR','RL','RR'])
        writer.writeheader()
        writer.writerows(rows.values())
    for method in ['kite3','qvina2','gnina','kite_ga']:
        group = [r for k,r in rows.items() if '_'+method+'_' in k]
        print(method, len(group), 'max center shift', max(r['shift_A'] for r in group))
        for label in ['LL','LR','RL','RR']:
            errors = [abs(r[label]-r['archive']) for r in group]
            print(label, 'max', max(errors), 'mean', sum(errors)/len(errors), 'above 1e-5', sum(x>1e-5 for x in errors))

if __name__ == '__main__':
    main()
