"""Cross-check the graphical abstract against V6 source tables and the Apex+ pose audit."""
import csv
import sys
from pathlib import Path

base = Path(__file__).resolve().parent
src = Path(sys.argv[1]) if len(sys.argv) == 2 else base.parent / 'source-data'
if not __debug__:
    raise RuntimeError('Run without -O so that all checks are active.')

def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        yield from csv.DictReader(stream)

def indexed(path, mask=None):
    out = {}
    for row in rows(path):
        if mask and row['mask'] != mask:
            continue
        key = row['case'], row['seed']
        assert key not in out, key
        out[key] = row
    return out

paired = indexed(base / 'paired.csv')
plus = indexed(base / 'plus.csv')
apex = indexed(src / 'MN5.csv', '15')
gnina = indexed(src / 'GNINA-ALL-4188.csv')
ref = indexed(src / 'THREE-METHODS-PAIRED-4188.csv')
seeds = ['20261201', '20261202', '20261203']
cases = {case for case, seed in paired}
assert len(cases) == 1396
assert paired.keys() == plus.keys() == apex.keys() == gnina.keys() == ref.keys()
assert set(paired) == {(c, s) for c in cases for s in seeds}

for key, row in paired.items():
    a, p, g, r = apex[key], plus[key], gnina[key], ref[key]
    assert p['status'] == r['apexplus_status']
    assert (p['status'] != 'pose') == bool(int(row['plus_missing']))
    if p['status'] == 'pose':
        assert abs(float(p['first_rmsd']) - float(r['apexplus_A'])) < 1e-5
        assert int(p['top1']) == (float(p['first_rmsd']) <= 2)
    else:
        assert p['pool'] == p['top1'] == '0'
    assert 0 <= int(p['first_hit']) <= int(p['n'])
    assert (int(p['first_hit']) > 0) == bool(int(p['pool']))
    for method, pool, field in [('apex', float(a['best_mapped_rmsd_A']) <= 2, 'apex'),
                                ('plus', int(p['pool']), 'apexplus'),
                                ('gnina', float(g['pool_min_A']) <= 2, 'gnina')]:
        assert int(row[method + '_pool']) == pool, key
        assert int(row[method + '_top1']) == int(r[field + '_Top1']) <= pool, key
    assert p['top1'] == row['plus_top1']

methods = {'Apex':'apex', 'Apex+':'plus', 'GNINA 32/132':'gnina'}
rates = list(rows(base / 'rates.csv'))
diffs = list(rows(base / 'vs-GNINA.csv'))
expected = {(m,s) for m in methods for s in seeds + ['All']}
assert len(rates) == 12 and {(r['method'], r['seed']) for r in rates} == expected
assert len(diffs) == 16 and {(r['method'],r['seed'],r['endpoint']) for r in diffs} == {
    (m,s,k) for m,s in expected if m != 'GNINA 32/132' for k in ['pool','Top1']}
for r in rates + diffs:
    subset = [v for (_, seed), v in paired.items() if r['seed'] in ('All',seed)]
    n = len(subset)
    assert int(r['n']) == n
    method = methods[r['method']]
    if 'endpoint' in r:
        k = '_' + r['endpoint'].lower()
        gains = sum(v[method+k] > v['gnina'+k] for v in subset)
        losses = sum(v[method+k] < v['gnina'+k] for v in subset)
        assert [gains, losses, gains-losses] == [int(r[z]) for z in ('only_KITE','only_GNINA','net')]
        assert f'{100*(gains-losses)/n:+.2f}' == r['delta_pp']
    else:
        assert sum(int(v.get(method+'_missing', 0)) for v in subset) == int(r['missing_n'])
        for endpoint in ('pool', 'top1'):
            hits = sum(int(v[method+'_'+endpoint]) for v in subset)
            assert hits == int(r[endpoint+'_n'])
            assert f'{100*hits/n:.2f}' == r[endpoint+'_pct']
        if r['seed'] == 'All':
            print(r['method'], n, 'pool', r['pool_pct'], 'Top1', r['top1_pct'])
print('PASS. 4,188 matched attempts per method, 12 rate rows, 16 paired contrasts.')
