"""Verify all MN5 Top1 success curves using the matched per-complex records."""
from pathlib import Path
import csv, math, json
def check(base):
    def rows(name):
        with (base/name).open(encoding='utf-8-sig') as fh:
            return list(csv.DictReader(fh))
    cases=rows('TOC-RMSD-cases.csv')
    curves=rows('TOC-RMSD-curves.csv')
    outcomes=rows('TOC-MN5.csv')
    assert len(cases)==len({r['case'] for r in cases})==1396
    assert {r['seed'] for r in cases+curves+outcomes}=={'20261201'}
    assert len(curves)==363 and len(outcomes)==3
    assert {r['method'] for r in outcomes}=={'Apex+','Apex','GNINA 32/132'}
    result={}
    for row in outcomes:
        name=row['method']
        measured=[float(r[name]) for r in cases if r[name]!='']
        assert all(t>=0 and math.isfinite(t) for t in measured)
        assert int(row['cases'])==len(cases)
        points=[r for r in curves if r['method']==name]
        assert len(points)==121
        for i,r in enumerate(points):
            assert float(r['threshold_A'])==i/20
            k=sum(v<=i/20 for v in measured)
            assert int(r['n'])==len(cases) and int(r['within'])==k
            assert abs(float(r['success_pct'])-100*k/len(cases))<1e-10
        assert points[40]['within']==row['top1_within_2A']
        result[name]=dict(measured=len(measured),n=len(cases),at_2A=int(points[40]['within']),thresholds=len(points))
    return result
if __name__=='__main__':
    print(json.dumps(check(Path(__file__).resolve().parent),sort_keys=True))
