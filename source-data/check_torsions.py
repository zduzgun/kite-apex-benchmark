"""Reproduce the 24 points in the graphical abstract. Python standard library only."""
import csv,json
from pathlib import Path
def check_bands(base):
    def read(name):
        with (base/name).open(encoding='utf-8-sig') as fp:return list(csv.DictReader(fp))
    angles=read('TOC-torsions.csv')
    poses=read('TOC-RMSD-cases.csv')
    summary=read('TOC-torsion-success.csv')
    totals=read('TOC-MN5.csv')
    assert len(summary)==24 and len(totals)==3
    boltz=read('TOC-Boltz2.csv')
    byid={r['case']:r for r in boltz}
    assert len(boltz)==len(byid)==1396 and set(byid)=={r['case'] for r in poses}
    assert {r['seed'] for r in boltz}=={'20261201'}
    assert all((r['status']=='ok')==bool(r['rmsd']) for r in boltz)
    assert sum(not r['rmsd'] for r in boltz)==221
    for r in poses:r['Boltz-2']=byid[r['case']]['rmsd']
    totals.append({'method':'Boltz-2','top1_within_2A':747,'seed':'20261201'})
    assert {r['seed'] for r in poses+summary+totals}=={'20261201'}
    bycase={r['case']:r for r in poses}
    assert len(angles)==len(poses)==len(bycase)==1396 and set(bycase)=={r['case'] for r in angles}
    bands=['0–3','4–7','8–11','12–15','16–19','≥20']
    result={}
    for i,label in enumerate(bands):
        records=[r for r in angles if int(r['torsdof'])>=4*i and (i==5 or int(r['torsdof'])<4*(i+1))]
        assert all(r['band']==label for r in records)
        assert len(records)==[137,398,285,349,99,128][i]
        result[label]={'n':len(records)}
        for t in totals:
            name=t['method']
            row,=[q for q in summary if q['method']==name and q['band']==label]
            values=[bycase[r['case']][name] for r in records]
            k=sum(float(x)<=2.0 for x in values if x)
            assert (int(row['n']),int(row['hits']),int(row['missing']))==(len(values),k,values.count(''))
            assert abs(100*k/len(records)-float(row['success_pct']))<1e-10
            result[label][name]=k
    for t in totals:
        assert sum(r[t['method']] for r in result.values())==int(t['top1_within_2A'])
    return result
if __name__=='__main__':print(json.dumps(check_bands(Path(__file__).resolve().parent)))
