"""Check every recorded rank/count and run inexpensive independent identities."""
from pathlib import Path
import json
import sympy as s
from sectors import cartesian_checks
root=Path(__file__).resolve().parent
expected_s={('2','0','0','-3'):(1,3,1,1,0,2),('2','3','0','-3'):(0,2,1,1,0,1),
            ('0','0','1','-3'):(1,3,1,1,0,2)}
expected_pp={('2','0','0','-3'):(2,5,1,3),('2','3','0','-3'):(2,4,1,3),
             ('0','0','1','-3'):(2,5,1,3)}
records=[]
for fn,count in [('out_search.txt',42),('out_more.txt',32),('out_confirm.txt',12),('out_n3.txt',7)]:
    data=[json.loads(l) for l in (root/fn).read_text().splitlines() if l.startswith('{')]
    assert len(data)==count,(fn,len(data))
    for r in data:
        assert s.isprime(r['p'])
        assert r['highrank']==r['highcols']
        assert r['nullity']==r['cols']-r['rank']==r['projected']
        assert r['projected']==r['lowcols']-r['rank']+r['highrank']
        cp=tuple(r['couplings']);n=r['n'];src=r['source'];tar=r['target']
        if src=='S' and n<=2:
            vals=expected_s.get(cp,(0,0,0,0,0,0))
            exp=vals[{'Po':0,'Pe':2,'De':4}[tar]+n-1]
        elif src==tar:
            vals=expected_pp.get(cp,(1,1,1,1))
            exp=vals[{'Po':0,'Pe':2}[tar]+n-1]
        elif src=='S' and n==3:
            exp={('2','0','0','-3'):4,('2','3','0','-3'):3,('0','0','1','-3'):4}.get(cp,0)
        else:exp=0
        assert r['projected']==exp,(fn,r,exp)
    records+=data
    print(fn,len(data),'ranks/counts/projections verified')
assert json.loads((root/'results.json').read_text())==records
for fn,last in [('out_controls.txt','All mandatory named controls PASS'),
                ('out_extra_controls.txt','Complete matching exact control lower bounds PASS'),
                ('out_pp_controls.txt','Matching P->P control lower bounds PASS'),
                ('out_n3_controls.txt','Matching order-three control lower bounds PASS')]:
    assert (root/fn).read_text().strip().endswith(last),fn
    print(fn,'completed exact-control run verified')
cartesian_checks()
print('93 rank records, all stated counts, and Cartesian identities PASS')
