"""Post-freeze comparison with the displayed source identities in claude14.
No Claude module is imported or executed; no ansatz result is assumed.
"""
from pathlib import Path
import json
import mpmath as m
O=Path(__file__).resolve().parent
m.mp.dps=80
cl=lambda x:m.clsin(2,x)

def Uclosed(a,v):
    s=m.sin(a);c=m.cos(a);b=m.asin(v);g=m.sqrt(1-v*v);mu=v/s
    delta=m.cos(a/2)-m.sin(a/2);xi=m.sqrt(1-v)
    return b*m.log(s*s/(g+c)**2)+(b+a)*m.log(1+mu)+(b-a)*m.log(1-mu)-cl(a-b)-cl(m.pi+b-a)+cl(m.pi-a-b)+cl(a+b)+m.pi*m.log((delta+xi)**2/(g+c))

def primitive(x):
    def f(y):return 4-2*m.pi if y==0 else 16*y/m.sin(4*y)-2*m.pi/m.cos(2*y)
    return m.quad(f,[0,x])
rows=[]
for aa,vv in [('1.230959417340774682134929178247987375710340009355094839055548333663992314478246','.25'),('.7','.2922146442847723474330307110238261710549396439606375302757046466573081450671473'),('1.2','-.470536301885365885236518296658015496992849681062903035476752498938051358600345'),('.3','-.2')]:
    a,v=m.mpf(aa),m.mpf(vv);beta=m.acos(v)
    phi=(a-beta)/4+m.pi/8;eta=(a+beta)/4-3*m.pi/8
    uerr=abs(Uclosed(a,v)-primitive(phi)-primitive(eta))
    sig=m.cos(a/2)+m.sin(a/2);xi=m.sqrt(1-v)
    lerr=abs(m.log(sig+xi)-m.log(2*m.sqrt(2))-m.log(m.cos(phi))-m.log(m.cos(eta)))
    row={'alpha':aa,'v':vv,'U_identity_error':m.nstr(uerr,10),'L_identity_error':m.nstr(lerr,10)}
    print(row,flush=True);rows.append(row)
    assert uerr<m.mpf('1e-72') and lerr<m.mpf('1e-72')
(O/'x33_comparison.json').write_text(json.dumps({'comparison':'claude14 sources.py, read after x33_independent.md was frozen','identities':rows,'status':'CO-SIGN source identities only. No saved closed forms or fitted result artifact existed at inspection.'},indent=2)+'\n')
