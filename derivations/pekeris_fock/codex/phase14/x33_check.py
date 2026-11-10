"""Independent source-row, spectral-refinement, and A5 integral verification.
Use --full to evaluate the one-dimensional integrals at all four points.
"""
from pathlib import Path
import json,sys,time,resource
import sympy as S
import mpmath as m
O=Path(__file__).resolve().parent
m.mp.dps=90

def readrows(name):
    return [[m.mpf(xx) for xx in ln.split()] for ln in (O/name).read_text().splitlines() if ln and not ln.startswith('#')]
source=readrows('x33_source_ref.txt');s80=readrows('x33_spectral80.txt');s96=readrows('x33_spectral96.txt')
raw=json.loads((O/'x33_sources.json').read_text())
t,q,G,lg2=S.symbols('t q G log2')
fns={name:[S.lambdify((t,q,G,lg2),S.sympify(e,locals={'t':t,'q':q,'G':G,'log2':lg2}),'mpmath') for e in row] for name,row in raw['rows'].items()}

def L(x):return 0 if x==0 else x*m.log(abs(2*m.sin(x)))+m.clsin(2,2*x)/2
def T(x):return -x*m.log(abs(2*m.cos(x)))+m.clsin(2,m.pi-2*x)/2

def atomvalues(alpha,beta):
    aa=alpha-m.pi/2;pp=beta-m.pi;wp=(aa+pp)/4;wm=(aa-pp)/4
    vals=[]
    for w in (wp,wm):vals += [L(w-m.pi/4),L(w),L(w+m.pi/4),T(w)]
    return vals+[L(pp/2),L(alpha/2),L((m.pi-alpha)/2),m.log(abs(2*m.cos(wp))),m.log(abs(2*m.cos(wm))),aa,pp,aa*aa,pp*pp,1]

rowchecks=[]
for idx,ss in enumerate(source):
    al,th,u,v=ss[:4];be=m.acos(v);tt=m.exp(1j*(al-m.pi/2)/2);qq=m.exp(1j*(be-m.pi)/2)
    atoms=atomvalues(al,be)
    errs=[]
    for k,name in enumerate(('D1','D2','A1_source','A2_source','A3_source','A4_source')):
        val=sum(fn(tt,qq,m.catalan,m.log(2))*at for fn,at in zip(fns[name],atoms))
        err=abs(val-ss[4+k]);errs.append(err)
    rowchecks.append({'point':idx,'max_source_row_error':m.nstr(max(errs),10)})
    print('source rows',idx,m.nstr(max(errs),10),flush=True)
    assert max(errs)<m.mpf('1e-80')

refine=[]
for i,(lo,hi) in enumerate(zip(s80,s96)):
    errs=[abs(x-y) for x,y in zip(lo[4:],hi[4:])]
    refine.append({'point':i,'A1_to_A5_abs_differences':[m.nstr(e,12) for e in errs]})
    print('spectral refinement',i,[m.nstr(e,6) for e in errs],flush=True)

out={'source_rows':rowchecks,'spectral_80_96_refinement':refine,'integrals':[]}
if '--full' in sys.argv:
    from x33_a5 import evaluate
    for i,ss in enumerate(source):
        start=time.time();u,v=map(lambda x:m.nstr(x,87),ss[2:4])
        a5,calls2=evaluate(u,v,65,power=2)
        # Symbolically reduce (Lambda^2-32) Z2 to Z1 before numerical integration.
        rhs,calls1=evaluate(u,v,65,power=1)
        pde=abs(rhs-ss[10]);sp=abs(a5-s96[i][8])
        row={'point':i,'u':u,'v':v,'dps':65,'A5':m.nstr(a5,65),'PDE_after_symbolic_reduction':m.nstr(pde,12),'spectral96_error':m.nstr(sp,12),'calls':[calls2,calls1],'seconds':time.time()-start}
        print('integral',json.dumps(row),flush=True)
        assert pde<m.mpf('1e-58') and sp<m.mpf('1e-58')
        out['integrals'].append(row)
    # Working-precision holdout for the first point, separate from the spectral run.
    u,v=map(lambda x:m.nstr(x,87),source[0][2:4]);hi,calls=evaluate(u,v,80,power=2)
    old=m.mpf(out['integrals'][0]['A5'])
    out['integral_65_80_refinement']={'A5_80':m.nstr(hi,80),'difference':m.nstr(abs(hi-old),12),'calls':calls}
    print('integral refinement',out['integral_65_80_refinement'],flush=True)
    assert abs(hi-old)<m.mpf('1e-63')
out['peak_rss_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
(O/'x33_checks.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS; peak_rss_bytes=',out['peak_rss_bytes'],flush=True)
