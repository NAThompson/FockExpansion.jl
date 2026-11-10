"""Exact rational PDE certificates for F1..F6 and single-centre inverses.
Separating chart: z=exp(2ir), w=exp(2it), r,t in (0,pi/4).
"""
import sympy as S
import json,time,resource
from pathlib import Path
from x34_moments import z,w,c,s,v,g,Q,Y0,Y2,weight
O=Path(__file__).resolve().parent
P=S.pi;I=S.I
r,t,U,L=S.symbols('r t U L')
S4=(z*z-z**-2)/(2*I);T4=(w*w-w**-2)/(2*I);D=S4+T4
up=16*r/S4-2*P/((z+1/z)/2)
upt=16*t/T4-2*P/((w+1/w)/2)
lp=I*(z-1)/(z+1);lpt=I*(w-1)/(w+1) # -tan(r), -tan(t)

def dz(f):return S.cancel(2*I*z*S.diff(f,z)+S.diff(f,r)+up*S.diff(f,U)+lp*S.diff(f,L))
def dw(f):return S.cancel(2*I*w*S.diff(f,w)+S.diff(f,t)-upt*S.diff(f,U)+lpt*S.diff(f,L))
def op(f,lam=32):return S.cancel(-(dz(S4*dz(f))+dw(T4*dw(f)))/D-lam*f)
W=c*v*U+4*v*g*(r+t)-4*s*c*(r-t)
A=[-(P+1)/(48*P)+s*v/8-Q*(s+3*v)/12,
   -(7*P+10)/(240*P)+7*s*v/40-Q*(13*s+21*v-6)/60,
   -(P+1)/(24*P)+s*v/12-Q*(3*s+v-2)/6,
   -S.Rational(1,40)+s*v/20-Q*(3*s-v-2)/10,
   -1/(240*P)-Q/30,
   -(3*P+4)/(24*P)+s*v/2-Q*(3*s+3*v-2)/3]
B=[-Y2/6,-7*Y2/30,-(Y0+Y2)/9,-(Y0+Y2)/15,0,-(Y0+4*Y2)/6]
ww=[S.Rational(1,12),S.Rational(1,6),S.Rational(1,6),0,S.Rational(1,60),S.Rational(2,3)]
T1=(z+w)/(z*w+1)
TT=[T1,T1*s,2*Q/s,2*Q*(1-v)/s,Q,T1/s]
proj=[(-2/(3*P),2-8/(3*P)),(-4/(3*P),S.Rational(14,5)-16/(3*P)),(S.Rational(4,3)-4/(3*P),S.Rational(4,3)-16/(3*P)),(S.Rational(4,5),S.Rational(4,5)),(-2/(15*P),-8/(15*P)),(2-16/(3*P),8-64/(3*P))]

if __name__=='__main__':
    begin=time.time();results=[]
    for label,F,src in [('Y40',Y0,0),('Y42',Y2,0),('v/s',-s*v/16,v/s),('sv',-v*(2*s-4*c*(r-t))/48,s*v),('v',-v/20,v),('1',-S.Rational(1,32),1)]:
        res=op(F)-src
        assert S.cancel(res)==0,(label,S.factor(res))
        results.append({'identity':label,'exact_residual':0});print(label,'PASS',flush=True)
    Wop=op(W)
    for k in range(6):
        start=time.time()
        res=S.cancel(op(A[k]+B[k]*L)+ww[k]*Wop/P-TT[k]+proj[k][0]*Y0+proj[k][1]*Y2)
        assert res==0,(k,S.factor(res))
        results.append({'identity':'F'+str(k+1),'exact_residual':0,'seconds':time.time()-start})
        print('F'+str(k+1),'PDE PASS',time.time()-start,flush=True)
    # Univariate alpha chart avoids an expensive bivariate polynomial gcd.
    xx,yy,AA=S.symbols('x y A') # cos(alpha),sin(alpha),alpha-pi/2
    sine3=yy*(4*xx*xx-1);cosine3=xx*(4*xx*xx-3);Y=4*xx*xx-1
    isc=(-2*AA*cosine3+sine3-P)/(36*P*yy)
    isn=(AA*cosine3/45-S.Rational(17,450)*sine3+P*(2*xx*xx-1)/40-P/72)/(P*yy)
    def da(f):return S.cancel(-yy*S.diff(f,xx)+xx*S.diff(f,yy)+S.diff(f,AA))
    def red(f):
        num=S.fraction(S.cancel(f))[0]
        return S.rem(num,yy*yy+xx*xx-1,yy)
    for label,F,src,pj in [('1/s',isc,1/yy,4*Y/(3*P)),('s',isn,yy,-8*Y/(15*P))]:
        res=red(-4*(da(da(F))+2*xx/yy*da(F))-32*F-src+pj)
        assert res==0,(label,S.factor(res))
        results.append({'identity':label,'exact_residual':0});print(label,'PDE PASS',flush=True)
        # Independent exact one-dimensional purity moment on the full sphere.
        zz=S.symbols('zz')
        expr=S.cancel((2*yy*yy*Y*F).subs({xx:(zz+1/zz)/2,yy:(zz-1/zz)/(2*I)}))
        def endpoint_moment(k,degree):
            if degree==0:return P if k==0 else (S.Integer(-1)**k-1)/(I*k)
            return 0 if k==0 else P*(S.Integer(-1)**k+1)/(2*I*k)+(S.Integer(-1)**k-1)/S.Integer(k*k)
        total=0
        for term in S.Add.make_args(S.expand(expr)):
            powers=term.as_powers_dict();k=int(powers.get(zz,0));j=int(powers.get(AA,0))
            assert j in (0,1)
            co=S.cancel(term/zz**k/AA**j)
            total+=co*endpoint_moment(k,j)
        assert S.simplify(total)==0,(label,total)
        results.append({'identity':label+' purity','exact_residual':0});print(label,'purity PASS',flush=True)
    out={'certificates':results,'count':len(results),'seconds':time.time()-begin,'peak_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    (O/'x34_pde.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS',len(results),'exact PDE certificates; peak_rss_bytes',out['peak_rss_bytes'],flush=True)
