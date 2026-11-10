"""Pure zonal inverses (Lambda^2-32)^+ and its square, exact Li1/Li2 form.

Independent derivation from the Chebyshev generating function. The n=3
resonance is omitted termwise; low modes are retained explicitly.
"""
from pathlib import Path
import json
import sympy as S
import mpmath as m
O=Path(__file__).resolve().parent
n,z=S.symbols('n z'); rho=2*z/(1+z*z)
AA={
 'inv':1+z*z,
 'log':-1/(n-1)+z*z/(n+1),
}
AA['xlog']=S.cancel(AA['log']-rho/2*(AA['log'].subs(n,n-1)/z+z*AA['log'].subs(n,n+1)))

def tables(power):
    out={}
    for kind,A in AA.items():
        R=S.cancel(A/(n*n-9)**power)
        terms=[]; recon=0
        for j in range(-3,4):
            rr=S.cancel(R*(n-j)**power)
            if S.denom(rr.subs(n,j))==0: continue
            for k in range(power,0,-1):
                c=S.factor(S.diff(rr,n,power-k).subs(n,j)/S.factorial(power-k))
                if c:
                    terms.append((j,k,c));recon+=c/(n-j)**k
        assert S.cancel(R-recon)==0,(kind,power)
        out[kind]=terms
    return out
TAB={p:tables(p) for p in (1,2)}
FNS={p:{kind:[(j,k,S.lambdify(z,c,'mpmath')) for j,k,c in ts] for kind,ts in tab.items()} for p,tab in TAB.items()}

def zonal(kind, r, c, power=2):
    h=m.sqrt(1-r*r);zz=r/(1+h); ss=m.sqrt(1-c*c)
    q=zz*m.mpc(c,ss)
    L=m.log((1+h)/2)
    fl0=L+zz*zz/2;fl1=-zz+zz**3/3;fl2=-zz*zz/2+zz**4/4
    if kind=='inv': f0,f1=1+zz*zz,(1+zz*zz)*zz
    elif kind=='log': f0,f1=fl0,fl1
    else:f0,f1=fl0-r*fl1/2,fl1-r*(fl0+fl2)/2
    polys=[0]
    # Cache small powers and truncated Li_k tails.
    LIs={1:-m.log(1-q),2:m.polylog(2,q)}
    H=0
    for j,k,fn in FNS[power][kind]:
        tail=LIs[k]-sum(q**ell/m.mpf(ell)**k for ell in range(1,4-j))
        H+=fn(zz)*q**j*tail
    return f0/(-32)**power+f1*2*c/(-20)**power+m.im(H)/(4**power*zz*ss)

def fcoef(kind,r,mm):
    h=m.sqrt(1-r*r);zz=r/(1+h);lc=m.log((1+h)/2)
    def logcoef(jj):
        if jj<0:return 0
        return lc+zz*zz/2 if jj==0 else -zz**jj/jj+zz**(jj+2)/(jj+2)
    if kind=='inv':return (1+zz*zz)*zz**mm
    if kind=='log':return logcoef(mm)
    return logcoef(mm)-r/2*(logcoef(mm-1)+logcoef(mm+1))

def chebsum(kind,r,c,power,N=650):
    out=0;um1=0;um=1
    for mm in range(N):
        if mm!=2:out+=fcoef(kind,r,mm)*um/(4*mm*(mm+2)-32)**power
        um1,um=um,2*c*um-um1
    return out

def check():
    m.mp.dps=90
    checks=[]
    for r,c in [(m.mpf('0.51'),m.mpf('0.23')),(m.mpf('0.88'),m.mpf('-0.37'))]:
        for kind in AA:
            f=lambda cc:zonal(kind,r,cc,2)
            val=f(c); err=abs(val-chebsum(kind,r,c,2))
            # Analytically differentiated Li2 formula via mpmath automatic
            # arbitrary-precision derivatives, without spectral substitution.
            df=m.diff(f,c);ddf=m.diff(f,c,2)
            pde=-4*((1-c*c)*ddf-3*c*df)-32*val-zonal(kind,r,c,1)
            row={'rho':str(r),'c':str(c),'kind':kind,'series_error':m.nstr(err,8),'pde_error':m.nstr(abs(pde),8)}
            print(row,flush=True);checks.append(row)
            assert err<m.mpf('1e-80') and abs(pde)<m.mpf('1e-80')
    encoded={str(p):{kind:[[j,k,str(c)] for j,k,c in ts] for kind,ts in tab.items()} for p,tab in TAB.items()}
    (O/'x33_zonal_tables.json').write_text(json.dumps(encoded,indent=2)+'\n')
    (O/'x33_zonal_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
if __name__=='__main__':check()
