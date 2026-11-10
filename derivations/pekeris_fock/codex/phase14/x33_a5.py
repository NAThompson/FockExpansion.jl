"""One-dimensional dilogarithmic integral for A5, with exact second jets.

The only project dependency is our independent x33_zonal coefficient table.
No finite differences are used inside the Feynman integral.
"""
import mpmath as m
import json,sys,time
from pathlib import Path
from x33_zonal import FNS
O=Path(__file__).resolve().parent

class Jet:
    __slots__=('x',)
    def __init__(self,x):self.x=tuple(x) if isinstance(x,(tuple,list)) else (x,0,0,0,0,0)
    def __add__(self,y):
        y=y if isinstance(y,Jet) else Jet(y)
        return Jet(tuple(a+b for a,b in zip(self.x,y.x)))
    __radd__=__add__
    def __neg__(self):return Jet(tuple(-a for a in self.x))
    def __sub__(self,y):return self+-y
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        y=y if isinstance(y,Jet) else Jet(y)
        a,ax,ay,axx,axy,ayy=self.x;b,bx,by,bxx,bxy,byy=y.x
        return Jet((a*b,ax*b+a*bx,ay*b+a*by,axx*b+2*ax*bx+a*bxx,axy*b+ax*by+ay*bx+a*bxy,ayy*b+2*ay*by+a*byy))
    __rmul__=__mul__
    def fun(self,v,df,ddf):
        _,ax,ay,axx,axy,ayy=self.x
        return Jet((v,df*ax,df*ay,df*axx+ddf*ax*ax,df*axy+ddf*ax*ay,df*ayy+ddf*ay*ay))
    def __pow__(self,n):
        if n==0:return Jet(1)
        a=self.x[0]
        return self.fun(a**n,n*a**(n-1),n*(n-1)*a**(n-2))
    def __truediv__(self,y):return self*(y**-1 if isinstance(y,Jet) else 1/m.mpf(y))
    def __rtruediv__(self,y):return self**-1*y
    def imag(self):return Jet(tuple(m.im(a) for a in self.x))

def log(a):
    if not isinstance(a,Jet):return m.log(a)
    x=a.x[0];return a.fun(m.log(x),1/x,-1/x**2)
def dilog(a):
    x=a.x[0];ll=m.log(1-x)
    return a.fun(m.polylog(2,x),-ll/x,(x/(1-x)+ll)/x**2)

def master(kind,p1,p2,u,v,power=2,omega=None):
    b=p1*p1+p2*p2; a=p1*u+p2*v
    h=(1-b if omega is None else omega)**m.mpf('.5');r=b**m.mpf('.5');d=(b-a*a)**m.mpf('.5')
    zz=r/(1+h);q=(a+1j*d)/(1+h);c=a/r
    lc=log((1+h)/2)
    fl0=lc+zz*zz/2;fl1=-zz+zz**3/3;fl2=-zz*zz/2+zz**4/4
    if kind=='inv':f0,f1=1+zz*zz,(1+zz*zz)*zz
    elif kind=='log':f0,f1=fl0,fl1
    else:f0,f1=fl0-r*fl1/2,fl1-r*(fl0+fl2)/2
    lis={1:-log(1-q),2:dilog(q)}
    H=Jet(0)
    for j,k,fn in FNS[power][kind]:
        tail=lis[k]-sum(q**ell/m.mpf(ell)**k for ell in range(1,4-j))
        H+=fn(zz)*q**j*tail
    return f0/(-32)**power+f1*2*c/(-20)**power+H.imag()*r/(4**power*zz*d)

def integrand(phi,u,v,power=2):
    # sin^2(phi), cos^2(phi) are computed separately to retain the endpoint.
    t=m.sin(phi)**2;omt=m.cos(phi)**2
    out=0
    for sig in (1,-1):
        pp=sig*t;qq=omt
        p1=Jet((pp,1,0,0,0,0));p2=Jet((qq,0,1,0,0,0))
        omega=Jet((2*t*omt,-2*pp,-2*qq,-2,0,-2))
        ii=master('inv',p1,p2,u,v,power,omega).x
        ll=master('log',p1,p2,u,v,power,omega).x
        xx=master('xlog',p1,p2,u,v,power,omega).x
        out+=-ii[0]/3+m.mpf(7)/3*ll[2]+m.mpf(5)/3*xx[5]+sig*xx[4]
    return out

def evaluate(u,v,dps=55,power=2):
    m.mp.dps=dps
    u,v=m.mpf(u),m.mpf(v)
    halfpi=m.pi/2
    calls=[0]
    def f(phi):
        near=min(abs(phi),abs(halfpi-phi))
        if near<m.mpf(10)**(-dps-8):return m.mpf(0)
        extra=max(0,int(-4*m.log10(near)))
        with m.workdps(dps+extra+15):
            val=integrand(phi,u,v,power)
        calls[0]+=1
        return +val
    result=m.sqrt(2)*(m.pi-2)/(3*m.pi**2)*m.quad(f,[0,m.pi/4,halfpi])
    return result,calls[0]

def checkjets():
    m.mp.dps=70
    from x33_zonal import zonal
    u,v=m.mpf('.31'),m.mpf('-.22'); pp,qq=m.mpf('.42'),m.mpf('.35')
    p1=Jet((pp,1,0,0,0,0));p2=Jet((qq,0,1,0,0,0))
    rows=[]
    for k in ('inv','log','xlog'):
        jj=master(k,p1,p2,u,v)
        def f(x,y):
            r=m.sqrt(x*x+y*y);return zonal(k,r,(u*x+v*y)/r)
        ref=(f(pp,qq),m.diff(lambda x:f(x,qq),pp),m.diff(lambda y:f(pp,y),qq),m.diff(lambda x:f(x,qq),pp,2),m.diff(lambda x:m.diff(lambda y:f(x,y),qq),pp),m.diff(lambda y:f(pp,y),qq,2))
        err=max(abs(a-b) for a,b in zip(jj.x,ref))
        print('jet',k,m.nstr(err,8),flush=True);assert err<m.mpf('1e-60')
        rows.append({'kind':k,'max_second_jet_error':m.nstr(err,10)})
    (O/'x33_jet_checks.json').write_text(json.dumps(rows,indent=2)+'\n')

if __name__=='__main__':
    if len(sys.argv)==1:checkjets()
    else:
        dps=int(sys.argv[1]);uu=sys.argv[2] if len(sys.argv)>2 else '0.33333333333333333333333333333333333333333333333333333333333333333333333333333333333333';vv=sys.argv[3] if len(sys.argv)>3 else '.25'
        start=time.time(); val,calls=evaluate(uu,vv,dps)
        row={'u':uu,'v':vv,'dps':dps,'power':2,'A5':m.nstr(val,dps),'calls':calls,'seconds':time.time()-start}
        print(json.dumps(row,indent=2),flush=True)
        (O/f'x33_a5_{dps}.json').write_text(json.dumps(row,indent=2)+'\n')
