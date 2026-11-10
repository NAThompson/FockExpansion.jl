"""Explicit pure closed forms for the twelve solvable constant sectors.
All coefficients are rational; Y4 constants have exact proofs in x34_moments.py.
"""
from pathlib import Path
import json
import mpmath as m
O=Path(__file__).resolve().parent
DATA=json.loads((O/'x34_constants.json').read_text())

def L(x):
    return m.mpf(0) if x==0 else x*m.log(abs(2*m.sin(x)))+m.clsin(2,2*x)/2

def T(x):return -x*m.log(abs(2*m.cos(x)))+m.clsin(2,m.pi-2*x)/2

def up(x):return 4*(L(x)-T(x)-L(x+m.pi/4)-L(x-m.pi/4))

def basis(u,v):
    u,v=m.mpf(u),m.mpf(v);a=m.acos(u);b=m.acos(v)
    s=m.sqrt(1-u*u);Q=m.sqrt(1+s)*m.sqrt(1-v)
    y0=4*u*u-1;y2=(3*v*v-s*s)/2
    ell=m.log(m.sqrt(1+s)+m.sqrt(1-v))
    ph=(a-b)/4+m.pi/8;et=(a+b)/4-3*m.pi/8
    g=m.sqrt(1-v*v)
    W=u*v*(up(ph)+up(et))+4*v*g*(ph-et)-4*s*u*(ph+et)
    P=m.pi;G=m.catalan
    aa=[-(3*P+10)/(864*P),-(15*P+44)/(864*P),(-58-17*P+96*G)/(432*P),(-360-91*P+480*G)/(3600*P),-(15*P+37)/(10800*P),(-22-9*P+36*G)/(108*P)]
    bb=[(-92-27*P+144*G)/(432*P),(-3280-1053*P+5040*G)/(10800*P),(-44-13*P+48*G)/(216*P),(120+67*P+240*G)/(1800*P),-(15*P+37)/(2700*P),(-22-9*P+36*G)/(27*P)]
    A=[-(P+1)/(48*P)+s*v/8-Q*(s+3*v)/12,
       -(7*P+10)/(240*P)+7*s*v/40-Q*(13*s+21*v-6)/60,
       -(P+1)/(24*P)+s*v/12-Q*(3*s+v-2)/6,
       -m.mpf(1)/40+s*v/20-Q*(3*s-v-2)/10,
       -1/(240*P)-Q/30,
       -(3*P+4)/(24*P)+s*v/2-Q*(3*s+3*v-2)/3]
    B=[-y2/6,-7*y2/30,-(y0+y2)/9,-(y0+y2)/15,0,-(y0+4*y2)/6]
    ww=[m.mpf(1)/12,m.mpf(1)/6,m.mpf(1)/6,0,m.mpf(1)/60,m.mpf(2)/3]
    f=[ax+bx*ell+wx*W/P+ah*y0+bh*y2 for ax,bx,wx,ah,bh in zip(A,B,ww,aa,bb)]
    isin=((a-P/2)*m.cos(3*a)/45-17*m.sin(3*a)/450+P*m.cos(2*a)/40-P/72)/(P*s)
    icsc=(-2*(a-P/2)*m.cos(3*a)+m.sin(3*a)-P)/(36*P*s)
    return {'1':-m.mpf(1)/32,'v':-v/20,'s':isin,'1/s':icsc,'sv':-v*(2*s+u*(P-2*a))/48,'v/s':-s*v/16,**{'T'+str(i+1):fi for i,fi in enumerate(f)}}

def rational(q):
    if '/' in q:
        a,b=q.split('/');return m.mpf(a)/m.mpf(b)
    return m.mpf(q)

def evaluate(u,v):
    bb=basis(u,v)
    return {an:{cn:sum(rational(co)*bb[bn] for bn,co in rr.items()) for cn,rr in ar.items()} for an,ar in DATA['inverse_rows'].items()}
