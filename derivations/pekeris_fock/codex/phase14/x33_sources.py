"""Exact rational classical source rows and sufficient source alphabet.
This does not identify the answer alphabet after Green inversion.
"""
import sympy as S
import json
from pathlib import Path
O=Path(__file__).resolve().parent
t,q,Z=S.symbols('t q Z');rt=S.sqrt(2);pi=S.pi;I=S.I;G,lg2=S.symbols('G log2')
sig=(t+1/t)/rt;delta=I*(t-1/t)/rt
r1=(sig+delta)/2;r2=(sig-delta)/2
x=(q+1/q)/rt;hh=I*(q-1/q)/rt
sa=(t*t+t**-2)/2;v=-(q*q+q**-2)/2
atoms=['L(w+ -pi/4)','L(w+)','L(w+ +pi/4)','T(w+)','L(w- -pi/4)','L(w-)','L(w- +pi/4)','T(w-)','L(p/2)','L(alpha/2)','L((pi-alpha)/2)','log(2cos(w+))','log(2cos(w-))','a','p','a^2','p^2','1']
row=[S.Integer(0)]*18

def K(mm,d,s,x,h):
    for _ in range(mm%4):d,s=-s,d
    return Z*(d*(-9*s*s+6*s*x+8*x*x-8)-h*(5-2*x*x))/(144*pi)-Z*Z*5*(x*x-1)*(d+h)/(32*pi)
def N(mm,d,s,x,h):
    nu=x*x-s*s if mm in (0,2) else 9*s*s+x*x-2+(-8 if mm==1 else 8)*s*h
    return d*nu/(36*pi)
for idx,sign in enumerate((1,-1)):
    h=sign*hh
    for j,mm in enumerate((-1,0,1,2)):
        row[idx*4+j]=(4 if mm!=2 else -4)*(K(mm,delta,sig,x,h)+Z*Z*N(mm,delta,sig,x,h))
    row[11+idx]=Z*(7*sig*delta*h+9*sig**3+8*sig*x*x-26*sig+10*x**3-12*x)/72+Z*Z*sig*(137*delta*h+64*sig*sig-154*x*x+26)/288
row[8]=-hh*(Z*(2*x*x-5)/(9*pi)-5*Z*Z*(x*x-1)/(2*pi))/2
row[9]=2*Z*Z*r2*(8*r2*r2+x*x-5)/(9*pi)
row[10]=2*Z*Z*r1*(8*r1*r1+x*x-5)/(9*pi)
row[15]=Z*x*(2*x*x+1)/(144*pi)-5*Z*Z*x*(x*x-1)/(32*pi)
row[13]=7*Z*x*delta*sig/144+Z*Z*(x*delta*sig/64+delta*(x*x-1)/(9*pi))
row[16]=Z*Z*sig*(4*sig*sig+x*x-9)/(36*pi)
row[14]=-Z*hh*(5*x*x-4)/(36*pi)+Z*Z*sig*x*hh/(18*pi)
e0=x*(3-2*x*x)/72
e1=-x*(5*x*x-6)*(lg2+4*G/pi)/72-pi*x*(1-x*x)/36+x*(91*x*x-106)/(144*pi)+(4*sig**3+4*sig*sig*x-32*sig*x*x+4*sig-27*x**3+26*x)/288
e2=-sig*(1-x*x)*(lg2+4*G/pi)/12+53*sig*(1-x*x)/(72*pi)+pi*(16*sig**3-4*sig*x*x-28*sig-45*x**3+45*x)/576-(503*sig**3-375*sig*sig*x+384*sig*x*x-1212*sig-656*x**3+960*x)/864
e3=-sig*(5*sig*sig-3)/36
row[17]=e0+Z*e1+Z*Z*e2+Z**3*e3
rows={}
for label,mult,j in [('D1',1,1),('D2',1,2),('A1_source',1/x,1),('A2_source',2*sig/sa,1),('A3_source',1/x,2),('A4_source',2*sig/sa,2)]:
    rr=[S.factor(S.cancel(S.expand(aa).coeff(Z,j)*mult)) for aa in row]
    rows[label]=[str(aa) for aa in rr]
letters=[t,q]
for root in (1,-1,I,-I):letters += [1-root*t*q,t-root*q]
letters += [1-q,1+q]
for root in ((1+I)/rt,(1-I)/rt,(-1+I)/rt,(-1-I)/rt):letters.append(t-root)
coeff_extra=[q-I,q+I]
wedges=[]
for ii,aa in enumerate(letters):
    for jj in range(ii+1,len(letters)):
        bb=letters[jj]
        w=S.factor(S.cancel((S.diff(aa,t)*S.diff(bb,q)-S.diff(aa,q)*S.diff(bb,t))/(aa*bb)))
        if w:wedges.append([ii,jj,str(w)])
out={'chart':{'t':'exp(i*(alpha-pi/2)/2)','q':'exp(i*(beta-pi)/2)','beta':'acos(sin(alpha)*cos(theta))'},'atoms':atoms,'rows':rows,'source_symbol_letters':[str(x) for x in letters],'additional_coefficient_poles':[str(x) for x in coeff_extra],'wedge_dt_dq':wedges,'integrability_weight3':'For each k, sum_ij c_ijk Omega_ij=0; for each i, sum_jk c_ijk Omega_jk=0, with antisymmetric Omega from wedge_dt_dq. These characterize constant-coefficient integrable weight-three symbols on this source alphabet, not the unknown inverse.'}
(O/'x33_sources.json').write_text(json.dumps(out,indent=2)+'\n')
print('18-state exact rows exported for D1,D2 and all four Coulomb products.',flush=True)
print('Source symbol letters:',len(letters),'additional coefficient-pole letters:',len(coeff_extra),'nonzero wedges:',len(wedges),flush=True)
