import independent as I
import mpmath as m
m.mp.dps=40
q1,q2,p1,p2=I.orbitdata()[0]
t=m.mpc('.3','.2')
def ab(t):
 x=I.add(q1,I.scale(p1,t)); z=I.add(I.sub(q1,q2),I.scale(I.sub(p1,p2),t)); e=I.cross(q1,p1); h=I.cross(I.sub(q1,q2),I.sub(p1,p2));
 a=I.scale(I.cross(e,x),-1/(I.dot(e,e)*m.sqrt(I.dot(x,x)))); b=I.scale(I.cross(h,z),1/(I.dot(h,h)*m.sqrt(I.dot(z,z)))); return a,b
C,Q=I.coefficients(q1,q2,p1,p2,t)
print('energy local',I.dot(C,p1+p2)/m.sqrt(Q),m.diff(lambda t:-I.dot(*ab(t)),t))
for n in [128,256,512,1024]:
 r,sh=I.periods(q1,q2,p1,p2,n);print(n,sh,r[0][0],I.dot(r[0],p1+p2))
