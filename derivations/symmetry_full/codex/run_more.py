from jet_search import run
import time
start=time.time()
cases=[('Z1',(2,0,0,-3)),('Z1Z2',(2,3,0,-3)),('lambda',(0,0,1,-3)),
       ('helium',(2,2,1,-3)),('generic',(2,3,5,-7)),('helium_E0',(2,2,1,0)),('generic_E0',(2,3,5,0))]
for name,c in cases:
    for sec in ('Po','Pe'):
        for n,D in ((1,6),(2,7)):
            print('CASE',name,flush=True);run(sec,sec,n,D,65521,c)
for sec,source in [('Po','Pe'),('Pe','Po')]:
    for n,D in ((1,6),(2,7)):
        print('CASE helium_cross',flush=True);run(sec,source,n,D,65521,(2,2,1,-3))
print('TOTAL_SECONDS',time.time()-start,flush=True)
