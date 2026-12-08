import time
from jet_search import run
cases=[('Z1',(2,0,0,-3)),('Z1Z2',(2,3,0,-3)),('lambda',(0,0,1,-3)),
       ('helium',(2,2,1,-3)),('generic',(2,3,5,-7)),('helium_E0',(2,2,1,0)),('generic_E0',(2,3,5,0))]
start=time.time()
for name,c in cases:
    for target in ('Po','Pe','De'):
        for n,D in ((1,6),(2,8)):
            print('CASE',name,flush=True)
            run(target,'S',n,D,65521,c)
print('TOTAL_SECONDS',time.time()-start,flush=True)
