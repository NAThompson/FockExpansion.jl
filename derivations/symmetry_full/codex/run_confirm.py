from jet_search import run
import time
start=time.time()
for name,c in [('helium',(2,2,1,-3)),('generic',(2,3,5,-7)),('helium_E0',(2,2,1,0)),('generic_E0',(2,3,5,0))]:
    for sec in ('Po','Pe','De'):
        print('CASE',name,flush=True);run(sec,'S',2,8,65519,c)
print('TOTAL_SECONDS',time.time()-start,flush=True)
