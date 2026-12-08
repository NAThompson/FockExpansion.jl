from jet_search import run
import time
start=time.time()
for name,c in [('Z1',(2,0,0,-3)),('Z1Z2',(2,3,0,-3)),('lambda',(0,0,1,-3)),('helium',(2,2,1,-3)),('generic',(2,3,5,-7)),('helium_E0',(2,2,1,0)),('generic_E0',(2,3,5,0))]:
    print('CASE',name,flush=True);run('Pe','S',3,9,65521,c)
print('TOTAL_SECONDS',time.time()-start,flush=True)
