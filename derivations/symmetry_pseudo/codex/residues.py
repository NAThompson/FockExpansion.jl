import independent as I
import mpmath as mp
import json
mp.mp.dps=60

def residue(q1,q2,p1,p2):
    e=I.cross(q1,p1); z=I.sub(q1,q2); v=I.sub(p1,p2); m=I.cross(z,v)
    ee=I.dot(e,e); mm=I.dot(m,m); de=I.scale(I.cross(p1,v),-1); dm=I.cross(v,p1)
    da=I.add(I.scale(I.cross(de,p1),-1/ee),I.scale(I.cross(e,p1),2*I.dot(e,de)/ee**2))
    db=I.sub(I.scale(I.cross(dm,v),1/mm),I.scale(I.cross(m,v),2*I.dot(m,dm)/mm**2))
    c=[da[k]/I.dot(v,v)+db[k]/I.dot(p1,p1) for k in range(3)]+[-db[k]/I.dot(p1,p1) for k in range(3)]
    return I.scale(c,-1/mp.sqrt(I.dot(p1,p1)*I.dot(v,v)))
if __name__=='__main__':
    out=[]
    for q1,q2,p1,p2 in I.orbitdata():
        r=residue(q1,q2,p1,p2); L=I.add(I.cross(q1,p1),I.cross(q2,p2)); g=I.candidates(p1,p2,L)
        out.append({'coefficient_residue':list(map(I.encode,r)), 'candidate_residues':{k:I.encode(I.dot(r,v)) for k,v in g.items()}})
    (I.OUT/'residues.json').write_text(json.dumps(out,indent=2)+'\n')
    print('Residues at infinity computed; finite branch-point residues vanish by parity.')
    for o in out: print(o['candidate_residues'])
