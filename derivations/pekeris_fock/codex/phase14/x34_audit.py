"""Append-only / ownership / input audit for the authorized TASK34 outputs."""
from pathlib import Path
import json,hashlib,time,sys
O=Path(__file__).resolve().parent;root=O.parent.parent
sha=lambda b:hashlib.sha256(b).hexdigest()
b=json.loads((O/'x34_baseline.json').read_text())
changed=[];missing=[]
for name,expected in b['files'].items():
    p=root/name
    if not p.exists():missing.append(name)
    elif sha(p.read_bytes())!=expected and name!='COLLAB.md':changed.append(name)
# Never mistake other agents' changes or the live transcript for our authorship.
new=[]
for p in root.rglob('*'):
    if not p.is_file() or '.git' in p.parts or 'claude16' in p.parts:continue
    name=str(p.relative_to(root))
    if name not in b['files'] and not (p.parent==O and p.name.startswith('x34_')):new.append(name)
collab=root/'COLLAB.md';raw=collab.read_bytes()
assert sha(raw[:b['collab_bytes']])==b['collab_sha256'],'COLLAB initial prefix changed'
append=O/'x34_append_audit.json'
if '--append' in sys.argv:
    assert not append.exists(),'refuse duplicate COLLAB append'
    entry=(O/'x34_collab_entry.md').read_bytes()
    pre=collab.read_bytes()
    assert pre.count(b'### Codex TASK 34 ')==0,'TASK34 entry already present'
    with collab.open('ab') as f:f.write(entry)
    after=collab.read_bytes()
    assert after==pre+entry
    append.write_text(json.dumps({'pre_bytes':len(pre),'pre_sha256':sha(pre),'entry_bytes':len(entry),'entry_sha256':sha(entry),'post_bytes':len(after),'post_sha256':sha(after)},indent=2)+'\n')
    print('PASS one append-only COLLAB entry',flush=True)
else:
    assert append.exists(),'append audit missing'
    aa=json.loads(append.read_text());entry=(O/'x34_collab_entry.md').read_bytes();raw=collab.read_bytes()
    assert sha(raw[:aa['pre_bytes']])==aa['pre_sha256']
    assert raw[aa['pre_bytes']:aa['post_bytes']]==entry
    assert raw.count(b'### Codex TASK 34 ')==1
    assert sha(entry)==aa['entry_sha256']
    authored=sorted(p for p in O.glob('x34_*') if p.is_file() and p.name not in ('x34_manifest.json','x34_audit.json','x34_audit.txt'))
    man={p.name:{'bytes':p.stat().st_size,'sha256':sha(p.read_bytes())} for p in authored}
    (O/'x34_manifest.json').write_text(json.dumps(man,indent=2)+'\n')
    elapsed=time.time()-b['start_unix'];assert elapsed<4*3600
    out={'COLLAB_initial_prefix_preserved':True,'own_entry_count':1,'own_append_preserved':True,'authored_inventory_files':len(man),'elapsed_seconds':elapsed,'changed_existing_outside_own_prefix':changed,'missing_baseline_files':missing,'new_outside_own_prefix_excluding_claude16':new,'classification':'Outside-prefix changes are concurrent/runner observations, not edits performed by this task. All task-authored outputs are inventoried x34_* files and the one COLLAB append.','main_requirement':'OPEN'}
    (O/'x34_audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS COLLAB prefixes and sole own append; inventoried',len(man),'x34 files; elapsed minutes',round(elapsed/60,2),flush=True)
    print('Outside-prefix observations:',changed,missing,new,flush=True)
