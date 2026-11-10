"""Post-freeze comparison with the available Claude16 symbolic source rows.
Executes only alg.py's algebraic prefix; excludes the pickle-writing tail.
Never imports or writes a Claude-owned artifact.
"""
import sympy as S
import ast,json,hashlib,time
from pathlib import Path
O=Path(__file__).resolve().parent
root=O.parent.parent
freeze=O/'x34_independent.md'
assert freeze.exists()
path=root/'claude16/alg.py'
if not path.exists():
    out={'status':'No Claude16 algebraic source artifact available.'}
else:
    source=path.read_text();tree=ast.parse(source)
    # End before the import-pickle statement and its subsequent write.
    keep=[]
    for node in tree.body:
        if isinstance(node,ast.Import) and any(alias.name=='pickle' for alias in node.names):break
        keep.append(node)
    ns={'__name__':'x34_readonly_compare','print':lambda *a,**k:None}
    exec(compile(ast.Module(body=keep,type_ignores=[]),str(path),'exec'),ns)
    data=json.loads((O/'x34_constants.json').read_text())
    names={'1':'ONE','v':'V','s':'S','1/s':'IS','v/s':'VS','sv':'SV'}
    rows=[]
    for an,vn,j in [('A1','V0',1),('A2','V1',1),('A3','V0',2),('A4','V1',2)]:
        e=S.expand(ns['out'][vn,j]);PI=ns['PI'];L2=ns['L2'];GC=ns['GC']
        cparts={'log2':e.coeff(L2),'G/pi':e.coeff(GC)*PI,'pi':e.subs({L2:0,GC:0}).coeff(PI,1)}
        for cn,rr in data['inverse_rows'][an].items():
            own=sum(S.Rational(co)*ns[names.get(bn,bn)] for bn,co in rr.items())
            residual=S.cancel(own-cparts[cn])
            assert residual==0,(an,cn,residual)
            rows.append({'target':an,'sector':cn,'exact_residual':0})
    out={'comparison_time':time.strftime('%Y-%m-%d %H:%M:%S %Z'),'freeze_sha256':hashlib.sha256(freeze.read_bytes()).hexdigest(),'alg_py_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'mode':'Only alg.py symbolic prefix before import pickle was executed. Claude files never written.','status':'CO-SIGN all twelve algebraic constant-source rows. No completed A1..A4 integral artifact or NOTES existed on first post-freeze inspection.','rows':rows,'not_cosigned':'vs.py/vs.wl contain variation-of-parameters/DSolve probes, without a saved completed verification. The v/s inverse is independently proved in x34_pde.py.'}
(O/'x34_comparison.json').write_text(json.dumps(out,indent=2)+'\n')
print(out['status'],flush=True)
