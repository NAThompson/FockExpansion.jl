"""Run final certificates serially without changing the frozen result artifacts."""
from pathlib import Path
import subprocess,sys,json,hashlib,time,os,resource,re
O=Path(__file__).resolve().parent

def run(name):
    source=O/(name+'.py')
    code=source.read_text()
    # Redirect only its authored outputs to a final-verification namespace.
    for suffix in ('.json','.txt'):
        for stem in ('x34_constants','x34_moments','x34_pde','x34_checks','x34_comparison'):
            code=code.replace(stem+suffix,stem+'_final'+suffix)
    # Check/compare consume the frozen constants, not another checker's output.
    if name=='x34_compare':code=code.replace("O/'x34_constants_final.json'","O/'x34_constants.json'")
    child="import sys; sys.path.insert(0,"+repr(str(O))+"); exec(compile("+repr(code)+","+repr(str(source))+",'exec'),{'__name__':'__main__','__file__':"+repr(str(source))+"})"
    path=O/(name+'_final.txt')
    with path.open('w') as log:
        result=subprocess.run([sys.executable,'-B','-c',child],stdout=log,stderr=subprocess.STDOUT)
    print(name,'exit',result.returncode,flush=True)
    if result.returncode:print(path.read_text(),flush=True)
    assert result.returncode==0
    return {'name':name,'exit_code':result.returncode,'log':path.name}

def report_table():
    import sympy as S
    data=json.loads((O/'x34_constants.json').read_text())
    labels=('1','v','s','1/s','v/s','sv','T1','T2','T3','T4','T5','T6')
    vals={label:S.Symbol('I'+str(i)) for i,label in enumerate(labels)}
    vals['1']=-S.Rational(1,32)
    loc={'V':vals['v'],'J':vals['v']+vals['v/s'],'R':vals['s']-vals['1/s']}
    loc.update({'F'+str(k):vals['T'+str(k)] for k in range(1,7)})
    count=0
    for ln in (O/'x34_report.md').read_text().splitlines():
        if not any(ln.startswith('| '+a+' |') for a in ('A1','A2','A3','A4')):continue
        cells=[x.strip().strip('`') for x in ln.split('|')[1:-1]]
        an=cells[0]
        for cn,expr in zip(('log2','G/pi','pi'),cells[1:]):
            actual=S.sympify(expr,locals=loc)
            expected=sum(S.Rational(co)*vals[bn] for bn,co in data['inverse_rows'][an][cn].items())
            assert S.expand(actual-expected)==0,(an,cn,actual-expected)
            count+=1
    assert count==12
    print('report table: 12/12 exact matches',flush=True)
    return count

if __name__=='__main__':
    start=time.time()
    results=[run(name) for name in ('x34_constants','x34_moments','x34_pde','x34_check','x34_compare')]
    table=report_table()
    # Independence freeze files must still match their recorded hashes.
    count=0
    for ln in (O/'x34_independent.md').read_text().splitlines():
        if not ln.startswith('- `'):continue
        name=ln.split('`')[1];expected=ln.rsplit(' ',1)[1]
        assert hashlib.sha256((O/name).read_bytes()).hexdigest()==expected,name
        count+=1
    assert count==9
    print('independence freeze: 9/9 hashes unchanged',flush=True)
    out={'serial_runs':results,'report_table_matches':table,'frozen_hashes_verified':count,'seconds':time.time()-start,'wrapper_child_peak_rss_bytes':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'main_integral_requirement':'OPEN; final verifier covers constant sectors only'}
    (O/'x34_verification.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS final verification; complete A1..A4 integral requirement remains OPEN.',flush=True)
