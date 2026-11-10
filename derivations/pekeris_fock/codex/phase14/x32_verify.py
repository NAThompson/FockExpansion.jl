"""Audit saved fresh runs, PSLQ caps, and independent Claude comparisons.

Needs mpmath; does not import or execute any Claude code.
"""
import hashlib,json,re
from pathlib import Path
from mpmath import mp
mp.dps=330
ROOT=Path(__file__).resolve().parent
BASE=ROOT.parent.parent

def parse_values(txt):
    return {k:mp.mpf(v) for k,v in re.findall(r'(c[02]_[123]|shift[02]) = ([^\n]+)',txt)}

log=(ROOT/'x32_check_full.txt').read_text()
blocks=re.split(r'n=(\d+) bits=\d+\n',log)
samples={int(blocks[i]):parse_values(blocks[i+1]) for i in range(1,len(blocks),2)}
assert set(samples)=={192,224}
P=mp.pi; G=mp.catalan; L=mp.log(2); T=mp.zeta(3)
forms={
 'c0_1':(206-71*P-2*P**2)/(8640*P),
 'c2_1':(416-152*P-8*P**2+9*P**3)/(8640*P),
 'c0_2':(-31664+7072*P-400*P**2-120*P**3+45*P**4-6720*P*L+1920*P**2*L+26880*G-5760*P*G+8400*T)/(129600*P**2),
 'c2_2':(-13432+1956*P+535*P**2-90*P**3-45*P**4-3360*P*L+960*P**2*L+13440*G-2880*P*G+4200*T)/(16200*P**2),
 'c0_3':(88-84*P+3*P**3+48*P*G-42*T)/(2160*P),
 'c2_3':(3668-2454*P+144*P**2+15*P**3+1728*P*L-2304*G+240*P*G-210*T)/(10800*P),
 'shift0':(-638+99*P+110*P**2+1200*G-600*P*G)/(16200*P**2),
 'shift2':(-1238+219*P+200*P**2+1200*G-600*P*G)/(4050*P**2),
}
max_difference=max(abs(samples[192][k]-samples[224][k]) for k in forms)
assert max_difference<mp.mpf('1e-295')
results={}
for k,x in forms.items():
    error=abs(samples[224][k]-x)
    assert error<mp.mpf('1e-300'),(k,error)
    results[k]=dict(value=str(samples[224][k]),rounded_70_digits=mp.nstr(samples[224][k],70),formula_absolute_error=str(error),status='CONJ closed form / VERIFIED numerical value')

cap_checks=[]
for file in ('x32_pslq.json','x32_pslq_extended.json','x32_shifts_pslq.json'):
    records=json.loads((ROOT/file).read_text())
    for rec in records:
        relation=rec['relation']
        if relation is None: continue
        n=len(relation); digits=rec['digits']
        bound=rec.get('maxcoeff',10**int((digits-10)//n))
        search_cap=n*mp.log10(bound)
        relation_cap=n*mp.log10(max(map(abs,relation)))
        assert search_cap<=digits-10
        assert relation_cap<=digits-10
        cap_checks.append(dict(file=file,key=rec['key'],n=n,declared_bound=bound,search_cap=str(search_cap),relation_cap=str(relation_cap),supported_digits=digits))
extended=json.loads((ROOT/'x32_pslq_extended.json').read_text())
assert next(r for r in extended if r['key']=='positive')['relation'][0]!=0
assert all(json.loads((ROOT/'x32_symbolic.json').read_text()).values())
assert 'PASS:' in log
assert 'PASS:' in (ROOT/'x32_sourcecheck.txt').read_text()

comparisons={}
for file in sorted((BASE/'claude12').glob('spec_*.log')):
    txt=file.read_text()
    vals={f'c{l}_{j}':mp.mpf(v) for l,j,v in re.findall(r'c41 l=([02]) Z\^([123]) ([^\n]+)',txt)}
    if len(vals)!=6: continue
    errors={k:abs(samples[224][k]-x) for k,x in vals.items()}
    comparisons[str(file.relative_to(BASE))]=dict(max_absolute_difference=str(max(errors.values())),minimum_absolute_decimal_agreement=str(-mp.log10(max(errors.values()))),per_coefficient_errors={k:str(v) for k,v in errors.items()},sha256=hashlib.sha256(file.read_bytes()).hexdigest())
assert any(mp.mpf(v['minimum_absolute_decimal_agreement'])>130 for v in comparisons.values())

input_files=[BASE/'codex/TASK_codex_32.md',BASE.parent.parent/'src/FockExpansion.jl',BASE.parent.parent/'src/fourth_order.jl']
output=dict(status='Six closed-form CONJECTURES; numerical values VERIFIED; auxiliary kernel identities PROVED by exact algebra',
            results=results,refinement_max_absolute_difference=str(max_difference),
            full_check_peak_resident_bytes=int(re.findall(r'peak resident bytes = (\d+)',log)[-1]),
            cap_checks=cap_checks,positive_control='PASS',symbolic_checks='PASS',source_and_legacy_precision_checks='PASS',
            claude_comparisons=comparisons,
            input_sha256={str(f.relative_to(BASE.parent.parent)):hashlib.sha256(f.read_bytes()).hexdigest() for f in input_files})
(ROOT/'x32_results.json').write_text(json.dumps(output,indent=2)+'\n')
print('PASS: all eight formulas independently evaluated with mpmath; all errors < 1e-300')
print('Refinement max difference:',mp.nstr(max_difference,8))
print('PSLQ caps and positive control: PASS')
for file,comparison in comparisons.items():
    print(file,'absolute decimal agreement >=',mp.nstr(mp.mpf(comparison['minimum_absolute_decimal_agreement']),8))
print('Peak resident bytes:',output['full_check_peak_resident_bytes'])
for key,rec in results.items():print(key,rec['rounded_70_digits'])
