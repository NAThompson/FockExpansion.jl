"""Fresh four-point, 12-sector spectral checks; no fitted harmonic constants."""
import mpmath as m
import json,time,resource
from pathlib import Path
from x34_closed import evaluate
O=Path(__file__).resolve().parent

def rows(name):return [[m.mpf(x) for x in ln.split()] for ln in (O/name).read_text().splitlines() if ln and not ln.startswith('#')]

def main():
    m.mp.dps=90
    low=rows('x34_spectral64.txt');high=rows('x34_spectral80.txt')
    out={'precision_dps':90,'points':[]}
    for idx,(lo,hi) in enumerate(zip(low,high)):
        start=time.time();uv=hi[2:4];vals=evaluate(*uv)
        got=[vals[an][cn] for an in ('A1','A2','A3','A4') for cn in ('log2','G/pi','pi')]
        errs=[abs(a-b) for a,b in zip(got,hi[4:])]
        refs=[abs(a-b) for a,b in zip(lo[4:],hi[4:])]
        out['points'].append({'index':idx,'u':m.nstr(uv[0],85),'v':m.nstr(uv[1],85),
            'values':{an:{cn:m.nstr(x,75) for cn,x in row.items()} for an,row in vals.items()},
            'spectral80_errors':[m.nstr(x,12) for x in errs],
            'spectral64_80_differences':[m.nstr(x,12) for x in refs],
            'seconds':time.time()-start})
        print('point',idx,'max closed-spectral80',m.nstr(max(errs),8),'max spectral64-80',m.nstr(max(refs),8),flush=True)
        assert max(errs)<m.mpf('1e-50') and max(refs)<m.mpf('1e-45')
    purity=[]
    for ln in (O/'x34_spectral80.txt').read_text().splitlines():
        if ln.startswith('# purity'):purity.extend(abs(m.mpf(x)) for x in ln.split()[3:])
    out['max_spectral_purity']=m.nstr(max(purity),12)
    out['max_spectral80_error']=m.nstr(max(m.mpf(x) for p in out['points'] for x in p['spectral80_errors']),12)
    out['max_refinement_difference']=m.nstr(max(m.mpf(x) for p in out['points'] for x in p['spectral64_80_differences']),12)
    assert max(purity)<m.mpf('1e-70')
    # Separate working-precision holdout at first point.
    uv=out['points'][0]['u'],out['points'][0]['v']
    m.mp.dps=110;hold=evaluate(*uv)
    diffs=[abs(hold[an][cn]-m.mpf(out['points'][0]['values'][an][cn])) for an in hold for cn in hold[an]]
    out['90_110_precision_holdout']=m.nstr(max(diffs),12)
    assert max(diffs)<m.mpf('1e-73')
    out['peak_rss_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    (O/'x34_checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS 48 spectral comparisons, 36 purity moments, and 12 precision holdouts.',flush=True)
    print('max spectral error',out['max_spectral80_error'],'RSS',out['peak_rss_bytes'],flush=True)

if __name__=='__main__':main()
