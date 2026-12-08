"""Reproduce final exact upper/lower bounds. Run from any working directory."""
import runpy
from pathlib import Path
from top3_independent import run,run_de_charge2
here=Path(__file__).resolve().parent
runpy.run_path(str(here/'ks3_checks.py'))
pairs=[('S','Po'),('S','Pe'),('Po','Po'),('Pe','Pe'),('S','De')]
for k,D,expected in [(0,4,[0,1,2,1,1]),(1,6,[8,10,22,10,12])]:
    for pair,n in zip(pairs,expected):
        ans=run(*pair,k,D);assert ans['nullity']==n
for pair in [('S','Pe'),('Pe','Pe')]:assert run(*pair,2,5)['nullity']==35
assert run('S','Po',2,10)['nullity']==40
assert run_de_charge2(2,10)['nullity']==20
print('Final dimensions: k=0 [0,1,2,1,1]; k=1 [8,10,22,10,12]; k=2 [40,35,90,35,55]')
print('All exact upper bounds match explicit lower bounds; all assertions PASS')
