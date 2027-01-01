"""Run arithmetic checks from an unpacked copy. No network access or writes.

python -B verify.py
python -B verify.py --all     # with optional symbolic checks
"""
import argparse
import csv
from fractions import Fraction as F
import io
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent

def run(name,*args,symbolic=False,short=False):
    path=ROOT/name
    flags=['-B'] if symbolic else ['-E','-S','-B']
    print('Running',name,*args,flush=True)
    result=subprocess.run([sys.executable,*flags,str(path),*args],
                          cwd=path.parent,stdout=subprocess.PIPE,encoding='utf-8',check=True)
    if not short: print(result.stdout.rstrip(),flush=True)
    return result.stdout

def rows(text):
    return [tuple(F(n) for n in row) for row in list(csv.reader(io.StringIO(text)))[1:] if row]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--all',action='store_true',help='run optional SymPy checks')
    parser.add_argument('--brief',action='store_true',help='skip optional full chart recomputation')
    parser.add_argument('--tex',type=Path,help='also compare chart and table entries with the supplied main.tex')
    opts=parser.parse_args()
    run('reported.py',*([str(opts.tex.resolve())] if opts.tex else []))
    for name in ['speed/polynomial.py','speed/independent.py','speed/speed.py',
                 'speed/endpoint.py','speed/fold.py','uniform/check.py','standing/window.py','standing/intervals.py',
                 'standing/certify.py','standing/regression.py','standing/cross.py','ordering.py']:
        run(name)
    txt=run('standing/enclose.py','--order','24')
    decimals=[s for s in txt.replace('[',' ').replace(']',' ').replace(',',' ').split()
              if s.startswith('0.6986322')]
    if len(decimals)!=2 or not (F('.698632298174218858601615935770')<F(decimals[0])<
                               F(decimals[1])<F('.698632298174218858601615935771')):
        raise ArithmeticError('solver vs printed interval')
    print('PASS  order-24 solver within the printed standing-wave interval',flush=True)
    if not opts.brief:
        orig=rows((ROOT/'guide/points.csv').read_text(encoding='utf-8-sig'))
        fresh=rows(run('standing/cross.py','--points',short=True))
        if not (len(orig)==40 and orig==fresh):
            raise ArithmeticError('chart rows do not match')
        for i,(p,a,b) in enumerate(orig,1):
            if p!=F(i,10000) or b-a!=1 or a*b<=0:
                raise ArithmeticError('chart enclosure')
        print('PASS  all 40 chart rows, endpoints and width',flush=True)
    if opts.all:
        for name in ['uniform/identities.py','standing/symbolic.py','spacing.py']:run(name,symbolic=True)
        run('ordering.py','--symbolic',symbolic=True)
    print('PASS  requested arithmetic checks. The analytic proof is not machine-verified.')

if __name__=='__main__':main()
