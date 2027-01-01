"""Exact bracketing of the finite tangency at sigma=1/4, h=1/100.
Uses three separate connections at a single rational delta below the merger.
Both polynomial bases are checked. No sampling and no floating point.
The curvature and parameter bounds follow from the proof of Theorem 2.1.
Run verify.py --all from the root of the companion files for all checks.
"""
from fractions import Fraction as F
import json,sys
from pathlib import Path
import polynomial
import independent
dlo=F('.1351408196836393267172732')
rad=F(1,10**12)
ymid=F('.382514714091985')
dhi=dlo+2*rad**2
s=F(1,4);h=F(1,100);q=1-s;b=q-h

def cases():
    return [('minus',1,ymid-rad),('center',-1,ymid),('plus',1,ymid+rad)]

def a(d):return h*(s*b-h*d)/(h+s*b)
def p(d,y):return a(d)*b/h-h*y*y/s

def interval(label,left,right,digits):
    def dec(k):
        v=str(k).zfill(digits+1)
        return v[:-digits]+'.'+v[-digits:]
    if not 0<left<right:raise ArithmeticError(label)
    print(label,dec(int(left*10**digits)),dec(-((-right*10**digits)//1)))

def check(file='fold.json'):
    cert=json.loads(Path(__file__).with_name(file).read_text(encoding='utf8'))
    if not (0<ymid-rad<ymid+rad<F(1,2) and F(1,8)<dlo<dhi<F(1,6)):
        raise ArithmeticError('parameters')
    for name,side,y in cases():
        point=p(dlo,y)
        A=a(dlo)+point
        r=b-q*point/A
        m=q*point*(1+s/A)/(A+r)
        alpha=A/r
        data=cert[name]
        x1,x2=polynomial.verify_reaction(m,alpha,s,side,data,F(1,10**28),F(1,10**28))
        print('PASS',name,'P' if side>0 else 'L','margins >=',int(x1*10**28),int(x2*10**28),'times 10^-28')
        # Recompute the scaled reactions independently from y and delta.
        AA=q-h*(1+dlo)/(s+h)-h*y*y/s
        rr=h*h*y*y/(s*AA)
        mm=1+(h*(dlo+y*y)-(1+s)*rr)/(AA+rr)
        if not (AA==A and rr==r and mm==m):raise ArithmeticError('coordinate conversion')
        independent.waveform_reaction(name,data,side,mm,AA/rr,s)
    # At dlo the signs P,L,P trap the entire negative set strictly inside.
    # The linear interpolation error is at most 3 rad^2/2. H_delta > .99.
    if F(99,100)*(dhi-dlo)<=F(3,2)*rad**2:raise ArithmeticError('interpolation bound')
    interval('delta_c',dlo,dhi,25)
    interval('y_c',ymid-rad,ymid+rad,15)
    interval('a_c',a(dhi),a(dlo),29)
    interval('p_c',p(dhi,ymid+rad),p(dlo,ymid-rad),17)
    print('PASS interior change and two-sided bracket for the fold.')
if __name__=='__main__':check(*sys.argv[1:])
