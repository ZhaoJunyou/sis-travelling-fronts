"""Reproducible rational tests for the side of 8/9.
Run from this directory with python -S -B regression.py. Python 3.9+.
All comparisons use exact fractions or outward boxes. Floats are for display.
"""
from fractions import Fraction as F
from enclose import enclose
from intervals import B, D
from certify import L,U

def require(t,message):
    if not t: raise ArithmeticError(message)

def parameters(sig,lam,delta):
    h=sig*lam
    q=1-sig
    a=h-h*h*(1+delta)/(q*(sig+h))
    m=a/2
    return sig,m,sig+h-m,m

def check(sig,lam,delta,side,between=None):
    args=parameters(sig,lam,delta)
    first=enclose(*args,order=10)
    second=enclose(*args,order=14)
    require(first['delta']==second['delta']==delta,'coordinates')
    require(max(first['lo'],second['lo'])<=min(first['hi'],second['hi']),'intersection')
    # Verify the printed claims for each order independently.
    gap=(B(1+delta).sqrt()-1)
    width=lam*gap*gap
    p0=first['p0']
    ref=B(p0)+F(8,9)*width
    for ans in (first,second):
        left=F(((B(ans['lo'])-ref)/width).lo,D)
        right=F(((B(ans['hi'])-ref)/width).hi,D)
        require(left<=right and (left>0 if side>0 else right<0),'side of 8/9')
        require(0<ans['lo']-p0<=ans['hi']-p0<F(width.lo,D),'physical interval')
        if between is not None:
            require(between[0]<left<=right<between[1],'printed crossing bounds')
    J=(1+sig)*(1+lam)*lam/(1-sig-lam*sig)
    print('PASS  sigma=',sig,'lambda=',lam,'delta=',delta,'J0=',J,
          'Theta-8/9 approx.',format(float((left+right)/2),'.10g'),flush=True)

if __name__=='__main__':
    for sig in map(F,['.01','.2','.25','.4','.9','.99']):
        lam=(1-sig)/max(16,10+30*sig)
        check(sig,lam,F(1,8),1)
    check(F(1,4),F(1),F(1,250),-1)
    sig=F(19,65)
    crit=F(5,8)
    require((1+sig)*(1+crit)*crit/(1-sig-crit*sig)==F(5,2),'critical point')
    check(sig,crit,F(1,250),-1)
    check(sig,F(78,125),F(1,1000),1,(F('8.32e-8'),F('8.34e-8')))
    check(sig,F(78,125),F(1,250),-1,(F('-3.09e-7'),F('-3.08e-7')))
    base=list(map(F,['.25','.00472','.25528','.00472']))
    result=enclose(*base,order=16)
    require(result['lo']<=U and result['hi']>=L,'reference interval')
    invalid=[
        (parameters(sig,crit,F(0)),{}),
        (parameters(sig,crit,F(1,5)),{}),
        (base,{'order':9}),(base,{'order':200}),(base,{'steps':0}),
        ([sig,-F(1,10),F(1,2),F(1,20)],{}),
        ([F(1,4),F(1,8),F(1,8),F(1,8)],{}),
    ]
    for vals,opts in invalid:
        try: enclose(*vals,**opts)
        except ValueError: continue
        raise AssertionError('invalid input accepted')
    print('PASS  ten comparisons at two orders, one reference and seven refusal checks')