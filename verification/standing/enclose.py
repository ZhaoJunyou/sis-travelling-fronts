"""Compute a rigorous enclosure for the SIS standing parameter in the paper's regime.
Usage: python -S -B enclose.py --order 24
       python -S -B enclose.py --sigma .4 --mu .002 --omega .007576 --gamma .408
Use rational or decimal inputs. No third-party dependencies.
"""
import argparse
from fractions import Fraction as F
from intervals import D, B, Z
from certify import envelope

def coords(f,delta,C,k):
    f=B(f)
    e=(2*B(delta))/((1+f)+((1+f)*(1+f)+4*f*B(delta)).sqrt())
    x=f*e*e
    chi=B(k)*e/(B(C)+x)
    return x,chi

def moment(f,chi,tau,n):
    """Direct scaled-power coefficients from the monomial rule, rounded outward."""
    f=B(f)
    b=B(tau)*chi*chi
    P=[[-f,1+f,B(-1)]]
    for r in range(1,n+1):
        row=[Z]+[-chi*t for t in P[r-1]]
        for i in range(r-1):
            j=r-2-i
            for a,x in enumerate(P[i]):
                v=-b*x/(a+2)
                for d,y in enumerate(P[j][1:],1):
                    row[a+d]=row[a+d]+v*y*(d*(a+2*d))
        P.append(row)
    return sum((2*t/(j+2) for row in P for j,t in enumerate(row)),Z)

def enclose(sigma,mu,gamma,omega,order=None,steps=40):
    sigma,mu,gamma,omega=map(F,(sigma,mu,gamma,omega))
    a=mu+omega
    h=mu+gamma-sigma
    if not (min(mu,gamma,omega)>0 and 0<sigma<1 and 0<h<1-sigma):
        raise ValueError('Require positive rates, 0<sigma<1 and 0<h<1-sigma.')
    p0=a*(1-sigma-h)/h
    delta=(sigma*(1-sigma-h)-a-sigma*p0)/h
    if not delta>0: raise ValueError('No backward interval in this regime.')
    C=sigma*(a+p0)/h
    k=1+sigma
    tau=sigma/k**2
    lo,hi=F(9,20),F(1,2)
    initial=coords(lo,delta,C,k)[1]
    prec=10**12
    s=F(-(-initial.hi*prec//D),prec)
    if not 0<s<=F(1,40):
        raise ValueError('The sufficient chi bound at f=9/20 was not certified.')
    max_n=int(F(1,4)/s)
    n=min(max_n,24) if order is None else order
    if not 10<=n<=max_n:
        raise ValueError('Admissible order is 10 to '+str(max_n)+'.')
    if steps<1: raise ValueError('Require positive steps.')
    eta,eps=envelope(n,s,tau)
    # -H'_n lies in [1/3-dm,1/3+dm], for the entire interval.
    dm=F(11,30)*s+84*s*s+3744*s**3
    slope0=F(1,3)-dm
    slope1=F(1,3)+dm
    if not slope0>F(1,5): raise ArithmeticError('slope sign')
    # Rigorous interval contraction, using only a midpoint evaluation
    # and the analytic derivative bounds of the paper.
    for i in range(steps):
        mid=(lo+hi)/2
        H=moment(mid,coords(mid,delta,C,k)[1],tau,n)
        values=[mid+t/m for t in (F(H.lo,D)-eps,F(H.hi,D)+eps)
                for m in (slope0,slope1)]
        newlo=max(lo,F((min(values)*D).__floor__(),D))
        newhi=min(hi,F((max(values)*D).__ceil__(),D))
        if newlo>newhi:raise ArithmeticError('empty certified interval')
        old=(lo,hi)
        lo,hi=newlo,newhi
        if (lo,hi)==old or hi-lo<7*eps:break
    # Monotonicity of x is available, so evaluate endpoints separately.
    xlo=coords(lo,delta,C,k)[0]
    xhi=coords(hi,delta,C,k)[0]
    pL=p0+h/sigma*F(xlo.lo,D)
    pU=p0+h/sigma*F(xhi.hi,D)
    if not (lo<=hi and p0<=pL<=pU):raise ArithmeticError('invalid result')
    return {'lo':pL,'hi':pU,'f_low':lo,'f_high':hi,'s':s,'eta':eta,'eps':eps,
            'order':n,'steps':i+1,'p0':p0,'delta':delta}

def fmt(f,places,up):
    t=f*10**places
    m=t.__ceil__() if up else t.__floor__()
    if m<0:raise ArithmeticError('negative endpoint')
    v=str(m).zfill(places+1)
    return v[:-places]+'.'+v[-places:]

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key,default in [('sigma','.25'),('mu','.00472'),('gamma','.25528'),('omega','.00472')]:
        parser.add_argument('--'+key,default=default,type=F)
    parser.add_argument('--order',type=int)
    parser.add_argument('--steps',type=int,default=40)
    args=parser.parse_args()
    try: ans=enclose(**vars(args))
    except (ValueError,ArithmeticError) as err:
        parser.error(str(err))
    print('s =',ans['s'],'order =',ans['order'],'steps =',ans['steps'])
    print('p0 =',ans['p0'],'delta =',ans['delta'])
    print('Certified closed interval conditional on the hypotheses and proof in the paper')
    print('[',fmt(ans['lo'],60,False),',')
    print(' ',fmt(ans['hi'],60,True),']')
    print('Width before decimal output (approx.) =',float(ans['hi']-ans['lo']))
    print('Moment remainder (approx.) =',float(ans['eps']))
