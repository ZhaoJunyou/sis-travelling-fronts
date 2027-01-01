"""Crossing of the 8/9 line. Run with python -S -B cross.py.
--points prints an additional comma-separated table of certified deviations.
No wave or quadrature data. No third-party dependencies.
"""
from fractions import Fraction as F
from intervals import B,D
from certify import envelope
from enclose import moment,enclose,fmt
from regression import parameters
import sys

sig=F(19,65)
lam=F(78,125)
h=lam*sig
k=1+sig
tau=sig/k**2
R=(1-sig-h)/lam
J0=k*(1+lam)/R
def require(condition,msg):
    if not condition: raise ArithmeticError(msg)
require(F(49,20)<J0<F(5,2),'explicit uniqueness regime')
require(J0==F(332514,133375),'coordinate J0')

def side(delta,n=14):
    C=(R-delta)/(1+lam)
    # Since e(f) <= delta/(1+f), this bounds chi over f >= 9/20.
    s=k*delta/(C*F(29,20))
    require(0<s<=F(1,40) and 10<=n<=1/(4*s),'truncation order')
    eta,eps=envelope(n,s,tau)
    T=B(1+delta).sqrt()-1
    z=2+T/9
    rad=(z*z-F(32,9)).sqrt()
    u=(z+rad)/2
    f=(z-rad)/(z+rad)
    chi=k*T*u/(B(C)+F(8,9)*T*T)
    require(F(9,20)<F(f.lo,D)<=F(f.hi,D)<F(1,2),'test f')
    require(F(chi.hi,D)<=s,'chi')
    H=moment(f,chi,tau,n)
    if F(H.lo,D)>eps:return 1,H,eps
    if F(H.hi,D)<-eps:return -1,H,eps
    raise ArithmeticError('inconclusive sign at '+str(delta))

def locate():
    # Bracket ticks in integer units of 10^-15, never rounded to float.
    u=10**15
    a=u//1000
    b=u//250
    while b-a>1:
        m=(a+b)//2
        if side(F(m,u))[0]>0:a=m
        else:b=m
    require((a,b)==(2557123146876,2557123146877),'printed endpoints')
    for t,sign in [(a,1),(b,-1)]:
        sg,H,eps=side(F(t,u))
        require(sg==sign,'crossing')
        require(eps<F(13,10**24),'printed bound on the remainder')
        if sign>0: require(F(H.lo,D)>F(247,10**22),'positive margin')
        else: require(F(H.hi,D)<-F(519,10**22),'negative margin')
        require(side(F(t,u),18)[0]==sign,'order 18')
        # Independent change of variable, solving for p_M before comparing.
        res=enclose(*parameters(sig,lam,F(t,u)),order=16)
        T=B(1+F(t,u)).sqrt()-1
        test=B(res['p0'])+lam*F(8,9)*T*T
        require(F(test.hi,D)<res['lo'] if sign>0 else F(test.lo,D)>res['hi'],
                'direct comparison of rates')
        print('delta',fmt(F(t,u),15,False),'H14',H,'epsilon approx',float(eps),flush=True)
    print('PASS  unique crossing in', (a,b),'times 1e-15',flush=True)

def deviation(delta):
    sig0,mu,ga,om=parameters(sig,lam,delta)
    res=enclose(sig0,mu,ga,om,order=12)
    T=B(1+delta).sqrt()-1
    width=lam*T*T
    low=(B(res['lo']-res['p0'])/width-F(8,9))*10**8
    high=(B(res['hi']-res['p0'])/width-F(8,9))*10**8
    return F(low.lo,D),F(high.hi,D)

def points():
    print('delta,lower_deviation_x1e16,upper_deviation_x1e16')
    for i in range(1,41):
        d=F(i,10000)
        l,r=deviation(d)
        require(l<=r and r-l<F(1,10**9),'width')
        a=(l*10**8).__floor__()
        z=(r*10**8).__ceil__()
        require(z-a<=2 and a*z>0,'printed deviation')
        require((a>0)==(i<=25),'sample sign')
        print(fmt(d,4,False),a,z,sep=',',flush=True)

if __name__=='__main__':
    if '--points' in sys.argv:points()
    else:locate()
