"""Rational and quadratic-field certificate for the standing-wave parameter.
No packages, input files, wave approximations, numerical quadrature, or ODE solver.
Python 3.9+. Run: python -S -B certify.py
"""
from fractions import Fraction as F

sigma=F(1,4)
h=F('0.01')
a=F('0.00944')
p0=a*(1-sigma-h)/h
delta=(sigma*(1-sigma-h)-a-sigma*p0)/h
tau=sigma/(1+sigma)**2
s=(1+sigma)*delta*h/(sigma*(a+p0))
L=F('0.698632298174218858601615935770')
U=F('0.698632298174218858601615935771')
N=24

def require(condition,msg):
    if not condition:
        raise ArithmeticError(msg)

def envelope(n,s,tau):
    # c_j bounds the coefficient l1 norm of P_j. t_j includes s^j.
    c=[F(3)]
    for k in range(1,n+1):
        c.append(c[-1]+tau*sum((j+2)**2*c[i]*c[j]
                                for i,j in ((k-2-j,j) for j in range(k-1))))
    t=[z*s**j for j,z in enumerate(c)]
    eta=tau*s*s*sum((j+2)**2*v for j,v in enumerate(t))
    R=s*t[-1]+tau*s*s*sum((j+2)**2*t[i]*t[j] for i in range(n+1)
                           for j in range(n+1) if i+j>=n-1)
    require(0<eta<1,'contraction margin')
    return eta,R/(1-eta)

def field_moment(p,n=N):
    # A pair (a,b) denotes a+b*sqrt(D). All coordinates stay rational.
    A=a+p
    d=sigma*(1-sigma-h)-a-sigma*p
    D=d*d-4*sigma*h*(p-p0)
    require(p0<p and 0<D<d*d and d>0,'two positive equilibria')
    def add(x,y): return x[0]+y[0],x[1]+y[1]
    def scale(x,t): return x[0]*t,x[1]*t
    def mul(x,y): return x[0]*y[0]+D*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
    def sign(x):
        u,v=x
        if not v: return (u>0)-(u<0)
        if not u: return (v>0)-(v<0)
        if (u>0)==(v>0): return 1 if u>0 else -1
        t=u*u-D*v*v
        return ((t>0)-(t<0))*(1 if u>0 else -1)
    E=scale((d,F(1)),1/(2*sigma))
    low=scale((d,F(-1)),1/(2*sigma))
    require(sign(add(scale(low,20),scale(E,-9)))>0,'f > 9/20')
    require(sign(add(E,scale(low,-2)))>0,'test is to the left of the cubic equal-area point')
    # Store W_j = E * chi^j * P_j. Multiplication by E removes F/E.
    # The order-j nonlinear convolution acquires coefficient b/E.
    chi=scale(E,(1+sigma)/A)
    bOverE=scale(E,sigma/A**2)
    zero=(F(0),F(0))
    poly=[[scale(low,-1),add(E,low),scale(E,-1)]]
    for r in range(1,n+1):
        v=[zero]+[scale(mul(chi,x),-1) for x in poly[-1]]
        rr=[zero for _ in range(r+3)]
        for i in range(r-1):
            j=r-2-i
            for m,c in enumerate(poly[i]):
                for k,y in enumerate(poly[j][1:],1):
                    z=scale(mul(c,y), F(-k*(m+2*k),m+2))
                    rr[m+k]=add(rr[m+k],z)
        poly.append([add(x,mul(bOverE,y)) for x,y in zip(v,rr)])
    W=zero
    for row in poly:
        for j,x in enumerate(row):
            W=add(W,scale(x,F(2,j+2)))
    def compare(target):
        return sign(add(W,scale(E,-target)))
    return compare

def check():
    require(p0==F('.69856') and delta==F('.092') and tau==F(4,25),'parameters')
    require(s==F(23,3540) and 0<s<=F(1,64) and 0<delta<=F(1,6),'smallness')
    require(N<=1/(4*s) and N>=2,'order')
    require(F(11,30)*s+84*s*s+3744*s**3<F(2,15),'moment derivative')
    eta,eps=envelope(N,s,tau)
    require(eta<F(1,10**4) and eps<F(3,10**31),'envelope')
    print('PASS  both inputs are in the uniform regime, order =', N, flush=True)
    print('PASS  eta < 1e-4, error < 3e-31, derivative < -1/5',flush=True)
    for p,sgn in [(L,1),(U,-1)]:
        compare=field_moment(p)
        require(compare(sgn*F(1,10**27))==sgn,'side of level set')
        print('PASS  M_24 at',str(p),'has sign',sgn,'and absolute value > 1e-27',flush=True)
    require(U-L==F(1,10**30),'width')
    print('PASS  width 1e-30, conditional on the analytic estimates in the paper')
    require(F('.698632298174218')<L<U<F('.698632298174219'),'direct comparison interval')
    print('PASS  interval lies inside the direct profile bracket')

if __name__=='__main__':
    check()