"""A second calculation for the two algebraic tests.
Integers scaled by 10**94, with all divisions and roots rounded outward.
Forms the product of differentiated polynomials directly. Does not import
the other check or use the quadratic-field multiplication rule.
"""
from math import isqrt
from fractions import Fraction as F

D=10**94
class Box:
    __slots__=('lo','hi')
    def __init__(self,lo,hi):
        if type(lo)!=int or type(hi)!=int or hi<lo: raise ArithmeticError
        self.lo=lo
        self.hi=hi
    def __add__(x,y):
        y=B(y)
        return Box(x.lo+y.lo,x.hi+y.hi)
    __radd__=__add__
    def __neg__(x): return Box(-x.hi,-x.lo)
    def __sub__(x,y): return x+(-B(y))
    def __rsub__(x,y): return B(y)+(-x)
    def __mul__(x,y):
        y=B(y)
        p=[x.lo*y.lo,x.lo*y.hi,x.hi*y.lo,x.hi*y.hi]
        return Box(min(p)//D,-(-max(p)//D))
    __rmul__=__mul__
    def __truediv__(x,y):
        y=B(y)
        if y.lo<=0: raise ArithmeticError
        return x*Box(D**2//y.hi,-(-D**2//y.lo))
    def sqrt(x):
        return Box(isqrt(x.lo*D),isqrt(x.hi*D)+1)
    def __repr__(x):
        return '['+str(x.lo)+', '+str(x.hi)+'] / 10^94'

def B(x):
    if isinstance(x,Box): return x
    q=F(x)*D
    return Box(q.numerator//q.denominator,-(-q.numerator//q.denominator))
Z=B(0)
def add(p,q):
    n=max(len(p),len(q))
    return [a+b for a,b in zip(p+[Z]*(n-len(p)),q+[Z]*(n-len(q)))]
def prod(p,q):
    r=[Z]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            r[i+j]=r[i+j]+a*b
    return r
def deriv(p):return [p[j]*j for j in range(1,len(p))]
def prim(p):return [Z]+[c/(j+1) for j,c in enumerate(p)]
def scale(x,p):return [x*c for c in p]

def check_at(p,N,sgn):
    sig=B('0.25')
    p=B(p)
    A=p+B('.00944')
    r=B('.74')-B('.75')*p/A
    C=B('.75')*p*(1+sig/A)
    delta=r*sig+C-A
    X=(delta*delta+4*sig*A*r).sqrt()
    E=(delta+X)/(2*sig)
    f=(delta-X)/(delta+X)
    chi=(1+sig)*E/A
    tau=sig/((1+sig)*(1+sig))
    if not (20*f.lo>9*D and 2*f.hi<D and 0<chi.lo<=chi.hi<D//64):raise ArithmeticError
    P=[[-f,1+f,B(-1)]]
    for n in range(1,N+1):
        ans=scale(-1,[Z]+P[n-1])
        for i in range(n-1):
            j=n-2-i
            Bi=scale(-2,prim([Z]+P[i]))
            A1=prod(Bi,deriv(deriv(P[j])))
            A2=scale(-1,prod([Z]+P[i],deriv(P[j])))
            ans=add(ans,scale(tau,add(A1,A2)))
        if len(ans)!=n+3:raise ArithmeticError('degree')
        P.append(ans)
    H=Z
    for t in reversed(P):
        H=chi*H+2*sum(prim([Z]+t),Z)
    if not (sgn*H).lo>10**67:raise ArithmeticError('side')
    lo,hi=(15413,15415) if sgn>0 else (-56284,-56281)
    if not lo*10**63<H.lo<=H.hi<hi*10**63:raise ArithmeticError('printed interval')
    print('Exact interval for H at the',('lower' if sgn==1 else 'upper'),'endpoint')
    print(H)

def second_error_bound():
    # Expand the positive majorants and extract their terms above N.
    n=24
    t=F(4,25)
    s=F(23,3540)
    c=[F(3)]
    while len(c)<=n:
        k=len(c)
        c.append(c[-1]+sum(t*(k-i)**2*c[i]*c[k-i-2] for i in range(k-1)))
    quad=prod([B(z) for z in c],[B((i+2)**2*v) for i,v in enumerate(c)])
    rem=c[n]*s**(n+1)
    for i in range(n-1,2*n+1):
        rem=rem+t*F(quad[i].hi,D)*s**(i+2)
    defect=t*s*s*sum((i+2)**2*v*s**i for i,v in enumerate(c))
    if not 0<defect<F(1,10000) or not 0<rem/(1-defect)<F(3,10**31):
        raise ArithmeticError('error bound')
    print('PASS  residual and denominator')
    # Uniform estimates, by rational inequalities.
    m=F(1,40)
    bounds=[
        F(11,30)*m+84*m*m+3744*m**3<F(2,15),
        F(33,2)*m*m<1,
        (3*m+F(27,8)*F(6,5)**2)/(1-F(33,2)*m*m)<5,
        F(10,9)+F(11,18)*m<2,
        F(11,20)/(F(9,20)*(1+F(9,20)))<1,
        F(9,10)+F(9,20)*m+F(13,48)*(F(9,20)*m)**2<1,
        F(1,6)*F(2)*F(16,15)/(15-F(1,6))<m,
        F(1,2**2)+F(3,16)*2<1,
        F(1,6)+F(3,16)*F(3,2)*2<1,
        F(1,8)+F(3,16)*F(4,3)*3<1,
    ]
    if not all(bounds):raise ArithmeticError('uniform estimates')
    print("PASS  uniform constants")
if __name__=='__main__':
    second_error_bound()
    check_at('.698632298174218858601615935770',24,1)
    check_at('.698632298174218858601615935771',24,-1)
    print('PASS  outward-rounded comparison')