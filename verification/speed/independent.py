"""A separate implementation in the power and Bernstein bases.
It differentiates each trial directly, recomputes both residuals, and
checks signs by exact dyadic subdivision. No imports from polynomial.py.
"""
import json
from pathlib import Path
from math import comb, gcd, lcm
from fractions import Fraction as F

class Power:
    def __init__(self,ns,den=1):
        ns=list(ns)
        while len(ns)>1 and not ns[-1]:ns.pop()
        if type(den)!=int or den<=0 or not ns or any(type(c)!=int for c in ns):
            raise ValueError((ns,den))
        g=gcd(den,*ns)
        self.a=[x//g for x in ns];self.den=den//g
    def __add__(self,b):
        b=as_poly(b)
        c=[0]*max(len(self.a),len(b.a))
        for i,x in enumerate(self.a):c[i]+=b.den*x
        for i,x in enumerate(b.a):c[i]+=self.den*x
        return Power(c,self.den*b.den)
    __radd__=__add__
    def __neg__(self):return Power([-x for x in self.a],self.den)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return b+(-self)
    def __mul__(self,b):
        b=as_poly(b)
        c=[0]*(len(self.a)+len(b.a)-1)
        for i,x in enumerate(self.a):
            if x:
                for j,y in enumerate(b.a):c[i+j]+=x*y
        return Power(c,self.den*b.den)
    __rmul__=__mul__
    def __pow__(self,n):
        if n<0:raise ValueError(n)
        if n==0:return Power([1])
        if n==1:return self
        q=self**(n//2)
        return q*q if not n%2 else q*q*self
    def diff(self):
        return Power([i*v for i,v in enumerate(self.a) if i] or [0],self.den)
    def strip(self,n):
        if any(self.a[:n]) or len(self.a)<=n:raise ArithmeticError('unexpected zero multiplicity')
        return Power(self.a[n:],self.den)

def as_poly(x):
    if isinstance(x,Power):return x
    if isinstance(x,(F,int)):return Power([x.numerator],x.denominator)
    raise TypeError(x)
X=Power([0,1])

def bernstein(p):
    # b_k = sum_{j<=k} C(k,j)/C(n,j) p_j. Positive common factor omitted.
    n=len(p.a)-1
    c=[comb(n,j) for j in range(n+1)]
    D=lcm(*c)
    v=[p.a[j]*(D//c[j]) for j in range(n+1)]
    return [sum(comb(k,j)*v[j] for j in range(k+1)) for k in range(n+1)]
def positive(b,depth=0):
    if min(b)>0:return 1
    if depth>=25 or b[0]<=0 or b[-1]<=0:raise ArithmeticError(('sign failure',depth))
    # de Casteljau at 1/2. Multiply both child lists by 2^n.
    n=len(b)-1
    left=[b[0]<<n];right=[b[-1]<<n]
    for i in range(n):
        b=[x+y for x,y in zip(b,b[1:])]
        left.append(b[0]<<(n-i-1));right.append(b[-1]<<(n-i-1))
    return positive(left,depth+1)+positive(right[::-1],depth+1)
def proof(poly):return positive(bernstein(poly))

def cheb_as_power(a,d):
    # T_0(2x-1)=1, T_1(2x-1)=2x-1, linear three-term recurrence.
    v=2*X-1
    prev,cur=as_poly(1),v
    p=as_poly(a[0])
    for j in a[1:]:
        p=p+j*cur
        prev,cur=cur,2*v*cur-prev
    return p*F(1,d)

def waveform(key,data,side):
    s=F(1,4)
    p=F(key)
    A=F(59,6250)+p
    r=F(37,50)-F(3,4)*p/A
    alpha=A/r
    m=F(3,4)*p*(A+s)/(A*(A+r))
    return waveform_reaction(key,data,side,m,alpha,s)

def waveform_reaction(key,data,side,m,alpha,s):
    den=10**data['decimals'];e=data['power'];k=data['Ypower']
    H=F(data['H'],den);z=F(data['z0'],den)
    y=X**e
    Z=z+X**k*cheb_as_power(data['Y'],den)
    J=1+y*cheb_as_power(data['phi'],den)
    P=(1-y)*J
    flow=-X*P*F(1,e)
    def dz(poly):return flow*poly.diff()
    def ode(poly):return dz(dz(poly))+2*dz(poly)
    u=H*y;w=y*(H+Z)
    r1=ode(u)+u*(1-u+w)
    r2=ode(w)+m*(1+alpha)*u-(alpha+s*u)*w
    # All signs must be strict after removal of the known monomial factors.
    if H<=0:raise ArithmeticError('negative amplitude')
    forms=[J-F(1,2), F(1,e)*w.diff().strip(e-1)-4,
           (side*r1).strip(2*e), (side*r2).strip(e)]
    print('POWER',key,'degrees',[len(z.a)-1 for z in forms],
          'positive pieces',[proof(z) for z in forms],flush=True)

def check():
    profiles=json.loads(Path(__file__).with_name('witnesses.json').read_text(encoding='utf8'))
    for k,side in [('.0607510070',-1),('.0607510071',1),('.68421217557',1),
                   ('.68421217558',-1),('.69745347909',-1),('.69745347910',1)]:
        waveform(k,profiles[k],side)
    print('PASS independent power and Bernstein checks.')
if __name__=='__main__':check()
