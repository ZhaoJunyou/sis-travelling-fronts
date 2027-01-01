"""Chebyshev coefficient bounds for the six transition tests.
Python 3.10 or newer, standard library only. No sampled signs, no floats.
The sign proof uses |T_j(t)| <= 1 for all real t in [-1,1].
"""
from pathlib import Path
from fractions import Fraction as F
import sys,json

# Keep a common denominator to speed up products. p[k] multiplies T_k(2*x-1).
class Poly:
    def __init__(self,p,d=1):
        p=list(p)
        if not (type(d) is int and d>0 and p and all(type(v) is int for v in p)):
            raise ValueError('integer polynomial and positive denominator required')
        while len(p)>1 and not p[-1]:p.pop()
        self.p=p
        self.d=d
    def __add__(self,b):
        b=poly(b)
        a=[0]*max(len(self.p),len(b.p))
        for j,v in enumerate(self.p):a[j]+=v*b.d
        for j,v in enumerate(b.p):a[j]+=v*self.d
        return Poly(a,self.d*b.d)
    __radd__=__add__
    def __neg__(self):return Poly([-v for v in self.p],self.d)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __mul__(self,b):
        b=poly(b)
        a=[0]*(len(self.p)+len(b.p)-1)
        for i,v in enumerate(self.p):
            if not v: continue
            for j,w in enumerate(b.p):
                # 2*T_i*T_j = T_(i+j) + T_|i-j|
                t=v*w
                a[i+j]+=t
                a[abs(i-j)]+=t
        return Poly(a,2*self.d*b.d)
    __rmul__=__mul__
    def dx(self):
        # d/dx T_k(2*x-1) = 2*k U_(k-1)(2*x-1).
        # U_l = 2*T_l+2*T_(l-2)+... ; constant term, when present, is 1.
        a=[0]*max(len(self.p)-1,1)
        for k,v in enumerate(self.p[1:],1):
            for j in range(k-1,-1,-2):
                a[j]+=(4 if j else 2)*k*v
        return Poly(a,self.d)
    def lower(self):
        return F(self.p[0]-sum(abs(v) for v in self.p[1:]),self.d)
    def at(self,x):
        t=2*x-1
        a,b=F(1),t
        z=0
        for v in self.p:
            z+=a*v
            a,b=b,2*t*b-a
        return z/self.d

def poly(b):
    if isinstance(b,Poly):return b
    if not isinstance(b,(int,F)):raise TypeError(b)
    return Poly([b.numerator],b.denominator)

def require(z,msg):
    if not z:raise ArithmeticError(msg)

def selfcheck():
    x=Poly([1,1],2)
    for p in (F(0),F(1,3),F(1,2),F(1)):
        require(x.at(p)==p and x.dx().at(p)==1,'linear')
        a=1+2*x+3*x*x-x*x*x
        require(a.at(p)==1+2*p+3*p*p-p**3,'sum or product')
        require(a.dx().at(p)==2+6*p-3*p*p,'derivative')
        require(a.lower()<=a.at(p),'coefficient norm')

def verify(p,side,data):
    # sign +1 means lower comparison (strictly nonlinear speed).
    # sign -1 means upper comparison (linear speed).
    s=F(1,4)
    A=F('.00944')+p
    r=F('.01')*(F('.69856')-p)/A
    C=(1-s)*p*(1+s/A)
    m=C/(A+r)
    alpha=A/r
    return verify_reaction(m,alpha,s,side,data,F(1,10**12),F(1,10**11))

def verify_reaction(m,alpha,s,side,data,tol1,tol2):
    e=data['power']
    require(type(e) is int and e>0,'power')
    den=10**data['decimals']
    require(type(data['H']) is int and type(data['z0']) is int,'integer values')
    H=F(data['H'],den)
    z0=F(data['z0'],den)
    phi=Poly(data['phi'],den)
    Y=Poly(data['Y'],den)
    x=Poly([1,1],2)
    y=poly(1)
    for _ in range(e):y=y*x
    def D(g):return F(1,e)*x*g.dx()
    k=data['Ypower']
    require(type(k) is int and k>0,'secondary power')
    y0=poly(1)
    for _ in range(k):y0=y0*x
    Z=z0+y0*Y
    L=-1+(1-y)*phi
    P=1+y*L
    J=H+Z+D(Z)
    # y'=-y P, U=H y, W=y(H+Z). At speed 2, R1=H*y^2*T
    # and R2/y=J*y*T+B. Direct formula below is equivalent.
    T=y*L*L+P*(L+D(L))+Z
    B=-J*(1+y*Z)+P*P*(D(Z)+D(D(Z)))+(1+alpha)*m*H-(alpha+s*H*y)*(H+Z)
    # Extra identity check using W'= -P*y*J.
    R=P*(P*J+D(P*J))-2*P*J+(1+alpha)*m*H-(alpha+s*H*y)*(H+Z)
    require((R-B-J*y*T).p==[0],'differential identity')
    require((P-(1-y)*(1+y*phi)).p==[0],'endpoint factorization')
    require(H>0 and y.at(F(0))==0 and y.at(F(1))==1,'endpoints')
    require((1+y*phi).lower()>F(1,2),'profile slope')
    require(J.lower()>4,'second component slope')
    a=(side*T).lower()
    b=(side*B).lower()/(1+alpha)
    require(a>tol1,'first signed margin')
    require(b>tol2,'second signed margin')
    return a,b

def check(name='witnesses.json'):
    selfcheck()
    cert=json.loads((Path(__file__).resolve().parent/name).read_text(encoding='utf-8'))
    for p,s in [('.0607510070',-1),('.0607510071',1),
                ('.68421217557',1),('.68421217558',-1),
                ('.69745347909',-1),('.69745347910',1)]:
        key=p
        a,b=verify(F(p),s,cert[key])
        # Integer floor after scaling, for a readable exact lower bound.
        print('PASS',key,'pushed' if s==1 else 'linear','margins >=',
              int(a*10**14),int(b*10**14),'times 10^-14')

if __name__=='__main__':check(*sys.argv[1:])
