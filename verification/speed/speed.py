"""Certified speeds for the three-switch example. Standard library only.
Every number in the input is rational. A second implementation expands the
actual residuals in powers and checks positivity on closed subintervals.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import sys,json
from polynomial import Poly,poly,require
from independent import X,cheb_as_power,proof
# p and midpoint of a bracket with radius 1e-8 in normalized speed.
centers=[('.08','2.028024071'),('.10','2.079363078'),('.20','2.290272964'),
         ('.30','2.367837996'),('.325','2.370790864'),('.35','2.368209617'),
         ('.50','2.255175796'),('.65','2.030061574'),('.68','2.000701600'),
         ('.698','2.006957571'),('.6985','2.468999864'),('.69855','4.473456351'),
         ('.698559','13.112269513')]
rad=F(1,10**8)
def checkone(p,s,side,v):
    e=v['power'];den=10**v['decimals']
    require(e in range(1,12) and type(v['H'])==int and den>0,'parameters')
    H=F(v['H'],den)
    Q=Poly(v['Q'],den);Z=Poly(v['Z'],den)
    sig=F(1,4);A=F('.00944')+p
    r=F('.01')*(F('.69856')-p)/A
    alpha=A/r;m=F('.75')*p*(1+sig/A)/(A+r)
    x=Poly([1,1],2);y=poly(1)
    for _ in range(e):y=y*x
    def D(g):return F(1,e)*x*g.dx()
    P=(1-y)*Q;J=H+Z+D(Z)
    f=P*(P+D(P)-s)+1+y*Z
    b=-J*(1+y*Z)+P*P*D(J)+(1+alpha)*m*H-(alpha+sig*H*y)*(H+Z)
    require(H>0 and s>2 and Q.lower()>F(1,2) and J.lower()>1,'positive trajectory')
    q=Q.at(F(0))
    if side==1:require(q>1 and q*q+1>s*q,'decay faster than fast root')
    u=(side*f).lower()
    v2=(side*b).lower()/(1+alpha)
    require(u>0 and v2>0,('speed sign',p,s,u,v2))
    # Reconstruct both wave equations in the ordinary power basis.
    y=X**e;Q=cheb_as_power(v['Q'],den);Z=cheb_as_power(v['Z'],den)
    u1=H*y;w1=y*(H+Z)
    flow=-X*F(1,e)*(1-y)*Q
    def drift(t):return flow*t.diff()
    def op(g):return drift(drift(g))+s*drift(g)
    r1=op(u1)+u1*(1-u1+w1)
    r2=op(w1)+m*(1+alpha)*u1-(alpha+sig*u1)*w1
    pieces=[proof(Q),proof(w1.diff().strip(e-1)),proof((side*r1).strip(e)),proof((side*r2).strip(e))]
    return min(u,v2),max(pieces)
def root_bound(squared,digits,up=False):
    # Bound sqrt(squared) by a decimal using integer arithmetic.
    scale=10**digits
    k=isqrt((squared.numerator*scale**2)//squared.denominator)
    if up and k*k* squared.denominator<squared.numerator*scale**2:k+=1
    a=str(k).zfill(digits+1)
    return a[:-digits]+'.'+a[-digits:]
def check(name='speeds.json'):
    store=json.loads(Path(__file__).with_name(name).read_text(encoding='utf8'))
    for key,center in centers:
        p=F(key); r=F('.74')-F('.75')*p/(F('.00944')+p)
        s=F(center)
        low=checkone(p,s-rad,1,store[key][0])
        high=checkone(p,s+rad,-1,store[key][1])
        print('SPEED',key,center,'+/- 1e-8','linear',root_bound(4*r,9),
              'physical',root_bound((s-rad)**2*r,10),root_bound((s+rad)**2*r,10,True),
              'margin x1e12 >=',int(min(low[0],high[0])*10**12),'pieces <=',max(low[1],high[1]),flush=True)
    print('PASS 26 rational speed witnesses, two different polynomial bases.')
if __name__=='__main__':check(*sys.argv[1:])
