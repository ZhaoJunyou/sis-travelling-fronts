"""Scalar checks for Theorem 2.5, Section 13 and the three example brackets.
Python standard library only. Add --symbolic to verify the extra identities.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import argparse
import json
count=0
def need(ok,name):
    global count
    if not ok: raise ArithmeticError(name)
    count+=1

def constants():
    # The inequalities below are uniform for R>=15.
    need(F(15,16)*F(4,5)==F(3,4) and F(3,4)*13>8,'short interval')
    need(15*F(3,11)>3 and F(8,3)*F(3,11)==F(8,11),'long interval')
    need(F(8,11)*F(300,301)>F(1,2),'negative bracket')
    need(F(1,2)-F(1,16)>F(1,4),'large weight')
    need(F(64,9)*F(301,300)/15<F(1,2),'sigma bound')
    # Coefficients of A(S) lower bound minus 2(1+omega_1)/3.
    need(F(15,16)*F(8,11)>F(2,3),'constant coefficient')
    need(2-F(15,16)*(F(301,300)+F(4,11))>F(2,3),'linear coefficient')
    need(F(15,32)*F(301,300)>0,'quadratic coefficient')
    for w in [F(0),F(1,4)]:
        need(F(2,3)*(1+w)*(F(14,15)-w)>F(6,11),'concavity endpoints')
    need(F(3,11)/(3*F(15,16)*F(8,11))==F(2,15),'F/A')
    need(1-F(4,15)-F(13,12)*F(2,15)**2>F(2,3)>F(6,11),'lower f')
    need(2*(F(15,16))-1>0,'dilation coefficient')
    need(1-F(1,5)-F(2,64)>F(3,4),'large R estimate')
    need(F(3,4)*32==24 and F(3,128)*64>1,'two e regimes')
    need(F(3,4)**2*2/24==F(3,64),'coefficient of P/e')

def examples():
    sig,h=F(1,4),F(1,100)
    q=1-sig
    R=sig*(q-h)/h
    need(R==F(37,2),'R')
    def pars(d,z):
        a=h-h*h*(1+d)/(q*(h+sig))
        p0=a*(q-h)/h
        p=p0-h*z/sig
        A=a+p
        r=q-h-q*p/A
        m=q*p*(1+sig/A)/(A+r)
        alpha=A/r
        need(0<p<p0 and 0<d<R,'feasible path')
        need(m==1+(h*(d+z)-(1+sig)*r)/(A+r),'independent m')
        return alpha,m
    # The sign of the two reference witnesses is tested by speed/polynomial.py
    # and speed/independent.py as part of the complete check.
    data=json.loads((Path(__file__).parent/'speed/witnesses.json').read_text(encoding='utf8'))
    for key,pushed in [('.0607510070',False),('.0607510071',True)]:
        need(key in data,'reference endpoint')
        alpha,m=pars(F('.092'),(F('.69856')-F(key))*sig/h)
        if pushed:
            need(alpha<F('.773') and m<F('1.291'),'reference P')
        else:
            need(alpha>F('.772') and m>F('1.290'),'reference L')
    rows=[('2.61','13.6242'),('2.63','13.8338'),
          ('3.88','12.47'),('3.97','12.73'),
          ('4.03','12.36'),('4.09','12.62')]
    for i,(d,z) in enumerate(rows):
        d,z=F(d),F(z)
        alpha,m=pars(d,z)
        need(2<d<3*R/11,'middle interval')
        if i%2==0:
            need(alpha>F('.78') and m>F('1.39'),'P via threshold order')
        else:
            need(alpha<F('.60') and m<F('1.29'),'L via threshold order')
        if i<2:
            need(2*d*d==z,'Z0')
        if i==2:
            x=z/9
            need(0<x<d and 9*x>2*(d-x)**2,'Z_M upper via cubic')
        if i==3:
            x=z/9
            H=sig*(R-d)/(sig+h)+x
            disc=(d-x)**2-4*x
            scale=10**18
            t=isqrt(disc.numerator*scale**2//disc.denominator)
            lower=F(t,scale)
            need(lower**2<disc<(lower+F(1,scale))**2<(d-x)**2,'quadratic discriminant')
            fmax=(d-x-lower)/(d-x+lower)
            ratio=(d-x-lower)/(2*H)
            need(fmax<F('.465') and ratio<F('.053'),'Z_M lower bounds')
            need(2*F('.465')+(1+sig)*F('.053')+13*sig*F('.053')**2/12<1,'strict positive test')
        if i>=4:
            # 8T^2 < z iff d < z/8 + 2 sqrt(z/8).
            need(d>z/8 and (1 if i==4 else -1)*(z/2-(d-z/8)**2)>0,'Z_N sign')
    print('PASS  disjoint brackets for delta_0, delta_M, delta_N')
    print('PASS ',count,'rational checks for global spacing')

def symbolic():
    from sympy import symbols, diff, factor, sqrt, Rational as Q
    n=0
    def zero(expr,name):
        nonlocal n
        if factor(expr)!=0: raise ArithmeticError(name,factor(expr))
        n+=1
    R,D,v,d,h,s,S,w,nu,t,x,u,g,H,r,U,W,A,C,l,e=symbols(
        'R D v d h s S w nu t x u g H r U W A C l e',positive=True)
    kappa=R*d-h
    E=d*v*(v-1)
    m=(1+kappa*v)/(1+E)-s
    z=s*(1-1/v)/d
    vp=v*(v-1)*R/(D*(R-D))
    dp=d/(R-D)
    derivative=lambda f:diff(f,v)*vp+diff(f,d)*dp+diff(f,D)
    zero(derivative(z/D),'ray')
    Av=2*v-1+kappa*v*v-kappa/d
    zero((R-D)*(1+E)**2/(d*v*(v-1))*derivative(m)+R*Av/D-R/(v-1)+1-h*v,'ray derivative')
    # After substitution of (s+h) S^2=(R+1/20) w and 2S-1=R(1-w).
    expr=R*(1-w)+kappa*(R+Q(1,20))*w/(s+h)-kappa/d
    ref=h/(s+h)*(R-D-(R+Q(1,20))*w)+R*w*(D+Q(1,20))/(R-D)
    zero(expr.subs(d,(s+h)/(R-D))-ref,'A at S')
    # Check the physical reaction comparison before normalizing.
    f1=U*(r-U+W)
    f2=C*U-(A+s*U)*W
    val=(f2-l*f1).subs({W:l*U,C:l*(A+r)+l*(s+l-1)*e})
    zero(val-l*(s+l-1)*U*(e-U),'lower slope')
    H2=H+(t-1)*(x-nu*D)
    lam=t*H/H2
    A2=h*H2/s
    C2=A2+t*h*(u+g)-s*lam*r
    C1=h*H/s+h*(u+g)-s*r
    new1=lam*U*(lam*r-lam*U+lam*W)
    new2=C2*lam*U-(A2+s*lam*U)*lam*W
    zero(new1-lam**2*f1,'first reaction')
    res=(new2-lam**2*f2.subs({A:h*H/s,C:C1}))/lam
    zero(res-(t-lam)*h*(u+g)*U-(lam*h*H/s-A2)*(W-U),'second reaction')
    zero(diff(lam*H-H2,t).subs(t,1).subs(H,nu*(R-D)+x)-nu*(R+D)+x,'dilation derivative')
    low=res.subs(W,(1+s*g/H)*U)/(h*U)
    want=(t-1)*(-t*(nu*D-x)*u/H2+nu*R*g/H)
    zero((low-want).subs(H,nu*(R-D)+x),'dilated residual lower bound')
    zero((m+s-R/v)*(1+E)-(1-h*v-R/v+R*d),'first transition limit')
    # t now denotes sqrt(R). The coefficients of t^2 and t must cancel.
    a=t/sqrt(2)-Q(1,4)
    T=t/3-Q(1,9)
    y=t/sqrt(10)-3/(20*sqrt(2))
    for eq in [2*a*a+a-t*t,9*T*T+2*T-t*t,T*T+2*T-t*t/9-16*t/27,
               10*y*y+3*y/sqrt(2)-t*t,y*y+3*y/sqrt(2)-t*t/10-27*t/(20*sqrt(5))]:
        zero(diff(eq,t),'asymptotic coefficients')
    print('PASS ',n,'symbolic identities for global spacing')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--symbolic',action='store_true')
    args=parser.parse_args()
    if args.symbolic: symbolic()
    else: constants();examples()
