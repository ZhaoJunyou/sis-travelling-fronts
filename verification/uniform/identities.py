"""Symbolic identities for the paper. Run: python -B identities.py (SymPy).
No numerical wave profiles or other source files are read.
Passing this file checks equalities only, not theorem hypotheses or conclusions.
"""
import sympy as s
from sympy import symbols as variables
passed=0

def same(a,b,label):
    global passed
    r=s.factor(s.together(a-b))
    if r!=0: raise AssertionError((label,r))
    passed+=1

def reduction():
    sg,h,p,mu,om,u,w,Y,V,eps,dp=variables('sg h p mu om u w Y V eps dp')
    q=1-sg
    g=sg+h
    b=1-g
    ga=g-mu
    a=mu+om
    A=a+p
    S=1-u-V
    fs=mu-S*u-(mu+p)*S+ga*u+om*V
    fi=(S+sg*V-g)*u
    fv=p*S-(a+sg*u)*V
    same(fs+fi+fv,0,'total density')
    r=b-q*p/A
    C=q*p*(1+sg/A)
    same(fi.subs(V,p/A-w/q),u*(r-u+w),'first cooperative reaction')
    same((-q*fv).subs(V,p/A-w/q),C*u-(A+sg*u)*w,'second reaction')
    Q=(r-u)*(A+sg*u)+C*u
    same(Q,(b-u)*(a+sg*u)-p*(h+sg*u),'root polynomial')
    same(Q,A*r+(sg*b-a-sg*p)*u-sg*u*u,'equilibrium expansion')
    J=s.Matrix([u*(r-u+w),C*u-(A+sg*u)*w]).jacobian([u,w]).subs(w,u-r)
    same(J.det(),-u*s.diff(Q,u),'stability determinant')
    Fy=-q*p*(1-u)-(A+sg*u)*Y
    same(Fy.subs({p:p+dp,Y:Y-eps})-Fy,
          -q*dp*(1-u+Y/q)+eps*(A+dp+sg*u),'strict upper solution')
    j=r-u+w
    same(-C*u+(A+sg*u)*w+u*j,(A+(1+sg)*u)*j-Q,'j equation')

def trials():
    sg,al,t,k,H,y=variables('sg al t k H y')
    m=1+t
    f=lambda u,w:u*(1-u+w)
    g=lambda u,w:m*(1+al)*u-(al+sg*u)*w
    u=H*y
    w=m*u-k*u*u
    # A logistic orbit gives y''+speed*y' without square roots.
    L2=H*H*k/2
    dy2=L2*y*y*(1-y)**2
    lap=L2*y*(1-y)*(1-2*y)-(L2+1)*y*(1-y)
    op=lambda a:s.diff(a,y,2)*dy2+s.diff(a,y)*lap
    same((op(u)+f(u,w)).subs(t,(k*H**2-1)/H),0,'logistic first equation')
    R=k*(al+2)-m*(t+sg)+k*(sg+3*m-2)*H*y-2*k*k*H*H*y*y-k*k*H*H*(1-y)**2
    same((op(w)+g(u,w)-R*u*u).subs(t,(k*H**2-1)/H),0,'logistic second equation')
    R2=R.subs({H:1/t,k:2*t*t})
    same(R2.subs(y,0),2*al*t*t-m*(sg+t),'zero endpoint')
    same(R2.subs(y,1)-R2.subs(y,0),2*t*(sg+1+t),'platform endpoint')
    u,w,l,da=variables('u w l da')
    same(g(u,m*u)-m*f(u,m*u),-m*(sg+t)*u*u,'upper affine bound')
    E=variables('E')
    r0=1-1/E
    same((g(u,r0*u)-r0*f(u,r0*u)).subs(t,(al+sg*E)*(E-1)/(E*(1+al))-1),
          r0*(sg-1/E)*u*(E-u),'lower affine bound')
    same(-m*f(u,w)+g(u,w)-(al+(sg+m)*u)*(m*u-w),-m*(t+sg)*u**2,'deviation equation')
    same(-l*f(u,w)+f(l*u,w+(l-1)*u),0,'transferred first')
    second=g(l*u,w+(l-1)*u).subs({t:t/l,al:al+da})-g(u,w)-(l-1)*f(u,w)
    same(second,da*(m*u-w)-(l-1)*u*(sg*(l+1)*u+(1+sg)*(w-u)),'transferred second')

def change():
    sg,h,D,v=variables('sg h delta v')
    q=1-sg
    b=q-h
    R=sg*b/h
    A0=q-h*(1+D)/(sg+h)
    d=h/A0
    a=h*A0/q
    p=A0/v-a
    A=p+a
    r=b-q*p/A
    al=A/r
    m=q*p*(1+sg/A)/(A+r)
    same(sg*b-a-sg*a*b/h,D*h,'delta')
    same(r,h*(v-1),'r')
    same(1/al,d*v*(v-1),'e')
    same(m+sg,(1+(R*d-h)*v)/(1+d*v*(v-1)),'m in v')
    same((1+al)*m,(q-h*v)*(al+sg/(h*(v-1))),'common-coordinate comparison')
    dd,kk=variables('d k')
    same(s.diff((1+kk*v)/(1+dd*v*(v-1)),v)*(1+dd*v*(v-1))**2,kk+dd-2*dd*v-kk*dd*v*v,'m derivative')
    xx=v-1
    J=1-(1+sg)*dd*v/sg-dd*v/(20*sg*xx)
    e=dd*v*xx
    t=(1+(sg-dd/20)*v)/(1+e)-1-sg
    same(t,sg*xx*J/(1+e),'reference t')
    same(e*(1+1/t)*(1+sg/t)/2,dd*(xx+1)*(sg*xx+(1+e)/J)*(xx+(1+e)/J)/(2*sg*xx),'convex bridge')
    z,u=variables('z u')
    S,K=variables('S K')
    RR=K*S*S+2*S-1
    beta=K/sg
    T=sg*(S-1)**2/(2*S-1)
    same(t.subs({v:S,dd:K/RR})/T,1-S*(beta-1+beta/(20*(S-1)))/((S-1)*(1+K*S)),'S endpoint')
    e0=K*S*(S-1)/RR
    same(e0*(1+1/T)*(1+sg/T)/2,
         (S/(S-1))**3*(1+(beta-1-K)*(2*S-1)/RR)/2,'Psi numerator')
    A=A0-h*z/sg
    e=h*h*z/(sg*A*A)
    B=h/(sg*A)
    j=(1+sg)*B
    N=D+z-j*z
    t=sg*B*N/(1+e)
    same(m.subs(v,A0/A)-1,t,'late parameter')
    same(2*t**2/(e*sg),2*N**2/(z*(1+e)**2),'late bound')
    same(s.diff(N,z),1-j*(1+B*z),'N derivative')
    Om=(1-h*(1+B*z)/A)/(1+e)
    same(s.diff(A*(1+e),z)/(A*(1+e)),-B*Om,'Omega')
    DD=(s.diff(t,z)/t)/(s.diff(e,z)/e)
    w0=z/(D+z)
    same(2*DD-1,(2*w0-1-2*j*w0*(1-w0+B*z)/(1-j*w0)-2*B*z*(1-Om))/(1+2*B*z),'transfer D')
    same(2*N*N/z,8*D*(1-j*w0)**2/(1-(2*w0-1)**2),'middle')
    y=variables('y')
    Ay=A.subs(z,y*y)
    fac=y*h/Ay
    By=B.subs(z,y*y)
    same(s.diff(fac,y),fac/y*(1+2*By*y*y),'scaled derivative 1')
    same(s.diff(fac,y,2),fac/y*(6*By*y+8*By**2*y**3),'scaled derivative 2')
    same(h*s.diff(fac,h)/fac,1+By*((1+D)*sg**2/(sg+h)**2+y*y),'h derivative')
    same((sg*b-a-sg*(Ay-a))/h,D+y*y,'d in physical variables')

def stationary():
    sg,E,F,U,y,A=variables('sg E F U y A')
    d=sg*E*F/A
    j=-d*(1-y)*(1-2*y)
    U0=E*y
    W=U0+d+j
    C=(E+d)*(A+sg*E)/E
    der=lambda g:y*(1-y)*s.diff(g,y)
    lap=lambda g:d*der(der(g))
    same(lap(U0)+U0*(-d-U0+W),0,'stationary trial first')
    same((lap(W)+C*U0-(A+sg*U0)*W)/(y*(1-y)),
         sg*E**2-2*A*d+(1+sg)*E*d*(1-2*y)+d*d*(3-14*y+12*y*y),'stationary trial second')
    same(s.integrate(sg*U*(E-U)*(U-F),(U,0,E)),sg*E**3*(E-2*F)/12,'area integral')
    # An exact local divergence identity; integrating gives (15).
    t=variables('t')
    u=s.Function('u')(t)
    j=-s.diff(u,t,2)/u
    v=s.diff(u,t)
    a=A+(1+sg)*u
    H=a*v**2/2+u*v*s.diff(j,t)-s.diff(u*v,t)*j-s.diff(u,t,2)**2/2
    same(-u*v*(a*j-s.diff(j,t,2))-s.diff(H,t),
         -(1+sg)*v**3/2-3*v*s.diff(u,t,2)**2/u,'area divergence')
    T=variables('T')
    same((T*(2+T)-T*T)**2-4*T*T,0,'fold discriminant')
    D=variables('D',positive=True)
    x=8*D**2/(9*(1+s.sqrt(1+8*D/9))**2)
    same(x-2*(D-x)**2/9,0,'area root')
    same(2*(D+2*D*D/(1-6*D))**2/(2*D*D/(1-6*D)),1-2*D*(1-8*D)/(1-6*D),'last-switch bracket')

def phase():
    y,la,T,q,v,e,sg,m=variables('y la T q v ell sg m',positive=True)
    u=s.sqrt(T)*y/(s.sqrt(sg)*e)
    w=u+v-1
    al=1/e**2
    d=((1+e*e)*(m-1)+(1+sg)*e*e)/(s.sqrt(sg)*e)
    rhs=-m*(1+al)*u+(al+sg*u)*w+u*v
    same(e*e*rhs,(1+(1+sg)*s.sqrt(T)*e*y/s.sqrt(sg))*v-1-d*s.sqrt(T)*y+T*y*y,'reduced V')
    f=(q*q-1)/2
    phi=y*(1-y)
    M=la**2*(1+2*f)
    W,fp=variables('W fp')
    G=W+(la**2-1)*f/y+(la**2+1)*(q-1)**2/(2*y)
    r=la**2*((1-2*y)*q*q+phi*fp)-(la**2+1)*q+(1+T*y+y*W)
    same(r/y,la**2*((1-y)*fp-4*f)-(2*la**2-T-G),'phase F')
    z=s.Function('Z')(y)
    dot=lambda g:phi*s.diff(g,y)
    same(phi*s.diff(phi*z,y,2),dot(dot(z))+(1-2*y)*dot(z)-2*phi*z,'dot derivatives')
    Z,Zp,S,eta,B,V1,V2=variables('Z Zp S eta B V1 V2')
    l=1-2*y
    val=e**2*(M*(phi*V2+(Z-S)/e**2+l*Zp-2*phi*Z)-B*(V1+l*Z+Zp))-(1+eta*y)*Z
    same(val,(M-1)*(Z-S)+e**2*(M*l-B)*Zp-(eta*y+e**2*(2*M*phi+B*l))*Z+e**2*(M*phi*V2-B*V1)-S,'fixed-point residual')
    same(s.diff(s.sqrt(T)-1/s.sqrt(T),T).subs(T,2)*s.sqrt(2)*s.Rational(7,5),s.Rational(21,20),'first correction')
    same(s.integrate(4*y*(1-y)**3,(y,0,1)),s.Rational(1,5),'first moment')
    same(s.integrate(4*y*y*(1-y)**3,(y,0,1)),s.Rational(1,15),'second moment')

def filters():
    sg,a,p,h,d,R,v,u=variables('sg a p h d R v u',positive=True)
    q=1-sg
    A=a+p
    C=q*p*(1+sg/A)
    same(A*(C-A),-sg*p*p+(q*sg-(1+sg)*a)*p-a*a,'exclusion quadratic')
    same((q*sg/(1+sg+2*s.sqrt(sg))).subs(sg,u**2),u**2*(1-u)/(1+u),'cutoff')
    cut=u**2*(1-u)/(1+u)
    same(s.diff(cut,u),2*u*(1-u-u*u)/(1+u)**2,'cutoff derivative')
    u0=(s.sqrt(5)-1)/2
    same(cut.subs(u,u0),u0**5,'sharp uniform maximum')
    kap=R*d-h
    den=1+d*v*(v-1)
    der=s.diff((1+kap*v)/den,v)*den**2
    same(der,kap+d-2*d*v-kap*d*v*v,'m slope')
    same(der.subs(v,1),-R*d*d+(R-1+h)*d-h,'endpoint')
    same((R-1+h-2*s.sqrt(R*h)),(s.sqrt(R)-s.sqrt(h))**2-1,'AM-GM')

if __name__=='__main__':
    for test in [reduction,trials,change,stationary,phase,filters]:
        test()
        print('PASS',test.__name__,passed)
    print('Total',passed,'exact identities. No claim of formal theorem verification.')