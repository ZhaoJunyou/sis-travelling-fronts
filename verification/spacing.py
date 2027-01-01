"""Independent exact checks for the local ordering theorem. Requires SymPy.
All series are finite jets. Analytic error estimates are proved in the text.
"""
from sympy import symbols, Rational as R, sqrt, integrate, diff, factor, expand, series
count=0
def check(e, name):
    global count
    if factor(e)!=0:
        raise ArithmeticError(name, factor(e))
    count+=1

Y,a,t,d,J,V,L=symbols("Y a t d J V L", positive=True)
# V = nu_0. L denotes the parameter R, not a length.
def jet(expr, var, n):
    return expand(series(expr,var,0,n+1).removeO())
def coeff(expr, var, n):
    return expand(expr).coeff(var,n)
def avg(p):
    return integrate(expand(4*(1-Y)**3*p),(Y,0,1))
def active():
    # Directly insert the proposed jets into both profile equations.
    T=2+7*sqrt(2)*a/5+(R(607,750)+3*V/5)*a**2
    eta=jet(a*sqrt(T),a,2)
    A=1+2*Y
    P=jet((1+T*Y)/(1+eta*Y),a,2)
    phi=Y*(1-Y)
    F1=-2*sqrt(2)*Y/5
    Z2=-1-2*Y+12*Y**2
    value=expand((1-Y)*P+phi*V*a**2*Z2)
    # Reaction balance through order two in epsilon.
    r=expand((1+eta*Y)*value-(1-Y)*(1+T*Y)-V*a**2*(
        phi**2*(1+2*a*F1)*diff(value,Y,2)-Y*value*diff(value,Y)))
    for i in range(3):check(coeff(r,a,i),'second profile '+str(i))
    # The missing second coefficient of F follows by quadrature.
    G2=coeff(-eta*P+V*a**2*Z2+(a*F1)**2/Y,a,2)
    check(avg(G2)+coeff(T,a,2),'solvability')
    F2=factor(integrate(((1-Y)**3*(G2-avg(G2))).subs(Y,t),(t,Y,1))/(1-Y)**4)
    check(F2.subs(Y,0),'decay')
    F=expand(a*F1+a**2*F2)
    Q=1+F-(a*F1)**2/2
    res=expand(phi*diff(phi,Y)*(1+2*F)+phi**2*diff(F,Y)-2*phi*Q+Y*value)
    for i in range(3):check(coeff(res,a,i),'first profile '+str(i))
    zeta=9*V/20-R(11,2000)
    ds=1/sqrt(2)+21*a/20+zeta*a**2/sqrt(2)
    check(jet(ds**2*T-(T-1)**2,a,2),'critical curve')
    A1=1-21*J/20
    w=d+2*A1*d**2+(8*A1**2-21*J/(10*L)-2*zeta*J**2)*d**3
    # eps=J*y/(1-d/L-J*y^2/k), with y=sqrt(2)*w.
    # The omitted denominator terms affect the next order only.
    eps=sqrt(2)*J*(d+(2*A1+1/L)*d**2)
    res=expand(d+2*w**2-sqrt(2)*w*ds.subs(a,eps))
    for i in range(4):check(coeff(res,d,i),'last root '+str(i))
    lb=1+4*A1*d+(20*A1**2-21*J/(5*L)-4*zeta*J**2)*d**2
    for i in range(3):check(coeff(w**2-d**2*lb,d,i+2),'L_b '+str(i))
    return expand(lb)

def standing():
    f1=-J/30
    f2=-J/20*(2*J/135-R(4,27)+2/(3*L))+(1-3*V)*J**2/90
    f=R(1,2)+f1*d+f2*d**2
    e0=R(2,3)
    e1=2*J/135-R(4,27)
    e2=2*(45*J**2*L*V-13*J**2*L-10*J*L+45*J+200*L)/(6075*L)
    e=e0*d+e1*d**2+e2*d**3
    chi=J*e*(1+d/L)
    P=f-R(1,2)+chi/20-(1-3*V)*chi**2/40
    for i in range(3):check(coeff(P,d,i),'f_M '+str(i))
    for i in range(4):check(coeff((1+f)*e+f*e**2-d,d,i),'root equation '+str(i))
    lm=1-(20+J)*d/45+(500+50*J+(11-45*V)*J**2-45*J/L)*d**2/2025
    for i in range(3):check(coeff(9*f*e**2-2*d**2*lm,d,i+2),'L_M '+str(i))
    ln=1-d/2+5*d**2/16
    check(jet(4*(sqrt(1+d)-1)**2-d**2*ln,d,4),'fold')
    return expand(lm),ln

def ratio(a,b,scale):
    return expand(scale*(1+(coeff(a,d,1)-coeff(b,d,1))*d+
                   (coeff(a,d,2)-coeff(b,d,2)+coeff(b,d,1)**2-coeff(a,d,1)*coeff(b,d,1))*d**2))
def signs():
    b=active()
    m,n=standing()
    bm=ratio(b,m,9)
    bn=ratio(b,n,8)
    mv=ratio(m,n,R(8,9))
    check(coeff(b,d,1)-R(1,5)*(20-21*J),'cutoff one')
    check(coeff(bm,d,1)-R(4,5)*(50-47*J),'cutoff two')
    check(coeff(bn,d,1)-R(12,5)*(15-14*J),'cutoff three')
    check(coeff(mv,d,1)-(20-8*J)/405,'cutoff four')
    for u,target in ((R(20,21),b-1),(R(15,14),b-n)):
        check((coeff(target,d,2)+21*J/(5*L)+4*(9*V/20-R(11,2000))*J**2).subs(J,u),'endpoint '+str(u))
    check(coeff(bm,d,2).subs(J,R(50,47))+R(40,6627)*(3000*V-29+6627/L),'endpoint 50/47')
    check(coeff(mv,d,2).subs(J,R(5,2))+(60*V-13+24/L)/486,'endpoint 5/2')
    print('PASS',count,'identities for the four local ordering cutoffs and borderline terms.')
if __name__=='__main__':signs()