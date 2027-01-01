"""Symbolic algebra audit, separate from enclosures. Requires SymPy.
Run with python -B symbolic.py. No wave files and no imported solver required.
"""
import sympy as s
from sympy import Rational as Q
x,A,k,D,h,u,v=s.symbols('x A k D h u v',positive=True)
R=s.Function('R')(x)
G=A+k*x
w=x/G
K=(6*A+k*x)/(8*x*G**2)
L=A*k*(A+4*k*x)/(2*x*x*G**4)
M=(3*A**3+10*A**2*k*x+2*A*k**2*x**2+k**3*x**3)/(4*x**3*G**4)
count=0
def same(a,b,name):
    global count
    gap=s.factor(s.together(a-b))
    if gap!=0:raise ArithmeticError(name,gap)
    count+=1

same(K,(5*w.diff(x)/x+w/x**2)/8,'K')
same(L,(w.diff(x,2)/x).diff(x)/4,'L')
same(M,-K.diff(x)/x-L,'M')
# Substitute R(v)=(U')^2 and j(v)=-R'(v)/(2 v).
j=-R.diff(x)/(2*x)
reaction=G*j-(R*j.diff(x,2)+R.diff(x)*j.diff(x)/2)
flux=-R/2-w*R*j.diff(x)+((w*R).diff(x)-w*R.diff(x)/2)*j
flux+=w.diff(x,2)*R**2/(4*x)+w*R.diff(x)**2/(8*x)
same(w*reaction-flux.diff(x),K*R.diff(x)**2-L*R**2,'area derivative')
same(w*reaction-(flux+K*R**2/x).diff(x),K*(R.diff(x)-R/x)**2+M*R**2,'area square')
print('PASS  weighted area and flux',count)

f,delta,y,chi,tau=s.symbols('f delta y chi tau',positive=True)
ep=2*delta/(1+f+s.sqrt((1+f)**2+4*f*delta))
same((1+f)*ep+f*ep**2,delta,'rationalized square root')
e=s.symbols('e',positive=True)
de=-e*(1+e)/(1+f+2*f*e)
same(s.diff((1+f)*e+f*e*e,f)+de*s.diff((1+f)*e+f*e*e,e),0,'e derivative')
same(e*e+2*f*e*de,(1-f)*e*e/(1+f+2*f*e),'x derivative')
sigma,E,F,t=s.symbols('sigma E F t',positive=True)
Y=s.Function('y')(t)
P=s.Function('P')
J=s.Function('J')(Y)
BJ=s.Function('B')(Y)
b=sigma*E**2/A**2
dd={Y.diff(t,2):-A*b*Y*J,Y.diff(t)**2:A*b*BJ}
same((P(Y).diff(t,2)/A).subs(dd),
     b*(BJ*P(Y).diff(Y,2)-Y*J*P(Y).diff(Y)),'chain rule')
same((E*Y).diff(t,2).subs(dd),-E*Y*(sigma*E**2/A)*J,'scaled first')
V0=(1+chi*y)
sigEst=sigma/(1+sigma)**2
same(sigEst*((1+sigma)*E/A)**2,b,'second parameter')
print('PASS  scaling and changes of variable',count)

def integ(p):return -2*s.integrate(y*p,(y,0,y))
def bilinear(p,g):return integ(p)*s.diff(g,y,2)-y*p*s.diff(g,y)
a,d=s.symbols('a d',integer=True,nonnegative=True)
same(s.simplify(bilinear(y**a,y**d)*y**2),-d*(a+2*d)*y**(a+d+2)/(a+2),'monomial')
p=[(1-y)*(y-f)]
for i in range(1,5):
    p.append(s.expand(-y*p[-1]+tau*sum(bilinear(p[j],p[i-2-j]) for j in range(i-1))))
for i,z in enumerate(p):
    if s.degree(z,y)>i+2:raise ArithmeticError('degree')
    rem=-z+(p[0] if i==0 else -y*p[i-1])
    rem+=tau*sum(bilinear(p[j],p[i-2-j]) for j in range(i-1))
    same(rem,0,'order '+str(i))
mom=[s.factor(2*s.integrate(y*q,(y,0,1))) for q in p]
same(mom[0],Q(1,6)-f/3,'M0')
same(mom[1],f/6-Q(1,10),'M1')
same(mom[2],(5*f*f*tau-18*f*tau-3*f+7*tau+2)/30,'M2')
same(mom[3],-(441*f*f*tau-1001*f*tau-42*f+382*tau+30)/630,'M3')
sol=Q(1,2)-chi/20+(1-3*tau)*chi**2/40+(187*tau-43)*chi**3/2800
sol+=(246*tau**2-342*tau+59)*chi**4/5600
T=s.expand(sum(chi**n*m.subs(f,sol) for n,m in enumerate(mom)))
for i in range(5):same(T.coeff(chi,i),0,'implicit root '+str(i))
# Independent expansion of the scalar equal-area ratio.
def weight(i):
    return sum((-chi)**j/((i+j+2)*(i+j+3)) for j in range(5))
same(s.series(weight(1)/weight(0),chi,0,5).removeO(),sol.subs(tau,0),'scalar roots')
same(Q(16,27)*Q(2,3)/20,Q(8,405),'bias order one')
same(Q(16,27)*Q(3,40)*Q(4,9),Q(8,405),'bias order two')
print('PASS  recurrence, fourth-order formula, two bias orders',count)
i=s.symbols('i',integer=True)
same(s.summation((i+2)**2/s.Integer(2)**i,(i,0,s.oo)),22,'eta sum')
same(s.summation((3*i+1)/s.Integer(2)**(i-3),(i,3,s.oo)),26,'slope sum')
print('PASS  majorants',count)
# Global side, upper-end strip and local crossing.
la,u0,R0,J0,z,T=s.symbols('la u0 R0 J0 z T',positive=True)
k=1+sigma
same(s.integrate(6*y*(1-y)*(y-Q(1,2))**2,(y,0,1)),Q(1,20),'variance')
same(2*chi/(1+chi/2)/20,chi/(10+5*chi),'covariance lower bound')
z=2+T/9
gap=s.sqrt(z*z-Q(32,9))
D=(3*gap-z)/2
same(D.subs(T,0),0,'D at zero')
same(D.diff(T).subs(T,0),Q(4,9),'D derivative')
same(D.diff(T,2),-Q(16,243)/gap**3,'D concavity')
L=s.symbols('L',positive=True)
poly=2*L**2+(3*sigma-2)*L-5*(1+sigma)
same((2*L+5*sigma)*(L-k)-5*(1-sigma)*k,poly,'critical equation')
same(poly.subs(L,Q(9,4)),Q(5,8)+Q(7,4)*sigma,'L upper bound')
u0=Q(4,3)+T/5
same(u0**2-z*u0+Q(8,9),T*(4*T/225-Q(2,135)),'upper endpoint root')
rhs=u0*(9*u0-20*T)/40-Q(8,9)*T*T
same(rhs,Q(2,5)-Q(41,75)*T-(Q(91,1000)+Q(8,9))*T*T,'strip')
same(rhs.subs(T,Q(5,12)),Q(109,51840),'strip margin')
if Q(109,51840)<=Q(1,500):raise ArithmeticError('strip margin')
base=1/(1+s.exp(t/s.sqrt(2)))
same(base.diff(t,2)+base*(1-base)*(base-Q(1,2)),0,'limiting wave')
same(base.diff(t),-base*(1-base)/s.sqrt(2),'translation kernel')
t1=-J0/30
t2=-J0*(2*J0/135-Q(4,27)+2/(3*R0))/20+(1-3*tau)*J0**2/90
ep1=Q(2,3)
ep2=-4*t1/9-Q(4,27)
same((1+Q(1,2))*ep2+t1*ep1+ep1**2/2,0,'e second term')
ch1,ch2=J0*ep1,J0*(ep2+ep1/R0)
same(-ch1/20,t1,'f slope')
same(-ch2/20+(1-3*tau)*ch1**2/40,t2,'f second term')
rf=4*f/(1+f)**2
at=lambda expr:expr.subs(f,Q(1,2))
co1=rf*(1-rf)/2
co2=rf*(-1-4*rf+5*rf**2)/16
rp=s.symbols('rp',positive=True)
exp=s.series(rp*((1+s.sqrt(1+delta))/(1+s.sqrt(1+rp*delta)))**2,delta,0,3).removeO()
same(exp.subs(rp,rf),rf+co1*delta+co2*delta**2,'rationalized position')
same(at(rf.diff(f)*t1+co1),(20-8*J0)/405,'P at zero')
quad=at(rf.diff(f)*t2+rf.diff(f,2)*t1**2/2+co1.diff(f)*t1+co2)
same(quad.subs(J0,Q(5,2)),-(60*tau-13+24/R0)/486,'P derivative')
print('PASS  global side, upper strip, transverse expansion',count)
# Theorem 2.3. Verify the differentiated equation in y before changing to t.
y=s.symbols('y',positive=True)
beta=s.symbols('beta',positive=True)
JJ=s.Function('J')(y)
BB=s.Function('B')(y)
P=JJ.diff(y)
V=P.diff(y)
bsub={BB.diff(y,2):-2*JJ-2*y*P, BB.diff(y):-2*y*JJ}
op=lambda v:-beta*(BB*v.diff(y,2)-y*JJ*v.diff(y))+(1+chi*y)*v
qq=(1-y)*(y-f)
same((op(JJ)-qq).diff(y,2).subs(bsub),
     op(V)+4*beta*y*JJ*V.diff(y)+beta*(4*JJ+5*y*P)*V+
     2+2*chi*P+2*beta*P**2,'curvature operator')
zz=s.Function('z')(t)
gg=zz.diff(t)/zz
w2=zz**(-2)
tmp=(-beta*w2.diff(t,2)-4*beta*gg*w2.diff(t)+(1+chi*y+4*beta*JJ+5*beta*y*P)*w2)/w2
same(tmp.subs(zz.diff(t,2),-(JJ+y*P)*zz),1+chi*y+beta*(2*JJ+3*y*P+2*gg**2),'singular barrier')
psi=y/(1+chi*y)
av=(5*y*psi.diff(y)+psi)/2
bv=-psi.diff(y,2)
primitive=psi*BB*P-psi.diff(y)*BB*JJ+psi*y*JJ**2/2
same((psi*(BB*V-y*JJ*P)+av*JJ**2+bv*BB*JJ-primitive.diff(y)).subs(bsub),0,'difference area flux')
same(bv.diff(chi),2*(1-2*chi*y)/(1+chi*y)**4,'b derivative')
same(integ((1-y)*(y-Q(1,2))),y*y*(1-y)**2/2,'first integral')
w=s.symbols('w',positive=True)
u=4*(1+w)/3
v=Q(8,9)/u
same(v/u,1/(2*(1+w)**2),'test fraction')
TT=6*w*(1+2*w)/(1+w)
same(9*(u+v-2),TT,'test parameter')
same(TT*u,8*w*(1+2*w),'test chi')
same((v/u-Q(1,2))/w,-(2+w)/(2*(1+w)**2),'test difference quotient')
print('PASS',count,'identities. Infinite-dimensional arguments require separate review.')