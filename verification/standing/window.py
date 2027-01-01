"""Rational audit of the uniform crossing window in Theorem 2.3.
Every number is exact. This file audits the scalar bounds, not the PDE proof.
"""
from fractions import Fraction as F
Q=lambda n:F(str(n))
count=0
def check(ok,label):
    global count
    if not ok: raise ArithmeticError(label)
    count+=1

L=F(13,6)
J=F(49,20)
check(2*L*L-2*L-5>0 and 3*L-5>0,'L bound')
check(L/J<F(9,10) and (1+Q('.4'))**2>1+L/J,'R,T')
for t in [Q('.023'),Q('.4')]:
    check((2/L-F(41,75))*t-(F(8,9)-1/L+F(91,1000))*t*t>1/J-F(2,5),'outer exclusion')
T=Q('.023')
wd=T*(2+T)
check(wd==Q('.046529'),'delta')
w=Q('.004')
check(T<6*w and 1/(2*(1+w)**2)>Q('.49602'),'w, f')
s=Q('.082')
check(T*4*(1+w)/3/(F(2,5)-wd/2)<s,'chi')
check((-2/L+(F(16,9)-2/L)*T)*6<-Q('5.4'),'H derivative')
check(-Q('5.4')+4*(1+4*w)<0,'covariance factor')
check(8*J>=Q('19.6')>19,'secant ratio')
print('PASS  exclusion and strip coordinates',count)
b=s*s/4
P=Q('1.55')
V=Q('2.31')
M=Q('1.94')
check(b==Q('.001681'),'beta')
check(1-b/2>0 and (Q('1.5')+s/2)/(1-b/2)<P,'J gradient')
check(1-b*(2+3*P)>0,'barrier')
check(1-b*(2+5*P)>0 and (2+2*s*P+2*b*P*P)/(1-b*(2+5*P))<V,'J second')
check((P+V)/2<M,'T')
check(F(1,12**2*3)<Q('.05')**2,'y*q')
e=Q('.012')
Y=Q('.058')
check(Q('.05')+Q('.004')+b*M<Y,'yJ')
check(Q('.004')+s*Q('.05')+b*M<e,'J comparison')
dj=Q('.2')
check(1-b*(P+V)>0 and (F(1,19)+Y+s*M/2)/(1-b*(P+V))<dj,'difference')
print('PASS  gradient, barrier and finite differences',count)
a=[-F(1,2),F(3,2),-F(1)]
def signed(i,p,x=F(1)):
    return sum(c*x**(i+j+1)/(i+j+1) for j,c in enumerate(p))
def absol(i):
    return signed(i,a)-2*signed(i,a,F(1,2))
aa=[F(0)]*5
for i,x in enumerate(a):
    for j,y in enumerate(a):
        aa[i+j]+=x*y
check(absol(1)==F(1,32) and absol(2)==F(1,64),'q absolute moments')
check(signed(1,aa)==F(1,240) and signed(2,aa)==F(1,840),'q quadratic moments')
m=Q('.038')
check(absol(1)+e/2<m,'first moment')
check(signed(1,aa)-2*absol(1)*e>Q('.0034'),'second lower')
check(signed(1,aa)+2*absol(1)*e+e*e/2<Q('.005'),'second upper')
check(signed(2,aa)+2*absol(2)*e+e*e/3<Q('.0017'),'higher moment')
check(F(2,27)+e<Q('.087') and F(1,60)+e/3<Q('.021'),'B')
check(3/(1+s)**2>Q('2.56'),'coefficient lower')
check(Q('2.56')*Q('.0034')-2*s*Q('.087')*m>Q('.008'),'N lower')
check(3*Q('.005')+2*s*Q('.087')*m<Q('.016'),'N upper')
dn=Q('5.5')*Q('.0017')+6*m*dj+2*Q('.087')*m+2*s*dj*(m+Q('.021'))
check(dn<Q('.064'),'difference of numerator')
check(6*(1+s)*Q('.064')+(6*(1+s))**2/12*Q('.016')<Q('.48'),'difference of D')
check(Q('.048')-Q('.48')*s>0,'strict increase')
print('PASS ',count,'rational checks for the unique crossing')
# Explicit separation away from the crossing in Theorem 2.3.
check(2*(1+T)*6*(1+4*w+2*w**2)<13,'delta slope')
check(Q('0.88')/(Q('.5')*(Q('1.5')+wd))>Q('.5'),'conversion to f')
check(1/(2*(1+w)**2)-w*w/2>Q('.496'),'test separation')
check(F(5,2)*wd/(Q('1.496')*(1-wd/Q('.8')))<Q('.083'),'nearby chi')
check(Q('.083')*(F(10,9)+F(11,18)*Q('.083'))<Q('.1'),'chi slope')
check(T*4*(1+w)/3/(F(2,5)-wd/2)<Q('.0818') and Q('.0818')+w*w/20<s,'chi perturbation')
check(19*(1+w/2)<8*J-w/20,'secant perturbation')
check(F(3,2)/(1+w)**3>Q('1.4')>Q('.513')>F(1,2)+F(1,80),'covariance perturbation')
check(4*13*13<1000,'metric conversion')
check((2+Q('.4')/9)**2-F(32,9)<F(5,8) and F(5,8)**3<F(1,4),'curvature denominator')
check(F(32,243)>Q('.13') and F(4,3)+F(2,9)*Q('.4')<F(13,9),'D curvature, u')
check(F(9,400)*F(5,19)*F(25,144)>F(1,1000),'outer quantitative gap')
print('PASS ',count,'rational checks including the global gap')
