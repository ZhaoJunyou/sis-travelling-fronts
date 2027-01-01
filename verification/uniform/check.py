"""Exact arithmetic for the constants in the selection and spacing estimates.

Run with Python >= 3.9, e.g. python -S -B check.py. Standard library only.
Checks algebraic margins, never assumes a floating-point approximation.
The comparison and existence arguments in the paper still require review.
"""
from fractions import Fraction as F

n = 0

def check(condition, name):
    global n
    n += 1
    if not condition:
        raise ArithmeticError(name)

def d(x):
    return F(str(x))

def add(*a):
    return [sum(c[k] for c in a if k < len(c)) for k in range(max(map(len,a)))]

def mul(*a):
    v = [F(1)]
    for p in a:
        w = [F(0)] * (len(p)+len(v)-1)
        for i,u in enumerate(v):
            for j,t in enumerate(p):
                w[i+j] += u*t
        v = w
    return v

def sc(c,p):
    return [v*c for v in p]

def val(p,x):
    return sum(a*x**i for i,a in enumerate(p))

def bridge():
    # Set s=(5+8x)/(1+x). Put k=(16-2s)/s^2, g=2/25.
    # Compute 1-Psi with exact polynomials, separately from the
    # degree-six coefficients printed in the paper.
    a=[5,8]; b=[1,1]
    y=add(a,sc(-1,b))
    t=add(sc(16,b),sc(-1,a))
    H=add(sc(16,b),sc(-2,a))
    G=F(2,25)
    P=add(mul(y,t),sc(-G,mul(a,a)))
    V=add(sc(15,mul(a,a,b)),
          mul(add(sc(2,a),sc(-1,b)),add(sc(G,mul(a,a)),sc(-1,mul(H,b)))))
    # 1 - (a/y)^3 /2 * V/(15*a*a*b) * (y*t/P)^2
    diff=add(sc(30,mul(y,b,P,P)),sc(-1,mul(a,V,t,t)))
    den=sc(30,mul(y,b,P,P))
    coeff=[274375,2962625,10838350,18085870,14507582,5110048,533376]
    printed=sc(18,mul(b,y,[350,855,424],[350,855,424]))
    check(mul(diff,printed)==mul(den,coeff), 'bridge polynomial')
    check(min(coeff)>0 and min(printed)>0,'positive for x>=0 incl infinity')
    check(F(1,2)*F(8,7)**3*(1+G)/(1-G*F(8,7))**2<1, 's>=8')
    check(F(1,16)+F(17,16)/80<G,'reference lower bound for t')
    check(F(17,16)*25<29,'S>5')
    print("PASS  7 exact bridge coefficients",coeff)

def ranges():
    # All the affine bounds below reduce to the endpoints on either
    # side of sigma=1/5. At 0 and 1 they are interpreted as limits.
    global J,B,E
    J=F(43,500); B=F(1,14); E=F(1,600)
    for s in (F(0),F(1,5),F(1)):
        M=max(16,10+30*s)
        D=M-2 # sigma A/h > M - 2 on the late interval
        check(M-s>=15,'R')
        check((1+s)/M<=F(3,40),'rho')
        check(1/D<=B and (1+s)/D<=J and s/D<=F(1,38),'B,j,h/A')
        check((M-F(3,2))*d(.064)*F(4,3)>=1+s,'w from j bound')
    # (8+30*s)*(1+s)-64*s>0 and
    # (10+30*s-1.5)^2 *(.024*4/3)^2 > s.
    check(26**2<4*8*30,'e/(j z) <= 1/64')
    check(4*F(17,2)*30*d(.032)**2>1,'w from ell bound')
    check(F(3,4)*B/38<E,'e')
    check((1-(1+F(3,4)*B)/38)/(1+E)>d(.97),'Omega')
    j=J
    check(2*(d(.70)-F(3,4)*j)**2/(F(3,4)*(1+E)**2)>(1+j*d(.70)/2)**2,'P at reference')
    check(8*F(1,6)*(1-j)/(1+E)**2>(1+j*F(11,12)/2)**2,'P for delta=1/6')
    check(F(3,4)*(1-F(13,60)/(16-F(19,20)))>F(1,2),'z at reference cutoff')
    print('PASS  coordinate bounds and both endpoints of the bridge')

def transfer():
    check((1+F(3,4)*B)**2/(2*(1-J*F(5,4)))+F(3,2)*d(.03)<d(.69),'2D numerator cost')
    check(1+F(3,2)*B<F(9,8),'2D denominator')
    # To upper-bound (1+Lj/2)^2 / ((1-aj)(1-bj)) by 1+Cj
    # subtract 1, divide by j, then use j<=J.
    for L,a,b,c,nu in [
        (d(.378),F(1,32),F(1,4),d(.70),None),
        (F(2,3),F(1,16),d(.354),d(1.2),F(1,5)),
        (F(11,12),F(3,32),d(.434),d(1.7),F(1,2))]:
        v=(L+a+b+L**2*J/4)/((1-a*J)*(1-b*J))
        check(v<c,'right cost '+str(c))
        check(((nu/J if nu is not None else d(1.6))-d(.69))*F(8,9)>c,'right margin')
    check(d(.354)**2>=F(1,8) and d(.434)**2>=F(3,16),'square roots')
    check(F(1,8)+F(3,40)/32<d(.128),'delta elementary range')
    check((1-d(1.6)*J)/2>d(.43),'omega lower')
    # (1-.43*j)^2 < (1-.62*j)*(1-2.56*j^2)
    check(d(.86)-d(.62)>(d(.43)**2+d(2.56))*J,'central square')
    check(2*d(.128)/(1-d(1.6)*J)<d(.30),'L central')
    check(d(.62)-F(1,4)>d(.30)+F(9,4)*J*d(.30)**2,'L margin')
    check(d(1.6)*F(8,9)>d(1.4),'left derivative')
    check(d(.26)**2+4*d(.13)<d(.77)**2,'left square root')
    check(2*d(.13)/64+(1+3*J*d(.26)/4)*(d(.26)+d(.77))/2<d(.54),'left cost')
    check(d(.13)+d(.54)+d(.13)*d(.54)*J<d(.70),'left denominator')
    check((1-J*(1+B/4))/(1+B/2)>d(.86),'delta<=0, z<=1/4')
    print('PASS  two transfer directions and elementary central interval')

def distances():
    # At the test point x=8t^2/9: 3*sqrt(17)>37/3.
    check(9*17>F(37,3)**2,'stationary comparison D(3)')
    check(F(8,3)>2+F(13,48),'positive logistic residual')
    check(F(15,16)>F(8,9),'A lower estimate')
    # On 0<z<=2delta^2, 0<delta<=1/6.
    check(2*(1-J)>d(1.8),'P below test')
    check(J*F(4,3)/2<d(.06) and J/192<d(.001),'t and e at test')
    check((1+d(.001)/6)*(1+d(.06)/6)<1+d(1.8)/6,'strict comparison')
    # z=2delta^2/(1-6delta), 0<delta<=.1
    check(J+F(9,4)*J**2*d(.15)<2*(1-8*d(.1)),'L above test')
    print("PASS  finite threshold spacing")

def complex_bounds():
    # L <= .024, D*L <= .064, scaled radius at most 1.
    L=d(.024)
    check(d(.064)**2*d(2.18)<d(.096)**2,'eta')
    check(4*d(.016)**2/3<d(.0185)**2,'convolution')
    check(d(.938)**2<d(.88),'sqrt .88')
    check(4*d(.06)*d(.10)/(1+d(.938))**2<d(.0064),'Q')
    b=d(.0249); a=d(.096)*d(2.18)/5
    check(d(.096)+a+b<d(.163),'T')
    check(a+b/2<d(.055) and a+2*b<d(.092),'F')
    t=d(.12)*d(.0345)+d(4.32)*L*d(.0185)+(d(.096)+d(3.76)*L**2)*d(.0185)
    t+=d(1.096)*L**2*(d(.56)*d(2.18)+d(3.2)*d(3.18))
    check(t<d(.0151),'S')
    check(d(1.349)**2<d(1.82) and d(1.414)**2<2,'sqrt lower')
    check(d(.064)*d(.18)/(d(1.349)+d(1.414))<d(.0042),'eta remainder')
    check(d(1.4)*d(.0042)+d(.096)*d(.276)/5+d(.096)**2*d(2.18)/15+b<d(.0375),'T remainder')
    check(3*d(.0375)/(4*d(1.414))+d(5.18)*d(.18)**2/(8*d(1.82)**2*d(1.349))<d(.025),'d remainder')
    check(d(.70711)**2>F(1,2),'sqrt upper')
    check(d(.70711)+d(.0672)*F(2,3)+d(.025)*F(4,9)<d(.765),'d upper')
    check(d(.0672)+d(.025)*F(9,2)*F(2,3)<d(.143),'d prime')
    check(d(.025)*18<=d(.45),'d double prime')
    check(F(4,3)*(1+B/2)<d(1.382) and F(4,3)*(3*B+B**2)<d(.293),'scaled derivatives')
    check(2*d(.143)*d(1.382)+(d(.45)*d(1.382)**2+d(.143)*d(.293))/2<1,'convexity')
    check(d(.765)+d(.143)*d(1.382)/2<1,'right slope')
    check(1-d(.143)*B/3>d(.996),'H delta')
    check(d(1.05)-d(.025)*d(.472)/d(.048)>d(.80),'fold lower')
    check(2*(3*d(.472))**2>4,'fold y0')
    check((d(1.05)+d(.025)*F(2,3)/d(.048))/(1-F(3,2)*F(3,40))<d(1.58),'fold upper')
    check(1/(8*(1-d(1.58)*F(3,40)))<F(1,6),'fold band')
    print('PASS  uniform complex ball, strict convexity and fold bounds')

def enclosure(x):
    from math import isqrt
    den=10**36
    lo=F(isqrt((x.numerator*den**2)//x.denominator),den)
    hi=lo+F(1,den)
    check(0<=lo and lo*lo<=x<hi*hi,'square root enclosure')
    return lo,hi

def width():
    check(d(.0625)*F(2,3)/d(.048)<d(.87),'Schwarz-Pick derivative')
    check(d(.0672)+d(.0625)*F(2,3)<d(.109),'d upper derivative')
    check((d(.765)+d(.109)*d(1.382)/2)/2<d(.421),'max y_c')
    check(d(1.92)*d(.421)**2*(1+F(3,2)*B)/((1-F(3,2)*F(3,40))*d(.996))<d(.43),'delta derivative')
    check(1-(2*F(7,6)+d(.43)*F(3,40))/16>d(.85),'a_c derivative')
    check(1/(8*(1-d(1.58)*F(3,40))*15)<d(.01),'relative width')
    print('PASS  monotonicity and relative width')

def example():
    sig=F(1,4)
    q=1-sig
    mu=om=d(.00472)
    ga=d(.25528)
    a=mu+om
    h=mu+ga-sig
    b=q-h
    R=sig*b/h
    p0=a*b/h
    D=(sig*b-a-sig*p0)/h
    rho=(1+sig)*h/(sig*q)
    check(0<h<=sig*q/max(16,10+30*sig),'sample range')
    check(D==d(.092) and R==d(18.5) and rho==F(1,15) and p0==d(.69856),'sample params')
    for ps,case in [('.04662','L'),('.10518','P'),('.68355','P'),('.68513','L'),('.69743','L'),('.69747','P')]:
        p=F(ps)
        A=a+p
        r=b-q*p/A
        alpha=A/r
        m=q*p*(1+sig/A)/(A+r)
        t=m-1
        yes=t>0 and ((2*alpha+9)*t*t+(1+sig)*t<sig if case=='L'
                     else 2*alpha*t*t>m*(sig+t))
        check(yes,'point '+ps)
    ll,lu=enclosure(1+D)
    rl,ru=enclosure(1+8*D/9)
    pn0=p0+h*(ll-1)**2/sig
    pn1=p0+h*(lu-1)**2/sig
    check(d(.6986409569)<pn0<pn1<d(.6986409570),'pN')
    check(p0+8*(pn0-p0)/9>d(.6986319617),'simple lower')
    check(p0+h*8*D*D/(9*sig*(1+rl)**2)<d(.6986323081),'simple upper')
    check(F(8,9)*((1+lu)/(1+rl))**2<d(.89317),'relative upper')
    for p in [d(.6986322587),d(.6986323081)]:
        A=a+p
        delta=sig*b-a-sig*p
        DL,DU=enclosure(delta*delta-4*sig*h*(p-p0))
        E0=(delta+DL)/(2*sig)
        E1=(delta+DU)/(2*sig)
        F0=(delta-DU)/(2*sig)
        F1=(delta-DL)/(2*sig)
        check(0<F0<F1<E0<E1,'positive roots')
        if p<d(.6986323):
            check(2*F1/E0+(1+sig)*F1/A+13*sig*(F1/A)**2/12<1,'tight lower')
        else:
            check(2*F0/E1>1,'tight upper')
    lower=F(1,8)+rho/10
    upper=1/(8*(1-d(1.58)*rho))
    a0=h-h*h/(q*(sig+h))
    def ac(x): return a0-h*h*x/(q*(sig+h))
    check(d(.00941552)<ac(upper)<ac(lower)<d(.00941966),'ac')
    check(d(.00948717)<a0<d(.00948718),'a0')
    check(d(.711)<100*lower/R<100*upper/R<d(.756),'proportion')
    print('PASS  six points, stationary enclosure, and example parameter width')


if __name__ == '__main__':
    bridge()
    ranges()
    transfer()
    distances()
    complex_bounds()
    width()
    example()
    print("PASS",n,"rational checks. This does not verify any infinite-dimensional proof.")