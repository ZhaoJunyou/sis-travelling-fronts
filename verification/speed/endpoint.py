"""Rational signs at r=0 and around the unique bistable stationary wave.
Independent of numerical solvers. Each sign is tested twice, in the ordinary
power basis and via a Chebyshev coefficient bound. All numbers are exact.
"""
from fractions import Fraction as F
from pathlib import Path
import sys,json
from polynomial import Poly,require
from independent import cheb_as_power,X,proof
p0=F('.69856')
def cases():
    return [('critical-low',p0,F('.001544268489339'),1),
            ('critical-high',p0,F('.001544268489341'),-1),
            ('stationary-left',F('.698632298174218'),F(0),1),
            ('stationary-right',F('.698632298174219'),F(0),-1)]

def data(p):
    a=F('.00944');q=F(3,4);sig=F(1,4)
    A=a+p
    r=F('.74')-q*p/A
    C=q*p*(1+sig/A)
    delta=F('.74')*sig-a-sig*p
    require(r<=0 and delta>0 and delta*delta+4*sig*r*A>0,'two roots or endpoint')
    require(C-r-A==delta-(1+sig)*r,'delta computation')
    return sig,A,r,C,delta

def proof_one(key,p,c,side,item):
    sig,A,r,C,delta=data(p)
    den=10**item['decimals']
    require(item['power']==1 and type(item['H'])==int,'wave data')
    H=F('.004')*F(item['H'],den)
    scale=F('.0016')
    d=scale*scale
    y=Poly([1,1],2)
    Q=Poly(item['Q'],den);Z=Poly(item['Z'],den)
    J=H+d*(Z+y*Z.dx());P=(1-y)*Q
    # Full physical wave residuals divided by H*y*d and A*y*d.
    f=P*(P+y*P.dx()-c/scale)+r/d+y*Z
    b=(d*P*P*y*J.dx()-J*(r+d*y*Z)+C*H-(A+sig*H*y)*(H+d*Z))*(1/(A*d))
    g=b+J*f*F(1,A)
    a1=(side*f).lower();a2=(side*g).lower()
    require(a1>0 and a2>0,(key,'residual',a1,a2))
    require(Q.lower()>0 and J.lower()>0 and H>0,'strict monotonicity')
    if r==0 and side==1:require(scale*Q.at(F(0))>c>0,'fast tail at endpoint')
    if r<0:require(c==0,'stationary trial')
    require(H>delta/(2*sig) and H<F('.74'),'left plateau/right side of quadratic vertex')
    W=H+d*Z.at(F(1))
    # For a definite residual, the plateau components bracket the larger root
    # and its second coordinate W*=U*-r. Verify this also directly.
    for value in (H,W+r):
        require(value>delta/(2*sig) and side*(r*A+delta*value-sig*value**2)>0,'plateau order')
    # Now apply the original equations before factoring out y.
    Z=cheb_as_power(item['Z'],den);Q=cheb_as_power(item['Q'],den)
    flow=-scale*X*(1-X)*Q
    def deriv(x):return flow*x.diff()
    def L(x):return deriv(deriv(x))+c*deriv(x)
    u=H*X;w=X*(H+d*Z)
    R1=L(u)+u*(r-u+w)
    R2=L(w)+C*u-(A+sig*u)*w
    counts=[proof(t) for t in (Q,w.diff(),(side*R1).strip(1),(side*R2).strip(1))]
    print('ENDPOINT',key,'scaled margins x1e15 >=',int(a1*10**15),int(a2*10**15),'pieces',counts)

def check(name='endpoint.json'):
    store=json.loads(Path(__file__).with_name(name).read_text(encoding='utf8'))
    for key,p,c,side in cases():proof_one(key,p,c,side,store[key])
    def disc(p):return (F('.00092')-(p-p0)/4)**2+F('.01')*(p0-p)
    require(disc(F('.698640956943275'))>0>disc(F('.698640956943276')),'fold')
    print('PASS endpoint speed, zero-speed brackets, and saddle-node location.')
if __name__=='__main__':check(*sys.argv[1:])
