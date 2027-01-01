"""Audit the numerical statements in Section 14 against their input data.

All inequalities involving the reported analytic brackets use exact rationals.
The last comparison is a consistency check of stored decimal collocation data.
If the optional argument points to main.tex, check the printed chart and tables.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys,csv,json,re

root=Path(__file__).resolve().parent

def need(ok,name):
    if not ok:
        raise ArithmeticError(name)

def scaled_sqrt(x):
    scale=10**50
    n=isqrt(x.numerator*scale**2//x.denominator)
    need(n*n*x.denominator<x.numerator*scale**2<(n+1)**2*x.denominator,'sqrt')
    return F(n,scale), F(n+1,scale)

def main(source=None):
    tex=Path(source).resolve().read_text(encoding='ascii') if source else ''
    if source:
        need('Repeated changes in speed selection and front reversal' in tex,'manuscript')
    sig=F(1,4)
    a=F('.00944')
    h=F('.01')
    p0=F('.69856')
    delta=F('.092')
    need((1-sig-h)*a==p0*h and sig*(1-sig-h)-a-sig*p0==h*delta,'path')
    lo,hi=scaled_sqrt(1+delta)
    N0,N1=h*(lo-1)**2/sig,h*(hi-1)**2/sig
    need(F('.698640956943275')<p0+N0<p0+N1<F('.698640956943276'),'p_N')
    L=F('.698632298174218858601615935770')-p0
    M=L+F(1,10**30)
    need(F('.893044762972514')<L/N1<M/N0<F('.893044762972515'),'Theta_M')
    last_lo,last_hi=F('.69745347909'),F('.69745347910')
    need(F('15.3049632')<(p0-last_hi)/M<(p0-last_lo)/L<F('15.3049634'),'last length')
    print('PASS  stationary fraction and ratio of lengths from the reported intervals')
    outer=[('0.04662','0.10518'),('0.68355','0.68513'),('0.69743','0.69747')]
    keys=sorted(json.loads((root/'speed/witnesses.json').read_text()),key=F)
    need(len(keys)==6,'six transition endpoints')
    for i,(left,right) in enumerate(outer):
        x,y=keys[2*i:2*i+2]
        need(F(left)<F(x)<F(y)<F(right),'nested transition brackets')
        for p,linear in [(F(left),i!=1),(F(right),i==1)]:
            A=a+p
            r=h*(p0-p)/A
            alpha=A/r
            m=(1-sig)*p*(1+sig/A)/(A+r)
            t=m-1
            need(t>0,'positive t')
            if linear:
                need((2*alpha+9)*t*t+(1+sig)*t<sig,'explicit linear test')
            else:
                need(2*alpha*t*t>m*(sig+t),'explicit pushed test')
        if source:
            need('('+left+','+right+')' in tex and '(0'+x+',0'+y+')' in tex,'Table 2')
    print('PASS  six explicit inequalities and nesting of the transition brackets')
    if source:
        values=[('2.61','13.6242'),('2.63','13.8338'),('3.88','12.47'),
                ('3.97','12.73'),('4.03','12.36'),('4.09','12.62')]
        for d,z in values:
            need('('+d+','+z+')' in tex,'global spacing table')
        for (d1,_),(d2,_),label in zip(values[::2],values[1::2],['0','M','N']):
            need(d1+'<'+chr(92)+'delta_'+label+'<'+d2 in tex,'global spacing interval')
        print('PASS  manuscript agreement for the three global spacing brackets')
    speeds=[
     ('.08','2.028024071','.5333325918','.5333325972'),
     ('.325','2.370790864','.2505614877','.2505614899'),
     ('.68','2.000701600','.0328263854','.0328263858'),
     ('.698','2.006957571','.0056466048','.0056466050'),
     ('.69855','4.473456351','.0016812397','.0016812398'),
     ('.698559','13.112269513','.0015583375','.0015583376')]
    impl=(root/'speed/speed.py').read_text(encoding='utf-8')
    prev=F(1)
    for p,s,l,u in speeds:
        need("('"+p+"','"+s+"')" in impl,'SPEED record')
        r=h*(p0-F(p))/(a+F(p))
        rad=F(1,10**8)
        need(F(l)**2 < (F(s)-rad)**2*r < (F(s)+rad)**2*r < F(u)**2,'speed rounding')
        need(F(u)<prev,'strict ordering')
        prev=F(l)
        if source:
            need('$0'+p+'$ & $'+s+'$ & $(0'+l+',0'+u+')$' in tex,'Table 3')
    print('PASS  physical speed conversions and strict order for the six table rows')
    with (root/'standing/bvp-check.csv').open(encoding='utf-8-sig',newline='') as f:
        rows=list(csv.DictReader(f))
    need(len(rows)==48 and len({(r['sigma'],r['h_over_sigma'],r['delta']) for r in rows})==48,
         'unique collocation cases')
    for r in rows:
        b,c=F(r['theta_L28']),F(r['theta_L40'])
        need(0<b<1 and 0<c<1 and abs(b-c)<F('2e-11'),'finite-interval difference')
        need(abs(abs(b-c)-F(r['abs_change_28_to_40']))<F('2e-16'),'reported difference')
    print('PASS  48 stored finite-interval comparisons. These values are approximate.')
    if source:
        points=re.findall(r'\\put\(([0-9.]+),([0-9.]+)\)\{\\circle\*\{3\.5\}\}',tex)
        with (root/'guide/points.csv').open(encoding='utf-8-sig',newline='') as f:
            numbers=[tuple(map(F,r)) for r in list(csv.reader(f))[1:]]
        need(len(points)==len(numbers)==40,'number of chart points')
        for (x,y),(d,l,u) in zip(points,numbers):
            yy=141+F(7,2)*(l+u)/(2*10**8)
            need(F(x)==33+88000*d and abs(F(y)-yy)<=F('0.0005'),'chart marker coordinates')
        print('PASS  manuscript agreement for Tables 2 and 3 and Figure 2')

if __name__=='__main__':
    main(*sys.argv[1:])
