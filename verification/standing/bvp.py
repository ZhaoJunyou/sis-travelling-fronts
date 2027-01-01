"""Optional numerical check via the two original cooperative components.
Requires NumPy and SciPy. No import of the proof, moment or interval code.
The result is a finite-interval approximation, never a certified enclosure.
"""
import numpy as np
from scipy.integrate import solve_bvp
from scipy.special import expit

def boundary(sigma,lam,delta,L=24,tol=1e-8):
    # lam=h/sigma. Parameter theta=(p-p0)/(pN-p0) is fitted directly.
    # E>F>0 are recomputed by the quadratic formula for each trial theta.
    h=lam*sigma
    q=1-sigma
    a=h-h*h*(1+delta)/(q*(sigma+h))
    p0=a*(q-h)/h
    width=lam*(delta/(1+np.sqrt(1+delta)))**2
    def scales(theta):
        shift=width*theta
        A=a+p0+shift
        c=h*delta-sigma*shift
        E=(c+np.sqrt(c*c-4*sigma*h*shift))/(2*sigma)
        d=h*shift/A
        return E/d,np.sqrt(A/d)
    # y=U/E, z=W/(E+d), d=-r. Coordinate t=sqrt(d)*xi.
    # The 5th equation fixes translation by integrating y on [-L,L].
    def fun(t,Y,p):
        y,v,z,j,g=Y
        alpha,scale=scales(p[0])
        return np.array([v,y*((1-z)+alpha*(y-z)),scale*j,
                         scale*(z-y)-sigma*alpha*y*(1-z)/scale,y])
    def jac(t,Y,p):
        y,v,z,j,g=Y
        a0,s0=scales(p[0])
        da,ds=(np.imag(a)/1e-24 for a in scales(p[0]+1e-24j))
        J=np.zeros((5,5,len(t)))
        J[0,1]=1
        J[1,0]=(1-z)+a0*(2*y-z)
        J[1,2]=-y*(1+a0)
        J[2,3]=s0
        J[3,0]=-s0-sigma*a0*(1-z)/s0
        J[3,2]=s0+sigma*a0*y/s0
        J[4,0]=1
        K=np.zeros((5,1,len(t)))
        K[1,0]=y*da*(y-z)
        K[2,0]=ds*j
        K[3,0]=ds*(z-y)-sigma*y*(1-z)*(da/s0-a0*ds/s0**2)
        return J,K
    def bc(left,right,p):
        return np.array([left[0]-1,right[0],left[2]-1,right[2],left[4],right[4]-L])
    x=np.linspace(-L,L,401)
    y=expit(-x)
    v=-y*(1-y)
    guess=.88
    a0,s0=scales(guess)
    m=sigma*a0/s0**2
    z=y*(1+m)/(1+m*y)
    j=v*(1+m)/(1+m*y)**2/s0
    integ=L-np.logaddexp(0,-x)
    sol=solve_bvp(fun,bc,x,np.array([y,v,z,j,integ]),p=[guess],
                  fun_jac=jac,tol=tol,max_nodes=18000)
    if not sol.success: raise RuntimeError((sol.message,sigma,lam,delta,L,tol))
    states=sol.sol(np.linspace(-L,L,4001))
    if np.max(states[[1,3]])>4e-9: raise ArithmeticError('nonmonotone fitted wave')
    return float(sol.p[0]),len(sol.x),float(np.max(sol.rms_residuals))

def inputs():
    from math import sqrt
    for delta in (.001,.0025,.0026,.004,.03,.1,.4,.8):
        yield 'example',19/65,78/125,332514/133375,delta
    for sigma in (.05,.25,.5,.75,.95):
        for target in (2.45,2.5):
            k=1+sigma
            linear=k+target*sigma
            lam=2*target*(1-sigma)/(linear+sqrt(linear*linear+4*k*target*(1-sigma)))
            for delta in (.001,.045,.25,.75):
                yield 'boundary',sigma,lam,target,delta

def main():
    import csv, sys
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['group','sigma','h_over_sigma','J0_target','delta',
                  'theta_L20','theta_L28','theta_L40','fine_minus_8over9',
                  'abs_change_20_to_28','abs_change_28_to_40','nodes_L40','max_rms_L40'])
    for name,sigma,lam,J,delta in inputs():
        ans=[boundary(sigma,lam,delta,L,tol) for L,tol in [(20,1e-7),(28,1e-9),(40,1e-9)]]
        a,b,c=(item[0] for item in ans)
        if not ((a>8/9)==(b>8/9)==(c>8/9)) or not (0<min(a,b,c)<=max(a,b,c)<1):
            raise ArithmeticError('inconsistent finite interval sign')
        out.writerow([name,sigma,lam,J,delta,a,b,c,c-8/9,
                      abs(a-b),abs(b-c),ans[-1][1],ans[-1][2]])
    print('PASS 48 finite-domain comparisons. These are not certified intervals.',file=sys.stderr)

if __name__=='__main__':main()
