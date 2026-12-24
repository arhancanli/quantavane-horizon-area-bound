"""Program 7 of 11. Theorem 5. Part A: the identity (S6) for arbitrary functions V(s), N(s), by Chebyshev series; the two components of S are
also computed from the curvature of the metric. Part B: spherical states made of vacuum layers and thin walls that obey the null energy
condition, with density >= 0 only on the larger horizon (Lambda = 1). Floating point. Needs numpy."""
import sys
import numpy as np
from numpy.polynomial import Chebyshev as C
failures=0
def report(ok,text):
    global failures
    failures+=not ok; print(('ok      ' if ok else 'FAILED  ')+text)
rg=np.random.default_rng(7); x,w=np.polynomial.legendre.leggauss(120); worst=curv=0.; ctrl=9.
for _ in range(40):
    l=rg.uniform(.6,2.); a=rg.uniform(-.25,.25,5); rb=rg.uniform(.2,1.); I=lambda f:C.interpolate(f,70,domain=[0,l])
    V=I(lambda s:np.sin(np.pi*s/l)*(1+a[0]*np.cos(np.pi*s/l)+a[1]*np.cos(2*np.pi*s/l)))
    N=I(lambda s:.8+a[2]*s/l+a[3]*np.cos(3*s/l)+a[4]*np.sin(5*s/l)); r=rb+C((N*V).integ(lbnd=0).coef,domain=[0,l]); s=l*(x+1)/2; W=l*w/2
    v,dv,ddv,n,dn=V(s),V.deriv()(s),V.deriv(2)(s),N(s),N.deriv()(s); R,dR,ddR=r(s),r.deriv()(s),r.deriv(2)(s); rc=r(l); kc=-V.deriv()(l)
    T=ddv+v/R**2-n**2*v**3/R**2-dn*v**2/R; lap=ddv+2*dv*dR/R
    curv=max(curv,np.max(abs(T-(v*((1-dR**2)/R**2-ddR/R)-dv*dR/R+lap))),np.max(abs(-2*v**2*dn/R-(-2*v*ddR/R-ddv+lap))))
    f=1-rb**3/R**3; left=(1-rb**3/rc**3)*rc**2*kc; last=1.5*rb**3*np.sum(W*dn*v**2/R**2)
    right=np.sum(W*f*dR/n)-np.sum(W*f*R**2*T)+last; worst=max(worst,abs(left-right)); ctrl=min(ctrl,abs(left-right+last))
report(curv<1e-7,'A: 40 random pairs V, N: the formulas for S(ds,ds) and S(e,e) against the curvature, largest defect %.1e'%curv)
report(worst<1e-9 and ctrl>1e-7,'A: identity (S6), largest defect %.1e; control: without the last term at least %.1e'%(worst,ctrl))
def state(sign):
    """layers with 1 - 2m/r - L r^2/3 and walls; sign=+1: walls obey the null energy condition, -1: negative surface density. None if not a state"""
    rb=rg.uniform(.05,.95); L=1-rg.exponential(4)*rg.integers(0,2); L=min(L,.98/rb**2); m=rb*(1-L*rb*rb/3)/2; r=rb; K=rg.integers(1,4); low=L
    for i in range(K):
        q=r*(1+rg.exponential(.35)); y=np.linspace(r,q,12)[1:]
        if min(1-2*m/y-L*y*y/3)<=1e-9: return None
        r=q; F=1-2*m/r-L*r*r/3; k=(1-rg.uniform(0,1)**2*.7) if sign>0 else 1+rg.uniform(.01,.3); h=3*m/r-1; f=k*k*F
        if i<K-1: m1=r/3*(1+k*h)+(rg.exponential(.1)*r if sign>0 else 0); L=3*(1-2*m1/r-f)/r**2; m=m1; low=min(low,L)
        else:                                                            # last wall: Lambda = 1 outside of it
            m1=r*(1-f-r*r/3)/2; L=1.
            if m1<r/3*(1+k*h): return None                               # null energy condition for the tangential pressure of the wall
            m=m1
    if not -5<m<1/3: return None
    z=np.roots([1/3,0,-1,2*m]); rc=max(z[abs(z.imag)<1e-9].real,default=0)
    if rc<=r*1.0001: return None
    y=np.linspace(r,rc,14)[1:-1]
    if min(1-2*m/y-y*y/3)<=0: return None
    return rb*rb+rb*rc+rc*rc,low,rc,rb
def sample(sign,n):
    out=[]
    for _ in range(n):
        z=state(sign)
        if z and z[2]>1: out.append(z)
    return out
Z=sample(1,60000); neg=[z for z in Z if z[1]<1]
report(len(Z)>1000 and len(neg)>300 and max(z[0] for z in Z)<=3+1e-9,'B: %d states, %d of them with negative density in some layer (lowest Lambda_eff %.1f): largest Lambda (r_b^2 + r_b r_c + r_c^2) = %.6f <= 3'%(len(Z),len(neg),min(z[1] for z in Z),max(z[0] for z in Z)))
Z=sample(-1,60000); bad=sum(z[0]>3 for z in Z); report(bad>50,'B: control: walls with negative surface density, %d of %d states violate the inequality'%(bad,len(Z)))
print('RESULT ALL CHECKS PASSED' if not failures else 'RESULT %d checks FAILED'%failures); sys.exit(failures>0)
