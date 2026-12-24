"""Program 6 of 11. Formula (S4) of Lemma 5: for a surface with H = lam V and normal speed V the second derivative of
area - lam * (integral of V over the enclosed set) is the integral of -V S(nu,nu) - |h|^2 V^2. The left side is computed directly from areas
and volumes of moved surfaces. Metrics p^4 (dx^2+dy^2+dz^2) with axial symmetry and no other symmetry. Floating point. Needs numpy."""
import sys
import numpy as np
failures=0; c,w=np.polynomial.legendre.leggauss(56); s=np.sqrt(1-c*c); rg,rw=np.polynomial.legendre.leggauss(20)
def report(ok,text):
    global failures
    failures+=not ok; print(('ok      ' if ok else 'FAILED  ')+text)
n=len(c); bw=np.array([1/np.prod(2*(c[i]-np.delete(c,i))) for i in range(n)])      # differentiation matrix on the Gauss points
D=np.array([[bw[j]/bw[i]/(c[i]-c[j]) if i!=j else 0. for j in range(n)] for i in range(n)]); D-=np.diag(D.sum(1))
def jet(f,x,z,h=2e-3):
    g=lambda i,j:f(x+i*h,z+j*h); d1=lambda a,b,d,e:(a-8*b+8*d-e)/12/h; d2=lambda a,b,m,d,e:(-a+16*b-30*m+16*d-e)/12/h/h; o=g(0,0)
    cross=(16*(g(1,1)-g(1,-1)-g(-1,1)+g(-1,-1))-(g(2,2)-g(2,-2)-g(-2,2)+g(-2,-2)))/48/h/h
    return d1(g(-2,0),g(-1,0),g(1,0),g(2,0)),d1(g(0,-2),g(0,-1),g(0,1),g(0,2)),d2(g(-2,0),g(-1,0),o,g(1,0),g(2,0)),d2(g(0,-2),g(0,-1),o,g(0,1),g(0,2)),cross
def case(seed):
    r=np.random.default_rng(seed); k=r.uniform(-.12,.12,4); b=r.uniform(-.4,.4,3); lam=r.uniform(.4,1.5)
    p=lambda x,z:1.3+k[0]*z+k[1]*(x*x-2*z*z)/2+k[2]*np.cos(1.3*x*x+z)+k[3]*x*x*z      # x = distance from the axis
    def H(x,z):                                                                     # mean curvature of the unit sphere in the metric p^4 delta
        a=jet(p,x,z); q=p(x,z); return 2/q**2*(1+2*(a[0]*x+a[1]*z)/q)
    def V(x,z):                                                                     # V = H/lam on the unit sphere, extended arbitrarily
        t=np.sqrt(x*x+z*z); return H(x/t,z/t)/lam*(1+b[0]*(t-1)+b[1]*(t-1)**2+b[2]*(t-1)*z/t)
    x,z=s,c; q=p(x,z); px,pz,pxx,pzz,pxz=jet(p,x,z); v=V(x,z); vx,vz,vxx,vzz,vxz=jet(V,x,z)
    # g = e^{2F} delta, F = 2 log p: Ric = -(Hess F - dF dF) - (Lap F + |dF|^2) delta, all with respect to delta
    fx,fz=2*px/q,2*pz/q; fxx,fzz,fxz=2*pxx/q-fx**2/2,2*pzz/q-fz**2/2,2*pxz/q-fx*fz/2; lap=fxx+fzz+fx/x; g2=fx**2+fz**2; e=q**-4.
    N=lambda a,m,d:a*x*x+2*m*x*z+d*z*z; fn=fx*x+fz*z; vn=vx*x+vz*z
    Ric=e*(-(N(fxx,fxz,fzz)-fn**2)-(lap+g2)); Hess=e*(N(vxx,vxz,vzz)-2*fn*vn+vx*fx+vz*fz); Lap=e*(vxx+vzz+vx/x+vx*fx+vz*fz)
    dA=q**4*2*np.pi*w; Snn=v*Ric-Hess+Lap; exact=-np.sum(v*Snn*dA)-np.sum((lam*v)**2/2*v*v*dA); wrong=-np.sum(v*Snn*dA)
    def F(eps):
        R=1+eps*v/q**2; a,m=R*s,R*c; area=np.sum(p(a,m)**4*R*np.sqrt(R*R+(1-c*c)*(D@R)**2)*2*np.pi*w); vol=0.
        for t,u in zip(rg,rw):
            y=1+(R-1)*(t+1)/2; vol+=np.sum(V(y*s,y*c)*p(y*s,y*c)**6*y*y*(R-1)/2*u*2*np.pi*w)
        return area-lam*vol
    h=1e-2; return (-F(2*h)+16*F(h)-30*F(0)+16*F(-h)-F(-2*h))/12/h/h,exact,wrong,(F(-2*h)-8*F(-h)+8*F(h)-F(2*h))/12/h,F(0)
u,t=np.array([.3,.7]),np.array([-.4,.9]); J=jet(lambda x,z:np.exp(x)*np.sin(2*z)+x*x*z**3,u,t); e=np.exp(u); T=(e*np.sin(2*t)+2*u*t**3,2*e*np.cos(2*t)+3*u*u*t*t,e*np.sin(2*t)+2*t**3,-4*e*np.sin(2*t)+6*u*u*t,2*e*np.cos(2*t)+6*u*t*t)
m=max(np.max(abs(a-b)) for a,b in zip(J,T)); report(m<1e-8,'difference formulas for the five derivatives on a known function: largest error %.1e'%m)
R=[case(i) for i in range(12)]
report(max(abs(r[3]/r[4]) for r in R)<1e-6,'12 random metrics: the first variation vanishes, largest relative value %.1e'%max(abs(r[3]/r[4]) for r in R))
m=max(abs(r[0]-r[1])/(abs(r[1])+1) for r in R); report(m<1e-4,'second variation from areas and volumes against (S4): largest relative difference %.1e (values %.3f to %.3f)'%(m,min(r[1] for r in R),max(r[1] for r in R)))
m=min(abs(r[0]-r[2])/(abs(r[1])+1) for r in R); report(m>1e-2,'control: without the term |h|^2 V the difference is at least %.1e'%m)
print('RESULT ALL CHECKS PASSED' if not failures else 'RESULT %d checks FAILED'%failures); sys.exit(failures>0)
