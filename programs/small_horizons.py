#!/usr/bin/env python3
"""Program 10 of 11. The states of Theorem B of "Area bounds for horizons in static and rotating spacetimes with a positive cosmological constant",
Section 11.4: N black holes of almost maximal size 4 pi/Lambda in a large round sphere with constant lapse. Lambda = 3. Floating point.
For each r_b: the piece on a grid, the smoothing layer as an ordinary differential equation with the two parameters s_1 and alpha found by bisection,
the signs of S and of Lap V + 3V, and a number of balls for which there is certainly room. Usage: python3 small_horizons.py   Needs numpy."""
import sys
import numpy as np
failures=0
def report(ok,text):
    global failures
    failures+=not ok; print(('ok      ' if ok else 'FAILED  ')+text)
def step(x):                                                                       # smooth, 0 for x <= 0, 1 for x >= 1
    if x<=0: return 0.
    if x>=1: return 1.
    a,b=np.exp(-1/x),np.exp(-1/(1-x)); return a/(a+b)
def bisect(F,a,b,n=60):
    fa=F(a)
    assert fa*F(b)<0
    for _ in range(n):
        c=(a+b)/2; fc=F(c)
        if fa*fc>0: a,fa=c,fc
        else: b=c
    return (a+b)/2
def state(rb,eps,delta,wrong=False):
    d0=1-3*rb*rb; r1,r2=rb*(1+.005*d0),rb*(1+.2*d0); tau=lambda r:eps*(1+rb/r)
    r=np.linspace(rb,r2,200001); th=np.array([1-step(x) for x in (r[::50]-r1)/(r2-r1)]); th=np.interp(r,r[::50],th); E=tau(r)+(3-tau(r))*th
    M=rb+np.concatenate([[0],np.cumsum(.5*(E[1:]*r[1:]**2+E[:-1]*r[:-1]**2)*np.diff(r))]); g1=M-E*r**3                 # M = 2m; r^2 f' = M - E r^3
    M2=M[-1]; m2=lambda x:M2+eps*((x**3-r2**3)/3+rb*(x*x-r2*r2)/2); e=lambda x:eps*(1+rb/x)                                # r >= r2, exact
    f=lambda x:1-m2(x)/x; fp=lambda x:m2(x)/x**2-e(x)*x; fpp=lambda x:-2*m2(x)/x**3+eps*rb/x
    r0=bisect(fp,r2,10*eps**(-1/3)); y=np.linspace(r2,r0,20001)
    ok=(1-M[1:]/r[1:]).min()>0 and g1.min()>0 and f(y).min()>0 and fp(y[:-1]).min()>0 and np.diff(E).max()<=1e-15 and fpp(r0)<0
    K1=min((-(E+.5*r*np.gradient(E,r))).min(),(-(e(y)-.5*eps*rb/y)).min())                                                  # Lap V / V on the piece
    n=300; h=delta/n
    def layer(ra,al,full=False):
        """start of the layer at the radius ra; unknowns: rL (left solution), V, V', r, W = r'/V"""
        z=np.array([ra,np.sqrt(f(ra)),.5*fp(ra),ra,1.]); low=[9.,9.]; last=None
        def F(s,z):
            rL,V,Vp,r,Wq=z; eta=step(s/delta); VL=np.sqrt(f(rL)); dW=-eta*al*r/(1. if wrong else V)
            return np.array([VL,Vp,(1-eta)*.5*fpp(rL)*VL,Wq*V,dW])
        for i in range(n+1):
            s=i*h; D=F(s,z)
            if full:
                _,V,Vp,r,Wq=z; Se=D[2]+V*(1-(Wq*V)**2)/r**2-D[4]*V**2/r; low=[min(low[0],Se/V),min(low[1],(D[2]+2*Vp*Wq*V/r)/V)]; last=(z,D)
            if i==n: break
            a=D; b=F(s+h/2,z+h/2*a); c=F(s+h/2,z+h/2*b); d=F(s+h,z+h*c); z=z+h/6*(a+2*b+2*c+d)
        return (z,low,last) if full else z
    ra=bisect(lambda x:layer(x,1.)[2],r0-1.2*delta,r0,34)
    def end(al): z=layer(ra,al); return (z[4]*z[1])**2+al*z[3]**2-1
    al=bisect(end,.5*e(r0),2*e(r0),34); z,low,(z1,D)=layer(ra,al,True)
    _,V,Vp,rr,Wq=z1; radial=-(D[4]*V+Wq*D[1])/rr; chi=np.arcsin(np.sqrt(al)*rr); room=int(np.pi/(2*chi-np.sin(2*chi)*np.cos(2*chi)))
    return dict(ok=ok,K=min(K1,low[1]),Se=low[0],Vp=Vp,ratio=radial/al,chi=chi,room=room,r0=r0,R=2*E[0],kappa=.5*(1/rb-3*rb),area=3*rb*rb)
for rb,eps in ((.45,1e-3),(.57,1e-3),(.577,1e-3),(.577,1e-6)):
    s=state(rb,eps,.05)
    report(s['ok'] and s['Se']>0 and s['K']>=-3-1e-6 and abs(s['Vp'])<1e-9 and abs(s['ratio']-1)<1e-8 and abs(s['R']-6)<1e-12 and s['kappa']>0 and s['area']<1,
        'r_b=%.3f eps=%g: piece up to r_0=%.1f; layer: S(e,e)/V >= %.1e > 0, Lap V/V >= %.4f >= -3, V\'=%.0e at the end, radial/tangential curvature behind it %.9f'%(rb,eps,s['r0'],s['Se'],s['K'],s['Vp'],s['ratio']))
    report(s['room']>=4 and s['room']*s['area']>3,'        each horizon: Lambda A/4 pi = %.4f < 1; angular radius %.4f, room for at least %d pieces; total area up to %.1f * 4 pi/Lambda, 12 pi/Lambda is 3'%(s['area'],s['chi'],s['room'],s['room']*s['area']))
try: s=state(.57,1e-3,.05,True); bad=abs(s['ratio']-1)>1e-3
except AssertionError: bad=True
report(bad,"control: with W' = -eta alpha r (without the factor 1/V) the metric behind the layer is not round")
report(not 1/.6-3*.6>0,'control: r_b = 0.6 > 1/sqrt 3 gives no black hole horizon (surface gravity with the wrong sign)')
print('RESULT ALL CHECKS PASSED' if not failures else 'RESULT %d checks FAILED'%failures); sys.exit(failures>0)
