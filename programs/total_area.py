#!/usr/bin/env python3
"""Program 9 of 11. Tests of Theorem A, Lemma 9, (T2), (T4) and Proposition 10 of "Area bounds for horizons in static and rotating spacetimes with
a positive cosmological constant", Section 11. Lambda = 3. Floating point, except part E, which is exact. Usage: python3 total_area.py
States: Schwarzschild- and Reissner-Nordstrom-de Sitter; spherical states with walls and with density of any sign in between; Kerr-de Sitter;
de Sitter C-metrics (a black hole that a string of positive tension holds away from the centre; the string is singular, so these are limits of
the states in the paper). There the large horizon is not round. Needs numpy."""
import sys
from fractions import Fraction as Fr
from math import comb,isqrt
import numpy as np
pi=np.pi; rng=np.random.default_rng(30); X,W=np.polynomial.legendre.leggauss(48); Leg=np.polynomial.legendre.Legendre.basis; failures=0
def report(ok,text):
    global failures
    failures+=not ok; print(('ok      ' if ok else 'FAILED  ')+text)
def lowest(a,b,end,G,q,rho,n=14):
    """lowest eigenvalue of int G f'^2 + q f^2 against int rho f^2 on [a,b], f = 0 at `end`, by polynomials"""
    h=(b-a)/2; x=(a+b)/2+h*X; s=x-end; P=np.array([Leg(j)(X)*s for j in range(n)]).T; Q=np.array([Leg(j).deriv()(X)/h*s+Leg(j)(X) for j in range(n)]).T; w=W*h
    A=(Q*(w*G(x))[:,None]).T@Q+(P*(w*q(x))[:,None]).T@P; B=(P*(w*rho(x))[:,None]).T@P; d=1/np.sqrt(np.diag(B)); B=B*d*d[:,None]; A=A*d*d[:,None]
    C=np.linalg.inv(np.linalg.cholesky(B)); return np.linalg.eigvalsh(C@A@C.T)[0]
def lemma(dp,dm,kc,v): return -2*kc/(3*v)*(dp**1.5-dm**1.5)/dp**.5                 # right side of (T1) divided by int f^2
def numbers(Ab,Ac,kc,v,halfR):
    """(T2) for the large horizon, (T6), (T7) and 12 pi/Lambda - total area; all must be >= 0"""
    J=halfR-4*pi; q=np.sqrt(Ab/Ac); P=(1+2*q*q)**1.5
    return [4*pi-halfR-2*kc*Ac**.5/(3*v)*(Ab**1.5-Ac**1.5), 12*pi-halfR-kc*Ac**2/(3*v)*(P-1),
            4*pi*(P+5-6*q**3)/(P+1-2*q**3)-J-4*pi if J>0 else 9., 4*pi-Ab-Ac if 3*Ac>4*pi else 9.]
# --- A: spherical states; parts of the large horizon are round caps
TH=np.linspace(.04,.97,32); CAP=np.array([lowest(1-2*t,1.,1-2*t,lambda x:1-x*x,lambda x:0*x,lambda x:1+0*x) for t in TH])    # fraction t of the area, unit sphere
report(abs(lowest(0.,1.,0.,lambda x:1-x*x,lambda x:0*x,lambda x:1+0*x)-2)<1e-10,'A: first Dirichlet eigenvalue of the half sphere is 2')
def caps(R,Ab,kc,v,ric):
    A=4*pi*R*R; return np.min(CAP/R**2-ric-lemma(TH*A,(1-TH)*A+Ab,kc,v))
def black_hole():
    m=rng.uniform(0,.1925); Q2=rng.uniform(0,1.1)*m*m*rng.integers(0,2); z=np.roots([-1,0,1,-2*m,Q2]); z=np.sort(z[abs(z.imag)<1e-9].real); z=z[z>1e-9]
    if len(z)<(3 if Q2>0 else 2) or z[-1]-z[-2]<1e-4: return None
    r,R=z[-2],z[-1]; kc=R+Q2/R**3-m/R**2; v=4*pi*(R**3-r**3)/3
    return numbers(4*pi*r*r,4*pi*R*R,kc,v,4*pi*(3*R*R+Q2/R**2))+[caps(R,4*pi*r*r,kc,v,3+Q2/R**4-1/R**2)]
Z=[z for z in (black_hole() for _ in range(3000)) if z]; m=np.min(Z,0)
report(len(Z)>1000 and m.min()>-1e-9,'A: %d Schwarzschild- and Reissner-Nordstrom-de Sitter states: smallest differences (T2) %.1e, (T6) %.1e, (T7) %.1e, total area %.1e, (T1) on caps %.1e'%((len(Z),)+tuple(m)))
def walls(sign):
    """layers 1-2m/r-E r^2 and walls; sign=1: null energy condition, sign=-1: walls of negative density. E = 1 (vacuum with Lambda = 3) outside"""
    r=rb=rng.uniform(.02,.55); E=1-(rng.exponential(3) if rng.random()<.5 else 0); m=rb*(1-E*rb*rb)/2; n0=1.; lay=[]; k=rng.integers(1,4)
    for i in range(k):
        r2=r*(1+rng.exponential(.4)); y=np.linspace(r,r2,30)[1:]
        if min(1-2*m/y-E*y*y)<=1e-9: return None
        lay.append((r,r2,E,n0)); r=r2; F=1-2*m/r-E*r*r; f=F*(1-(rng.uniform(0,.6)**2 if sign>0 else -rng.uniform(.3,6)))
        h=((m/r-E*r*r)/np.sqrt(F)-np.sqrt(F)+(rng.exponential(.1) if sign>0 else 0)+np.sqrt(f))*np.sqrt(f)
        if i<k-1: m1=(1-f+h)/3*r; E=(m1/r-h)/r**2
        else:
            m1=(1-f-r*r)*r/2; E=1.
            if m1/r-r*r<h-1e-12: return None
        n0*=np.sqrt(F/f); m=m1
    if not -5<m<.19245: return None
    z=np.roots([-1,0,1,-2*m]); R=max(z[abs(z.imag)<1e-9].real,default=0)
    if R<=r*1.0001 or 3*R*R<=1: return None
    y=np.linspace(r,R,30)[1:-1]
    if min(1-2*m/y-y*y)<=0: return None
    lay.append((r,R,1.,n0)); v=sum(4*pi*n1*(b**3-a**3)/3 for a,b,_,n1 in lay); kc=n0*(R-m/R**2)
    return numbers(4*pi*rb*rb,4*pi*R*R,kc,v,12*pi*R*R)+[caps(R,4*pi*rb*rb,kc,v,3-1/R**2),min(l[2] for l in lay)]
Z=np.array([z for z in (walls(1) for _ in range(8000)) if z]); m=Z.min(0)
report(len(Z)>300 and sum(Z[:,5]<1)>50 and m[:5].min()>-1e-9,'A: %d states with walls, %d of them with negative density inside: smallest differences %s'%(len(Z),sum(Z[:,5]<1),' '.join('%.1e'%x for x in m[:5])))
Z=np.array([z for z in (walls(-1) for _ in range(20000)) if z]); bad=int(sum(Z[:,:5].min(1)<-1e-9)); report(bad>20,'A: control: walls that violate the null energy condition: %d of %d states violate one of the inequalities'%(bad,len(Z)))
# --- B: Kerr-de Sitter
def kerr(scale=1.):
    a=rng.uniform(0,.27); m=rng.uniform(0,.24); z=np.roots([-1,0,1-a*a,-2*m,a*a]); z=np.sort(z[abs(z.imag)<1e-9].real); z=z[z>1e-9]
    if len(z)!=3 or z[2]-z[1]<1e-3: return None
    r,R=z[1],z[2]; Xi=1+a*a; q=R*R+a*a; dD=-4*R**3+2*R*(1-a*a)-2*m; kc=abs(dD)/(2*Xi*q); v=4*pi/(3*Xi**2)*(R**3-r**3+a*a*(R-r))
    S=R*R+(a*X)**2; Dt=1+(a*X)**2; w=-a*(2*R/q**2+dD*S/(Dt*q**3)); K2=Dt*(1-X*X)*q*q/(S*Xi**2)*w**2*Xi**2*q*q/(2*S*S)
    return numbers(scale*4*pi*(r*r+a*a)/Xi,4*pi*q/Xi,kc,v,12*pi*q/Xi+pi*q/Xi*np.sum(W*K2))
Z=[z for z in (kerr() for _ in range(8000)) if z]; m=np.min(Z,0)
report(len(Z)>1000 and m.min()>-1e-9,'B: %d Kerr-de Sitter states: smallest differences (T2) %.1e, (T6) %.1e, (T7) %.1e, total area %.1e'%((len(Z),)+tuple(m)))
bad=sum(min(z)<-1e-9 for z in (kerr(1.6**2) for _ in range(2000)) if z); report(bad>100,'B: control: area of the black hole 2.56 times too large: %d violations'%bad)
# --- C: C-metrics, large horizon not round, parts x < x0 and x > x0 of it
m=[9.]*5; n=ctrl=big=0; gb=0.
for _ in range(1200):
    al=np.exp(rng.uniform(-3,2)); k=rng.uniform(0,1)**2/27**.5*.999
    G=np.roots([-2*k,-1,0,1]); G=np.sort(G[abs(G.imag)<1e-9].real); F=np.roots([-2*k,1,0,-1-1/al**2]); F=np.sort(F[abs(F.imag)<1e-9].real); F=F[F>0]
    if len(G)!=3 or len(F)!=2 or F[1]-F[0]<1e-3*F[0] or F[0]+G[1]<=2e-2: continue
    x1,x2,yc,yb=G[1],G[2],F[0],F[1]; g=lambda x:-2*x-6*k*x*x; C=2/max(abs(g(x1)),abs(g(x2))); I3=lambda y:(1/(x1+y)**2-1/(x2+y)**2)/6
    ar=lambda y,a,b:2*pi*C/al**2*(1/(a+y)-1/(b+y)); kc=abs(2*yc-6*k*yc**2)/2; v=2*pi*C/al**4*(I3(yc)-I3(yb)); Ab,Ac=ar(yb,x1,x2),ar(yc,x1,x2)
    m[:4]=np.minimum(m[:4],numbers(Ab,Ac,kc,v,3*Ac+4*pi-pi*C*(abs(g(x1))+abs(g(x2))))); big+=3*Ac>4*pi
    Gx=lambda x:1-x*x-2*k*x**3; Kd=lambda x:1+6*k*x+g(x)/(x+yc)-Gx(x)/(x+yc)**2; O=lambda x:1/(al*(x+yc))**2
    x=(x1+x2)/2+(x2-x1)/2*X; gb=max(gb,abs(np.sum(W*Kd(x))*(x2-x1)/2-(g(x1)-g(x2))/2))
    for a,b in ((lambda c:(c,x2))(x1+(x2-x1)*rng.uniform(.05,.95)),(lambda c:(x1,c))(x1+(x2-x1)*rng.uniform(.05,.95))):
        end=a if b==x2 else b; lam=lowest(a,b,end,Gx,lambda x:Kd(x)-3*O(x),O); dp=ar(yc,a,b); n+=1
        m[4]=min(m[4],(lam-lemma(dp,Ac-dp+Ab,kc,v))/(1+abs(lam))); ctrl+=lam<lemma(dp,Ac-dp+4*Ab,kc,v)-1e-9
report(n>1000 and big>300 and gb<1e-5 and min(m)>-1e-8,'C: C-metrics, %d parts of the large horizon, (T1): smallest relative difference %.1e; (T2) %.1e, (T6) %.1e, (T7) %.1e, total area %.1e'%(n,m[4],*m[:4]))
report(ctrl>10,'C: control: area of the black hole 4 times too large: %d parts violate (T1)'%ctrl)
# --- D: the disc estimate behind (T4): lambda = first Dirichlet eigenvalue of -Lap + K on a disc; lambda |B| <= 6 pi, with 2 |B_(rho-sigma)| added
def disc(c,R,n=500):
    j=np.arange(1,len(c)+1); g=lambda r:np.sin(np.outer(r,j))**2@c; dg=lambda r:np.sin(2*np.outer(r,j))@(c*j); x=(np.arange(n)+.5)*R/n; d=R/n
    H=np.sin(x)*np.exp(g(x)); D=np.exp(g(x))*(np.cos(x)+np.sin(x)*dg(x)); a=np.zeros(n+1); a[1:]+=H/d+D; a[:-1]+=H/d-D; a[0]+=1; M=np.zeros(n+1); M[1:]+=H*d/2; M[:-1]+=H*d/2
    a,M=a[:-1],M[:-1]; b=-(H/d)[:-1]; T=np.diag(a/M)+np.diag(b/np.sqrt(M[:-1]*M[1:]),1)+np.diag(b/np.sqrt(M[:-1]*M[1:]),-1); l=np.linalg.eigvalsh(T)[0]
    s=pi/2*np.sqrt(3/l) if l>0 else 0; return l,2*pi*np.sum(H)*d,2*pi*np.sum(H[x<R-s])*d
l,A,_=disc(np.zeros(1),pi/2); report(abs(l*A/6/pi-1)<1e-4,'D: half sphere: lambda |B| / 6 pi = %.6f'%(l*A/6/pi))
Z=[disc(rng.normal(size=4)*rng.choice([.05,.2,.6,1.])/np.arange(1,5),rng.uniform(.2,3.),160) for _ in range(300)]; Z=[l*(A+2*B)/6/pi for l,A,B in Z if l>0]
report(len(Z)>100 and max(Z)<1+3e-3 and max(Z)>.95,'D: %d discs on random surfaces of revolution: largest lambda (|B| + 2|B_(rho-sigma)|) / 6 pi = %.4f <= 1'%(len(Z),max(Z)))
# --- E: numbers in the proofs, exact
def leg(l): return {l-2*k:Fr((-1)**k*comb(l,k)*comb(2*l-2*k,l),2**l) for k in range(l//2+1)}
ok=True
for l in range(1,40,2):
    c=leg(l); a=sum(v/(p+1) for p,v in c.items()); b=sum(v/(p+3) for p,v in c.items()); ok&=a!=0 and b*(l-2)*(l+3)==-2*a
report(ok,'E: Funk-Hecke multipliers of sgn(t) and t|t|: ratio -2/((l-2)(l+3)) for odd l < 40, so their product is negative except for l = 1')
def root(x,up): n=10**20; r=isqrt(int(x*n*n)); return Fr(r+(1 if up else 0),n)
hi=lambda a:9*root(a,1)*(1-a); lo=lambda a:(3-a)*root(3-a,0)-a*root(a,1); P=[Fr(0),Fr(53,100),Fr(62,100),Fr(3,4),Fr(9,10),Fr(1)]
ok=all((hi(Fr(1,3)) if a<Fr(1,3) else hi(a))<lo(b) for a,b in zip(P,P[1:])); report(ok,'E: phi_3 < 1/6 on [0,1], five intervals')
report(not hi(Fr(1,3))<lo(Fr(3,5)),'E: control: with 0.60 in place of 0.53 the first interval fails')
ok=all((2-y)*(1+3*y+y*y*Fr(3,2)-y**3/2)==2+5*y-y**3*Fr(5,2)+y**4/2 for y in (Fr(k,7) for k in range(6)))
q=np.linspace(1e-2,1-1e-6,20001); P=(1+2*q*q)**1.5; tot=(1+q*q)*(P+5-6*q**3)/(P+1-2*q**3); lin=(1+q*q)*(1+2/(1+1.5*q*q/(1-q**3)))
report(ok and tot.max()<3 and abs(4*lin.max()-12.026)<1e-3,'E: algebra of (T7); Lambda (total area)/4 pi < 3; with the linear profile only %.3f pi/Lambda'%(4*lin.max()))
t=np.linspace(3,40,3000); worst=max((t[(t-1)**1.5-1<=1.5*np.sqrt(N*t)*(1-t/N)].max(initial=0)-1-1.5*N**.5) for N in range(2,400)); report(worst<0,'E: (T5) implies t < 1 + (3/2) sqrt N for N < 400, largest t - 1 - (3/2) sqrt N = %.2f'%worst)
print('RESULT ALL CHECKS PASSED' if not failures else 'RESULT %d checks FAILED'%failures); sys.exit(failures>0)
