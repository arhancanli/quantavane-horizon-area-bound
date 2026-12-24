#!/usr/bin/env python3
"""Program 8 of 10. Tests of inequality (S7) and Corollary 8 of "Area bounds for horizons in static and rotating spacetimes with a positive
cosmological constant", Section 10. Lambda = 3, floating point. Usage: python3 lapse_pass.py
Families: Schwarzschild- and Reissner-Nordstrom-de Sitter; Kerr-de Sitter; the de Sitter C-metric, that is, one black hole, neutral or
charged, that is held away from the centre by a string of positive tension on the axis. There the pass is much lower than max V.
The string is singular; it is the limit of matter that obeys the null energy condition and has density + pressures = 0."""
import sys
import numpy as np
pi=np.pi; failures=0; rng=np.random.default_rng(2026); T,W=np.polynomial.legendre.leggauss(80)
def report(ok,text):
    global failures
    failures+=not ok; print(('ok      ' if ok else 'FAILED  ')+text)
def radii(poly):
    z=np.roots(poly); z=np.sort(z[np.abs(z.imag)<1e-10].real); z=z[z>1e-6]
    return (z[-2],z[-1]) if len(z)>1 and z[-1]-z[-2]>1e-3 else None
def middle(x,r): return 2*x**3/r-3*x*x+r*r
def state(Ab,Ac,kc,vol,h,top):
    """numbers of Section 10 from the areas, the surface gravity of the large horizon, int V, the pass and max V"""
    R=np.sqrt(Ac/4/pi); r=np.sqrt(Ab/4/pi); mu=R*(1-R*R)/2; k0=(3*R*R-1)/2/R; mK=(3*vol-kc*Ac)/4/pi; rho3=r**3+k0*mK/kc
    return dict(R=R,r=r,mu=mu,k0=k0,kc=kc,mK=mK,rho=rho3**(1/3),left=(k0*h/kc)**2,h=h,top=top,V02=1-3*mu**(2/3))
def cmetric(m,e,al,sign):
    """ds^2 = (1+al r cos th)^-2 [-Q dt^2 + dr^2/Q + r^2 dth^2/P + P r^2 sin^2 th C^2 dphi^2]; al = 0: Reissner-Nordstrom-de Sitter.
    sign = 1: the half axis th = 0 is regular, a string of positive tension lies on th = pi. sign = -1: th = pi is regular, and a strut
    of negative energy density lies on th = 0 (null energy condition violated)."""
    f=lambda r:1-2*m/r+e*e/r**2; df=lambda r:2*m/r**2-2*e*e/r**3
    z=radii(np.polyadd(np.polymul([1,-2*m,e*e],[-al*al,0,1]),[-1,0,0,0,0]))
    if z is None: return None
    b,c=z; P0=1+2*al*m+(al*e)**2; Ppi=1-2*al*m+(al*e)**2
    if al*c>=1 or Ppi<=0: return None
    C=1/(P0 if sign>0 else Ppi); area=lambda r:4*pi*C*r*r/(1-(al*r)**2)
    Q=lambda r:f(r)*(1-(al*r)**2)-r*r; dQ=lambda r:df(r)*(1-(al*r)**2)-2*al*al*r*f(r)-2*r
    if dQ(b)<=0 or dQ(c)>=0 or 3*area(c)<4*pi*1.01: return None
    r=(b+c)/2+(c-b)/2*T; u=al*r; u_=np.where(u>1e-4,u,.5); ang=np.where(u>1e-4,((1-u_)**-3-(1+u_)**-3)/3/u_,2+20*u*u/3)
    if u.max()>.9: return None                                                 # the quadrature needs a smooth integrand
    s=np.linspace(b,c,1501); q=np.sqrt(np.clip(Q(s),0,None))
    return state(area(b),area(c),-dQ(c)/2,2*pi*C*np.sum(W*r*r*ang)*(c-b)/2,(q/(1+al*s)).max(),(q/(1-al*s)).max())
th=np.linspace(0,pi/2,41)[:,None]; X=(T+1)/2                                     # Gauss points for cos th in [0,1]
def kerr(m,a):
    z=radii([-1,0,1-a*a,-2*m,a*a]); 
    if z is None: return None
    b,c=z; Xi=1+a*a; D=lambda r:(r*r+a*a)*(1-r*r)-2*m*r; dD=lambda r:2*r*(1-r*r)-2*r*(r*r+a*a)-2*m; area=lambda r:4*pi*(r*r+a*a)/Xi
    if dD(b)<=0 or 3*area(c)<4*pi*1.01: return None
    s=np.linspace(b,c,801)[None,:]; Dt=1+(a*np.cos(th))**2; S=s*s+(a*np.cos(th))**2
    V2=S*D(s)*Dt/((s*s+a*a)**2*Dt-D(s)*(a*np.sin(th))**2)/Xi**2
    # V sqrt(g) = (r^2+a^2 cos^2 th) sin th / Xi^2
    vol=2*pi/Xi**2*2*((c**3-b**3)/3+a*a*(c-b)/3)
    return state(area(b),area(c),-dD(c)/2/Xi/(c*c+a*a),vol,np.sqrt(V2.max(axis=1).min()),np.sqrt(V2.max()))
def test(name,L,least,equal=False):
    g=lambda k:np.array([z[k] for z in L]); r,rho,mu,left=g('r'),g('rho'),g('mu'),g('left'); F=middle(rho,r); G=middle(mu**(1/3),r)
    tot=g('R')**2+r*r; full=tot+g('R')*r; hb=left>=g('V02')-1e-6
    report(len(L)>=least,name+': %d states, pass/max V from %.3f to %.3f'%(len(L),(g('h')/g('top')).min(),(g('h')/g('top')).max()))
    report((g('mK')>0).all() and (F-left).min()>-1e-9 and (G-F).min()>-1e-9 and (mu-rho**3).min()>-1e-9,
        name+': (S7), smallest differences %.1e (left) and %.1e (right)'%((F-left).min(),(G-F).min()))
    ha=g('h')/g('kc')>=.1513
    report((tot[ha]<1).all() and (full[hb]<=1+1e-5).all(),name+': Corollary 8: (a) applies to %d states, (b) to %d, no exception'%(ha.sum(),hb.sum()))
    if equal: report(np.abs(F-left).max()<1e-5 and np.abs(G-F).max()<1e-9,name+': equality up to %.1e and %.1e'%(np.abs(F-left).max(),np.abs(G-F).max()))
    return F-left,F,left
def draw(n,make): 
    L=[]
    while len(L)<n:
        z=make()
        if z: L.append(z)
    return L
mass=lambda:10**rng.uniform(-2.5,np.log10(.19))
A=draw(300,lambda:cmetric(rng.uniform(.002,.19),0.,0.,1)); d,F,l=test('Schwarzschild-de Sitter',A,300,True)
report((1.01*l>F+1e-6).all(),'  control: (S7) with a left side larger by 1 percent has %d exceptions in 300'%(1.01*l>F+1e-6).sum())
def rn(): m=mass(); return cmetric(m,m*rng.uniform(.1,1),0.,1)
test('Reissner-Nordstrom-de Sitter',draw(500,rn),500)
def kr(): m=mass(); return kerr(m,m*rng.uniform(0,1.05))
test('Kerr-de Sitter',draw(400,kr),400)
def cm(sign):
    m=mass(); return cmetric(m,m*rng.uniform(0,1)*rng.integers(0,2),10**rng.uniform(-1.5,1.2),sign)
B=draw(1500,lambda:cm(1)); d,F,l=test('C-metric with a string',B,1500)
low=sum(z['h']<.5*z['top'] for z in B); report(low>100,'  the pass is lower than half of max V in %d of them'%low)
S=draw(1500,lambda:cm(-1)); g=lambda k:np.array([z[k] for z in S]); bad=g('mu')<g('r')**3+g('k0')*g('mK')/g('kc')-1e-6; bad|=g('left')>middle(g('mu').clip(0)**(1/3),g('r'))+1e-6
report(bad.sum()>50,'  control: with a strut of negative energy in place of the string (S7) has %d exceptions in 1500'%bad.sum())
q=np.linspace(1e-6,.5,500001); tau=4*(q+q*q-3*(q*q/2)**(2/3))/(2-q*q)**2
report(tau.max()<.02288<.1513**2,'largest value of tau: %.6f at q = %.4f; control: 0.151^2 = %.6f is %s'%(tau.max(),q[tau.argmax()],.151**2,'too small' if .151**2<tau.max() else 'large enough'))
report(.151**2<tau.max(),'  control: the number 0.1510 in place of 0.1513 is rejected')
# two equal black holes near the centre, Remark (ii): points at +-p on a line, p^3 = 1/4, Phi = |y|^2/2 + sum 1/|y-p_a|; pass on the axis outside
p=.25**(1/3); y=np.linspace(p+.05,6,2000001); phi=y*y/2+1/(y-p)+1/(y+p); c=1.5*2**(2/3)
report(abs(phi.min()/c-1.152)<5e-4,'two equal black holes: pass at %.4f c on the axis, above c'%(phi.min()/c))
print('RESULT ALL CHECKS PASSED' if not failures else 'RESULT %d checks FAILED'%failures); sys.exit(failures>0)
