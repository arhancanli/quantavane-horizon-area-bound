"""Program 5 of 10. The inequalities (S1), (S2) and (S5) for the sum of the areas on Kerr-de Sitter and Reissner-Nordstrom-de Sitter
black holes with a horizon larger than 4 pi/Lambda. Lambda = 3. Floating point. Needs numpy. Shares no code with programs 1 to 4."""
import sys
import numpy as np
failures=0; pi=np.pi; X,W=np.polynomial.legendre.leggauss(48)
def report(ok,text):
    global failures
    failures+=not ok; print(('ok      ' if ok else 'FAILED  ')+text)
def kerr(rb,rc):
    """the Kerr-de Sitter black hole with these horizon radii: a and M follow from Delta(r) = (r^2+a^2)(1-r^2) - 2 M r = 0"""
    f=lambda r:(1-r*r)/r
    a2=(rc*rc*f(rc)-rb*rb*f(rb))/(f(rb)-f(rc)); M=(rb*rb+a2)*f(rb)/2
    if not 1e-6<a2<.5 or M<=0: return None
    z=np.roots([-1,0,1-a2,-2*M,a2]); z=np.sort(z[abs(z.imag)<1e-9].real); z=z[z>1e-9]
    if len(z)!=3 or abs(z[1]-rb)>1e-7 or abs(z[2]-rc)>1e-7 or z[1]-z[0]<1e-4: return None
    a=np.sqrt(a2); Xi=1+a2; A=lambda r:4*pi*(r*r+a2)/Xi; k=lambda r:abs(-4*r**3+2*(1-a2)*r-2*M)/2/(r*r+a2)
    r=(rb+rc)/2+(rc-rb)/2*X                                   # V sqrt(det g) = (r^2 + a^2 x^2)/Xi, x = cos(theta)
    v=2*pi/Xi*(rc-rb)/2*np.sum(W[:,None]*W[None,:]*(r[:,None]**2+a2*X[None,:]**2))
    Dt=1+a2*X*X; s2=1-X*X; S=rc*rc+a2*X*X; q=rc*rc+a2; dD=-4*rc**3+2*(1-a2)*rc-2*M; B=q*q*Dt; dB=4*rc*q*Dt-dD*a2*s2
    dw=a*Xi*((Dt*2*rc-dD)*B-Dt*q*dB)/B**2                     # radial derivative of w on the horizon, where Delta = 0
    K2=s2*B*B*dw**2/(2*S**3*Dt*Xi**2)                         # |K|^2 = psi |dw|^2/(2 V^2)
    J=3*A(rc)+.5*np.sum(W*K2)*2*pi*q/Xi-4*pi
    return A(rb),A(rc),k(rb),k(rc),v,J,a
def charged(rb,rc):
    """Reissner-Nordstrom-de Sitter: 1 - 2M/r + Q^2/r^2 - r^2 = 0 at both radii"""
    M=(rc+rb)*(1-rc*rc-rb*rb)/2; Q2=rb*rc*(1-rb*rb-rc*rc-rb*rc)         # sum and product of the two roots of the quadratic factor
    f=lambda r:1-2*M/r+Q2/r**2-r*r; d=lambda r:2*M/r**2-2*Q2/r**3-2*r
    if Q2<0 or M<=0 or abs(f(rb))+abs(f(rc))>1e-9 or d(rb)<=0 or d(rc)>=0: return None
    A=lambda r:4*pi*r*r; J=4*pi*rc*rc*(3+Q2/rc**4)-4*pi
    return A(rb),A(rc),d(rb)/2,-d(rc)/2,4*pi*(rc**3-rb**3)/3,J,Q2
def test(name,states,equal):
    n=0; s1=s2=s5=f=9.; m1=0; w=[0,0,0]; tot=0
    for Ab,Ac,kb,kc,v,J,e in states:
        if 3*Ac<4*pi*1.02: continue
        n+=1; l=Ac**1.5-Ab**1.5; r=3*J*v/(2*kc*Ac**.5); s1=min(s1,1-r/l); m1=max(m1,abs(1-r/l)); w[0]+=1.02*r>l
        t=np.sqrt(Ac/Ab)*(4*pi-3*Ab)/(3*Ac-4*pi); s2=min(s2,1-kb/kc/t); w[1]+=kb/kc>.8*t
        x,y=3*Ac/4/pi,3*Ab/4/pi; q=np.sqrt(y/x); Y=(3*v/kc-Ac)*3/4/pi; s5=min(s5,3-x*(1+2*q**3)-3*(1-1/x)*Y); w[2]+=x*(1+2*q*q)+3*(1-1/x)*Y>3
        f=min(f,3-x*(1+q+q*q)); tot=max(tot,x+y)
    report(n>300 and s1>-1e-9 and (m1<1e-9 if equal else m1>1e-4),name+': %d states, (S1): smallest relative slack %.1e, largest %.1e'%(n,s1,m1))
    report(s2>-1e-9,name+': (S2), smallest relative slack %.1e'%s2)
    report(s5>-1e-9 and f>-1e-9 and tot<3,name+': (S5), smallest slack %.1e; largest total area %.4f times 4 pi/Lambda'%(s5,tot))
    report(min(w)>0,name+': controls: (S1) with 2 percent more, (S2) with the factor 0.8, (S5) with q^2 for q^3 have %d, %d, %d exceptions'%tuple(w))
rg=np.random.default_rng(11)
P=[np.sort(rg.uniform(.02,1,2)) for _ in range(40000)]
K=[z for z in (kerr(*p) for p in P) if z]; test('Kerr-de Sitter',K,False)
report(max(z[6] for z in K)>.2,'Kerr-de Sitter: largest rotation parameter a = %.3f'%max(z[6] for z in K))
test('Reissner-Nordstrom-de Sitter',[z for z in (charged(*p) for p in P[:8000]) if z],True)
D=[]
for b in np.linspace(.02,.55,200):
    c=(-b+np.sqrt(4-3*b*b))/2; k=lambda r:abs(1/r-3*r)/2; D.append((4*pi*b*b,4*pi*c*c,k(b),k(c),4*pi*(c**3-b**3)/3,12*pi*c*c-4*pi,0))
e1=max(abs(1-3*J*v/(2*kc*Ac**.5)/(Ac**1.5-Ab**1.5)) for Ab,Ac,kb,kc,v,J,_ in D); e2=max(abs(1-kb/kc/(np.sqrt(Ac/Ab)*(4*pi-3*Ab)/(3*Ac-4*pi))) for Ab,Ac,kb,kc,v,J,_ in D)
report(e1<1e-9 and e2<1e-9,'Schwarzschild-de Sitter, 200 masses: equality in (S1) up to %.1e and in (S2) up to %.1e'%(e1,e2))
q=np.linspace(0,1,2000001); h=(1+q*q)/(1+2*q**3); report(12.4152<=12*h.max()<12.4153,'largest value of 12 (1+q^2)/(1+2q^3): %.5f at q = %.4f'%(12*h.max(),q[h.argmax()]))
print('RESULT ALL CHECKS PASSED' if not failures else 'RESULT %d checks FAILED'%failures); sys.exit(failures>0)
