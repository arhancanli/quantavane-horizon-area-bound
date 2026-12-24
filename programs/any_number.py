#!/usr/bin/env python3
"""Program 11 of 11. Section 12 of "Area bounds for horizons in static and rotating spacetimes with a positive cosmological constant".
A, B, C, E: exact rational arithmetic. D: floating point. Lambda = 3 unless it is said otherwise. Metrics dr^2/f + r^2 dOmega^2 with lapse
V = f^{1/2}, f = 1 - 2m/r + q^2/r^2 - r^2. Usage: python3 any_number.py   Needs only the standard library."""
import sys, math, random
from fractions import Fraction as Q
failures=0
def report(ok,text):
    global failures
    failures+=not ok; print(('ok      ' if ok else 'FAILED  ')+text)
# Laurent polynomials in r: dictionaries exponent -> coefficient
def add(*a):
    o={}
    for p in a:
        for k,c in p.items(): o[k]=o.get(k,0)+c
    return {k:c for k,c in o.items() if c}
def mul(a,b):
    o={}
    for i,x in a.items():
        for j,y in b.items(): o[i+j]=o.get(i+j,0)+x*y
    return {k:c for k,c in o.items() if c}
def sc(c,a): return {k:c*x for k,x in a.items() if c*x}
def d(a): return {k-1:k*c for k,c in a.items() if k}
def at(a,x): return sum(c*x**k for k,c in a.items())
def integral(a,x,y):
    """the integral of a from x to y, and the coefficient of 1/r, which would give a logarithm"""
    return sum(c*(y**(k+1)-x**(k+1))/(k+1) for k,c in a.items() if k!=-1),a.get(-1,Q(0))
one={0:Q(1)}; inv={-1:Q(1)}
def sides(f,w,rb,rc,mode='P'):
    """left side of (U1) and its logarithm term, the additional term int dR(Z)/6 for metrics that are not vacuum, the right side; all divided by 4 pi"""
    f1,f2=d(f),d(d(f)); w1,w2=d(w),d(d(w))
    Pss=add(mul(f,w2),sc(Q(1,2),mul(f1,w1))); Pee=mul(mul(f,w1),inv)                             # Hess w: radial, tangential
    if mode=='P': Pss=add(Pss,sc(Q(-1,2),mul(w,f2))); Pee=add(Pee,sc(Q(-1,2),mul(mul(w,f1),inv)))        # minus w Hess V / V
    ric=sc(-1,mul(f1,inv)); rie=add(sc(Q(-1,2),mul(f1,inv)),mul(add(one,sc(-1,f)),{-2:Q(1)})); R=add(ric,sc(2,rie)); third=sc(Q(-1,3),R)
    integrand=add(mul(add(ric,third),Pss),sc(2,mul(add(rie,third),Pee)))
    left,log=integral(mul(integrand,{2:Q(1)}),rb,rc)                                                # volume element times V: 4 pi r^2 dr
    Z=add(mul(f,w1),sc(Q(-1,2),mul(w,f1)))                                                         # radial component of V dw - w dV
    extra,log2=integral(mul(mul(d(R),Z),{2:Q(1,6)}),rb,rc)
    kb,kc=at(f1,rb)/2,-at(f1,rc)/2
    right=kb*at(w,rb)*(at(R,rb)/6*rb**2-1)+kc*at(w,rc)*(at(R,rc)/6*rc**2-1)                          # R/6 = Lambda/3 in vacuum
    return left,log,extra,log2,right
def radii(t): D=t*t+t+1; return sorted(((1-t*t)/D,(t*t+2*t)/D))                                    # rational points of x^2 + x y + y^2 = 1
def poly(w0,w1,rb,rc,deg):
    """a random polynomial with the values w0 at rb and w1 at rc"""
    p={k:Q(random.randint(-9,9),random.randint(1,9)) for k in range(deg+1)}; a,b=w0-at(p,rb),w1-at(p,rc); s=(b-a)/(rc-rb)
    return add(p,{0:a-s*rb,1:s})
random.seed(20261224); n=0; nz=0; good=True; zero=True; other=True; logs=True; twob=0; hess=0
while n<60:
    t=Q(random.randint(1,40),41); rb,rc=radii(t)
    if rb==rc or rb<=0: continue
    n+=1; M=rb-rb**3; assert M==rc-rc**3
    f={0:Q(1),-1:-M,2:Q(-1)}; f1=d(f); kb,kc=at(f1,rb)/2,-at(f1,rc)/2; assert kb>0 and kc>0
    w=poly(Q(random.randint(-9,9),7),Q(random.randint(-9,9),5),rb,rc,5); l,g,_,_,r=sides(f,w,rb,rc); good&=(l==r); logs&=(g==0); nz+=(r!=0)
    w=poly(-rb/kb,rc/kc,rb,rc,5); l,g,_,_,r=sides(f,w,rb,rc); zero&=(l==0==r and g==0)
    hess+=sides(f,w,rb,rc,'Hess w only')[0]!=0
    w=poly(rb/kb,rc/kc,rb,rc,5); l,_,_,_,r=sides(f,w,rb,rc); other&=(l==r!=0)
report(good and logs and nz>50,'A: (U1) for %d Schwarzschild-de Sitter metrics and random polynomials w of degree 5: both sides equal, exactly; %d of them not zero'%(n,nz))
report(zero,'B: with the boundary values of (U2) both sides are exactly 0, as the equality A_b + A_c + sqrt(A_b A_c) = 12 pi/Lambda demands')
report(other,'control: with the wrong sign of w at the black hole the integral is not 0 (it is the other value that (U1) gives)')
report(hess==n,'control: with Hess w in place of P = Hess w - w E the integral is not 0')
wrong=0; repaired=True
for _ in range(40):
    rb,rc=Q(random.randint(10,40),100),Q(random.randint(60,90),100); a,b=rb*rb-rb**4,rc*rc-rc**4; M=(b-a)/(rc-rb); q=M*rb-a              # M r - q = r^2 - r^4 at both radii
    f={0:Q(1),-1:-M,-2:q,2:Q(-1)}; f1=d(f); kb,kc=at(f1,rb)/2,-at(f1,rc)/2
    if q<=0 or kb<=0 or kc<=0: continue
    w=poly(-rb/kb,rc/kc,rb,rc,4); l,g,x,g2,r=sides(f,w,rb,rc); lr=math.log(rc/rb)
    vac=-rb*(rb*rb-1)+rc*(rc*rc-1)                                                                # right side of (U2)/4 pi
    wrong+=abs(float(l)+float(g)*lr-float(vac))>1e-6; repaired&=(l+x==r and g+g2==0); twob+=1
report(twob>5 and wrong==twob,'control: for %d charged black holes, which are not vacuum, (U2) fails'%twob)
report(repaired,'        and with the term int dR(Z)/6, which vanishes in vacuum, the identity holds again, exactly')
ok=True
for _ in range(200):
    L,rb,rc=Q(random.randint(1,30),7),Q(random.randint(1,30),17),Q(random.randint(1,30),13)
    ok&= -rb*(L*rb*rb/3-1)+rc*(L*rc*rc/3-1)==L/3*(rc-rb)*(rb*rb+rc*rc+rb*rc-3/L)
report(ok,'C: the algebra from (U1) to (U2) for 200 random Lambda, r_b, r_c, exactly')
# D: the states of Section 12.3
def step(x):
    if x<=0: return 0.
    if x>=1: return 1.
    a,b=math.exp(-1/x),math.exp(-1/(1-x)); return a/(a+b)
def bisect(F,a,b,k=60):
    fa=F(a); assert fa*F(b)<0
    for _ in range(k):
        c=(a+b)/2; fc=F(c)
        if fa*fc>0: a,fa=c,fc
        else: b=c
    return (a+b)/2
def state(m,delta,fault=False,steps=400):
    f=lambda x:1-2*m/x-x*x; fp=lambda x:2*m/x**2-2*x; fpp=lambda x:-4*m/x**3-2; r0=m**(1/3); rb=bisect(lambda x:x-x**3-2*m,0,3**-.5); h=delta/steps
    def layer(ra,al,full=False):
        z=[ra,math.sqrt(f(ra)),.5*fp(ra),ra,1.]; low=[math.inf]*4                                       # radius of the unchanged piece, V, V', r, W = r'/V
        def F(s,z):
            rp,V,V1,r,W=z; e=step(s/delta); Vp=math.sqrt(f(rp)); return [Vp,V1,(1-e)*.5*fpp(rp)*Vp,W*V,0. if fault else -e*al*r/V]
        for i in range(steps+1):
            s=i*h; D=F(s,z); _,V,V1,r,W=z; e=step(s/delta)
            if full and e>1e-6:                                                                  # the four signs, divided by eta
                r1,r2=W*V,D[4]*V+W*V1; low=[min(a,b) for a,b in zip(low,((-4*r2/r+2*(1-r1*r1)/r**2-6)/e,(D[2]+V*(1-r1*r1)/r**2-D[4]*V*V/r)/(e*V),(D[2]+2*r1*V1/r+3*V)/(e*V),-2*V*V*D[4]/(r*e*V)))]
            if i==steps: return (z,low,D) if full else z
            b=F(s+h/2,[x+h/2*y for x,y in zip(z,D)]); c=F(s+h/2,[x+h/2*y for x,y in zip(z,b)]); g=F(s+h,[x+h*y for x,y in zip(z,c)])
            z=[x+h/6*(p+2*q+2*u+v) for x,p,q,u,v in zip(z,D,b,c,g)]
    ra=bisect(lambda x:layer(x,3.)[2],r0-1.2*delta,r0,40)
    al=3. if fault else bisect(lambda a:(lambda z:(z[4]*z[1])**2+a*z[3]**2-1)(layer(ra,a)),1.5,6.,40)
    z,low,D=layer(ra,al,True); r2=D[4]*z[1]+z[4]*z[2]; return dict(rb=rb,r0=r0,al=al,low=low,round=-r2/z[3]/al,psi=math.asin(min(1,math.sqrt(al)*z[3])))
for m,N,room in ((.06,8,'the 8 points +-e_i'),(.002,8,'the 8 points +-e_i'),(1e-4,100,'volume')):
    s=state(m,.002*m**(1/3)); p=s['psi']; free=p<math.pi/4 if room!='volume' else N*(4*p-math.sin(4*p))<=2*math.pi                # balls of radius 2 psi cannot cover
    T=N*s['rb']**2; lo=s['low']
    report(min(lo)>0 and all(abs(x/y-1)<.05 for x,y in zip(lo,(12,6,3,6))) and abs(s['round']-1)<1e-6 and free and T<min(1,9*math.pi*m/(2*3**.5))*(1+1e-9),
      'D: m = %g, N = %d: in the layer (R-6)/eta >= %.3f, S(e,e)/(eta V) >= %.3f, (Lap V + 3V)/(eta V) >= %.3f, limits 12, 6, 3; curvature behind it %.4f; angular radius %.4f, room by %s; total area %.2g * 12 pi/Lambda'%(m,N,lo[0],lo[1],lo[2],s['al'],p,room,T))
s=state(.06,.001,True); report(min(s['low'])<0 and abs(s['round']-1)>1e-3,'control: if only V is changed in the layer and not W, R falls below 6 and the metric behind it is not round')
# E: where Theorem C says something. In units of 4 pi/Lambda: 6 against N, and against 1 + (3/2) N^{1/2} in vacuum, that is 9 N against 4 (6-1)^2
def begin(c): return next(N for N in range(2,99) if N>c),next(N for N in range(2,99) if 9*N>4*(c-1)**2)
report(begin(6)==(7,12) and begin(8)==(9,22),'E: 24 pi/Lambda is better than the bounds of version 3.0 from N = %d on, in vacuum from N = %d on; 32 pi/Lambda from N = %d and %d on'%(begin(6)+begin(8)))
print('RESULT ALL CHECKS PASSED' if not failures else 'RESULT %d checks FAILED'%failures); sys.exit(failures>0)
