# Written 2026-12-22. Checks Proposition 8.1, Lemma 8.3, Remarks 5.2, 6.2 and 7.1 by direct quadrature and elimination.
import mpmath as mp, numpy as np
mp.mp.dps=25; ok=lambda n,c: print(("PASS " if c else "FAIL ")+n)
J=lambda b,t: mp.quad(lambda x: mp.exp(-mp.pi*t*x*x-mp.pi*b*x),[0,1,2,4,8,16,32])
# expansion in b, against derivatives of the integral: coefficient = (-pi)^n/n! * int x^n e^{-pi t x^2}
good=True
for t in (mp.mpf(1)/3,1,2.5):
    for n in range(9):
        d=(-mp.pi)**n/mp.factorial(n)*mp.quad(lambda x:x**n*mp.exp(-mp.pi*t*x*x),[0,1,2,4,8,16])
        good&=abs(d-(-1)**n/mp.gamma(mp.mpf(n)/2+1)*(mp.sqrt(mp.pi)/(2*mp.sqrt(t)))**n/(2*mp.sqrt(t)))<1e-15
ok("J_+ expansion",good)
import sympy as sp
ok("pi-degree floor(n/2), algebraic factor",all(sp.simplify(sp.sqrt(sp.pi)**n/sp.gamma(sp.Rational(n,2)+1)/sp.pi**(n//2)).is_rational for n in range(20)))
Jc=lambda b,t: mp.exp(mp.pi*b*b/(4*t))*mp.erfc(b*mp.sqrt(mp.pi)/(2*mp.sqrt(t)))/(2*mp.sqrt(t))
h=lambda u,t: mp.quad(lambda x:mp.exp(-mp.pi*t*x*x-2*mp.pi*u*x)/mp.cosh(mp.pi*x),mp.linspace(-24,24,97))
S=lambda u,t: 2*mp.nsum(lambda n:(-1)**int(n)*(Jc(2*n+1+2*u,t)+Jc(2*n+1-2*u,t)),[0,mp.inf],method='alternating')
ok("chamber sum, t>0, any real u",all(abs(h(u,t)-S(u,t))<1e-8 for u,t in ((.2,1),(.7,.6),(1.3,2))))
# clothoid kernel, by direct quadrature at t=iy (b>0: absolutely convergent)
P=lambda v:mp.fresnelc(v)+1j*mp.fresnels(v)
good=True
for b,y in ((1,1),(.6,.5),(2.2,3)):
    b,y=mp.mpf(b),mp.mpf(y); L=mp.quad(lambda x:mp.exp(-1j*mp.pi*y*x*x-mp.pi*b*x),mp.linspace(0,30/b/mp.pi*2,400)); v=b/mp.sqrt(2*y)
    e=abs(L-(-1j/mp.sqrt(2*y))*mp.exp(-1j*mp.pi*v*v/2)*((1+1j)/2-P(v))); good&=e<1e-15; 
ok("clothoid kernel lemma",good)
ok("Mordell at t=iy, |u|<1/2",all(abs(mp.quad(lambda x:mp.exp(-1j*mp.pi*y*x*x-2*mp.pi*u*x)/mp.cosh(mp.pi*x),mp.linspace(-24,24,1200))-S(u,mp.mpc(0,y)))<1e-6 for u,y in ((.1,1),(-.2,.5))))
# half-lattice decomposition and defect
Phi=lambda u,t:mp.nsum(lambda m:mp.exp(-mp.pi*t*m*m+2j*mp.pi*u*m),[0,40]); Th=lambda u,t:mp.nsum(lambda m:mp.exp(-mp.pi*t*m*m+2j*mp.pi*u*m),[-40,40])
def W(u,t,K): return sum(mp.exp(-mp.pi*(u-k)**2/t)*mp.erf(1j*(u-k)*mp.sqrt(mp.pi/t)) for k in range(-K,K+1))/(2*mp.sqrt(t))
e=[abs(Phi(.25,1)-.5-Th(.25,1)/2-W(mp.mpf(.25),mp.mpf(1),K)) for K in (100,200,400)]; print("  PV error at K=100,200,400:",[mp.nstr(x,3) for x in e]); ok("wall decomposition (error ->0)",e[2]<e[1]<e[0]<2e-3)
# Binet
r=lambda n,w:mp.cos(n*w)**(1/mp.mpf(n))
ok("u''+u=(n+1)u^(2n+1)",all(abs(mp.diff(lambda w:1/r(n,w),.2,2)+1/r(n,.2)-(n+1)*r(n,.2)**(-(2*n+1)))<1e-8 for n in (.5,1,2,3,-.5,-1,-2)))
# support functions
f=np.linspace(0,2*np.pi,9)[:-1]; hs=lambda x:.5*np.sin(2*x); hw=lambda x:1+.1*np.cos(3*x)+.03*np.sin(5*x)
ok("astroid h even harmonic; orbiform h(f)+h(f+pi) const",np.allclose(hs(f),hs(f+np.pi)) and np.ptp(hw(f)+hw(f+np.pi))<1e-12)
# minus signature: algebraic curves for p odd, q even coincide; p even: real loci differ. m=3/2 and m=2/3
x,y=sp.symbols('x y')
def alg(p,q,s): # eliminate X=x^(1/q)...: X^q=x, with a=x^(p/q): a^q=x^p, c^q=y^p, a+s c=1
    c=sp.symbols('c'); return sp.factor(sp.resultant(sp.expand((1-s*c)**q-x**p),c**q-y**p,c))
ok("m=3/2, 1/2: same curve",all(sp.simplify(alg(p,2,1)-alg(p,2,-1))==0 or sp.simplify(alg(p,2,1)+alg(p,2,-1))==0 for p in (1,3)))
A,B=alg(2,3,1),alg(2,3,-1); ok("m=2/3: different curves; plus symmetric under swap, minus not",sp.expand(A-A.subs({x:y,y:x},simultaneous=True))==0 and all(sp.expand(B+k*B.subs({x:y,y:x},simultaneous=True))!=0 for k in (1,-1)))
ok("m=1/3: y->-y",sp.expand(alg(1,3,1)-alg(1,3,-1).subs(y,-y))==0)
