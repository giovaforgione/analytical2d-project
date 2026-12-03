"""SUPERSEDED prototype (reference only): old Phase 2 variant with the adsorption rate
distributed through the isotherm (pressure weighting). The model in use is
analytical2d/source.py (uniform rate, only dH varies). Kept because it gives the
"optional check" of CLAUDE.md: about 0.1 K difference in the centre temperature.
"""
import numpy as np
from scipy.special import j0, j1
from scipy.optimize import brentq
R=0.0469; L=0.361; k=0.43; eb=0.49; rhos=517.6
n0=71.6; p0=1470e6; al=3080; be=18.9; Rg=8.314
P=9.27e6; Pdot=9.24e6/1042; Tinf=282.5; U=35.8
Bir=U*R/k; BiL=U*L/k; eps=R/L
ndot=7.64e-3
def roots(Bi,N):
    f=lambda m: m*j1(m)-Bi*j0(m); g=np.linspace(1e-6,(N+2)*np.pi,40000); v=f(g); r=[]
    for i in range(len(g)-1):
        if v[i]*v[i+1]<0:
            r.append(brentq(f,g[i],g[i+1]))
            if len(r)==N: break
    return np.array(r)
N=80; mu=roots(Bir,N); a=mu/eps; Nn=0.5*(j0(mu)**2+j1(mu)**2)
E=np.exp(-a); D=a*(1-E)+BiL*(1+E)
Phibar=1-2*BiL*(1-E)/(a*D); Phimid=1-2*BiL*np.exp(-a/2)/D
xi=np.linspace(0,1,1201); w2=2*xi; J=j0(np.outer(mu,xi))
def na_iso(T): A=Rg*T/(al+be*T); return n0*np.exp(-(A*np.log(p0/P))**2)
def dnadP(T): A=Rg*T/(al+be*T); return na_iso(T)*2*A**2*np.log(p0/P)/P
dH=lambda n: al*np.sqrt(np.log(n0/n))
def sol(s,qref,Phi):
    sh=np.array([np.trapezoid(xi*s*J[i],xi)/Nn[i] for i in range(N)])
    return Tinf+qref*R**2/k*np.sum((sh/mu**2*Phi)[:,None]*J,axis=0)
print("Bir",Bir,"BiL",BiL)
# step0
Tb=np.full_like(xi,300.0)
nbar=np.trapezoid(w2*na_iso(Tb),xi)
qref=rhos*(1-eb)*dH(nbar)*ndot+eb*Pdot
s=np.ones_like(xi)
Tb=sol(s,qref,Phibar); Tc=sol(s,qref,Phimid)
# re-evaluate qref with consistent nbar once
nbar=np.trapezoid(w2*na_iso(Tb),xi); qref=rhos*(1-eb)*dH(nbar)*ndot+eb*Pdot
Tb=sol(s,qref,Phibar); Tc0=sol(s,qref,Phimid)[0]
print("uniform: qref=%.0f Tcentre(mid)=%.3f Tbar(0)=%.3f Tbar(1)=%.3f"%(qref,Tc0,Tb[0],Tb[-1]))
old=Tb[0]
for it in range(1,6):
    na=na_iso(Tb); w=dnadP(Tb); w/=np.trapezoid(w2*w,xi)
    q=rhos*(1-eb)*dH(na)*ndot*w+eb*Pdot; s=q/qref
    Tb=sol(s,qref,Phibar); Tc=sol(s,qref,Phimid)[0]
    print("it%d Tbar(0)=%.4f d=%.4f Tcentre(mid)=%.4f  q0/q1=%.0f/%.0f dH0/dH1=%.0f/%.0f na0/na1=%.2f/%.2f"%(it,Tb[0],Tb[0]-old,Tc,q[0],q[-1],dH(na[0]),dH(na[-1]),na[0],na[-1]))
    old=Tb[0]
print("dTcentre change vs uniform: %.3f K (%.2f%% of rise)"%(Tc-Tc0,(Tc-Tc0)/(Tc0-Tinf)*100))
