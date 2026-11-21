import numpy as np
from scipy.special import j0, j1
from scipy.optimize import brentq
from scipy.sparse import diags, kron, identity, csr_matrix
from scipy.sparse.linalg import spsolve

def roots(Bi, N):
    f=lambda m: m*j1(m)-Bi*j0(m)
    grid=np.linspace(1e-6, (N+2)*np.pi, 20000*N//10+2000); v=f(grid); r=[]
    for i in range(len(grid)-1):
        if v[i]*v[i+1]<0:
            r.append(brentq(f,grid[i],grid[i+1]))
            if len(r)==N: break
    return np.array(r)

def series(xi, eta, eps, Bir, BiL, N=150):
    mu=roots(Bir,N); a=mu/eps
    s=2*j1(mu)/(mu*(j0(mu)**2+j1(mu)**2))
    x=eta-0.5
    # Phi = 1 - BiL cosh(a x)/(a sinh(a/2)+BiL cosh(a/2)), stable
    num=np.exp(a*(abs(x)-0.5))*(1+np.exp(-2*a*abs(x)))/2      # cosh(ax)/e^{a/2}
    den=(a*(1-np.exp(-a))+BiL*(1+np.exp(-a)))/2               # (a sinh + Bi cosh)/e^{a/2}
    Phi=1-BiL*num/den
    return np.sum(s/mu**2*Phi*j0(mu*xi))

def fd(eps,Bir,BiL,Nr=200,Nz=400):
    dr=1/Nr; xi=(np.arange(Nr)+0.5)*dr; dz=1/Nz; eta=(np.arange(Nz)+0.5)*dz
    main=np.zeros(Nr); up=np.zeros(Nr-1); lo=np.zeros(Nr-1)
    for i in range(Nr):
        rp=xi[i]+dr/2; rm=xi[i]-dr/2
        main[i]=-(rp+rm)/(xi[i]*dr**2)
        if i<Nr-1: up[i]=rp/(xi[i]*dr**2)
        if i>0: lo[i-1]=rm/(xi[i]*dr**2)
    g=(1-Bir*dr/2)/(1+Bir*dr/2); main[-1]+=g*(xi[-1]+dr/2)/(xi[-1]*dr**2)
    Ar=diags([lo,main,up],[-1,0,1])
    gz=(1-BiL*dz/2)/(1+BiL*dz/2)
    mz=-2*np.ones(Nz); mz[0]+=gz; mz[-1]+=gz
    Az=diags([np.ones(Nz-1),mz,np.ones(Nz-1)],[-1,0,1])/dz**2*eps**2
    A=kron(identity(Nz),Ar)+kron(Az,identity(Nr))
    th=spsolve(csr_matrix(A),-np.ones(Nr*Nz)).reshape(Nz,Nr)
    return xi,eta,th

for (LD,Bir,BiL) in [(1.0,3.9,2.0),(0.5,3.9,8.0),(3.85,3.9,1.0)]:
    eps=1/(2*LD); xi,eta,th=fd(eps,Bir,BiL)
    jm=len(eta)//2
    for i,j in [(0,jm),(len(xi)//2,jm),(len(xi)-1,jm),(0,0),(0,len(eta)//8)]:
        s=series(xi[i],eta[j],eps,Bir,BiL); f=th[j,i]
        print(f"L/D={LD} Bir={Bir} BiL={BiL} xi={xi[i]:.4f} eta={eta[j]:.4f} series={s:.6f} fd={f:.6f} rel={(s-f)/f*100:+.3f}%")
# 1D limit BiL=0
for xx in [0,0.5,1.0]:
    print("BiL=0:",series(xx,0.3,0.5,3.9,0.0),(1-xx**2)/4+1/(2*3.9))
# Dirichlet limit
print("Bi->inf:",series(0,0.5,0.5,1e8,1e8),"vs 0.200662")
