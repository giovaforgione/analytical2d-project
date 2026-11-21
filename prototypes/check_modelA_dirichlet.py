import numpy as np
from scipy.special import jn_zeros, j0, j1
from scipy.optimize import brentq
from scipy.sparse import diags, kron, identity, csr_matrix
from scipy.sparse.linalg import spsolve

def theta_star(xi, eta, eps, N=200):
    """theta*k/(q R^2); xi=r/R, eta=z/L, eps=R/L. Dirichlet on all walls."""
    mu = jn_zeros(0, N)
    a = mu/eps  # k_n*L
    x = eta-0.5
    # cosh(a x)/cosh(a/2) stable
    ratio = (np.exp(a*(np.abs(x)-0.5)) + np.exp(-a*(np.abs(x)+0.5)))/(1+np.exp(-a))
    c = 2/(mu**3*j1(mu))
    return np.sum(c*(1-ratio)*j0(mu*xi))

# 1) L -> inf limit at centre
print("centre, eps->0:", theta_star(0,0.5,1e-4), "exact 0.25")
for xi in [0,0.5,0.9]:
    print(" xi",xi, theta_star(xi,0.5,1e-4,400), (1-xi**2)/4)

# 2) FD check
def fd(eps, Nr=200, Nz=400):
    # cell-centred r, nodes in z; solve (1/xi)(xi th')' + eps^2 th_eta eta = -1
    dr=1/Nr; xi=(np.arange(Nr)+0.5)*dr
    dz=1/Nz; Nzi=Nz-1
    # radial operator with symmetry at 0, Dirichlet at 1 (ghost)
    main=np.zeros(Nr); up=np.zeros(Nr-1); lo=np.zeros(Nr-1)
    for i in range(Nr):
        rp=xi[i]+dr/2; rm=xi[i]-dr/2
        main[i]=-(rp+rm)/(xi[i]*dr**2)
        if i<Nr-1: up[i]=rp/(xi[i]*dr**2)
        if i>0: lo[i-1]=rm/(xi[i]*dr**2)
    main[-1]+= -(xi[-1]+dr/2)/(xi[-1]*dr**2)  # ghost = -T_N
    Ar=diags([lo,main,up],[-1,0,1])
    Az=diags([np.ones(Nzi-1),-2*np.ones(Nzi),np.ones(Nzi-1)],[-1,0,1])/dz**2*eps**2
    A=kron(identity(Nzi),Ar)+kron(Az,identity(Nr))
    th=spsolve(csr_matrix(A),-np.ones(Nr*Nzi)).reshape(Nzi,Nr)
    return xi, (np.arange(1,Nz))*dz, th

for LD in [1.0, 3.85]:
    eps=1/(2*LD)
    xi,eta,th=fd(eps)
    jm=len(eta)//2
    pts=[(0,jm),(len(xi)//2,jm),(len(xi)-3,jm),(0,len(eta)//8)]
    print(f"L/D={LD}")
    for i,j in pts:
        s=theta_star(xi[i],eta[j],eps,300); f=th[j,i]
        print(f"  xi={xi[i]:.4f} eta={eta[j]:.4f} series={s:.6f} fd={f:.6f} relerr={(s-f)/f*100:.3f}%")

# 3) convergence near wall
for N in [5,10,20,50,100]:
    print("N",N,"centre",theta_star(0,0.5,1/(2*3.85),N),"xi=0.98",theta_star(0.98,0.5,1/(2*3.85),N))
print("exact infinite xi=0.98:", (1-0.98**2)/4)

# 4) L/D sweep
print("L/D sweep centre theta*, ratio to 0.25, volume mean")
from scipy.integrate import quad
def volmean(eps,N=200):
    mu=jn_zeros(0,N); a=mu/eps
    c=2/(mu**3*j1(mu))
    radial=2*j1(mu)/mu  # 2∫xi J0 dxi
    axial=1-np.tanh(a/2)/(a/2)
    return np.sum(c*radial*axial)
for LD in [0.25,0.5,1,2,3,3.85,5,10]:
    eps=1/(2*LD); tc=theta_star(0,0.5,eps)
    print(f"  L/D={LD:5}: theta*_c={tc:.5f}  ratio={tc/0.25:.4f}  mean={volmean(eps):.5f} (inf 0.125)")
