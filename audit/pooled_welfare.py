"""Independent numerical check using endogenous bottom pooling, not a certificate.
Log utility, e=.5. Solve the monotone allocation with a free bottom pool.
Compute exact tax-envelope choices, including the bottom kink and upper linear tail.
"""
import numpy as np
import sys
from scipy.integrate import solve_bvp
from scipy.optimize import brentq
from scipy.stats import exponnorm
from scipy.special import roots_legendre
from functools import lru_cache
K=3.; law=exponnorm(1.,loc=0,scale=.5); a,b=law.ppf([.01,.9999]); mass=.9899
F=lambda s:(law.cdf(s)-.01)/mass
f=lambda s:law.pdf(s)/mass
X,W=roots_legendre(12)
def quad(l,r,n=200):
    g=np.linspace(l,r,n+1); mid=(g[1:]+g[:-1])/2; h=(r-l)/(2*n); return (mid[:,None]+h*X).ravel(),np.tile(W*h,n)
def alloc(s,U,M):
    # z first-order equation: c*z**2/exp(3s) + 3M*z**2/(f*exp(3s))=1
    p=np.asarray(s); w=np.exp(p); m=K*M/f(p); h=np.full_like(p, -.3,dtype=float)
    for _ in range(100):
        y=np.exp(h); c=np.exp(U+y/K); d=c+m
        if np.any(d<=0): d=np.maximum(d,1e-100)
        step=(np.log(d)+2*h/3-p)/(c*y/(K*d)+2/3)
        h-=np.clip(step,-1,1)
        if np.max(np.abs(step))<1e-13: break
    y=np.exp(h); return np.exp(U+y/K),w*y**(1/K)
def integral_pool(l,cp,z,q):
    s,w=quad(a,l,8); yy=(z/np.exp(s))**K
    # integral of marginal objective wrt common z
    return np.dot(w,f(s)*(1-cp*yy/z)-K*(q-cp)*F(s)*yy/z)/(l-a)
@lru_cache(maxsize=256)
def solve(q,tol=2e-9):
    def rhs(s,Y):
        c,z=alloc(s,*Y); return np.vstack([(z/np.exp(s))**K,(q-c)*f(s)])
    s=np.linspace(a,b,500); v=np.vstack([np.log(q)-.3+.25*(s-a),.001*np.sin(np.pi*(s-a)/(b-a))]); r=solve_bvp(rhs,lambda L,R:[L[1],R[1]],s,v,tol=tol,max_nodes=50000)
    assert r.success,r.message
    g=np.linspace(a,a+.12,1000); zz=alloc(g,*r.sol(g))[1]
    if np.min(np.diff(zz))>=0: return r,a,None
    # Solve a fixed-boundary BVP and bracket the aggregate stationarity residual.
    def fixed_boundary(L):
        grid=np.linspace(L,b,400)
        def bc(yl,yr):
            c,z=alloc(np.array([L]),np.array([yl[0]]),np.array([yl[1]]))
            return np.array([yl[1]-(q-c[0])*F(L),yr[1]])
        rr=solve_bvp(rhs,bc,grid,r.sol(grid),tol=tol,max_nodes=50000)
        assert rr.success,rr.message
        cp,zp=alloc(np.array([L]),*rr.sol(np.array([L])))
        return rr,cp,zp,integral_pool(L,cp[0],zp[0],q)
    LL=a+1e-5; HH=a+.12
    if fixed_boundary(LL)[3]*fixed_boundary(HH)[3]>=0: raise RuntimeError((q,fixed_boundary(LL)[3],fixed_boundary(HH)[3]))
    L=brentq(lambda x:fixed_boundary(x)[3],LL,HH,xtol=1e-11)
    rr,cp,zp,_=fixed_boundary(L)
    # KKT: cumulative gradient must nonnegative for nondecreasing choices, and vanish at end
    gg=np.linspace(a,L,201); yy=(zp[0]/np.exp(gg))**K; grd=f(gg)*(1-cp[0]*yy/zp[0])-K*(q-cp[0])*F(gg)*yy/zp[0]
    cum=np.cumsum((grd[1:]+grd[:-1])*np.diff(gg)/2)
    assert cum.min()>-1e-8,(q,L,cum.min(),cum.max())
    return rr,L,(cp[0],zp[0])
def curve(A,s):
    r,L,pool=A
    if pool is None: return alloc(s,*r.sol(s))
    return alloc(s,*r.sol(s))
def totals(A,n=100):
    _,L,pool=A; s,w=quad(L,b,n); c,z=curve(A,s); U=np.log(c)-(z/np.exp(s))**K/K; p=w*f(s); g=np.dot(p,z-c); y=np.dot(p,z); v=np.dot(p,U)
    if pool:
        c,z=pool;s,w=quad(a,L,8);p=w*f(s);g+=F(L)*(z-c);y+=F(L)*z;v+=np.dot(p,np.log(c)-(z/np.exp(s))**K/K)
    return np.array([g,y,v])
def at(func,lo,hi):
    q=brentq(lambda q:func(totals(solve(q))),lo,hi,xtol=1e-11); A=solve(q); return q,A,totals(A)
def fixed(A,d,n=100):
    _,L,pool=A; cb,zb=curve(A,np.array([b])); cb,zb=cb[0],zb[0]; cL,zL=curve(A,np.array([L])); cL,zL=cL[0],zL[0]
    sl=L+np.log1p(-d/cL)/K; sh=b+np.log1p(-d/cb)/K
    g=v=0.
    if sl>a:
        assert pool
        s,w=quad(a,sl,8);p=w*f(s); g+=p.sum()*(zL-cL+d);v+=np.dot(p,np.log(cL-d)-(zL/np.exp(s))**K/K)
    s,w=quad(max(a,sl),sh,n);p=w*f(s);lo=np.full_like(s,L);hi=np.full_like(s,b)
    for _ in range(52):
        m=(lo+hi)/2;c,_=curve(A,m);too_low=m+np.log1p(-d/c)/K<s;lo=np.where(too_low,m,lo);hi=np.where(too_low,hi,m)
    c,z=curve(A,(lo+hi)/2);c-=d;g+=np.dot(p,z-c);v+=np.dot(p,np.log(c)-(z/np.exp(s))**K/K)
    if sh<b:
        s,w=quad(sh,b,12);p=w*f(s);lo=np.full_like(s,zb);hi=np.full_like(s,2*zb)
        for _ in range(52):
            z=(lo+hi)/2; c=cb-d+z-zb; tl=1/c>z**2/np.exp(3*s);lo=np.where(tl,z,lo);hi=np.where(tl,hi,z)
        z=(lo+hi)/2;c=cb-d+z-zb;g+=np.dot(p,z-c);v+=np.dot(p,np.log(c)-(z/np.exp(s))**K/K)
    return g,v
if __name__=='__main__':
    qa,A,base=at(lambda x:x[0]-.2*x[1],1.50,1.53); print('initial q, G,Y,W, pool share',qa,base,F(A[1]),flush=True);print('baseline reconstructed',fixed(A,0.),flush=True)
    for D in [float(x)/100 for x in (sys.argv[1:] or ["5","20"])]:
        G=base[0]+D*base[1]; qb,B,v=at(lambda x:x[0]-G,(1.43 if D==.05 else 1.22),(1.45 if D==.05 else 1.25)); d=brentq(lambda d:fixed(A,d)[0]-G,0.,.6*curve(A,np.array([A[1]]))[0][0],xtol=1e-12); Gf,Wf=fixed(A,d); qc,C,vc=at(lambda x:x[2]-Wf,qb*.998,qb*1.001); print('D, loss as %Y, transfer/dG, pool shares at B and C, budget residual',D,100*(vc[0]-G)/base[1],d/(D*base[1]),F(B[1]),F(C[1]),Gf-G,flush=True)
