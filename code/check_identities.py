"""Exact check, in rational arithmetic with random values, of the algebraic identities used in the proofs of
Theorem 1 (Section 4) and Theorem 2 (Appendix B). Exit code 0 only if all hold exactly."""
from fractions import Fraction as Q
import random
def need(ok):
    if not ok: raise SystemExit('FAILED')
random.seed(7);R=lambda:Q(random.randint(1,40),random.randint(1,20));SG=lambda:random.choice([-1,1])*R()
CNT=[0,0]
for _ in range(400):
    n=random.randint(1,5);r=[Q(random.randint(1,19),20) for _ in range(n)];y=[R()]
    for v in r: y.append(y[-1]*v)                       # y[n]=y_b^+
    ya,yb=y[0],y[n];f=[R() for _ in range(n)];g=[R() for _ in range(n)];x,B,e,eps=R(),R(),R(),R();F=sum(f);M0=SG();M1=M0+sum(g)-x*F
    zF=ya*M0-yb*M1+sum(g[i]*y[i] for i in range(n))      # sum of the first-order conditions in the pool
    if zF<=0: continue
    z=zF/F;M=[M0]
    for i in range(n): M.append(M[-1]+g[i]-x*f[i])
    need(sum(f[i]*(z-x*y[i]) for i in range(n))==sum((y[i]-y[i+1])*M[i+1] for i in range(n)))   # first-order conditions in the pool
    C=(ya-yb)/zF;ta=1-x*ya/z;tb=1-x*yb/z;Ga=sum(g[i]*(y[i]-yb) for i in range(n))/zF;Gb=sum(g[i]*(ya-y[i]) for i in range(n))/zF
    need(C*M0==tb-Ga and C*M1==ta+Gb)                   # M at the two ends of the pool and the end wedges
    xi,N0=SG(),SG();N1=N0-x*F*xi+eps*sum(g);eta=(ya*N0-yb*N1+eps*sum(g[i]*y[i] for i in range(n)))/zF
    need(zF*eta==(ya-yb)*N1+x*F*xi*ya-eps*sum(g[i]*(ya-y[i]) for i in range(n)))               # linearised
    CNT[0]+=1;p,h=xi-eps,eta-eps;E0,E1=eps*M0-N0,eps*M1-N1;need(C*E0==p*(1-tb)-h and C*E1==p*(1-ta)-h and E1-E0==x*F*p)
    th=lambda v:B/(B+e*v);rho=lambda v:th(v)*p+(1-th(v))*h;need(rho(ya)==(B*xi+e*ya*eta)/(B+e*ya)-eps)
    need(C*(E0+rho(ya)*M0)==(p-h)*(1-(1-th(ya))*tb)-rho(ya)*Ga and C*(E1+rho(yb)*M1)==(p-h)*(1-(1-th(yb))*ta)+rho(yb)*Gb)  # K at the two ends
print(f'identities within a pool (Section 4): exact in all {CNT[0]} admissible draws')
# Growth (Appendix B): random (xi, eta, N) satisfying the linearised conditions; dG-k dY directly and by the formula
for _ in range(4000):
    m=random.randint(2,5);e,eps,k=R(),SG(),Q(random.randint(0,19),20);K=1+1/e;f=[R() for _ in range(m)];x=[R() for _ in range(m)];g=[R() for _ in range(m)]
    s=sum(x[i]*f[i] for i in range(m))/sum(g);g=[v*s for v in g];M=[sum(x[j]*f[j]-g[j] for j in range(i,m)) for i in range(m+1)];r=[Q(random.randint(1,19),20) for _ in range(m-1)]+[Q(1)]
    y=[];z=[]
    ok=True
    for i in range(m):                                   # f(z-xy)=(1-R)yM -> z=y(x+(1-R)M/f)
        w=x[i]+(1-r[i])*M[i+1]/f[i];yy=R();y.append(yy);z.append(yy*w);ok&=w>0
    if not ok: continue
    yp=[r[i]*y[i] for i in range(m)];Du=[(y[i+1]-yp[i])/K for i in range(m-1)]
    if any(v<=0 for v in Du): continue
    T=[R() for _ in range(m)];B=[T[i]/x[i] for i in range(m)];c=[R() for _ in range(m)]
    Tb=[(B[i+1]-B[i])/Du[i]+1 for i in range(m-1)]       # B_{i+1}-B_i=(T̄_i-1)Δu_i
    # solve for xi_1..xi_m by recursion; N_m=0 pins down xi_1
    def run(xi0):
        xi=[xi0];N=[Q(0)];eta=[];
        for i in range(m):
            N.append(N[i]-x[i]*f[i]*xi[i]+g[i]*eps);t=1-x[i]*y[i]/z[i];a=(y[i]-yp[i])/(f[i]*z[i]);eta.append((1-t)*xi[i]+a*N[i+1])
            if i<m-1:                                    # B'(xi'-1)+e y' eta'=B(xi-1)+e y^+ eta, and eta' is linear in xi'
                L=B[i]*(xi[i]-1)+e*yp[i]*eta[i];j=i+1;t2=1-x[j]*y[j]/z[j];a2=(y[j]-yp[j])/(f[j]*z[j]);n0=N[i+1]+g[j]*eps
                xi.append((L+B[j]-e*y[j]*a2*n0)/(B[j]+e*y[j]*((1-t2)-a2*x[j]*f[j])))
        return xi,eta,N
    a0=run(Q(0));a1=run(Q(1))
    if a1[2][m]==a0[2][m]: continue
    xi,eta,N=run(-a0[2][m]/(a1[2][m]-a0[2][m]));need(N[m]==0)
    CNT[1]+=1;dY=sum(f[i]*z[i]*e*eta[i] for i in range(m));dC=sum(f[i]*T[i]*(1-xi[i])-f[i]*c[i] for i in range(m))   # spending at the price 1/a: d(pc)=dc-c
    C=sum(f[i]*c[i] for i in range(m));tb=sum(f[i]*T[i] for i in range(m))/C;E=[eps*M[i]-N[i] for i in range(m+1)]
    need((1-k)*dY-dC==C*(1-tb+eps*(tb+e))+((1-k)*sum(f[i]*z[i] for i in range(m))-C)*e*eps-sum(E[i+1]*(Tb[i]+e-k*(1+e))*Du[i] for i in range(m-1)))
print(f'growth identities (Appendix B): exact in all {CNT[1]} admissible draws')
need(min(CNT)>=100)
