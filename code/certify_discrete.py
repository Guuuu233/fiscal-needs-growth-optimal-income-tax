"""Certificate for the three-type example (Proposition 3(a)). Arb ball arithmetic (python-flint).

u'(c) = r^(-5) (1 + r^p)^(3/p), r = c/1.139: relative risk aversion 2 + 3/(1 + r^p), analytic and strictly
decreasing from 5 to 2. e = 1, G = 0, utilitarian weights; wages (1,4,15), population shares (.96,.03,.01).
For productivity 1 and 1.01 the program encloses a solution of the first-order conditions (Krawczyk test) and
checks all incentive constraints, positive multipliers and increasing earnings. The problem is concave, so
each solution is the global optimum. The idea of a Krawczyk certificate for the full set of optimality
conditions is due to GPT-6.2, which applied it to the piecewise CRRA version.
Usage: python3 certify_discrete.py [p ...]   (default 100 40).  Exit code 0 only if every claim is verified."""
from flint import arb, acb, arb_mat, ctx
import mpmath as mp, sys
def need(ok,m):
    if not ok: print('FAILED:',m);sys.exit(1)
ctx.prec=160; mp.mp.dps=45
F=['.96','.03','.01'];N=['1','4','15'];CS='1.139'
def mpx(c,p): r=c/mp.mpf(CS);return r**5*(1+r**p)**(-mp.mpf(3)/p)
def approx(p,a,g):
    f=[mp.mpf(v) for v in F];n=[mp.mpf(v)*mp.mpf(a) for v in N];R=[(n[i]/n[i+1])**2 for i in range(2)]
    Du=lambda s,t:mp.quad(lambda v:1/mpx(v,p),[s,mp.mpf(CS)*mp.mpf('.95'),mp.mpf(CS),mp.mpf(CS)*mp.mpf('1.08'),t] if s<mp.mpf(CS)*mp.mpf('.95') else sorted([s,t,*[mp.mpf(CS)*mp.mpf(w) for w in('1','1.08') if s<mp.mpf(CS)*mp.mpf(w)<t]]))
    def S(*v):
        c,y,q=v[:3],v[3:6],v[6];X=[mpx(w,p) for w in c];M1=(X[1]-q)*f[1]+(X[2]-q)*f[2];M2=(X[2]-q)*f[2]
        return [M1+(X[0]-q)*f[0],f[0]*(n[0]/mp.sqrt(y[0])-X[0])-(1-R[0])*M1,f[1]*(n[1]/mp.sqrt(y[1])-X[1])-(1-R[1])*M2,n[2]/mp.sqrt(y[2])-X[2],
                Du(c[0],c[1])-(y[1]-R[0]*y[0])/2,Du(c[1],c[2])-(y[2]-R[1]*y[1])/2,sum(f[i]*(n[i]*mp.sqrt(y[i])-c[i]) for i in range(3))]
    return [v for v in mp.findroot(S,g,tol=1e-34,maxsteps=60)]
A=lambda s:arb(s)
def x_(c,p): r=c/A(CS);return (5*r.log()-(A(3)/p)*(1+(p*r.log()).exp()).log()).exp()
def rra(c,p): r=c/A(CS);return 2+3/(1+(p*r.log()).exp())
def up(z,an,p): r=z/acb(A(CS));L=r.log(analytic=an);return (-5*L+(acb(3)/p)*(1+(p*L).exp()).log(analytic=an)).exp()
def du(s,t,p):                                   # encloses the integral of u' from s to t
    ms,mt=s.mid(),t.mid();cs=A(CS);pts=[ms]+[w for w in (cs*A('.97'),cs,cs*A('1.03')) if ms<w and w<mt]+[mt]
    I=sum((acb.integral(lambda z,an:up(z,an,p),acb(pts[i].mid()),acb(pts[i+1].mid())).real for i in range(len(pts)-1)),A(0))
    return I+(t-mt)/x_(t,p)-(s-ms)/x_(s,p)
def system(v,p,a,jac):
    f=[A(w) for w in F];n=[A(w)*A(a) for w in N];R=[(n[i]/n[i+1])**2 for i in range(2)];c,y,q=v[:3],v[3:6],v[6];X=[x_(w,p) for w in c]
    M2=(X[2]-q)*f[2];M1=(X[1]-q)*f[1]+M2;z=[n[i]*y[i].sqrt() for i in range(3)]
    if not jac: return [M1+(X[0]-q)*f[0],f[0]*(z[0]/y[0]-X[0])-(1-R[0])*M1,f[1]*(z[1]/y[1]-X[1])-(1-R[1])*M2,z[2]/y[2]-X[2],du(c[0],c[1],p)-(y[1]-R[0]*y[0])/2,du(c[1],c[2],p)-(y[2]-R[1]*y[1])/2,sum((f[i]*(z[i]-c[i]) for i in range(3)),A(0))]
    J=[[A(0)]*7 for _ in range(7)];Xc=[X[i]*rra(c[i],p)/c[i] for i in range(3)]
    for i in range(3): J[0][i]=f[i]*Xc[i];J[6][i]=-f[i];J[6][3+i]=f[i]*z[i]/(2*y[i])
    J[0][6]=-(f[0]+f[1]+f[2]);J[1][0]=-f[0]*Xc[0];J[1][3]=-f[0]*z[0]/(2*y[0]**2);J[1][1]=-(1-R[0])*f[1]*Xc[1];J[1][2]=-(1-R[0])*f[2]*Xc[2];J[1][6]=(1-R[0])*(f[1]+f[2])
    J[2][1]=-f[1]*Xc[1];J[2][4]=-f[1]*z[1]/(2*y[1]**2);J[2][2]=-(1-R[1])*f[2]*Xc[2];J[2][6]=(1-R[1])*f[2];J[3][2]=-Xc[2];J[3][5]=-z[2]/(2*y[2]**2)
    for i in range(2): J[4+i][i]=-1/X[i];J[4+i][i+1]=1/X[i+1];J[4+i][3+i]=R[i]/2;J[4+i][4+i]=-A(1)/2
    return J
def certify(p,a,g):
    root=approx(p,a,g);s=[mp.nstr(v,40) for v in root];ctr=[A(w) for w in s];rad=A('1e-20');box=[w+rad*arb(0,1) for w in ctr];pa=A(p)
    Jm=system(ctr,pa,a,True);Y=arb_mat(7,7,[w.mid() for w in arb_mat(7,7,[w for r in Jm for w in r]).inv().entries()])
    D=arb_mat(7,7,[A(int(i==j)) for i in range(7) for j in range(7)])-Y*arb_mat(7,7,[w for r in system(box,pa,a,True) for w in r]);r=Y*arb_mat(7,1,system(ctr,pa,a,False))
    for i in range(7):                           # row by row, no comparison in floating point
        row=sum((abs(D[i,j]) for j in range(7)),A(0));need(row<1 and abs(r[i,0])+row*rad<rad,f'Krawczyk inclusion, row {i}')
    f=[A(w) for w in F];n=[A(w)*A(a) for w in N];c,y,lam=box[:3],box[3:6],box[6];X=[x_(w,pa) for w in c];z=[n[i]*y[i].sqrt() for i in range(3)];M2=(X[2]-lam)*f[2];M1=(X[1]-lam)*f[1]+M2
    need(lam>0 and M1>0 and M2>0,'positive multipliers');need(z[1]>z[0] and z[2]>z[1],'increasing earnings');need(c[0]>0 and c[1]>c[0] and c[2]>c[1],'increasing consumption')
    u=[A(0),du(c[0],c[1],pa)];u.append(u[1]+du(c[1],c[2],pa));U=[u[i]-y[i]/2 for i in range(3)]
    sl=[U[i]-U[j]+((n[j]/n[i])**2-1)*y[j]/2 for i in range(3) for j in range(3) if i!=j and i!=j+1];need(all(w>A('.22') for w in sl),'slack incentive constraints')
    t=[1-X[i]*y[i]/z[i] for i in range(3)];print(f"  p = {p}, a = {a}: c = {', '.join(w.str(8,radius=False) for w in c)}; t = {t[0].str(9,radius=False)}, {t[1].str(9,radius=False)}, 0; multipliers {M1.str(5,radius=False)}, {M2.str(5,radius=False)}")
    return root,t
START={'100':[1.12244,1.42458,4.18065,.8912,.547694,1.23966,1.06833],'40':[1.12791,1.42784,4.18395,.902849,.544494,1.23575,1.06152]}
if __name__=='__main__':
    for ps in sys.argv[1:] or ['100','40']:
        need(ps in START,'p must be 100 or 40');p=int(ps);r,t0=certify(p,'1',START[ps]);_,t1=certify(p,'1.01',r);d=[t1[i]-t0[i] for i in range(2)];need(d[0]<0 and d[1]>0,'signs of the changes')
        print(f"  verified: productivity +1% changes the wedge of type 1 by {d[0].str(8)} and of type 2 by {d[1].str(8)}")
