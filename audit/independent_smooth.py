# Independent certificate, no FLINT. Rational closed Newton-Cotes integration
# of analytic u' with a Cauchy tail bound; interval Krawczyk in (c,y,q).
import numpy as np, math
import mpmath as mp
import sympy as sy
from scipy.integrate import quad
from scipy.optimize import root
mp.iv.dps=35; iv=mp.iv; A=iv.mpf
p=100; cs=1.139; f=np.array([.96,.03,.01]); n0=np.array([1.,4.,15.]); rr=(n0[:-1]/n0[1:])**2
up=lambda c: (c/cs)**-5*np.exp(3/p*np.logaddexp(0,p*np.log(c/cs)))
X=lambda c:1/up(c)
ui=lambda c: (c/A('1.139'))**-5*(1+(c/A('1.139'))**p)**(A(3)/p)
# exact quadrature weights for x in [-1,1], 13 nodes, degree >=12
N=12; nodes=[sy.Rational(-1)+sy.Rational(2*j,N) for j in range(N+1)]
w=sy.Matrix([[v**j for v in nodes] for j in range(N+1)]).inv()*sy.Matrix([sy.Rational(2,j+1) if j%2==0 else 0 for j in range(N+1)])
weights=[A(int(v.p))/int(v.q) for v in w]; xx=[A(int(v.p))/int(v.q) for v in nodes]; W=sum(abs(v) for v in weights)
# For |z-m|<= m/(4p), 1+(z/cs)^p lies in right half-plane and |u'(z)| <= 2u'(m).
# With h/m <= 1/(32p), Taylor tail from degree 13 <= 2u'(m)*(1/8)^13/(1-1/8).
# Integral and quadrature errors combined <= h*(2+sum|w|)*tail.
def integral(a,b):
 a0,b0=float(a.mid),float(b.mid); steps=int(math.ceil((b0-a0)*16*p/a0))+2
 h=(b-a)/(2*steps); acc=A(0); err=A(0)
 for i in range(steps):
  m=a+(2*i+1)*h
  assert (h/m).b < A(1)/(32*p)
  acc+=h*sum(wi*ui(m+h*xi) for wi,xi in zip(weights,xx))
  err+=h*(2+W)*2*ui(m)*A(1)/8**13/(1-A(1)/8)
 return acc+A([-1,1])*err.b

def system(c,y,q,a):
 n=n0*a; x=X(c); M=np.array([f[1:]@(x[1:]-q),f[2]*(x[2]-q)])
 return np.r_[f@(x-q),f[:2]*(n[:2]/np.sqrt(y[:2])-x[:2])-(1-rr)*M,n[2]/np.sqrt(y[2])-x[2], [quad(up,c[i],c[i+1],epsabs=1e-12,epsrel=1e-12)[0]-(y[i+1]-rr[i]*y[i])/2 for i in (0,1)], f@(n*np.sqrt(y)-c)]
fi=[A('.96'),A('.03'),A('.01')]; ri=[(A(1)/4)**2,(A(4)/15)**2]
def ivx(c):return 1/ui(c)
def JF(v,a,jac):
 n=[A(s)*A(a) for s in (1,4,15)];c,y,q=v[:3],v[3:6],v[6];x=[ivx(t) for t in c];z=[n[i]*iv.sqrt(y[i]) for i in range(3)];M=[sum(fi[j]*(x[j]-q) for j in range(i+1,3)) for i in range(2)]
 if not jac:return [sum(fi[i]*(x[i]-q) for i in range(3)),fi[0]*(n[0]/iv.sqrt(y[0])-x[0])-(1-ri[0])*M[0],fi[1]*(n[1]/iv.sqrt(y[1])-x[1])-(1-ri[1])*M[1],n[2]/iv.sqrt(y[2])-x[2],integral(c[0],c[1])-(y[1]-ri[0]*y[0])/2,integral(c[1],c[2])-(y[2]-ri[1]*y[1])/2,sum(fi[i]*(z[i]-c[i]) for i in range(3))]
 D=iv.matrix(7);xp=[x[i]*(2+3/(1+(c[i]/A('1.139'))**p))/c[i] for i in range(3)]
 for i in range(3):D[0,i]=fi[i]*xp[i];D[6,i]=-fi[i];D[6,i+3]=fi[i]*z[i]/(2*y[i])
 D[0,6]=-1
 for i in range(2):
  D[1+i,i]=-fi[i]*xp[i];D[1+i,3+i]=-fi[i]*z[i]/(2*y[i]**2)
  for j in range(i+1,3):D[1+i,j]=-(1-ri[i])*fi[j]*xp[j]
  D[1+i,6]=(1-ri[i])*sum(fi[i+1:]);D[4+i,i]=-1/x[i];D[4+i,i+1]=1/x[i+1];D[4+i,3+i]=ri[i]/2;D[4+i,4+i]=-A(1)/2
 D[3,2]=-xp[2];D[3,5]=-z[2]/(2*y[2]**2);return D
prev=np.array([1.12244,1.42458,4.18065,.8912,.547694,1.23966,1.06833]);tbox=[]
for a in ('1','1.01'):
 sol=root(lambda v:system(v[:3],v[3:6],v[6],float(a)),prev,tol=1e-11);prev=sol.x;assert max(abs(sol.fun))<1e-9
 mid=[A(format(v,'.16g')) for v in prev];rad=A('1e-7');box=[v+rad*A([-1,1]) for v in mid]
 J=JF(mid,a,True);Y=np.linalg.inv(np.array([[float(J[i,j].mid) for j in range(7)] for i in range(7)]));Y=iv.matrix([[A(format(t,'.17g')) for t in row] for row in Y]);D=iv.eye(7)-Y*JF(box,a,True);r=Y*iv.matrix(JF(mid,a,False))
 for i in range(7):assert (abs(r[i])+rad*sum(abs(D[i,j]) for j in range(7))).b<rad.a
 c,y,q=box[:3],box[3:6],box[6];n=[A(i)*A(a) for i in (1,4,15)];x=[ivx(v) for v in c];z=[n[i]*iv.sqrt(y[i]) for i in range(3)];M1=sum(fi[i]*(x[i]-q) for i in (1,2));M2=fi[2]*(x[2]-q);assert q>0 and M1>0 and M2>0 and z[1]>z[0] and z[2]>z[1]
 t=[1-x[i]*y[i]/z[i] for i in range(3)]; tbox.append(t);print('a',a,'Krawczyk PASS','t',*[str(v) for v in t],flush=True)
assert (tbox[1][1]-tbox[0][1])>0
print('middle change',tbox[1][1]-tbox[0][1])
