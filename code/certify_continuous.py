"""Certificate for the example with a continuum of types (Proposition 3(b)). Arb ball arithmetic (python-flint).

Economy: s = ln n uniform on [0, 7/2]; u(c) = ln c - 8/c, so relative risk aversion is 1 + 8/(c+8) and
T(c) is convex; c = 2 at the lowest wage; the optimal schedule is t(s) = .4 sin(pi s/3.5). The welfare weights are
recovered from the first-order condition and G/Y from the allocation.
The differential equations are integrated by Taylor steps with rigorous remainders. Claims checked:
  (i)   weights positive (and increasing in the wage), z increasing, 0 <= t < 1, Assumption 3 of
        Ferriere, Grubener and Sachs (2026), T'(c(n0)) below the average of T over the average of c;
  (ii)  the linearised first-order conditions are nonsingular;
  (iii) with G/Y fixed, dln[1/(1-t)]/dln a > 0 on an interval of types.
Usage: python3 certify_continuous.py [e ...]   (default .5 .3).  Exit code 0 only if every claim is verified."""
from flint import arb, arb_series as Sr, ctx
import math,sys
def need(ok,m):
    if not ok: print('FAILED:',m);sys.exit(1)
ctx.prec=260;ORD=16;NS=300;S=arb(7)/2;DL=arb(8);TM=arb('.4');pi=arb.pi();E=K=None   # E: Frisch elasticity, K=1+1/E
def hull(a,b): return a.union(b)
def coef(s,L):                                   # series for s and L=ln c; returns L' and all coefficients
    a=s*(pi/S);t=TM*a.sin();dt=a.cos()*(TM*pi/S);m=1-t;c=L.exp();ga=1+DL/(c+DL);lx=2*L-(c+DL).log()
    n=s.exp();lnl=(s+m.log()-lx)*E;l=lnl.exp();y=(lnl*K).exp();x=lx.exp();z=n*l;zt=z*m
    num=(1+E)*m-E*dt                             # z'>0 iff num>0
    Lp=z*num/(c+E*zt*ga);return Lp,dict(t=t,dt=dt,m=m,ga=ga,l=l,c=c,x=x,z=z,num=num,Lp=Lp,y=y,a3=1/E+dt*z/(c*Lp))
def lin(d):
    y=d['y'];T=d['c']/d['ga'];B=T/d['x'];x,m,t=d['x'],d['m'],d['t'];Dt=B+E*y*m;tM=K*m/x
    g=x+(x/K)*(d['dt']/(m*m)+t/m*d['ga']*d['Lp'])   # welfare weight times q (the density is constant in s)
    a1=1/Dt;a2=-E*y*tM/Dt;a3=B/Dt;b1=m*a1;b2=m*a2+tM;b3=m*a3
    return dict(g=g,a=(a1,a2,a3),b=(b1,b2,b3),wy=-(1+E)*y,x=x,T=T,c=d['c'],ze=d['z']*E,z=d['z'],Dt=Dt)
def const(v,cap): return Sr([v],cap)
def Lseries(s0,L0,n):
    ctx.cap=n+1;s=Sr([s0,1],n+1);L=Sr([L0],1)
    for j in range(1,n+1):
        ctx.cap=j;Lp,_=coef(Sr([s0,1],j),Sr([L[i] for i in range(j)],j));L=Sr([L0]+[Lp[i]/(i+1) for i in range(j)],j+1)
    ctx.cap=n+1;return s,L
def poly(co,h):
    r=arb(0)
    for v in reversed(co): r=r*h+v
    return r
def rng(cs,bs,h,J=6):                            # range on [0,h]: J centre coefficients plus remainder
    X=hull(arb(0),h);return poly([cs[j] for j in range(J)],X)+bs[J]*X**J
def linseries(A,Y0,src,n):                       # Y=(w,N,P,Q), src=(eps,growth); P-kQ is the resource balance
    ep,pp=src;g=A['g'];a=A['a'];b=A['b'];w=[Y0[0]];N=[Y0[1]];Pp=[Y0[2]];Q=[Y0[3]];xi=[];eta=[]
    cv=lambda F,G,j:sum((F[i]*G[j-i] for i in range(j+1)),arb(0))
    for j in range(n):
        xi.append(cv(a[0],w,j)+cv(a[1],N,j)+a[2][j]*pp);eta.append(cv(b[0],w,j)+cv(b[1],N,j)+b[2][j]*pp)
        dw=cv(A['wy'],eta,j);dN=-cv(A['x'],xi,j)+g[j]*ep;ze=cv(A['ze'],eta,j);dP=ze+cv(A['T'],xi,j)+(A['c'][j]-A['T'][j])*pp
        for V,d in ((w,dw),(N,dN),(Pp,dP),(Q,ze)): V.append(d/(j+1))
    return w,N,Pp,Q,xi,eta
def steps():                                     # per step: series at the left end, series on the whole step
    h=S/NS;L0=arb(2).log();out=[];mn={}
    for i in range(NS):
        s0=h*i;sb=hull(s0,s0+h);s,Lc=Lseries(s0,L0,ORD);r=arb('1e-3')
        ctx.cap=1
        for _ in range(30):
            C=hull(L0,L0+h)+arb(0,r);Lp,_d=coef(const(sb,1),const(C,1));new=L0+hull(arb(0),h)*Lp[0]
            if C.contains(new): break
            r=r*2
        else: need(False,'a priori enclosure of c')
        C=new;_,Lb=Lseries(sb,C,ORD);ctx.cap=ORD+1
        da=coef(s,Lc)[1];db=coef(Sr([sb,1],ORD+1),Lb)[1];A=lin(da);Ab=lin(db);V=lambda k:rng((da if k in da else A)[k],(db if k in db else Ab)[k],h)
        for k,v in (('num',V('num')),('m',V('m')),('g',V('g')),('c',V('c')),('Dt',V('Dt')),('a3',V('a3'))):
            need(v>0,f'{k}>0 on step {i}');mn[k]=min(mn.get(k,9e9),float(v.lower()))
        tI=[A['T'][j]/(j+1) for j in range(ORD)];It=poly(tI,h)*h+Ab['T'][ORD]*h**(ORD+1)/(ORD+1);cI=[A['c'][j]/(j+1) for j in range(ORD)];zI=[A['z'][j]/(j+1) for j in range(ORD)];hh=h**(ORD+1)
        Ic=poly(cI,h)*h+Ab['c'][ORD]*hh/(ORD+1);Iz=poly(zI,h)*h+Ab['z'][ORD]*hh/(ORD+1)
        L1=poly([Lc[j] for j in range(ORD)],h)+Lb[ORD]*h**ORD
        need(rng([(j+1)*A['g'][j+1] for j in range(8)],[(j+1)*Ab['g'][j+1] for j in range(8)],h)>0,f'weights increasing on step {i}')
        mn['gmax']=max(mn.get('gmax',0.),float(V('g').upper()))
        out.append((A,Ab,h,s0,Ic,Iz,V('t'),It));L0=L1
    return out,mn,L0
def propagate(st,Y,src,record=False):
    rec=[]
    for A,Ab,h,s0,*_ in st:
        ser=linseries(A,Y,src,ORD);W=[v+arb(0,'1e-60') for v in Y]
        for _ in range(80):
            e1=linseries(Ab,W,src,1);new=[Y[k]+hull(arb(0),h)*e1[k][1] for k in range(4)]
            if all(W[k].contains(new[k]) for k in range(4)): break
            W=[new[k]+arb(0,abs(new[k]-Y[k]).upper()/10+arb('1e-60')) for k in range(4)]
        else: need(False,'a priori enclosure of (w,N)')
        for _ in range(2): e1=linseries(Ab,new,src,1);new=[Y[k]+hull(arb(0),h)*e1[k][1] for k in range(4)]
        if record:
            rs=linseries(A,Y,src,8);re=linseries(Ab,new,src,8);D=rng([u-v for u,v in zip(rs[4],rs[5])],[u-v for u,v in zip(re[4],re[5])],h);a,b=A['a'],A['b'];x0=a[0][0]*Y[0]+a[1][0]*Y[1]+a[2][0]*src[1];e0=b[0][0]*Y[0]+b[1][0]*Y[1]+b[2][0]*src[1]
            rec.append((s0,x0-e0,D,x0))
        rb=linseries(Ab,new,src,ORD);Y=[poly(ser[k][:ORD],h)+rb[k][ORD]*h**ORD for k in range(4)]
    return Y,rec
def up(x): return f"{math.ceil(float((x.exp()*10000).upper()))/10000:.4f}"          # interval ends are rounded inward
def down(x): return f"{math.floor(float((x.exp()*10000).lower()))/10000:.4f}"
def main(es):
    global E,K
    E=arb(es);K=1+1/E;st,mn,LS=steps();k=1-sum((q[4] for q in st),arb(0))/sum((q[5] for q in st),arb(0));need(k>0 and k<1,'0 < G/Y < 1')
    th=sum((q[7] for q in st),arb(0))/sum((q[4] for q in st),arb(0));T1=1-2*DL**2/(2+2*DL)**2;need(T1<th,'level condition fails')
    print(f"e = {es}: weights positive and increasing, q s from {mn['g']:.3f} to {mn['gmax']:.3f}; z increasing; 1-t >= {mn['m']:.3f}; Assumption 3 margin {mn['a3']:.3f}")
    print(f"  c(n1) = {LS.exp().str(9)}, G/Y = {k.str(9)}, T'(c(n0)) = {T1.str(5)} < {th.str(5)} = average T / average c")
    z=arb(0);o=arb(1);Y1,_=propagate(st,[o,z,z,z],(z,z));Y2,_=propagate(st,[z,z,z,z],(o,z));Y3,_=propagate(st,[z,z,z,z],(z,o));R=lambda Y:Y[2]-k*Y[3]
    det=Y1[1]*R(Y2)-Y2[1]*R(Y1);need(not det.contains(0),'nonsingular linear system')
    w0=(-Y3[1]*R(Y2)+Y2[1]*R(Y3))/det;ep=(-Y1[1]*R(Y3)+Y3[1]*R(Y1))/det;print(f"  determinant {det.str(8)}, -dln q/dln a = {ep.str(8)}")
    _,rec=propagate(st,[w0,z,z,z],(ep,o),True);pos=[bool(q[2]>0) for q in rec];neg=[bool(q[2]<0) for q in rec];need(any(pos),'an interval with rising rates')
    a=pos.index(True);b=a
    while pos[b+1]: b+=1
    h=S/NS;need(sum(pos)==b+1-a,'the interval is unique up to undecided steps')
    print(f"  marginal rate rises for every wage in [{up(h*a)}, {down(h*(b+1))}] (ln n from {a}/{NS} to {b+1}/{NS} of 3.5), at least {1000*(b+1-a)//NS/10:.1f}% of types; falls on {sum(neg)} steps of {NS}; undecided {NS-sum(pos)-sum(neg)}")
    for i in range(0,NS,NS//10):
        q=rec[i];A=st[i][0];tt=1-A['b'][0][0]/A['a'][0][0];print(f"    n = {float(q[0].exp()):7.4f}  t = {float(tt):.5f}  dt/dln a = {float(q[1]*(1-tt)):+.7f}")
if __name__=='__main__':
    for a in sys.argv[1:] or ['.5','.3']: main(a)
