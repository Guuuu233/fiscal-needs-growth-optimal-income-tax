"""Certificate for the comparison with linear taxation (Section 3). Interval arithmetic of mpmath.

CRRA 2.703, e = .405, utilitarian, two types: 2.68% of the population earn a wage 26.42 times that of the rest.
Shows that the optimal linear tax rate exceeds .675 when G = 0 and lies below .675 when G = .1 (mean wage 1),
from the sign of W'(t) = E[u'] b'(t) - E[u'z], b = tZ - G, on [0, 1). Negative rates are excluded separately, so
the statements hold for all t < 1.
Usage: python3 certify_linear_tax.py [part ...]   parts 0-7, default all.  Exit code 0 only if verified."""
import mpmath as mp, sys
mp.mp.dps=20; mp.iv.dps=20; I=mp.iv
S=lambda s:I.mpf(s)
e,g,p,h=S('.405'),S('2.703'),S('.0268'),S('26.42'); one=I.mpf(1)
D=one-p+p*h; n=[one/D,h/D]; f=[one-p,p]
fe,fg=.405,2.703; fp=.0268; fD=1-fp+fp*26.42; fn=[1/fD,26.42/fD]; ff=[1-fp,fp]
def fl(w,b):                                  # floating-point guess
    lo,hi=(max(0.,-b/w)*(1+1e-13)+1e-14),50.
    for _ in range(70):
        m=(lo+hi)/2
        if w*(w*m+b)**(-fg)>m**(1/fe): lo=m
        else: hi=m
    return (lo+hi)/2
def fb(t,G):
    lo,hi=-G if t<=0 else -.35,3.
    for _ in range(60):
        m=(lo+hi)/2
        try: r=m-t*sum(a*k*fl((1-t)*k,m) for a,k in zip(ff,fn))+G
        except Exception: r=-1
        if r<0: lo=m
        else: hi=m
    return (lo+hi)/2
def box(a,b): return I.mpf([a,b])
def L(w,B,wa,wb,ba,bb):                       # enclosure of labour supply: ln w-g ln(wl+b)-ln(l)/e=0, decreasing in l
    c=[fl(x,y) for x in (wa,wb) for y in (ba,bb)]; lo,hi=min(c),max(c); d=1e-9+.02*(hi-lo)
    lo=max(lo-d,1e-12); hi=hi+d
    F=lambda l:I.log(w)-g*I.log(w*S(l)+B)-I.log(S(l))/e
    for _ in range(40):
        if S(lo).a*w.a+B.a>0 and F(lo).a>0: break
        d*=1.6; lo-=d
        if lo<=0: raise ValueError
    else: raise ValueError
    for _ in range(40):
        if F(hi).b<0: break
        d*=1.6; hi+=d
    else: raise ValueError
    return box(lo,hi)
def dW(ta,tb,G,FG):
    T=box(ta,tb); w=[(one-T)*x for x in n]; wa=[(1-tb)*x for x in fn]; wb=[(1-ta)*x for x in fn]
    b0,b1=fb(ta,FG),fb(tb,FG); lo,hi=min(b0,b1),max(b0,b1); d=1e-8+.02*(hi-lo)+.02*(tb-ta)
    def R(b): return S(b)-T*sum(f[i]*n[i]*L(w[i],S(b),wa[i],wb[i],b,b) for i in (0,1))+G
    lo-=d; hi+=d
    for _ in range(25):
        if R(lo).b<0: break
        lo-=d; d*=1.7
    else: raise ValueError
    for _ in range(25):
        if R(hi).a>0: break
        hi+=d; d*=1.7
    else: raise ValueError
    B=box(lo,hi); l=[L(w[i],B,wa[i],wb[i],lo,hi) for i in (0,1)]
    c=[w[i]*l[i]+B for i in (0,1)]; u=[I.exp(-g*I.log(x)) for x in c]
    den=[g*w[i]/c[i]+one/(e*l[i]) for i in (0,1)]
    lw=[(one/w[i]-g*l[i]/c[i])/den[i] for i in (0,1)]; lb=[-g/c[i]/den[i] for i in (0,1)]
    Z=sum(f[i]*n[i]*l[i] for i in (0,1)); Zt=-sum(f[i]*n[i]*n[i]*lw[i] for i in (0,1)); Zb=sum(f[i]*n[i]*lb[i] for i in (0,1))
    bp=(Z+T*Zt)/(one-T*Zb)
    return sum(f[i]*u[i]*(bp-n[i]*l[i]) for i in (0,1)),l,c
def sweep(a,b,G,FG,sign):
    st=[(a,b)]; k=0
    while st:
        x,y=st.pop(); k+=1
        try: v=dW(x,y,G,FG)[0]; ok=(v.a>0 if sign>0 else v.b<0)
        except (ValueError,ZeroDivisionError,mp.libmp.ComplexResult): ok=False
        if not ok:
            if y-x<1e-7: raise SystemExit(f'FAILED at {x},{y}')
            m=(x+y)/2; st+=[(m,y),(x,m)]
    return k
def welfare(t,G,FG):
    _,l,c=dW(t,t,G,FG); return sum(f[i]*(I.exp((one-g)*I.log(c[i]))/(one-g)-I.exp((one+one/e)*I.log(l[i]))/(one+one/e)) for i in (0,1))
def tail(t1,ref):                             # t>=t1: c1>=chat would imply c1<=w1 l1+Z<chat; hence W<f1 u(chat)
    for ch in ('.05','.08','.1','.15','.2','.25','.3','.35','.4'):
        C=S(ch); w=[(one-S(t1))*x for x in n]; l=[I.exp(e*(I.log(w[i])-g*I.log(C))) for i in (0,1)]
        if (w[0]*l[0]+sum(f[i]*n[i]*l[i] for i in (0,1))).b<C.a and (f[0]*I.exp((one-g)*I.log(C))/(one-g)).b<ref.a: return ch
def negative(G,FG,ref):                       # t<0: c1=z1+t(Z-z1)-G<=z1-G as z1<=Z, and u<0; hence W<f1 max_l[u(n1 l-G)-v(l)]
    l=L(n[0],-G,fn[0],fn[0],-FG,-FG); c=n[0]*l-G
    top=f[0]*(I.exp((one-g)*I.log(c))/(one-g)-I.exp((one+one/e)*I.log(l))/(one+one/e)); r=welfare(ref,G,FG)
    if not top.b<r.a: raise SystemExit(f'FAILED: negative rates, G = {FG}')
    return mp.nstr(mp.mpf(top.b),5),mp.nstr(mp.mpf(r.a),5)
PARTS=[(0.,.6,0),(.6,.675,0),(.675,.85,1),(.85,.97,1),(.97,.999,1),'tail','neg0','neg1']
if __name__=='__main__':
    for i in map(int,sys.argv[1:] or range(8)):
        if PARTS[i] in ('neg0','neg1'):
            g1=i==7; r=negative(S('.1') if g1 else S(0),.1 if g1 else 0.,.667 if g1 else .675)
            print(f"G = {'.1' if g1 else '0'}: welfare at any t < 0 is below {r[0]}, at t = {'.667' if g1 else '.675'} it is above {r[1]}")
        elif PARTS[i]!='tail':
            a,b,g1=PARTS[i];k=sweep(a,b,S('.1') if g1 else S(0),.1 if g1 else 0.,-1 if g1 else 1);print(f"G = {'.1' if g1 else '0'}: W'(t) {'<' if g1 else '>'} 0 on [{a}, {b}], {k} subintervals")
        else:
            ch=tail('.999',welfare(.667,S('.1'),.1))
            if ch is None: raise SystemExit('FAILED: tail')
            print(f"G = .1: no optimum with t >= .999 (consumption bound {ch})")
