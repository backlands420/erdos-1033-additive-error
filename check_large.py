"""Exact rational verification of the constants used in the proof for n >= 20000 (Fractions and interval arithmetic only)."""
from fractions import Fraction as Q
from itertools import product
PP=[Q(x) for x in(-215708,617212,-697963,379016,-86712,-832,1744,384)]
# ---- arithmetic modulo P
def tr(p):
    p=p[:]
    while p and p[-1]==0:p.pop()
    return p
def add(p,q,s=1): m=max(len(p),len(q));return tr([(p[i] if i<len(p) else 0)+s*(q[i] if i<len(q) else 0) for i in range(m)])
def mul(p,q):
    r=[Q(0)]*(len(p)+len(q)) 
    for i,x in enumerate(p):
        for j,z in enumerate(q): r[i+j]+=x*z
    return tr(r)
def dm(p,q):
    p=tr(p);o=[Q(0)]*max(1,len(p)-len(q)+1)
    while len(p)>=len(q):
        k=p[-1]/q[-1];d=len(p)-len(q);o[d]=k;p=add(p,[Q(0)]*d+[k*x for x in q],-1)
    return tr(o),p
class K:
    def __init__(s,p): s.p=dm([Q(x) for x in p],PP)[1]
    def c(o): return o if isinstance(o,K) else K([o])
    def __add__(s,o): return K(add(s.p,K.c(o).p))
    __radd__=__add__
    def __sub__(s,o): return K(add(s.p,K.c(o).p,-1))
    def __rsub__(s,o): return K.c(o)-s
    def __mul__(s,o): return K(mul(s.p,K.c(o).p))
    __rmul__=__mul__
    def __truediv__(s,o):
        a,b,x,z=PP,K.c(o).p,[],[Q(1)]
        while len(b)>1: q,r=dm(a,b);a,b,x,z=b,r,z,add(x,mul(q,z),-1)
        assert len(b)==1;return s*K([t/b[0] for t in z])
    def zero(s): return not s.p
# ---- intervals
class I:
    def __init__(s,l,h=None): s.l=Q(l);s.h=Q(l if h is None else h);assert s.l<=s.h
    def c(o): return o if isinstance(o,I) else I(o)
    def __add__(s,o): o=I.c(o);return I(s.l+o.l,s.h+o.h)
    __radd__=__add__
    def __neg__(s): return I(-s.h,-s.l)
    def __sub__(s,o): return s+(-I.c(o))
    def __rsub__(s,o): return I.c(o)-s
    def __mul__(s,o): o=I.c(o);v=[s.l*o.l,s.l*o.h,s.h*o.l,s.h*o.h];return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(s,o): o=I.c(o);assert o.l*o.h>0;return s*I(1/o.h,1/o.l)
    def mag(s): return max(abs(s.l),abs(s.h))
ev=lambda y:sum(c*y**i for i,c in enumerate(PP))
lo,hi=Q(1463877226961,10**12),Q(1463877226962,10**12);assert ev(lo)*ev(hi)<0
for _ in range(150):
    m=(lo+hi)/2
    if ev(lo)*ev(m)>0: lo=m
    else: hi=m
def r(x,up): D=10**40;return Q(-((-x.numerator*D)//x.denominator) if up else (x.numerator*D)//x.denominator,D)
y=I(r(lo,0),r(hi,1))
def params(y):
    nu=(76*y*y*y-388*y*y+703*y-436)/(4*y*y*y-428*y*y+1269*y-953)
    z1=(-13988*y*y*y+69464*y*y-131761*y+87992)/(25500*y*y*y-203232*y*y+389219*y-214046)
    k=(nu-(nu+2)*z1)/(2*nu*(nu-1)*(nu-1))
    return z1,k*(4*nu*nu-5*nu+2)/2,k*nu/2
def F(A,B,C,y): return -3*A*A*A+A*A*B-7*A*A*C-5*A*C*C-C*C*C-A*B*C-B*B*C+2*B*C*C+(A-A*A-A*B+3*A*C)*y+4*A*A+A*B+A*C+B*C+C*C-2*A-C
def dF(A,B,C,y): return (-9*A*A+2*A*B-14*A*C-5*C*C-B*C+(1-2*A-B+3*C)*y+8*A+B+C-2,
  A*A-A*C-2*B*C+2*C*C-A*y+A+C, -7*A*A-10*A*C-3*C*C-A*B-B*B+4*B*C+3*A*y+A+B+2*C-1)
def HF(A,B,C,y): return ((-18*A+2*B-14*C-2*y+8,2*A-C-y+1,-14*A-10*C-B+3*y+1),(None,-2*C,-A-2*B+4*C+1),(None,None,-10*A-6*C+4*B+2))
# 1. polynomial identities, tested exactly on 5^4 grids (every degree is at most 3 in each variable)
G=[Q(k,3) for k in range(5)]
def Estar(A,B,C,y): s=(A*(y-1-A)+C*(B+C))/(A+C);u=y-1-A+C-s;v=A-B-C+s;W=1-A-B-C;assert A*u==C*v;return A*(B+W)+B*C+A*u+W*s/4
for A,B,C,t in product(G[1:],G,G,G): assert F(A,B,C,t)==4*(A+C)*(Estar(A,B,C,t)-Q(1,4))
e=Q(1,7)
for A,B,C,t in product(G,repeat=4):
    x=(A,B,C)
    for i in range(3):
        f=lambda k:F(*[x[j]+(k*e if i==j else 0) for j in range(3)],t)
        d3=(f(2)-2*f(1)+2*f(-1)-f(-2))/(2*e**3);assert (f(1)-f(-1))/(2*e)-d3*e*e/6==dF(*x,t)[i]      # exact for cubics
        for j in range(i,3):
            g=lambda k:dF(*[x[l]+(k*e if l==j else 0) for l in range(3)],t)[i];assert (g(1)-g(-1))/(2*e)==HF(*x,t)[i][j]  # exact for quadratics
print("1. F = 4(A+C)(E*-1/4); gradient and Hessian formulas: ok")
z=params(K([0,1]));Y=K([0,1]);assert F(*z,Y).zero() and all(g.zero() for g in dF(*z,Y));print("2. F and its gradient vanish at (z1,z2,z3) in Q(y0): ok")
z=params(y);assert max(t.h-t.l for t in z)<Q(1,10**25);print("   z =",[round(float(t.l),10) for t in z])
N=20000;rad=Q(5,2)/N;bx=[I(t.l-rad,t.h+rad) for t in z];A,B,C=bx;W=1-A-B-C
H=HF(A,B,C,y);sF=sum(H[i][j].mag()*(1 if i==j else 2) for i in range(3) for j in range(i,3))
quad=sF*Q(25,4)/2/(4*(A+C).l);print("3. E*(a,b,c,y0 n) >= n^2/4 - q, q =",round(float(quad),3))
def sgrad(A,B,C): D=A+C;s=(A*(y-1-A)+C*(B+C))/D;return s,(y-1-2*A-s)/D,C/D,(B+2*C-s)/D
s,gA,gB,gC=sgrad(*bx);D=A+C
HS=[[(-2-2*gA)/D,(0-gB)/D,(0-gA-gC)/D],[None,I(0),(1-gB)/D],[None,None,(2-2*gC)/D]]
sS=sum(HS[i][j].mag()*(1 if i==j else 2) for i in range(3) for j in range(i,3))
delta=165-112*y-1;tau=(delta+1).h
err=(2*Q(5,2)*sS+ 2*2*tau*max(C.h,A.h)/D.l**2)/N   # shift error of S* over the 125 points, n>=N
_,a0,b0,c0=sgrad(*z);import math
res=[]
for i,j,k in product(range(-2,3),repeat=3):
    v=i*a0+j*b0+k*c0;f=math.floor(v.l);assert math.floor(v.h)==f;res.append((v.l-f,v.h-f))
res.sort();gap=max([res[t+1][1]-res[t][0] for t in range(124)]+[res[0][1]+1-res[-1][0]]);print("4. largest circular gap",round(float(gap),6),"shift error",round(float(err),6))
g2,g1=Q(6,1000),Q(17,1000);assert gap+2*err<=g1+g2
up=(A-W/4).h*g2;dn=(C+W/4).h*g1;gain=(A*(C+W/4)/D).l*delta.l;rate=gain-max(up,dn)
Smin=(s.l)*N-1;wing=1+W.h/(4*(s.l-Q(1,N)))
print("5. gain per n",round(float(gain),6),"rounding loss per n",round(float(max(up,dn)),6),"constant loss",round(float(quad+wing),3))
tot=rate*N-quad-wing;print("   E - n^2/4 >=",round(float(tot),3),"at n = 20000, increasing in n");assert rate>0 and tot>1
eps=Q(1,1000)+tau/N;S=I(s.l-eps,s.h+eps);u=y-1-A+C-S;v=A-B-C+S
assert u.l-eps>0 and (C-u).l>eps and v.l>0 and (A-v).l>0 and (y-3*A-Q(3,2)*S).l>eps and (W-S).l>eps and min(A.l,B.l,C.l,W.l,S.l)>0;print("6. feasibility of all parameters: ok")
