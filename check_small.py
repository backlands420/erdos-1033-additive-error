"""For every n in a range, integer search for parameters (a,b,c,w,S) proving h(n) <= T := floor(y0*n + 165 - 112*y0).
Integers only; y0 enters through a rational enclosure checked by a sign change of P. usage: check_small.py n0 n1"""
import sys
from math import floor
P=lambda y:384*y**7+1744*y**6-832*y**5-86712*y**4+379016*y**3-697963*y**2+617212*y-215708
D=10**40; lo,hi=1463877226961*10**28,1463877226962*10**28
sg=lambda k:sum(c*k**i*D**(7-i) for i,c in enumerate((-215708,617212,-697963,379016,-86712,-832,1744,384)))
assert sg(lo)*sg(hi)<0
while hi-lo>1:
    m=(lo+hi)//2
    if sg(lo)*sg(m)>0: lo=m
    else: hi=m
def target(n):
    m=n-112
    if m==0: return 165
    A,B=sorted((m*lo,m*hi)); assert A//D==B//D; return 165+A//D
def wing(w,S):            # edges on w vertices, adjacent degrees summing to at most S
    s=S//2
    if s>=w-1 or S>w: return -1
    if S%2==0: return w*s//2
    h=w*s//(2*s+1); return (w*s+h)//2
Z=(.42727842923,.24709063,.07094347)
def edges(n,T,a,b,c,S):
    w=n-a-b-c;u=T-n-a+c-S;v=a-b-c+S
    if min(a,w)<1 or min(b,c,S,u,v)<0 or u>c or v>a or 2*3*a+3*S>2*T: return -1
    m=wing(w,S)
    return -1 if m<0 else a*(b+w)+b*c+min(a*u,c*v)+m
ORD=sorted(((i,j,k) for i in range(-6,7) for j in range(-20,21) for k in range(-6,7)),key=lambda e:9*e[0]**2+e[1]**2+4*e[2]**2)
def find(n,T):
    need=n*n//4+1
    a0=round((1-3**-.5)*n)
    for a in range(a0-6,a0+7):              # two parts: b=c=0
        for S in range(max(0,T-n-a-1),T-n-a+1):
            if edges(n,T,a,0,0,S)>=need: return a,0,0,S
    p=[round(n*z) for z in Z]
    for i,j,k in ORD:
        a,b,c=p[0]+i,p[1]+j,p[2]+k
        if min(b,c)<1: continue
        s=(a*(T-n-a)+c*(b+c))//(a+c)
        for S in (s,s+1):
            if edges(n,T,a,b,c,S)>=need: return a,b,c,S
    if n<=400:                              # full search before giving up
        for a in range(1,n):
            for b in range(n-a):
                for c in range(n-a-b):
                    for S in range(max(0,b+c-a),T-n-a+c+1):
                        if edges(n,T,a,b,c,S)>=need: return a,b,c,S
if __name__=="__main__":
    n0,n1=map(int,sys.argv[1:3]);bad=[]
    for n in range(n0,n1+1):
        if find(n,target(n)) is None: bad.append(n)
    print(f"n={n0}..{n1}: no parameters found for",bad)
