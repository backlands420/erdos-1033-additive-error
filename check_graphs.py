"""Builds the graphs explicitly and measures edges and the largest triangle degree sum directly. usage: check_graphs.py n0 n1 step"""
import sys
from check_small import *
def spread(L,R,dl,dr,m,adj):   # m edges, cyclic: degrees <=dl on L, <=dr on R
    l,r=len(L),len(R);q,x=divmod(m,l);pos=0
    for i,v in enumerate(L):
        for _ in range(q+(i<x)):
            z=R[pos%r];assert z not in adj[v];adj[v].add(z);adj[z].add(v);pos+=1
def nearreg(V,d,adj):          # Havel-Hakimi on the list of wanted degrees d (one unit dropped if the sum is odd)
    d=list(d)
    if sum(d)%2: d[d.index(max(d))]-=1
    r={v:x for v,x in zip(V,d)}
    while True:
        o=sorted((v for v in V if r[v]>0),key=lambda v:-r[v])
        if not o: return
        v=o[0];k=r[v];r[v]=0;t=[z for z in sorted((z for z in V if z!=v and r[z]>0 and z not in adj[v]),key=lambda z:-r[z])][:k];assert len(t)==k
        for z in t: r[z]-=1;adj[v].add(z);adj[z].add(v)
def build(n,T,p):
    a,b,c,S=p;w=n-a-b-c;A=list(range(a));B=list(range(a,a+b));C=list(range(a+b,a+b+c));W=list(range(a+b+c,n))
    adj=[set() for _ in range(n)]
    def full(X,Y):
        for x in X:
            for z in Y: adj[x].add(z);adj[z].add(x)
    full(A,B);full(A,W);full(B,C)
    u=T-n-a+c-S;v=a-b-c+S
    if c: spread(A,C,u,v,min(a*u,c*v),adj)
    s=S//2
    if S%2==0: nearreg(W,[s]*w,adj)
    else:
        h=w*s//(2*s+1);H,L=W[:h],W[h:]
        if h: spread(H,L,s+1,s,h*(s+1),adj)
        nearreg(L,[s-len(adj[z]&set(H)) for z in L],adj)
    return adj
def M(adj):
    n=len(adj);d=[len(x) for x in adj];best=0
    for i in range(n):
        for j in adj[i]:
            if j>i:
                for k in adj[i]&adj[j]:
                    if k>j: best=max(best,d[i]+d[j]+d[k])
    return sum(d)//2,best
if __name__=="__main__":
    n0,n1,st=map(int,sys.argv[1:4]);c=0
    for n in range(n0,n1+1,st):
        T=target(n);p=find(n,T)
        if p is None: print("n =",n,"skipped (no parameters)");continue
        e,m=M(build(n,T,p));assert e>=n*n//4+1 and m<=T,(n,T,p,e,m);c+=1
    print(c,"graphs built and checked, n =",n0,"to",n1,"step",st)
