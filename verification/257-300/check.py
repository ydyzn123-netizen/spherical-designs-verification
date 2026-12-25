"""Verification for the ring-pair proof. The only proposed floating point
objects are integers. Every proposal is checked by Arb or exact integer tests."""
import sys, math, time
from pathlib import Path
from flint import arb, ctx
import numpy as np

root=Path(__file__).resolve().parent
S=1<<29
target=(91*S*S)//100000
bound=(S*S)//100000

def check(test):
    if not test: raise ArithmeticError("certificate did not pass")

def read(degree):
    raw=(root/f'{degree}.txt').read_text().splitlines()
    t=int(raw[0])
    check(t==degree and 1<=t<=320)
    L=t+1
    ctx.prec=2*t+112
    budgets=list(map(int,raw[1].split()))
    check(len(budgets)==L and min(budgets)>0)
    check(sum(r*r for r in budgets)<33000**2)
    rings=[]
    for line in raw[2:]:
        q,a,b=map(int,line.split())
        check(q>=3 and (b!=0 or q%2==1))
        u=arb(a)/(1<<50)
        v=arb(b)/(1<<50) if b else None
        rings.append((q,u,v))
    return L,rings,budgets

def geometry(L,rings):
    size=sum(q*(1+(b is not None)) for q,a,b in rings)
    check(size==L*L)
    heights=sorted((a,0 if v is None else j+1) for j,(q,u,v) in enumerate(rings)
                 for a in ((u,) if v is None else (u,v)))
    # Chords within a ring or between the staggered rings.
    for q,u,v in rings:
        for a in ((u,) if v is None else (u,v)):
            check(0<a and a<arb.pi())
            check(2*L*a.sin()*(arb.pi()/(2*q)).sin()>1)
    for (a,j),(b,k) in zip(heights,heights[1:]):
        if not j or j!=k: check(L*(b-a)>1)
    return size

def weights(m,q,pair):
    r=min(m%q,(-m)%q)
    low=(not pair or 100*r<=23*q)
    beta=arb(3)/5 if low else arb(8)/25
    near=(m==r or m==q-r)
    if low and m==r:
        return (beta,beta)
    if (not low) and near:
        return (beta,-(arb(5)/4)*beta/(1-beta))
    if low and m in (q-r,q+r):
        cost=arb(5)/2
    else:
        h=(2*m+q)//(2*q)
        cost=arb(22)*max(1,h-1)**2
    return (-cost*beta/(1-beta),)*2

def round_checked(y):
    scaled=S*y
    k=round(float(scaled))
    check(abs(k)<=2*S and abs(scaled-k)<1)
    return k

def sample(L,m,rings,budget):
    first=max(m,1)
    d=L-first
    count=sum(1+int(b is not None) for _,_,b in rings)
    X=np.zeros((d,2*count+1),dtype=np.int64)
    signs=np.ones(X.shape[1],dtype=np.int64)
    F=[arb(0) for _ in range(d)]
    diag=arb(1)
    for k in range(1,m+1): diag*=(arb(2*k+1)/(2*k)).sqrt()
    recurrence=[]
    for l in range(first,L):
        if l==m: A=B=None
        else:
            A=(arb(4*l*l-1)/(l*l-m*m)).sqrt()
            B=A*(arb((l-1)**2-m*m)/(4*(l-1)**2-1)).sqrt()
        D=(arb(l*(l+1))).rsqrt()
        R=(arb((l*l-m*m)*(2*l+1))/(2*l-1)).sqrt()
        recurrence.append((l,A,B,D,R))
    def waves(theta):
        sn,cs=theta.sin_cos()
        q=diag*sn**m
        prev=arb(0)
        out=[]
        A0=m/sn
        for l,A,B,D,R in recurrence:
            if A is not None: prev,q=q,A*cs*q-B*prev
            y=q*D
            out.append((y,D*(l*cs*q-R*prev)/sn,A0*y))
        return out
    idx=0
    for n,a,b in rings:
        vals=waves(a)
        pair=b is not None
        if pair: others=waves(b)
        co=weights(m,n,pair)
        if m%n==0:
            sgn=(-1)**(m//n)
            for i in range(d):
                F[i]+=n*(vals[i][0]+(sgn*others[i][0] if pair else 0))
        for r in range(2 if pair else 1):
            check(co[r]>0 or co[r]<0)
            signs[idx:idx+2]=(1 if co[r]>0 else -1)
            a0=(abs(co[r])*n/(2 if pair else 1)).sqrt()/L
            for i in range(d):
                for j in (1,2):
                    y=vals[i][j]
                    if pair: y=y+others[i][j] if r==0 else y-others[i][j]
                    X[i,idx+j-1]=round_checked(a0*y)
            idx+=2
    check(idx==X.shape[1]-1)
    e=(arb(2).sqrt() if m else arb(1))*1000000/budget
    for i in range(d): X[i,-1]=round_checked(e*F[i])
    signs[-1]=-1
    return X,signs

def test(X,signs):
    d,p=X.shape
    check(d<=320 and p<=720)
    def size(A):
        # Python integers for the precondition on all int64 products.
        norms=[sum(int(k)**2 for k in row) for row in A]
        check(max(norms)<=4*S*S)
        return sum(norms)
    check(size(X)<=2*d*S*S)
    G=(X*signs)@X.T
    G.flat[::d+1]-=target
    # Only a proposal for an integer witness
    C=np.ascontiguousarray(np.rint(np.linalg.cholesky(G.astype(float))),dtype=np.int64)
    size(C)
    diff=np.abs(G-C@C.T)
    check(diff.max()<bound)
    worst=int(np.sum(diff,axis=1).max())
    check(worst<bound)
    return worst

def verify(job):
    degree,m=job
    L,rings,budgets=read(degree)
    check(0<=m<L)
    X,signs=sample(L,m,rings,budgets[m])
    res=test(X,signs)
    return (degree,m,len(X),budgets[m],res)

if __name__=='__main__':
    from multiprocessing import Pool
    n=int(sys.argv[1]) if len(sys.argv)>1 else 1
    degrees=list(map(int,sys.argv[2:])) or sorted(int(f.stem) for f in root.glob('*.txt') if f.stem.isdecimal())
    check(len(degrees)>0)
    with Pool(n) as pool:
        for degree in degrees:
            L,rings,budgets=read(degree)
            check(geometry(L,rings)==L*L)
            jobs=[(degree,m) for m in range(L)]
            results=pool.map(verify,jobs,chunksize=1)
            check([(t,m) for t,m,d,b,r in results]==jobs)
            for row in results: print(*row,'PASS')
            print("verified",degree,"modes",L,"nodes",L*L,flush=True)

